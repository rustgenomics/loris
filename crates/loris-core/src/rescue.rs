//! Phase 4 specialized variant rescue modules (zero `.lidx v2` bloat):
//! 1. **Long ITD / Tandem Duplication Clip-Consensus Rescue (`24–180 bp`, e.g., `FLT3-ITD`):**
//!    Clusters high-BQ soft-clipped reads (`>= 15 bp`) sharing a CSG breakpoint, builds a
//!    position-wise consensus overhang, and matches it back against the local exon sequence
//!    (`24..=180 bp` upstream for right-clips or downstream for left-clips) to recover large
//!    tandem duplications that exceed the `±40 bp` Gotoh indel band width.
//! 2. **Canonical `±20 bp` Intronic Splice-Flank (`GT/AG`) Genotyping:**
//!    Aligns exon-boundary soft-clipped consensus overhangs against compact `±20 bp` intronic
//!    flank reference sequences (from `.lann` `SpliceFlanks` or a supplied table) to recover
//!    retained-intron / read-through canonical `±1–2 bp` splice donor/acceptor mutations.

use crate::indel::{left_normalize_indel, CompactAlleleStr, IndelKey};
use crate::lann::format::{complement_base, LannBinding, MmapAnn};
use crate::pileup::UniqueStartTracker;
use langur_core::index::MmapIndex;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use smallvec::SmallVec;

/// Number of outward intronic flank bases tracked for exact read-level haplotype phasing.
const SPLICE_FLANK_HAP_LEN: usize = 20;
const HAP20_SEQ_MASK: u64 = (1u64 << (2 * SPLICE_FLANK_HAP_LEN)) - 1;
const HAP20_VALID_MASK: u32 = (1u32 << SPLICE_FLANK_HAP_LEN) - 1;
/// Exact commutative-monoid cap on distinct 20-bp clip prefixes per breakpoint.
const MAX_HAP20_DISTINCT: usize = 512;

/// Exact commutative-monoid multiset of 20-bp clip prefixes (`(seq20, valid20) -> count`).
///
/// Stores up to 4 distinct prefixes inline (zero heap alloc for 95%+ of breakpoints), promotes to a
/// hash map up to `MAX_HAP20_DISTINCT`, and absorbs into `Overflow` above that threshold so chunk
/// merging is strictly associative and commutative across arbitrary `-t` thread counts.
#[derive(Clone, Debug)]
enum Hap20Sketch {
    Small(SmallVec<[(u64, u32, u32); 4]>),
    Map(FxHashMap<(u64, u32), u32>),
    Overflow,
}

impl Hap20Sketch {
    #[inline]
    fn from_single(seq20: u64, valid20: u32) -> Self {
        let mut v = SmallVec::new();
        v.push((seq20, valid20, 1));
        Self::Small(v)
    }

    #[inline]
    fn record(&mut self, seq20: u64, valid20: u32, cnt: u32) {
        if cnt == 0 {
            return;
        }
        match self {
            Self::Overflow => {}
            Self::Small(v) => {
                for (s, m, c) in v.iter_mut() {
                    if *s == seq20 && *m == valid20 {
                        *c = c.saturating_add(cnt);
                        return;
                    }
                }
                if v.len() < 4 {
                    v.push((seq20, valid20, cnt));
                } else {
                    let mut map: FxHashMap<(u64, u32), u32> =
                        FxHashMap::with_capacity_and_hasher(8, Default::default());
                    for &(s, m, c) in v.iter() {
                        map.insert((s, m), c);
                    }
                    map.insert((seq20, valid20), cnt);
                    *self = Self::Map(map);
                }
            }
            Self::Map(map) => {
                if let Some(c) = map.get_mut(&(seq20, valid20)) {
                    *c = c.saturating_add(cnt);
                } else if map.len() < MAX_HAP20_DISTINCT {
                    map.insert((seq20, valid20), cnt);
                } else {
                    *self = Self::Overflow;
                }
            }
        }
    }

    fn merge_from(&mut self, other: &Self) {
        if matches!(self, Self::Overflow) {
            return;
        }
        match other {
            Self::Overflow => {
                *self = Self::Overflow;
            }
            Self::Small(v) => {
                for &(s, m, c) in v {
                    self.record(s, m, c);
                    if matches!(self, Self::Overflow) {
                        return;
                    }
                }
            }
            Self::Map(map) => {
                for (&(s, m), &c) in map {
                    self.record(s, m, c);
                    if matches!(self, Self::Overflow) {
                        return;
                    }
                }
            }
        }
    }

    /// Count `(n_both_alt, n_both_ref)` across clips covering both `d1` and `d2` (`d1, d2 < 20`),
    /// returning `None` if the sketch overflowed `> MAX_HAP20_DISTINCT` distinct prefixes.
    #[inline]
    fn count_pair_cis_counts(
        &self,
        d1: usize,
        ref1: usize,
        alt1: usize,
        d2: usize,
        ref2: usize,
        alt2: usize,
    ) -> Option<(u32, u32)> {
        if d1 >= SPLICE_FLANK_HAP_LEN || d2 >= SPLICE_FLANK_HAP_LEN {
            return Some((0, 0));
        }
        let bit1 = 1u32 << d1;
        let bit2 = 1u32 << d2;
        let sh1 = (2 * d1) as u32;
        let sh2 = (2 * d2) as u32;
        let r1 = ref1 as u64;
        let a1 = alt1 as u64;
        let r2 = ref2 as u64;
        let a2 = alt2 as u64;
        let mut both_alt = 0u32;
        let mut both_ref = 0u32;
        let mut visit = |s: u64, m: u32, c: u32| {
            if (m & bit1) != 0 && (m & bit2) != 0 {
                let v1 = (s >> sh1) & 3;
                let v2 = (s >> sh2) & 3;
                if v1 == a1 && v2 == a2 {
                    both_alt = both_alt.saturating_add(c);
                } else if v1 == r1 && v2 == r2 {
                    both_ref = both_ref.saturating_add(c);
                }
            }
        };
        match self {
            Self::Overflow => None,
            Self::Small(v) => {
                for &(s, m, c) in v {
                    visit(s, m, c);
                }
                Some((both_alt, both_ref))
            }
            Self::Map(map) => {
                for (&(s, m), &c) in map {
                    visit(s, m, c);
                }
                Some((both_alt, both_ref))
            }
        }
    }
}

/// Minimum soft-clip length (bp) to enter general clip-consensus clustering (e.g. long ITDs).
pub const MIN_RESCUE_CLIP_LEN: usize = 15;
/// Minimum soft-clip length (bp) at an exon boundary for `±20 bp` intronic splice-flank genotyping.
pub const MIN_BOUNDARY_CLIP_LEN: usize = 12;
/// Maximum alignment bleed (bp) across a CSG exon boundary that will be snapped back to the boundary.
pub const MAX_BOUNDARY_BLEED_BP: usize = 6;
/// Maximum soft-clip overhang length retained for consensus voting.
pub const MAX_RESCUE_CLIP_LEN: usize = 48;

/// Breakpoint key for soft-clip clustering inside a gene's CSG.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub struct ClipBreakKey {
    pub gene_id: u32,
    /// 0-based CSG coordinate of the first clipped base (for right-clip: `aligned_end`;
    /// for left-clip: `aligned_start`).
    pub csg_pos: u32,
    /// `true` = 3' (right) soft-clip extending downstream of `csg_pos`;
    /// `false` = 5' (left) soft-clip extending upstream of `csg_pos` (stored reversed outward from breakpoint).
    pub is_right_clip: bool,
}

/// Full per-breakpoint base-vote table allocated only once a breakpoint sees `>= 2` clips.
#[derive(Clone, Debug)]
struct FullClipCluster {
    total_clips: u32,
    fwd_clips: u32,
    rev_clips: u32,
    bq_sum: u32,
    unique_starts: UniqueStartTracker,
    /// `[A, C, G, T]` vote counts at distance `d in 0..MAX_RESCUE_CLIP_LEN` from breakpoint.
    pos_votes: [[u32; 4]; MAX_RESCUE_CLIP_LEN],
    /// Exact commutative-monoid 20-bp prefix haplotype sketch for cis co-mismatch phasing.
    hap20: Hap20Sketch,
}

#[derive(Copy, Clone)]
struct SingleClipData {
    is_fwd: bool,
    mean_bq: u8,
    valid_hi: u16,
    frag_hash: u32,
    valid_lo: u32,
    seq_hi: u32,
    seq_lo: u64,
}

#[derive(Clone, Debug)]
enum ClipClusterRepr {
    Empty,
    SingleFwd {
        mean_bq: u8,
        valid_hi: u16,
        frag_hash: u32,
        valid_lo: u32,
        seq_hi: u32,
        seq_lo: u64,
    },
    SingleRev {
        mean_bq: u8,
        valid_hi: u16,
        frag_hash: u32,
        valid_lo: u32,
        seq_hi: u32,
        seq_lo: u64,
    },
    Multi(Box<FullClipCluster>),
}

/// Compact per-breakpoint base-vote table for building a soft-clip consensus overhang.
///
/// Singleton breakpoints (`~88%` of breakpoints) are stored inline in 24 bytes using 2-bit
/// base encoding plus a 48-bit valid-base mask (`A/C/G/T` vs absent/`N`), allocating
/// `Box<FullClipCluster>` only upon a breakpoint's 2nd clip or merge.
///
/// For `is_right_clip == true`, position `d` votes for the nucleotide `d` bp downstream of `csg_pos`.
/// For `is_right_clip == false`, position `d` votes for the nucleotide `d + 1` bp upstream of `csg_pos`
/// (i.e., moving outward away from the aligned exon into the left soft-clip!).
#[derive(Clone, Debug)]
pub struct ClipCluster {
    repr: ClipClusterRepr,
}

const _: () = assert!(MAX_RESCUE_CLIP_LEN == 48);
const _: () = assert!(std::mem::size_of::<ClipCluster>() <= 24);

impl Default for ClipCluster {
    fn default() -> Self {
        Self {
            repr: ClipClusterRepr::Empty,
        }
    }
}

#[inline]
fn add_single_votes_to(
    pos_votes: &mut [[u32; 4]; MAX_RESCUE_CLIP_LEN],
    seq_lo: u64,
    seq_hi: u32,
    valid_lo: u32,
    valid_hi: u16,
) {
    let mut v = valid_lo;
    while v != 0 {
        let d = v.trailing_zeros() as usize;
        v &= v - 1;
        let bi = ((seq_lo >> (2 * d)) & 3) as usize;
        pos_votes[d][bi] = pos_votes[d][bi].saturating_add(1);
    }
    let mut vh = valid_hi;
    while vh != 0 {
        let j = vh.trailing_zeros() as usize;
        vh &= vh - 1;
        let bi = ((seq_hi >> (2 * j)) & 3) as usize;
        pos_votes[32 + j][bi] = pos_votes[32 + j][bi].saturating_add(1);
    }
}

impl FullClipCluster {
    fn from_single(s: SingleClipData) -> Box<Self> {
        let mut unique_starts = UniqueStartTracker::default();
        unique_starts.record(s.frag_hash);
        let mut pos_votes = [[0u32; 4]; MAX_RESCUE_CLIP_LEN];
        add_single_votes_to(&mut pos_votes, s.seq_lo, s.seq_hi, s.valid_lo, s.valid_hi);
        let hap20 = Hap20Sketch::from_single(s.seq_lo & HAP20_SEQ_MASK, s.valid_lo & HAP20_VALID_MASK);
        Box::new(Self {
            total_clips: 1,
            fwd_clips: u32::from(s.is_fwd),
            rev_clips: u32::from(!s.is_fwd),
            bq_sum: s.mean_bq as u32,
            unique_starts,
            pos_votes,
            hap20,
        })
    }

    fn record_outward_clip(
        &mut self,
        outward_seq: &[u8],
        mean_bq: u8,
        is_fwd: bool,
        frag_hash: u32,
    ) {
        self.total_clips = self.total_clips.saturating_add(1);
        if is_fwd {
            self.fwd_clips = self.fwd_clips.saturating_add(1);
        } else {
            self.rev_clips = self.rev_clips.saturating_add(1);
        }
        self.bq_sum = self.bq_sum.saturating_add(mean_bq as u32);
        self.unique_starts.record(frag_hash);

        let mut seq20 = 0u64;
        let mut valid20 = 0u32;
        for (d, &b) in outward_seq.iter().take(MAX_RESCUE_CLIP_LEN).enumerate() {
            if let Some(bi) = ClipCluster::base_idx(b) {
                self.pos_votes[d][bi] = self.pos_votes[d][bi].saturating_add(1);
                if d < SPLICE_FLANK_HAP_LEN {
                    valid20 |= 1u32 << d;
                    seq20 |= (bi as u64) << (2 * d);
                }
            }
        }
        self.hap20.record(seq20, valid20, 1);
    }

    fn merge_single(&mut self, s: SingleClipData) {
        self.total_clips = self.total_clips.saturating_add(1);
        if s.is_fwd {
            self.fwd_clips = self.fwd_clips.saturating_add(1);
        } else {
            self.rev_clips = self.rev_clips.saturating_add(1);
        }
        self.bq_sum = self.bq_sum.saturating_add(s.mean_bq as u32);
        self.unique_starts.record(s.frag_hash);
        add_single_votes_to(
            &mut self.pos_votes,
            s.seq_lo,
            s.seq_hi,
            s.valid_lo,
            s.valid_hi,
        );
        self.hap20
            .record(s.seq_lo & HAP20_SEQ_MASK, s.valid_lo & HAP20_VALID_MASK, 1);
    }

    fn merge_full(&mut self, other: &Self) {
        self.total_clips = self.total_clips.saturating_add(other.total_clips);
        self.fwd_clips = self.fwd_clips.saturating_add(other.fwd_clips);
        self.rev_clips = self.rev_clips.saturating_add(other.rev_clips);
        self.bq_sum = self.bq_sum.saturating_add(other.bq_sum);
        self.unique_starts.merge_from(&other.unique_starts);
        for d in 0..MAX_RESCUE_CLIP_LEN {
            for b in 0..4 {
                self.pos_votes[d][b] = self.pos_votes[d][b].saturating_add(other.pos_votes[d][b]);
            }
        }
        self.hap20.merge_from(&other.hap20);
    }
}

impl ClipCluster {
    #[inline]
    fn base_idx(b: u8) -> Option<usize> {
        match b {
            b'A' | b'a' => Some(0),
            b'C' | b'c' => Some(1),
            b'G' | b'g' => Some(2),
            b'T' | b't' => Some(3),
            _ => None,
        }
    }

    #[inline]
    fn encode_single_seq(outward_seq: &[u8]) -> (u64, u32, u32, u16) {
        let len = outward_seq.len().min(MAX_RESCUE_CLIP_LEN);
        let lo_len = len.min(32);
        let mut seq_lo = 0u64;
        let mut valid_lo = 0u32;
        for (d, &b) in outward_seq[..lo_len].iter().enumerate() {
            if let Some(bi) = Self::base_idx(b) {
                valid_lo |= 1u32 << d;
                seq_lo |= (bi as u64) << (2 * d);
            }
        }
        let mut seq_hi = 0u32;
        let mut valid_hi = 0u16;
        if len > 32 {
            for (j, &b) in outward_seq[32..len].iter().enumerate() {
                if let Some(bi) = Self::base_idx(b) {
                    valid_hi |= 1u16 << j;
                    seq_hi |= (bi as u32) << (2 * j);
                }
            }
        }
        (seq_lo, seq_hi, valid_lo, valid_hi)
    }

    #[inline]
    fn as_single(&self) -> Option<SingleClipData> {
        match self.repr {
            ClipClusterRepr::SingleFwd {
                mean_bq,
                valid_hi,
                frag_hash,
                valid_lo,
                seq_hi,
                seq_lo,
            } => Some(SingleClipData {
                is_fwd: true,
                mean_bq,
                valid_hi,
                frag_hash,
                valid_lo,
                seq_hi,
                seq_lo,
            }),
            ClipClusterRepr::SingleRev {
                mean_bq,
                valid_hi,
                frag_hash,
                valid_lo,
                seq_hi,
                seq_lo,
            } => Some(SingleClipData {
                is_fwd: false,
                mean_bq,
                valid_hi,
                frag_hash,
                valid_lo,
                seq_hi,
                seq_lo,
            }),
            ClipClusterRepr::Empty | ClipClusterRepr::Multi(_) => None,
        }
    }

    #[inline]
    pub fn total_clips(&self) -> u32 {
        match &self.repr {
            ClipClusterRepr::Empty => 0,
            ClipClusterRepr::SingleFwd { .. } | ClipClusterRepr::SingleRev { .. } => 1,
            ClipClusterRepr::Multi(full) => full.total_clips,
        }
    }

    #[inline]
    pub fn fwd_clips(&self) -> u32 {
        match &self.repr {
            ClipClusterRepr::Empty | ClipClusterRepr::SingleRev { .. } => 0,
            ClipClusterRepr::SingleFwd { .. } => 1,
            ClipClusterRepr::Multi(full) => full.fwd_clips,
        }
    }

    #[inline]
    pub fn rev_clips(&self) -> u32 {
        match &self.repr {
            ClipClusterRepr::Empty | ClipClusterRepr::SingleFwd { .. } => 0,
            ClipClusterRepr::SingleRev { .. } => 1,
            ClipClusterRepr::Multi(full) => full.rev_clips,
        }
    }

    #[inline]
    pub fn bq_sum(&self) -> u32 {
        match &self.repr {
            ClipClusterRepr::Empty => 0,
            ClipClusterRepr::SingleFwd { mean_bq, .. }
            | ClipClusterRepr::SingleRev { mean_bq, .. } => *mean_bq as u32,
            ClipClusterRepr::Multi(full) => full.bq_sum,
        }
    }

    #[inline]
    pub fn unique_starts_count(&self) -> u32 {
        match &self.repr {
            ClipClusterRepr::Empty => 0,
            ClipClusterRepr::SingleFwd { .. } | ClipClusterRepr::SingleRev { .. } => 1,
            ClipClusterRepr::Multi(full) => full.unique_starts.count(),
        }
    }

    #[inline]
    pub fn pos_votes_at(&self, d: usize) -> [u32; 4] {
        let mut out = [0u32; 4];
        if d >= MAX_RESCUE_CLIP_LEN {
            return out;
        }
        match &self.repr {
            ClipClusterRepr::Empty => out,
            ClipClusterRepr::SingleFwd {
                seq_lo,
                seq_hi,
                valid_lo,
                valid_hi,
                ..
            }
            | ClipClusterRepr::SingleRev {
                seq_lo,
                seq_hi,
                valid_lo,
                valid_hi,
                ..
            } => {
                if d < 32 {
                    if (*valid_lo & (1u32 << d)) != 0 {
                        let bi = ((*seq_lo >> (2 * d)) & 3) as usize;
                        out[bi] = 1;
                    }
                } else {
                    let j = d - 32;
                    if (*valid_hi & (1u16 << j)) != 0 {
                        let bi = ((*seq_hi >> (2 * j)) & 3) as usize;
                        out[bi] = 1;
                    }
                }
                out
            }
            ClipClusterRepr::Multi(full) => full.pos_votes[d],
        }
    }

    /// Count `(n_both_alt, n_both_ref)` across clips covering both `d1` and `d2` (`d1, d2 < 20`).
    #[inline]
    fn count_pair_cis_counts(
        &self,
        d1: usize,
        ref1: usize,
        alt1: usize,
        d2: usize,
        ref2: usize,
        alt2: usize,
    ) -> Option<(u32, u32)> {
        if d1 >= SPLICE_FLANK_HAP_LEN || d2 >= SPLICE_FLANK_HAP_LEN {
            return Some((0, 0));
        }
        match &self.repr {
            ClipClusterRepr::Empty => Some((0, 0)),
            ClipClusterRepr::SingleFwd {
                seq_lo, valid_lo, ..
            }
            | ClipClusterRepr::SingleRev {
                seq_lo, valid_lo, ..
            } => {
                if (*valid_lo & (1u32 << d1)) != 0 && (*valid_lo & (1u32 << d2)) != 0 {
                    let v1 = ((*seq_lo >> (2 * d1)) & 3) as usize;
                    let v2 = ((*seq_lo >> (2 * d2)) & 3) as usize;
                    let ba = u32::from(v1 == alt1 && v2 == alt2);
                    let br = u32::from(v1 == ref1 && v2 == ref2);
                    Some((ba, br))
                } else {
                    Some((0, 0))
                }
            }
            ClipClusterRepr::Multi(full) => {
                full.hap20
                    .count_pair_cis_counts(d1, ref1, alt1, d2, ref2, alt2)
            }
        }
    }

    pub(crate) fn from_single_clip(
        outward_seq: &[u8],
        mean_bq: u8,
        is_fwd: bool,
        frag_hash: u32,
    ) -> Self {
        let (seq_lo, seq_hi, valid_lo, valid_hi) = Self::encode_single_seq(outward_seq);
        let repr = if is_fwd {
            ClipClusterRepr::SingleFwd {
                mean_bq,
                valid_hi,
                frag_hash,
                valid_lo,
                seq_hi,
                seq_lo,
            }
        } else {
            ClipClusterRepr::SingleRev {
                mean_bq,
                valid_hi,
                frag_hash,
                valid_lo,
                seq_hi,
                seq_lo,
            }
        };
        Self { repr }
    }

    /// Record one oriented clipped sequence (`outward` order: index 0 is immediately adjacent to breakpoint).
    pub fn record_outward_clip(
        &mut self,
        outward_seq: &[u8],
        mean_bq: u8,
        is_fwd: bool,
        frag_hash: u32,
    ) {
        match &mut self.repr {
            ClipClusterRepr::Empty => {
                *self = Self::from_single_clip(outward_seq, mean_bq, is_fwd, frag_hash);
            }
            ClipClusterRepr::Multi(full) => {
                full.record_outward_clip(outward_seq, mean_bq, is_fwd, frag_hash);
            }
            ClipClusterRepr::SingleFwd {
                mean_bq: sm,
                valid_hi,
                frag_hash: sf,
                valid_lo,
                seq_hi,
                seq_lo,
            } => {
                let mut full = FullClipCluster::from_single(SingleClipData {
                    is_fwd: true,
                    mean_bq: *sm,
                    valid_hi: *valid_hi,
                    frag_hash: *sf,
                    valid_lo: *valid_lo,
                    seq_hi: *seq_hi,
                    seq_lo: *seq_lo,
                });
                full.record_outward_clip(outward_seq, mean_bq, is_fwd, frag_hash);
                self.repr = ClipClusterRepr::Multi(full);
            }
            ClipClusterRepr::SingleRev {
                mean_bq: sm,
                valid_hi,
                frag_hash: sf,
                valid_lo,
                seq_hi,
                seq_lo,
            } => {
                let mut full = FullClipCluster::from_single(SingleClipData {
                    is_fwd: false,
                    mean_bq: *sm,
                    valid_hi: *valid_hi,
                    frag_hash: *sf,
                    valid_lo: *valid_lo,
                    seq_hi: *seq_hi,
                    seq_lo: *seq_lo,
                });
                full.record_outward_clip(outward_seq, mean_bq, is_fwd, frag_hash);
                self.repr = ClipClusterRepr::Multi(full);
            }
        }
    }

    pub fn merge_from(&mut self, other: &Self) {
        if matches!(other.repr, ClipClusterRepr::Empty) {
            return;
        }
        if matches!(self.repr, ClipClusterRepr::Empty) {
            self.repr = other.repr.clone();
            return;
        }
        if let Some(self_s) = self.as_single() {
            let mut full = FullClipCluster::from_single(self_s);
            if let Some(other_s) = other.as_single() {
                full.merge_single(other_s);
            } else if let ClipClusterRepr::Multi(other_full) = &other.repr {
                full.merge_full(other_full);
            }
            self.repr = ClipClusterRepr::Multi(full);
            return;
        }
        if let ClipClusterRepr::Multi(dst) = &mut self.repr {
            if let Some(other_s) = other.as_single() {
                dst.merge_single(other_s);
            } else if let ClipClusterRepr::Multi(other_full) = &other.repr {
                dst.merge_full(other_full);
            }
        }
    }

    /// Consume and merge `other` into `self`, reusing `other`'s heap `FullClipCluster` when
    /// `self` is a singleton and `other` is already multi-clip.
    pub(crate) fn merge_owned(&mut self, other: Self) {
        if matches!(other.repr, ClipClusterRepr::Empty) {
            return;
        }
        if matches!(self.repr, ClipClusterRepr::Empty) {
            self.repr = other.repr;
            return;
        }
        if let Some(self_s) = self.as_single() {
            match other.repr {
                ClipClusterRepr::Multi(mut other_full) => {
                    other_full.merge_single(self_s);
                    self.repr = ClipClusterRepr::Multi(other_full);
                }
                _ => {
                    let mut full = FullClipCluster::from_single(self_s);
                    if let Some(other_s) = other.as_single() {
                        full.merge_single(other_s);
                    }
                    self.repr = ClipClusterRepr::Multi(full);
                }
            }
            return;
        }
        if let ClipClusterRepr::Multi(dst) = &mut self.repr {
            if let Some(other_s) = other.as_single() {
                dst.merge_single(other_s);
            } else if let ClipClusterRepr::Multi(other_full) = &other.repr {
                dst.merge_full(other_full);
            }
        }
    }

    /// Build consensus sequence outward from the breakpoint, stopping once coverage drops below
    /// `min_pos_cov` or consensus agreement drops below 70%.
    pub fn build_consensus(&self, min_pos_cov: u32) -> Vec<u8> {
        const BASES: [u8; 4] = *b"ACGT";
        match &self.repr {
            ClipClusterRepr::Empty => {
                if min_pos_cov == 0 {
                    vec![b'A'; MAX_RESCUE_CLIP_LEN]
                } else {
                    Vec::new()
                }
            }
            ClipClusterRepr::SingleFwd {
                seq_lo,
                seq_hi,
                valid_lo,
                valid_hi,
                ..
            }
            | ClipClusterRepr::SingleRev {
                seq_lo,
                seq_hi,
                valid_lo,
                valid_hi,
                ..
            } => {
                if min_pos_cov > 1 {
                    return Vec::new();
                }
                let mut out = Vec::with_capacity(MAX_RESCUE_CLIP_LEN);
                for d in 0..32usize {
                    if (*valid_lo & (1u32 << d)) != 0 {
                        let bi = ((*seq_lo >> (2 * d)) & 3) as usize;
                        out.push(BASES[bi]);
                    } else if min_pos_cov == 0 {
                        out.push(b'A');
                    } else {
                        return out;
                    }
                }
                for j in 0..16usize {
                    if (*valid_hi & (1u16 << j)) != 0 {
                        let bi = ((*seq_hi >> (2 * j)) & 3) as usize;
                        out.push(BASES[bi]);
                    } else if min_pos_cov == 0 {
                        out.push(b'A');
                    } else {
                        return out;
                    }
                }
                out
            }
            ClipClusterRepr::Multi(full) => {
                let mut out = Vec::with_capacity(MAX_RESCUE_CLIP_LEN);
                for votes in full.pos_votes.iter().take(MAX_RESCUE_CLIP_LEN) {
                    let tot: u64 = votes.iter().map(|&v| v as u64).sum();
                    if tot < (min_pos_cov as u64) {
                        break;
                    }
                    let (mut best_b, mut best_v) = (0usize, 0u32);
                    for (b, &v) in votes.iter().enumerate() {
                        if v > best_v {
                            best_v = v;
                            best_b = b;
                        }
                    }
                    if (best_v as u64) * 10 < tot * 7 {
                        break;
                    }
                    out.push(BASES[best_b]);
                }
                out
            }
        }
    }
}

/// Maximum non-templated spacer bases allowed at an ITD junction (common in clinical `FLT3-ITD`).
pub const MAX_ITD_SPACER_BP: usize = 12;

/// Recovered long internal tandem duplication (`24–180 bp`, with optional `0–12 bp` non-templated
/// junction spacer, e.g., clinical `FLT3-ITD`) from soft-clip consensus clustering.
#[derive(Clone, Debug)]
pub struct LongItdCall {
    pub key: IndelKey,
    pub gene_id: u32,
    pub dup_len: usize,
    pub spacer_len: usize,
    pub alt_count: u32,
    pub alt_fwd: u32,
    pub alt_rev: u32,
    pub mean_bq: f64,
    pub unique_starts: u32,
    pub consensus_len: usize,
    pub match_identity: f64,
}

/// Extract a clean soft-clip breakpoint from a seeded-but-`Unmapped` read (e.g., a 100 bp read
/// split 50/50 across a 66 bp `FLT3-ITD` breakpoint that falls below `min_valid_score` and exceeds
/// the `±40 bp` Gotoh band!).
///
/// Extends ungapped left and right from the exact CSG seed anchor `(nid, noff, rpos)` allowing at
/// most 1 isolated mismatch, then records any `>= 15 bp` high-BQ mismatching tail into `clusters`
/// provided the anchored exact match is `>= 28 bp`.
#[allow(clippy::too_many_arguments)]
pub fn record_seeded_unmapped_clip(
    idx: &MmapIndex,
    gene_id: u32,
    nid: u16,
    noff: u32,
    rpos: u32,
    oseq: &[u8],
    oqual: &[u8],
    is_fwd: bool,
    frag_hash: u32,
    min_bq: u8,
    clusters: &mut FxHashMap<ClipBreakKey, ClipCluster>,
) {
    let nodes = idx.gene_nodes(gene_id);
    let Some(nd) = nodes.get(nid as usize) else {
        return;
    };
    let gene_seq = idx.gene_seq(gene_id);
    let anchor_csg = (nd.gene_seq_offset + noff) as usize;
    let anchor_q = rpos as usize;
    if anchor_csg >= gene_seq.len() || anchor_q >= oseq.len() {
        return;
    }

    // Extend right from anchor until 3 mismatches occur within any 5-bp step (or sequence ends)
    let mut r_q = anchor_q;
    let mut r_c = anchor_csg;
    let mut last_good_rq = anchor_q;
    let mut last_good_rc = anchor_csg;
    let mut consec_mm = 0u32;
    while r_q < oseq.len() && r_c < gene_seq.len() {
        if oseq[r_q] == gene_seq[r_c] {
            consec_mm = 0;
            last_good_rq = r_q + 1;
            last_good_rc = r_c + 1;
        } else {
            consec_mm += 1;
            if consec_mm >= 2 {
                break;
            }
        }
        r_q += 1;
        r_c += 1;
    }

    // Extend left from anchor
    let mut l_q = anchor_q;
    let mut l_c = anchor_csg;
    let mut last_good_lq = anchor_q;
    let mut last_good_lc = anchor_csg;
    consec_mm = 0;
    while l_q > 0 && l_c > 0 {
        l_q -= 1;
        l_c -= 1;
        if oseq[l_q] == gene_seq[l_c] {
            consec_mm = 0;
            last_good_lq = l_q;
            last_good_lc = l_c;
        } else {
            consec_mm += 1;
            if consec_mm >= 2 {
                break;
            }
        }
    }

    // Snap 1..=8 bp alignment bleed across the anchored CSG exon node boundary back to the exact
    // exon boundary so intronic read-through clips at `±1–2 bp` canonical splice sites are not lost.
    let node_start = nd.gene_seq_offset as usize;
    let node_end = (nd.gene_seq_offset + nd.len) as usize;
    if last_good_rc > node_end && last_good_rc - node_end <= MAX_BOUNDARY_BLEED_BP + 2 {
        let bleed = last_good_rc - node_end;
        if last_good_rq >= anchor_q + bleed {
            last_good_rc = node_end;
            last_good_rq -= bleed;
        }
    }
    if last_good_lc < node_start && node_start - last_good_lc <= MAX_BOUNDARY_BLEED_BP + 2 {
        let bleed = node_start - last_good_lc;
        if last_good_lq + bleed <= anchor_q {
            last_good_lc = node_start;
            last_good_lq += bleed;
        }
    }

    let matched_len = last_good_rq.saturating_sub(last_good_lq);
    let at_right_bnd = last_good_rc == node_end;
    let at_left_bnd = last_good_lc == node_start;
    let min_matched = if at_right_bnd || at_left_bnd { 24 } else { 28 };
    if matched_len < min_matched {
        return;
    }

    // Right mismatching tail (`>= 8 bp` at exon boundary, `>= 15 bp` internally) -> right-clip
    let sr = oseq.len().saturating_sub(last_good_rq);
    let min_sr = if at_right_bnd {
        MIN_BOUNDARY_CLIP_LEN
    } else {
        MIN_RESCUE_CLIP_LEN
    };
    if sr >= min_sr {
        let q_slice = &oqual[last_good_rq..];
        let q_sum: u32 = q_slice.iter().map(|&q| q.saturating_sub(33) as u32).sum();
        let mean_q = (q_sum / (q_slice.len().max(1) as u32)) as u8;
        if mean_q >= min_bq {
            let key = ClipBreakKey {
                gene_id,
                csg_pos: last_good_rc as u32,
                is_right_clip: true,
            };
            use std::collections::hash_map::Entry;
            match clusters.entry(key) {
                Entry::Occupied(mut o) => {
                    o.get_mut()
                        .record_outward_clip(&oseq[last_good_rq..], mean_q, is_fwd, frag_hash);
                }
                Entry::Vacant(vac) => {
                    vac.insert(ClipCluster::from_single_clip(
                        &oseq[last_good_rq..],
                        mean_q,
                        is_fwd,
                        frag_hash,
                    ));
                }
            }
        }
    }

    // Left mismatching tail (`>= 8 bp` at exon boundary, `>= 15 bp` internally) -> left-clip
    let sl = last_good_lq;
    let min_sl = if at_left_bnd {
        MIN_BOUNDARY_CLIP_LEN
    } else {
        MIN_RESCUE_CLIP_LEN
    };
    if sl >= min_sl {
        let q_slice = &oqual[..sl];
        let q_sum: u32 = q_slice.iter().map(|&q| q.saturating_sub(33) as u32).sum();
        let mean_q = (q_sum / (q_slice.len().max(1) as u32)) as u8;
        if mean_q >= min_bq {
            let key = ClipBreakKey {
                gene_id,
                csg_pos: last_good_lc as u32,
                is_right_clip: false,
            };
            let take_n = sl.min(MAX_RESCUE_CLIP_LEN);
            let mut rev_out = [0u8; MAX_RESCUE_CLIP_LEN];
            for (d, slot) in rev_out.iter_mut().take(take_n).enumerate() {
                *slot = oseq[sl - 1 - d];
            }
            use std::collections::hash_map::Entry;
            match clusters.entry(key) {
                Entry::Occupied(mut o) => {
                    o.get_mut()
                        .record_outward_clip(&rev_out[..take_n], mean_q, is_fwd, frag_hash);
                }
                Entry::Vacant(vac) => {
                    vac.insert(ClipCluster::from_single_clip(
                        &rev_out[..take_n],
                        mean_q,
                        is_fwd,
                        frag_hash,
                    ));
                }
            }
        }
    }
}

/// Map a CSG offset inside `gene_id` to its 1-based genomic coordinate (returns `None` if OOB).
fn csg_off_to_genomic(idx: &MmapIndex, gene_id: u32, csg_off: u32) -> Option<(u32, bool)> {
    let g = &idx.genes()[gene_id as usize];
    let is_pos = g.is_pos_strand();
    let nodes = idx.gene_nodes(gene_id);
    let ni = nodes.partition_point(|nd| nd.gene_seq_offset + nd.len <= csg_off);
    let nd = nodes.get(ni)?;
    if csg_off < nd.gene_seq_offset || csg_off >= nd.gene_seq_offset + nd.len {
        return None;
    }
    let rel = csg_off - nd.gene_seq_offset;
    let gpos = if is_pos {
        nd.genomic_coord + rel
    } else {
        nd.genomic_coord + nd.len - 1 - rel
    };
    Some((gpos, is_pos))
}

/// Extract the contiguous genomic `+`-strand reference slice `(g_start_1based, g_ref)` covering
/// `csg_off` inside `gene_id` (merging adjacent contiguous CSG nodes without crossing any intron).
fn contiguous_exon_genomic_ref(
    idx: &MmapIndex,
    gene_id: u32,
    csg_off: u32,
) -> Option<(u32, Vec<u8>)> {
    let g = &idx.genes()[gene_id as usize];
    let is_pos = g.is_pos_strand();
    let nodes = idx.gene_nodes(gene_id);
    let ni = nodes.partition_point(|nd| nd.gene_seq_offset + nd.len <= csg_off);
    let nd = nodes.get(ni)?;
    if csg_off < nd.gene_seq_offset || csg_off >= nd.gene_seq_offset + nd.len {
        return None;
    }
    let mut lo_ni = ni;
    while lo_ni > 0 {
        let prev = &nodes[lo_ni - 1];
        let cur = &nodes[lo_ni];
        let contiguous = if is_pos {
            prev.genomic_coord + prev.len == cur.genomic_coord
        } else {
            cur.genomic_coord + cur.len == prev.genomic_coord
        };
        if !contiguous {
            break;
        }
        lo_ni -= 1;
    }
    let mut hi_ni = ni;
    while hi_ni + 1 < nodes.len() {
        let cur = &nodes[hi_ni];
        let next = &nodes[hi_ni + 1];
        let contiguous = if is_pos {
            cur.genomic_coord + cur.len == next.genomic_coord
        } else {
            next.genomic_coord + next.len == cur.genomic_coord
        };
        if !contiguous {
            break;
        }
        hi_ni += 1;
    }
    let gene_seq = idx.gene_seq(gene_id);
    let csg_lo = nodes[lo_ni].gene_seq_offset as usize;
    let csg_hi = (nodes[hi_ni].gene_seq_offset + nodes[hi_ni].len) as usize;
    if csg_hi > gene_seq.len() || csg_lo >= csg_hi {
        return None;
    }
    if is_pos {
        Some((nodes[lo_ni].genomic_coord, gene_seq[csg_lo..csg_hi].to_vec()))
    } else {
        let g_ref: Vec<u8> = gene_seq[csg_lo..csg_hi]
            .iter()
            .rev()
            .map(|&b| complement_base(b))
            .collect();
        Some((nodes[hi_ni].genomic_coord, g_ref))
    }
}

/// Detect long internal tandem duplications (`24–180 bp`, e.g., `FLT3-ITD`) from soft-clip clusters.
///
/// For a right-clip at CSG position `p`, an ITD of length `L` inserts a copy of
/// `gene_seq[p - L .. p]` immediately at `p`, so the right-clip consensus matches
/// `gene_seq[p - L .. p - L + k]`. Symmetrically, for a left-clip at `p`, an ITD of length `L`
/// inserts a copy of `gene_seq[p .. p + L]` immediately before `p`, so the reversed left-clip
/// consensus matches `gene_seq[p + L - k .. p + L]` (reversed).
pub fn detect_long_itds_from_clips(
    idx: &MmapIndex,
    clusters: &FxHashMap<ClipBreakKey, ClipCluster>,
    min_clips: u32,
    min_unique_starts: u32,
) -> Vec<LongItdCall> {
    let mut keys: Vec<ClipBreakKey> = clusters.keys().copied().collect();
    keys.sort_unstable();

    let min_dup_len = 24usize;
    let max_dup_len = 180usize;

    let eval_key = |key: ClipBreakKey| -> Option<LongItdCall> {
        let cl = &clusters[&key];
        let total_clips = cl.total_clips();
        let unique_starts = cl.unique_starts_count();
        if total_clips < min_clips || unique_starts < min_unique_starts {
            return None;
        }
        let min_pos_cov = (total_clips / 3).max(3);
        let cons = cl.build_consensus(min_pos_cov);
        if cons.len() < MIN_RESCUE_CLIP_LEN {
            return None;
        }

        let gene_seq = idx.gene_seq(key.gene_id);
        let csg_pos = key.csg_pos as usize;
        if csg_pos == 0 || csg_pos >= gene_seq.len() {
            return None;
        }

        // (dup_len, spacer_len, matched_len, identity)
        let mut best_dup: Option<(usize, usize, usize, f64)> = None;
        let max_spacer = MAX_ITD_SPACER_BP.min(cons.len().saturating_sub(MIN_RESCUE_CLIP_LEN));

        if key.is_right_clip {
            // Right-clip at `csg_pos`: optional `spacer in 0..=max_spacer` followed by copy of
            // `gene_seq[csg_pos - L .. csg_pos]` for `L in min_dup_len..=max_dup_len`.
            let max_l = max_dup_len.min(csg_pos);
            for spacer in 0..=max_spacer {
                let tail = &cons[spacer..];
                let max_k = tail.len();
                for l in min_dup_len..=max_l {
                    let start = csg_pos - l;
                    let cmp_len = max_k.min(l);
                    if cmp_len < MIN_RESCUE_CLIP_LEN {
                        continue;
                    }
                    let mut matches = 0usize;
                    for i in 0..cmp_len {
                        if tail[i] == gene_seq[start + i] {
                            matches += 1;
                        }
                    }
                    let id = (matches as f64) / (cmp_len as f64);
                    if id >= 0.90 {
                        let better = match best_dup {
                            None => true,
                            Some((_, bs, bl, bid)) => {
                                (id > bid + 0.02)
                                    || ((id - bid).abs() <= 0.02
                                        && (spacer < bs || (spacer == bs && cmp_len > bl)))
                            }
                        };
                        if better {
                            best_dup = Some((l, spacer, cmp_len, id));
                        }
                    }
                }
            }
        } else {
            // Left-clip at `csg_pos`: `cons[0..spacer]` is optional non-templated spacer immediately
            // upstream of `csg_pos`, and `cons[spacer..]` matches `gene_seq[csg_pos + L - 1 ..]` reversed.
            let max_l = max_dup_len.min(gene_seq.len().saturating_sub(csg_pos));
            for spacer in 0..=max_spacer {
                let tail = &cons[spacer..];
                let max_k = tail.len();
                for l in min_dup_len..=max_l {
                    let end = csg_pos + l;
                    let cmp_len = max_k.min(l);
                    if cmp_len < MIN_RESCUE_CLIP_LEN {
                        continue;
                    }
                    let mut matches = 0usize;
                    for i in 0..cmp_len {
                        if tail[i] == gene_seq[end - 1 - i] {
                            matches += 1;
                        }
                    }
                    let id = (matches as f64) / (cmp_len as f64);
                    if id >= 0.90 {
                        let better = match best_dup {
                            None => true,
                            Some((_, bs, bl, bid)) => {
                                (id > bid + 0.02)
                                    || ((id - bid).abs() <= 0.02
                                        && (spacer < bs || (spacer == bs && cmp_len > bl)))
                            }
                        };
                        if better {
                            best_dup = Some((l, spacer, cmp_len, id));
                        }
                    }
                }
            }
        }

        let (dup_len, spacer_len, matched_len, identity) = best_dup?;

        // Reconstruct spacer in transcript 5'->3' sense and duplicated segment bounds.
        // Mutated transcript is `... A | dup | S | dup | B ...`.
        let (dup_start_csg, dup_end_csg, spacer_sense): (usize, usize, Vec<u8>) =
            if key.is_right_clip {
                (csg_pos - dup_len, csg_pos, cons[..spacer_len].to_vec())
            } else {
                (
                    csg_pos,
                    csg_pos + dup_len,
                    cons[..spacer_len].iter().rev().copied().collect(),
                )
            };
        let dup_seq = &gene_seq[dup_start_csg..dup_end_csg];
        let g = &idx.genes()[key.gene_id as usize];
        let is_pos = g.is_pos_strand();
        let chrom_id = g.chrom_id;

        // Build exact genomic `+`-strand anchor `(g_pos, ref_b, ins_genomic)` without ever
        // reading across an intron boundary, then left-normalize prior to reciprocal dedup.
        // - `+` strand: inserting immediately before `dup` requires `ins_sense = dup + S`.
        //   If `dup_start_csg - 1` is across an intron or at CSG 0, anchor on `dup_start_csg`
        //   with rotated insertion `dup[1..] + S + dup[0]`.
        // - `-` strand: genomic order is `... rc(B) | rc(dup) | rc(S) | rc(dup) | rc(A) ...`.
        //   Inserting immediately before `rc(dup)` requires `rc(S + dup) = rc(dup) + rc(S)`.
        //   If `dup_end_csg` crosses an intron or hits `gene_seq.len()`, anchor on `dup_end_csg - 1`
        //   (first exonic base `X` of `rc(dup)`) with rotated insertion `rc(dup)[1..] + rc(S) + X`.
        let (anchor_csg_for_exon, g_pos, ref_b, ins_genomic): (usize, u32, u8, Vec<u8>) =
            if is_pos {
                let (dup_start_gpos, _) = csg_off_to_genomic(idx, key.gene_id, dup_start_csg as u32)?;
                let mut ins_sense = Vec::with_capacity(dup_len + spacer_len);
                let has_prev_exonic = dup_start_csg > 0
                    && dup_start_gpos > 1
                    && csg_off_to_genomic(idx, key.gene_id, (dup_start_csg - 1) as u32)
                        == Some((dup_start_gpos - 1, true));
                if has_prev_exonic {
                    ins_sense.extend_from_slice(dup_seq);
                    ins_sense.extend_from_slice(&spacer_sense);
                    let a_csg = dup_start_csg - 1;
                    (a_csg, dup_start_gpos - 1, gene_seq[a_csg], ins_sense)
                } else {
                    ins_sense.extend_from_slice(&dup_seq[1..]);
                    ins_sense.extend_from_slice(&spacer_sense);
                    ins_sense.push(dup_seq[0]);
                    (dup_start_csg, dup_start_gpos, dup_seq[0], ins_sense)
                }
            } else {
                let (lo_gpos, _) =
                    csg_off_to_genomic(idx, key.gene_id, (dup_end_csg - 1) as u32)?;
                let mut ins_sense = Vec::with_capacity(spacer_len + dup_len);
                ins_sense.extend_from_slice(&spacer_sense);
                ins_sense.extend_from_slice(dup_seq);
                let ins_rc: Vec<u8> = ins_sense
                    .iter()
                    .rev()
                    .map(|&b| complement_base(b))
                    .collect();
                let has_left_exonic = dup_end_csg < gene_seq.len()
                    && lo_gpos > 1
                    && csg_off_to_genomic(idx, key.gene_id, dup_end_csg as u32)
                        == Some((lo_gpos - 1, false));
                if has_left_exonic {
                    let rb = complement_base(gene_seq[dup_end_csg]);
                    (dup_end_csg, lo_gpos - 1, rb, ins_rc)
                } else {
                    let rb = complement_base(gene_seq[dup_end_csg - 1]);
                    let mut rot = Vec::with_capacity(ins_rc.len());
                    rot.extend_from_slice(&ins_rc[1..]);
                    rot.push(rb);
                    (dup_end_csg - 1, lo_gpos, rb, rot)
                }
            };

        let mut alt_bytes = Vec::with_capacity(1 + ins_genomic.len());
        alt_bytes.push(ref_b);
        alt_bytes.extend_from_slice(&ins_genomic);

        let key_norm = if let Some((g_start, g_ref)) =
            contiguous_exon_genomic_ref(idx, key.gene_id, anchor_csg_for_exon as u32)
        {
            left_normalize_indel(chrom_id, g_start, &g_ref, g_pos, vec![ref_b], alt_bytes)
        } else {
            IndelKey {
                chrom_id,
                pos: g_pos,
                ref_seq: CompactAlleleStr::from_utf8_lossy_bytes(&[ref_b]),
                alt_seq: CompactAlleleStr::from_utf8_lossy_bytes(&alt_bytes),
            }
        };

        Some(LongItdCall {
            key: key_norm,
            gene_id: key.gene_id,
            dup_len,
            spacer_len,
            alt_count: total_clips,
            alt_fwd: cl.fwd_clips(),
            alt_rev: cl.rev_clips(),
            mean_bq: (cl.bq_sum() as f64) / (total_clips.max(1) as f64),
            unique_starts,
            consensus_len: matched_len,
            match_identity: identity,
        })
    };

    let raw_calls: Vec<LongItdCall> = if keys.len() >= 64 && rayon::current_num_threads() > 1 {
        keys.into_par_iter().filter_map(eval_key).collect()
    } else {
        keys.into_iter().filter_map(eval_key).collect()
    };

    // Deduplicate reciprocal left/right breakpoint calls for the exact same ITD (keep higher support, sum clips)
    let mut merged: FxHashMap<IndelKey, LongItdCall> = FxHashMap::default();
    for call in raw_calls {
        merged
            .entry(call.key.clone())
            .and_modify(|e| {
                e.alt_count = e.alt_count.saturating_add(call.alt_count);
                e.alt_fwd = e.alt_fwd.saturating_add(call.alt_fwd);
                e.alt_rev = e.alt_rev.saturating_add(call.alt_rev);
                e.unique_starts = e.unique_starts.max(call.unique_starts);
                e.match_identity = e.match_identity.max(call.match_identity);
            })
            .or_insert(call);
    }

    let mut out: Vec<LongItdCall> = merged.into_values().collect();
    out.sort_by_key(|a| (a.key.chrom_id, a.key.pos, a.dup_len));
    out
}

/// One canonical `±20 bp` intronic splice-flank reference site (donor `5'` or acceptor `3'` boundary).
#[derive(Clone, Debug)]
pub struct SpliceFlankSite {
    pub gene_id: u32,
    pub chrom_id: u32,
    /// 0-based CSG offset of the exon boundary (`node.gene_seq_offset + node.len` for donor right-clip;
    /// `node.gene_seq_offset` for acceptor left-clip).
    pub boundary_csg_pos: u32,
    /// `true` = 5' splice donor (intron extends downstream of `boundary_csg_pos`, right soft-clip);
    /// `false` = 3' splice acceptor (intron extends upstream of `boundary_csg_pos`, left soft-clip).
    pub is_donor: bool,
    /// 1-based genomic coordinate of the first intronic base (`+1` for donor, `-1` for acceptor).
    pub intron_base1_gpos: u32,
    /// `true` if the gene is on genomic `+` strand.
    pub is_pos_strand: bool,
    /// Up to `20 bp` intronic reference sequence in outward order from the exon boundary
    /// (on the gene's transcript sense strand: e.g., `GT...` for donor, reversed `GA...` for acceptor `...AG`).
    pub outward_intron_ref: Vec<u8>,
}

/// Recovered intronic `±1..20 bp` splice-site mutation from exon-boundary soft-clipped / retained-intron reads.
#[derive(Clone, Debug)]
pub struct SpliceFlankMutCall {
    pub chrom_id: u32,
    pub pos: u32,
    pub ref_base: u8,
    pub alt_base: u8,
    pub gene_id: u32,
    pub is_donor: bool,
    /// Signed intronic offset from exon boundary (`+1..=+20` for donor, `-20..=-1` for acceptor).
    pub intron_offset: i8,
    pub alt_count: u32,
    pub alt_fwd: u32,
    pub alt_rev: u32,
    pub mean_bq: f64,
    pub total_flank_clips: u32,
    pub unique_starts: u32,
    pub is_canonical_gt_ag: bool,
}

/// Bind `.lann` `SpliceFlanks` records onto `.lidx` `(gene_id, boundary_csg_pos)` sites for
/// direct exon-boundary soft-clip genotyping during `call_variants`.
pub fn bind_lann_splice_flanks(
    idx: &MmapIndex,
    ann: &MmapAnn,
    binding: &LannBinding,
) -> Vec<SpliceFlankSite> {
    if ann.splice_flanks().is_empty() {
        return Vec::new();
    }
    let genes = idx.genes();
    let chroms = idx.chroms();

    let bind_chrom = |lcid: usize| -> Vec<SpliceFlankSite> {
        let Some(acid) = binding.lidx_to_ann_chrom.get(lcid).copied().flatten() else {
            return Vec::new();
        };
        let flanks = ann.chrom_splice_flanks(acid);
        if flanks.is_empty() {
            return Vec::new();
        }
        let c = &chroms[lcid];
        // Index all gene exon-boundary coordinates on this chromosome:
        // key = `(intron_base1_gpos, is_pos_strand, is_donor)` -> `(gene_id, boundary_csg_pos)`
        let mut boundary_map: FxHashMap<(u32, bool, bool), Vec<(u32, u32)>> = FxHashMap::default();
        let g_start = c.first_gene as usize;
        let g_end = g_start + (c.num_genes as usize);
        for (gid, g) in genes.iter().enumerate().take(g_end).skip(g_start) {
            let nodes = idx.gene_nodes(gid as u32);
            if nodes.len() < 2 {
                continue;
            }
            let is_pos = g.is_pos_strand();
            for nd in nodes {
                if nd.len == 0 {
                    continue;
                }
                if is_pos {
                    // Donor right-clip immediately after exon end (`genomic_coord + len`)
                    boundary_map
                        .entry((nd.genomic_coord + nd.len, true, true))
                        .or_default()
                        .push((gid as u32, nd.gene_seq_offset + nd.len));
                    // Acceptor left-clip immediately before exon start (`genomic_coord - 1`)
                    if nd.genomic_coord > 1 {
                        boundary_map
                            .entry((nd.genomic_coord - 1, true, false))
                            .or_default()
                            .push((gid as u32, nd.gene_seq_offset));
                    }
                } else {
                    // Minus-strand donor right-clip immediately after 3' CSG end (`genomic_coord - 1`)
                    if nd.genomic_coord > 1 {
                        boundary_map
                            .entry((nd.genomic_coord - 1, false, true))
                            .or_default()
                            .push((gid as u32, nd.gene_seq_offset + nd.len));
                    }
                    // Minus-strand acceptor left-clip immediately before 5' CSG start (`genomic_coord + len`)
                    boundary_map
                        .entry((nd.genomic_coord + nd.len, false, false))
                        .or_default()
                        .push((gid as u32, nd.gene_seq_offset));
                }
            }
        }

        let mut local = Vec::new();
        for sf in flanks {
            let key = (sf.intron_pos, sf.is_pos_strand(), sf.is_donor());
            let Some(targets) = boundary_map.get(&key) else {
                continue;
            };
            let seq = sf.decode_outward_seq();
            for &(gid, csg_pos) in targets {
                local.push(SpliceFlankSite {
                    gene_id: gid,
                    chrom_id: lcid as u32,
                    boundary_csg_pos: csg_pos,
                    is_donor: sf.is_donor(),
                    intron_base1_gpos: sf.intron_pos,
                    is_pos_strand: sf.is_pos_strand(),
                    outward_intron_ref: seq.clone(),
                });
            }
        }
        local
    };

    if chroms.len() > 1
        && ann.splice_flanks().len() >= 256
        && rayon::current_num_threads() > 1
    {
        let per_chrom: Vec<Vec<SpliceFlankSite>> =
            (0..chroms.len()).into_par_iter().map(bind_chrom).collect();
        let total: usize = per_chrom.iter().map(Vec::len).sum();
        let mut out = Vec::with_capacity(total);
        for mut v in per_chrom {
            out.append(&mut v);
        }
        out
    } else {
        let mut out = Vec::new();
        for lcid in 0..chroms.len() {
            out.append(&mut bind_chrom(lcid));
        }
        out
    }
}

/// Genotype canonical `±1–20 bp` intronic splice-flank mutations directly from exon-boundary
/// soft-clip clusters against `SpliceFlankSite` reference sequences.
pub fn call_splice_flank_mutations(
    clusters: &FxHashMap<ClipBreakKey, ClipCluster>,
    flanks: &[SpliceFlankSite],
    min_clips: u32,
    min_unique_starts: u32,
) -> Vec<SpliceFlankMutCall> {
    const BASES: [u8; 4] = *b"ACGT";

    let scan_slice = |slice: &[SpliceFlankSite]| -> Vec<SpliceFlankMutCall> {
        let mut local = Vec::new();
        for site in slice {
            let key = ClipBreakKey {
                gene_id: site.gene_id,
                csg_pos: site.boundary_csg_pos,
                is_right_clip: site.is_donor,
            };
            let Some(cl) = clusters.get(&key) else {
                continue;
            };
            let unique_starts = cl.unique_starts_count();
            if cl.total_clips() < min_clips || unique_starts < min_unique_starts {
                continue;
            }
            let cmp_len = site.outward_intron_ref.len().min(MAX_RESCUE_CLIP_LEN);
            if cmp_len < MIN_BOUNDARY_CLIP_LEN {
                continue;
            }
            // Verify intronic identity directly from per-position `pos_votes_at(d)` rather than
            // `build_consensus`'s 70% top-base break (which truncated consensus to length 0 on
            // 30–70% heterozygous mutations at `±1..±12 bp`).
            // Scale `min_pos_cov` with cluster depth so a sparse 2–4 clip sequencing-error tail
            // never invalidates a clean deep retained-intron core.
            let cl_total = cl.total_clips();
            let min_pos_cov = (cl_total / 5).max(min_clips / 2).max(2);
            let mut pos_tot = [0u32; MAX_RESCUE_CLIP_LEN];
            let mut pos_ref = [0u32; MAX_RESCUE_CLIP_LEN];
            let mut pos_non_ref = [0u32; MAX_RESCUE_CLIP_LEN];
            let mut pos_top_alt = [0u32; MAX_RESCUE_CLIP_LEN];
            let mut pos_top_alt_bi = [0u8; MAX_RESCUE_CLIP_LEN];
            let mut ov = 0usize;
            for d in 0..cmp_len {
                let ref_sense = site.outward_intron_ref[d];
                let votes = cl.pos_votes_at(d);
                let mut tot = 0u32;
                let mut r_cnt = 0u32;
                let mut non_ref = 0u32;
                let mut top_alt = 0u32;
                let mut top_alt_bi = 0u8;
                for (bi, &vc) in votes.iter().enumerate() {
                    tot = tot.saturating_add(vc);
                    if BASES[bi] == ref_sense {
                        r_cnt = r_cnt.saturating_add(vc);
                    } else {
                        non_ref = non_ref.saturating_add(vc);
                        if vc > top_alt {
                            top_alt = vc;
                            top_alt_bi = bi as u8;
                        }
                    }
                }
                if tot < min_pos_cov {
                    break;
                }
                pos_tot[d] = tot;
                pos_ref[d] = r_cnt;
                pos_non_ref[d] = non_ref;
                pos_top_alt[d] = top_alt;
                pos_top_alt_bi[d] = top_alt_bi;
                ov = d + 1;
            }
            if ov < MIN_BOUNDARY_CLIP_LEN {
                continue;
            }

            // Require >= 12 contiguous covered positions where `ref + top_alt >= 85% * tot`,
            // tolerating at most 1 low-depth tail position (`d >= 12 && tot < total_clips / 2`)
            // failing the 85% biallelic/ref check so isolated tail noise never kills a clean core.
            let mut biallelic_clean_pos = 0usize;
            let mut core_biallelic_fails = 0usize;
            let mut tail_biallelic_fails = 0usize;
            let mut ref_clean_pos = 0usize;
            let mut discordant_pos = 0usize;
            let mut tail_discordant_pos = 0usize;
            let mut pos_ignored_tail = [false; MAX_RESCUE_CLIP_LEN];
            for d in 0..ov {
                let tot = pos_tot[d] as u64;
                let r_cnt = pos_ref[d] as u64;
                let top_alt = pos_top_alt[d] as u64;
                let is_low_depth_tail =
                    d >= MIN_BOUNDARY_CLIP_LEN && (pos_tot[d] as u64) * 2 < (cl_total as u64);
                let is_biallelic = (r_cnt + top_alt) * 100 >= tot * 85;
                if is_biallelic {
                    biallelic_clean_pos += 1;
                    if r_cnt * 100 >= tot * 85 {
                        ref_clean_pos += 1;
                    } else if is_low_depth_tail {
                        tail_discordant_pos += 1;
                        pos_ignored_tail[d] = true;
                    } else {
                        discordant_pos += 1;
                    }
                } else if is_low_depth_tail {
                    tail_biallelic_fails += 1;
                    pos_ignored_tail[d] = true;
                } else {
                    core_biallelic_fails += 1;
                }
            }
            let total_tail_anomalies = tail_biallelic_fails + tail_discordant_pos;
            let effective_discordant = discordant_pos + total_tail_anomalies.saturating_sub(1);
            let effective_ov = ov.saturating_sub(total_tail_anomalies.min(1));
            if core_biallelic_fails > 0
                || tail_biallelic_fails > 1
                || biallelic_clean_pos < MIN_BOUNDARY_CLIP_LEN
                || effective_ov < MIN_BOUNDARY_CLIP_LEN
                || effective_discordant > 2
                || (ref_clean_pos as f64) / (effective_ov as f64) < 0.80
            {
                continue;
            }

            // ADAR1 intronic RNA-editing guard: reject non-canonical (`d >= 2`) flank calls when
            // >= 2 non-canonical intronic positions carry same-direction A>G or T>C substitutions.
            // Canonical `d < 2` GT/AG sites are excluded so a single benign intronic A>G / T>C
            // SNP or mild editing site can never veto a pathogenic canonical -2 A>G acceptor or
            // +2 T>C donor driver mutation.
            let mut ag_edit_sites = 0usize;
            let mut tc_edit_sites = 0usize;
            for d in 2..ov {
                if pos_ignored_tail[d] || pos_tot[d] == 0 {
                    continue;
                }
                let ref_sense = site.outward_intron_ref[d];
                let votes = cl.pos_votes_at(d);
                let tot = pos_tot[d];
                if ref_sense == b'A'
                    && votes[2] >= min_clips
                    && (votes[2] as f64) / (tot as f64) >= 0.15
                {
                    ag_edit_sites += 1;
                } else if ref_sense == b'T'
                    && votes[1] >= min_clips
                    && (votes[1] as f64) / (tot as f64) >= 0.15
                {
                    tc_edit_sites += 1;
                }
            }
            let has_non_canon_editing_cluster = ag_edit_sites >= 2 || tc_edit_sites >= 2;

            let cl_tot = cl_total.max(1);
            let cl_fwd = cl.fwd_clips();
            let cl_mean_bq = ((cl.bq_sum() as f64) / (cl_tot as f64)).clamp(20.0, 40.0);

            // Scan intronic positions `d in 0..ov` for clean single-base substitutions
            for d in 0..ov {
                if pos_ignored_tail[d] || (d >= 2 && has_non_canon_editing_cluster) {
                    continue;
                }
                let ref_sense = site.outward_intron_ref[d];
                let votes = cl.pos_votes_at(d);
                let tot = pos_tot[d];
                if tot < min_clips {
                    continue;
                }
                for (bi, &vc) in votes.iter().enumerate() {
                    let alt_sense = BASES[bi];
                    if alt_sense == ref_sense || vc < min_clips {
                        continue;
                    }
                    let alt_cnt = vc;
                    if (alt_cnt as f64) / (tot as f64) < 0.25 {
                        continue;
                    }
                    // Candidate site itself must be cleanly biallelic (`ref + alt >= 85% * tot`)
                    if ((pos_ref[d] as u64) + (alt_cnt as u64)) * 100 < (tot as u64) * 85 {
                        continue;
                    }
                    // Reject if `>= 2` other positions carry comparable non-ref support (3+ total
                    // mismatches = <=85%-identity paralog/novel exon). For non-canonical `d >= 2`
                    // calls, also veto if another polymorphic position (`pos_ref[d2]` >= 10% and
                    // >= `min_clips`, excluding homozygous-ALT germline SNPs) carries a consistent
                    // second allele in CIS on the same reads (`[ref,ref] + [alt1,alt2]` paralog
                    // mixture). Canonical `d < 2` GT/AG drivers are exempt from the single-pair
                    // cis veto so somatic canonical splice mutations phased in CIS with a single
                    // heterozygous germline SNP in the 20-bp flank are never dropped, and sketch
                    // overflow falls back to `co_mismatch_pos >= 2` instead of fail-closing.
                    let co_min_cnt = (alt_cnt / 2).max(2);
                    let mut co_mismatch_pos = 0usize;
                    let mut cis_paralog_veto = false;
                    for d2 in 0..ov {
                        if d2 == d || pos_ignored_tail[d2] || pos_tot[d2] == 0 {
                            continue;
                        }
                        if pos_non_ref[d2] >= co_min_cnt
                            && (pos_non_ref[d2] as f64) / (pos_tot[d2] as f64) >= 0.12
                        {
                            co_mismatch_pos += 1;
                            if d >= 2 {
                                let alt2_cnt = pos_top_alt[d2];
                                let alt2_bi = pos_top_alt_bi[d2] as usize;
                                let d2_has_ref_allele = pos_ref[d2] >= min_clips
                                    && (pos_ref[d2] as u64) * 100 >= (pos_tot[d2] as u64) * 10;
                                if d2_has_ref_allele
                                    && alt2_cnt >= min_clips.max(co_min_cnt)
                                    && (alt2_cnt as f64) / (pos_tot[d2] as f64) >= 0.15
                                {
                                    let ref1_bi = ClipCluster::base_idx(ref_sense).unwrap_or(0);
                                    let ref2_bi =
                                        ClipCluster::base_idx(site.outward_intron_ref[d2])
                                            .unwrap_or(0);
                                    if let Some((n_both_alt, n_both_ref)) = cl
                                        .count_pair_cis_counts(d, ref1_bi, bi, d2, ref2_bi, alt2_bi)
                                    {
                                        if n_both_alt >= min_clips
                                            && n_both_ref >= min_clips
                                            && (n_both_ref as u64) * 100
                                                >= (pos_tot[d2] as u64) * 10
                                            && n_both_alt.saturating_mul(2)
                                                >= alt_cnt.min(alt2_cnt)
                                        {
                                            cis_paralog_veto = true;
                                            break;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if cis_paralog_veto || co_mismatch_pos >= 2 {
                        continue;
                    }
                    // Convert outward intronic offset `d` to canonical genomic `+`-strand `(pos, ref, alt)`
                    let gpos = if site.is_donor == site.is_pos_strand {
                        site.intron_base1_gpos.saturating_add(d as u32)
                    } else {
                        site.intron_base1_gpos.saturating_sub(d as u32)
                    };
                    let (ref_g, alt_g) = if site.is_pos_strand {
                        (ref_sense, alt_sense)
                    } else {
                        (complement_base(ref_sense), complement_base(alt_sense))
                    };
                    let signed_off = if site.is_donor {
                        (d + 1) as i8
                    } else {
                        -((d + 1) as i8)
                    };
                    let est_fwd =
                        ((alt_cnt as f64) * (cl_fwd as f64) / (cl_tot as f64)).round() as u32;
                    let alt_fwd = est_fwd.min(alt_cnt);
                    let alt_rev = alt_cnt.saturating_sub(alt_fwd);
                    local.push(SpliceFlankMutCall {
                        chrom_id: site.chrom_id,
                        pos: gpos,
                        ref_base: ref_g,
                        alt_base: alt_g,
                        gene_id: site.gene_id,
                        is_donor: site.is_donor,
                        intron_offset: signed_off,
                        alt_count: alt_cnt,
                        alt_fwd,
                        alt_rev,
                        mean_bq: cl_mean_bq,
                        total_flank_clips: tot,
                        unique_starts,
                        is_canonical_gt_ag: d < 2,
                    });
                }
            }
        }
        local
    };

    let mut calls: Vec<SpliceFlankMutCall> =
        if flanks.len() >= 1024 && rayon::current_num_threads() > 1 {
            let chunks: Vec<Vec<SpliceFlankMutCall>> =
                flanks.par_chunks(1024).map(scan_slice).collect();
            let total: usize = chunks.iter().map(Vec::len).sum();
            let mut out = Vec::with_capacity(total);
            for mut v in chunks {
                out.append(&mut v);
            }
            out
        } else {
            scan_slice(flanks)
        };

    calls.sort_by_key(|c| (c.chrom_id, c.pos, c.alt_base));
    calls
}
