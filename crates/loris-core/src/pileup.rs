//! Single-pass variant-grade pileup & gene expression engine.
//!
//! Architecture highlights (verified against the Phase 0 audit):
//! - **Paged lazy `AtomicI16` (with lock-free `AtomicI32` promotion) prefix-sum difference
//!   blocks** per gene, allocating only touched `DEPTH_BLOCK_LEN`-base windows at 2 B/base and
//!   promoting hot blocks seamlessly to `AtomicI32` with bit-for-bit deterministic reconstruction.
//! - **Exact canonical genomic-coordinate DNA pileups** (`(lidx_chrom_id, pos)`), merging reads
//!   across overlapping sense/antisense genes (`TP53`/`WRAP53`, `EGFR`/`EGFR-AS1`) without
//!   duplicate variant calls or lost coverage.
//! - **Exact tracked-site accumulation** for `.lann` `FpSnps` and `CommonBaf` SNPs (exact
//!   overlap-deduplicated REF/ALT counts even at `DP = 1..4`).
//! - **Quality-aware R1/R2 overlap deduplication** (`max(Q1, Q2)` on agree; `|Q1 - Q2|` with
//!   discard `< 10` on disagree) + compact `UniqueStartTracker` for PCR-stack filtering.
//! - **Single-pass transcript VBEM** (`langur_core::quant::solve_cc_vbem`) reusing the exact
//!   same aligned reads to produce gene TPMs and genetic sex marker expression.

use crate::align_filter::{
    filter_paired_for_variants, filter_single_for_variants, DecoyNodeMask, VariantFilterOutcome,
    DEFAULT_PARALOG_MARGIN,
};
use crate::ase::{
    wasp_verify_paired_flips_strict, wasp_verify_single_flips_strict, WaspFlipScratch,
};
use crate::cis_splice::{
    CisAltKey, CisAltObs, CompactCisAltMap, CompactJncReachMap, JncReachHist, JncReachLookup,
    NarrowJncReach, SpliceJncKey,
};
use crate::error::{LorisError, Result};
use crate::fusion::{
    screen_clipped_mapped_pair_for_fusion, screen_clipped_mapped_read_for_fusion,
    screen_unmapped_pair_for_fusions, screen_unmapped_single_for_fusions, FusionAccum,
    FusionSpanObs, FusionSplitKey, FusionSplitObs,
};
use crate::indel::{
    alignment_needs_indel_realign, anchor_from_alignment, realign_oriented_read_for_indels,
    realign_oriented_read_for_indels_min_score, CigarOp, IndelKey, IndelObs, IndelScratch,
};
use crate::io::{
    recommended_pool_capacity, BoundedWorkQueue, PairedQualFastqReader, QualFastqChunk,
    QualFastqReader, DEFAULT_CHUNK_SIZE,
};
use crate::lann::format::{
    complement_base, decode_base_2bit, encode_base_2bit, LannBinding, MmapAnn,
    GNOMAD_FLAG_COMMON_BAF,
};
use crate::microbial::{collect_sampled_k25_with_pos, MicrobialAccum, MicrobialScreenIndex};
use crate::rescue::{
    record_seeded_unmapped_clip, ClipBreakKey, ClipCluster, MAX_BOUNDARY_BLEED_BP,
    MAX_RESCUE_CLIP_LEN, MIN_BOUNDARY_CLIP_LEN, MIN_RESCUE_CLIP_LEN,
};
use langur_core::align::seed::{
    collect_seeds_from_mins, collect_seeds_from_mins_pair, GeneAnchor, GeneCandidate,
};
use langur_core::align::{
    align_paired_reads, align_single_read, AlignConfig, AlignScratch,
    PairedAlignOutcome, PairedAlignment, ReadAlignment, SingleAlignOutcome, StrandMode,
};
use langur_core::discover::{
    observe_paired_outcome_for_discover, observe_single_outcome_for_discover, DiscoverConfig,
    SinglePassDiscoverWorker,
};
use langur_core::index::MmapIndex;
use langur_core::io::{
    record_paired_outcome_into_shard, record_single_outcome_into_shard, QuantConfig,
};
use langur_core::quant::{
    fld::{single_end_effective_length, FragLenAccum, FragLenDist},
    shard::compatible_txs_for_single,
    solve_cc_vbem, ApaIndex, QuantShard, VbemConfig, VbemResult,
};
use langur_core::seq::{
    append_normalized, append_revcomp_normalized, is_clean_upper_acgt, ASCII_NORM, ASCII_RC_NORM,
};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet, FxHasher};
use smallvec::SmallVec;
use std::collections::VecDeque;
use std::hash::{Hash, Hasher};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicI16, AtomicI32, AtomicU32, Ordering};
use std::sync::{Mutex, OnceLock};
use std::time::Instant;

/// Cap on distinct fragment-coordinate hashes tracked per non-REF allele for PCR-stack detection.
const MAX_UNIQUE_STARTS: usize = 32;

/// Maximum read records buffered for automatic strand-mode probing when `StrandMode::Auto`.
const AUTO_STRAND_PROBE_READS: usize = 50_000;

/// Configuration for single-pass Loris profiling.
#[derive(Clone, Debug)]
pub struct ProfileConfig {
    pub r1: PathBuf,
    pub r2: Option<PathBuf>,
    /// Treat `r1` as an interleaved paired-end FASTQ stream (`R1, R2, R1, R2, ...`).
    /// Mutually exclusive with `r2`. Works with stdin (`-`) and plain or gzipped streams.
    pub interleaved: bool,
    pub force_gz: bool,
    pub align: AlignConfig,
    /// Minimum alignment score margin above any competing paralog locus (default `6` = 1 mismatch).
    pub paralog_margin: i32,
    /// Minimum alignment score margin above any genomic decoy (default `6` = 1 mismatch).
    pub decoy_margin: i32,
    /// Minimum Phred base quality (`Q`, ASCII - 33) for pileup counting (default `20`).
    pub min_bq: u8,
    /// Minimum quality difference `|Q1 - Q2|` required to retain a discordant overlapping PE base (default `10`).
    pub min_overlap_diff_q: u8,
    /// FASTQ records per parallel chunk (default `4,096`).
    pub chunk_size: usize,
    /// Parallel chunks per deterministic merge wave (default `recommended_pool_capacity(n_threads)`).
    pub chunks_per_wave: usize,
    /// Exclude mapped reads carrying mismatches (`>= 2`) or soft-clips (`>= 8 bp`) that match
    /// `>= 2` human-subtracted `CrossSpecies` canonical k-mers in `.lann` (e.g., *Mus musculus*
    /// PDX stroma, mouse feeder cells, or NovaSeq index-hopping) before pileup, variants, ASE,
    /// and TPM/Langur quantification (default `false`).
    pub filter_xspecies: bool,
    /// Optional compact full-transcriptome `.xeno v1` cross-species read filter (built via
    /// `loris build-xeno`). Checked strictly on mapped reads carrying `>= 2` mismatches or
    /// `>= 8 bp` soft-clips; requires `>= 2` non-overlapping exact human-subtracted 25-mer hits.
    pub xeno_filter: Option<std::sync::Arc<crate::xeno::XenoFilterIndex>>,
    /// VBEM quantification configuration.
    pub vbem: VbemConfig,
}

impl Default for ProfileConfig {
    fn default() -> Self {
        let align = AlignConfig {
            strand_mode: StrandMode::Auto,
            allow_circ: false, // monotonic node indices required for genomic pileup/overlap dedup
            ..AlignConfig::default()
        };
        let n_threads = rayon::current_num_threads().max(1);
        Self {
            r1: PathBuf::new(),
            r2: None,
            interleaved: false,
            force_gz: false,
            align,
            paralog_margin: DEFAULT_PARALOG_MARGIN,
            decoy_margin: DEFAULT_PARALOG_MARGIN,
            min_bq: 20,
            min_overlap_diff_q: 10,
            chunk_size: DEFAULT_CHUNK_SIZE,
            chunks_per_wave: recommended_pool_capacity(n_threads),
            filter_xspecies: false,
            xeno_filter: None,
            vbem: VbemConfig::default(),
        }
    }
}

#[derive(Clone, Debug, Default)]
enum UniqueStartRepr {
    #[default]
    Empty,
    One(u32),
    Two(u32, u32),
    Three(u32, u32, u32),
    Small(u8, Box<[u32; 8]>),
    Med(u8, Box<[u32; 16]>),
    Large(u8, Box<[u32; MAX_UNIQUE_STARTS]>),
}

/// Compact 16-byte fixed-cap tracker of distinct fragment coordinate hashes (`<= 32` entries).
///
/// Stores `0..=3` distinct hashes inline with zero heap allocation and promotes lazily across
/// single-allocation boxed tiers (`8`, `16`, `32`).
#[derive(Clone, Debug, Default)]
pub struct UniqueStartTracker {
    repr: UniqueStartRepr,
}

impl UniqueStartTracker {
    #[inline]
    pub(crate) const fn from_single(h: u32) -> Self {
        Self {
            repr: UniqueStartRepr::One(h),
        }
    }

    #[inline]
    pub fn record(&mut self, h: u32) {
        match &mut self.repr {
            UniqueStartRepr::Empty => {
                self.repr = UniqueStartRepr::One(h);
            }
            UniqueStartRepr::One(a) => {
                let a = *a;
                if h != a {
                    self.repr = UniqueStartRepr::Two(a, h);
                }
            }
            UniqueStartRepr::Two(a, b) => {
                let (a, b) = (*a, *b);
                if h != a && h != b {
                    self.repr = UniqueStartRepr::Three(a, b, h);
                }
            }
            UniqueStartRepr::Three(a, b, c) => {
                let (a, b, c) = (*a, *b, *c);
                if h != a && h != b && h != c {
                    self.repr = UniqueStartRepr::Small(4, Box::new([a, b, c, h, 0, 0, 0, 0]));
                }
            }
            UniqueStartRepr::Small(len, arr) => {
                let n = *len as usize;
                if arr[..n].contains(&h) {
                    return;
                }
                if n < 8 {
                    arr[n] = h;
                    *len = (n + 1) as u8;
                } else {
                    let mut next = Box::new([0u32; 16]);
                    next[..8].copy_from_slice(&arr[..]);
                    next[8] = h;
                    self.repr = UniqueStartRepr::Med(9, next);
                }
            }
            UniqueStartRepr::Med(len, arr) => {
                let n = *len as usize;
                if arr[..n].contains(&h) {
                    return;
                }
                if n < 16 {
                    arr[n] = h;
                    *len = (n + 1) as u8;
                } else {
                    let mut next = Box::new([0u32; MAX_UNIQUE_STARTS]);
                    next[..16].copy_from_slice(&arr[..]);
                    next[16] = h;
                    self.repr = UniqueStartRepr::Large(17, next);
                }
            }
            UniqueStartRepr::Large(len, arr) => {
                let n = *len as usize;
                if n >= MAX_UNIQUE_STARTS || arr[..n].contains(&h) {
                    return;
                }
                arr[n] = h;
                *len = (n + 1) as u8;
            }
        }
    }

    pub fn merge_from(&mut self, other: &Self) {
        if self.count() >= MAX_UNIQUE_STARTS as u32 {
            return;
        }
        match &other.repr {
            UniqueStartRepr::Empty => {}
            &UniqueStartRepr::One(a) => self.record(a),
            &UniqueStartRepr::Two(a, b) => {
                self.record(a);
                self.record(b);
            }
            &UniqueStartRepr::Three(a, b, c) => {
                self.record(a);
                self.record(b);
                self.record(c);
            }
            UniqueStartRepr::Small(len, arr) => {
                for &h in &arr[..(*len as usize)] {
                    if self.count() >= MAX_UNIQUE_STARTS as u32 {
                        break;
                    }
                    self.record(h);
                }
            }
            UniqueStartRepr::Med(len, arr) => {
                for &h in &arr[..(*len as usize)] {
                    if self.count() >= MAX_UNIQUE_STARTS as u32 {
                        break;
                    }
                    self.record(h);
                }
            }
            UniqueStartRepr::Large(len, arr) => {
                for &h in &arr[..(*len as usize)] {
                    if self.count() >= MAX_UNIQUE_STARTS as u32 {
                        break;
                    }
                    self.record(h);
                }
            }
        }
    }

    pub(crate) fn merge_owned(&mut self, other: Self) {
        if matches!(other.repr, UniqueStartRepr::Empty) {
            return;
        }
        if matches!(self.repr, UniqueStartRepr::Empty) {
            *self = other;
            return;
        }
        if self.count() >= MAX_UNIQUE_STARTS as u32 {
            return;
        }
        if other.count() > self.count() {
            let prev = std::mem::replace(self, other);
            self.merge_from(&prev);
        } else {
            self.merge_from(&other);
        }
    }

    #[inline]
    pub fn count(&self) -> u32 {
        match &self.repr {
            UniqueStartRepr::Empty => 0,
            UniqueStartRepr::One(_) => 1,
            UniqueStartRepr::Two(_, _) => 2,
            UniqueStartRepr::Three(_, _, _) => 3,
            UniqueStartRepr::Small(len, _)
            | UniqueStartRepr::Med(len, _)
            | UniqueStartRepr::Large(len, _) => *len as u32,
        }
    }
}

const _: () = assert!(std::mem::size_of::<UniqueStartTracker>() == 16);

/// Sparse DNA-level non-REF allele observations at one canonical genomic coordinate `(chrom_id, pos)`.
#[derive(Clone, Debug, Default)]
pub struct AlleleObs {
    /// Canonical `+`-strand reference base (`A/C/G/T`).
    pub ref_base: u8,
    /// Non-REF base counts indexed by 2-bit code (`0=A, 1=C, 2=G, 3=T`).
    pub alt_cnt: [u32; 4],
    /// Forward-strand (genomic `+` / F1R2) ALT counts.
    pub alt_fwd: [u32; 4],
    /// Reverse-strand (genomic `-` / F2R1) ALT counts.
    pub alt_rev: [u32; 4],
    /// Sum of Phred Q scores for each ALT base.
    pub alt_bq_sum: [u32; 4],
    /// Sum of distance-to-nearest-read-end (bp) for each ALT base (`END_BIAS`).
    pub alt_end_dist_sum: [u32; 4],
    /// Distinct fragment coordinate hashes per ALT base (`PCR_STACK`).
    pub alt_starts: [UniqueStartTracker; 4],
    /// Number of observations from reads that tied across overlapping sense/antisense genes.
    pub overlapping_gene_obs: u32,
}

impl AlleleObs {
    pub fn merge_from(&mut self, other: &Self) {
        if self.ref_base == 0 {
            self.ref_base = other.ref_base;
        }
        for b in 0..4 {
            self.alt_cnt[b] = self.alt_cnt[b].saturating_add(other.alt_cnt[b]);
            self.alt_fwd[b] = self.alt_fwd[b].saturating_add(other.alt_fwd[b]);
            self.alt_rev[b] = self.alt_rev[b].saturating_add(other.alt_rev[b]);
            self.alt_bq_sum[b] = self.alt_bq_sum[b].saturating_add(other.alt_bq_sum[b]);
            self.alt_end_dist_sum[b] =
                self.alt_end_dist_sum[b].saturating_add(other.alt_end_dist_sum[b]);
            self.alt_starts[b].merge_from(&other.alt_starts[b]);
        }
        self.overlapping_gene_obs = self
            .overlapping_gene_obs
            .saturating_add(other.overlapping_gene_obs);
    }

    #[inline]
    pub(crate) fn summary(&self) -> AlleleObsSummary {
        let mut best_b = 0usize;
        let mut best_cnt = 0u32;
        let mut tot_alt = 0u32;
        for (b, &cnt) in self.alt_cnt.iter().enumerate() {
            tot_alt = tot_alt.saturating_add(cnt);
            if cnt > best_cnt {
                best_cnt = cnt;
                best_b = b;
            }
        }
        AlleleObsSummary {
            ref_base: self.ref_base,
            best_b: best_b as u8,
            best_cnt,
            tot_alt,
            best_fwd: self.alt_fwd[best_b],
            best_rev: self.alt_rev[best_b],
            best_bq_sum: self.alt_bq_sum[best_b],
            best_end_dist_sum: self.alt_end_dist_sum[best_b],
            best_uniq_starts: self.alt_starts[best_b].count(),
            overlapping_gene_obs: self.overlapping_gene_obs,
        }
    }
}

/// Summary of the dominant ALT allele at one genomic coordinate, shared across expanded and compact stores.
#[derive(Copy, Clone, Debug)]
pub struct AlleleObsSummary {
    pub ref_base: u8,
    pub best_b: u8,
    pub best_cnt: u32,
    pub tot_alt: u32,
    pub best_fwd: u32,
    pub best_rev: u32,
    pub best_bq_sum: u32,
    pub best_end_dist_sum: u32,
    pub best_uniq_starts: u32,
    pub overlapping_gene_obs: u32,
}

/// Read-only access abstraction over sparse non-REF SNV observations (`FxHashMap<u64, AlleleObs>`
/// or `CompactAlleleObsMap`).
pub trait AlleleObsStore {
    fn obs_len(&self) -> usize;
    fn contains_genomic_key(&self, key: u64) -> bool;
    fn get_ref_and_counts(&self, key: u64) -> Option<(u8, [u32; 4])>;
    fn for_each_summary(&self, min_alt: u32, f: impl FnMut(u64, AlleleObsSummary));
}

impl AlleleObsStore for FxHashMap<u64, AlleleObs> {
    #[inline]
    fn obs_len(&self) -> usize {
        self.len()
    }

    #[inline]
    fn contains_genomic_key(&self, key: u64) -> bool {
        self.contains_key(&key)
    }

    #[inline]
    fn get_ref_and_counts(&self, key: u64) -> Option<(u8, [u32; 4])> {
        self.get(&key).map(|o| (o.ref_base, o.alt_cnt))
    }

    #[inline]
    fn for_each_summary(&self, min_alt: u32, mut f: impl FnMut(u64, AlleleObsSummary)) {
        for (&key, obs) in self {
            let s = obs.summary();
            if s.best_cnt >= min_alt {
                f(key, s);
            }
        }
    }
}

const MULTI_ALLELE_TAG: u64 = 1u64 << 63;
const MAX_INLINE_END_DIST: u32 = (1u32 << 17) - 1;

#[inline]
const fn encode_upper_base_2bit(b: u8) -> Option<u8> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

#[inline]
const fn pack_singleton_obs(
    ref_2b: u8,
    alt_2b: u8,
    q: u8,
    end_dist: u32,
    is_fwd_orient: bool,
    frag_hash: u32,
    overlapping_gene_tie: bool,
) -> u64 {
    (frag_hash as u64)
        | (((end_dist & MAX_INLINE_END_DIST) as u64) << 32)
        | ((q as u64) << 49)
        | (((ref_2b & 0x03) as u64) << 57)
        | (((alt_2b & 0x03) as u64) << 59)
        | ((is_fwd_orient as u64) << 61)
        | ((overlapping_gene_tie as u64) << 62)
}

#[inline]
const fn unpack_singleton_obs(val: u64) -> (u8, u8, u8, u32, bool, u32, bool) {
    let frag_hash = val as u32;
    let end_dist = ((val >> 32) as u32) & MAX_INLINE_END_DIST;
    let q = (val >> 49) as u8;
    let ref_2b = ((val >> 57) & 0x03) as u8;
    let alt_2b = ((val >> 59) & 0x03) as u8;
    let is_fwd = ((val >> 61) & 1) != 0;
    let overlap_tie = ((val >> 62) & 1) != 0;
    (ref_2b, alt_2b, q, end_dist, is_fwd, frag_hash, overlap_tie)
}

#[inline]
const fn extra_allele_slot(alt_2b: u8, primary_alt: u8) -> usize {
    if alt_2b < primary_alt {
        alt_2b as usize
    } else {
        (alt_2b - 1) as usize
    }
}

#[inline]
const fn extra_allele_base(slot: usize, primary_alt: u8) -> usize {
    let s = slot as u8;
    if s < primary_alt {
        s as usize
    } else {
        (s + 1) as usize
    }
}

#[derive(Clone, Debug, Default)]
struct CompactSingleAllele {
    alt_fwd: u32,
    alt_rev: u32,
    alt_bq_sum: u32,
    alt_end_dist_sum: u32,
    starts: UniqueStartTracker,
}

impl CompactSingleAllele {
    #[inline]
    fn from_single(q: u8, end_dist: u32, is_fwd: bool, frag_hash: u32) -> Self {
        Self {
            alt_fwd: u32::from(is_fwd),
            alt_rev: u32::from(!is_fwd),
            alt_bq_sum: q as u32,
            alt_end_dist_sum: end_dist,
            starts: UniqueStartTracker::from_single(frag_hash),
        }
    }

    #[inline]
    fn cnt(&self) -> u32 {
        self.alt_fwd.saturating_add(self.alt_rev)
    }

    #[inline]
    fn record(&mut self, q: u8, end_dist: u32, is_fwd: bool, frag_hash: u32) {
        if is_fwd {
            self.alt_fwd = self.alt_fwd.saturating_add(1);
        } else {
            self.alt_rev = self.alt_rev.saturating_add(1);
        }
        self.alt_bq_sum = self.alt_bq_sum.saturating_add(q as u32);
        self.alt_end_dist_sum = self.alt_end_dist_sum.saturating_add(end_dist);
        self.starts.record(frag_hash);
    }

    #[inline]
    fn merge_owned(&mut self, other: Self) {
        self.alt_fwd = self.alt_fwd.saturating_add(other.alt_fwd);
        self.alt_rev = self.alt_rev.saturating_add(other.alt_rev);
        self.alt_bq_sum = self.alt_bq_sum.saturating_add(other.alt_bq_sum);
        self.alt_end_dist_sum = self.alt_end_dist_sum.saturating_add(other.alt_end_dist_sum);
        self.starts.merge_owned(other.starts);
    }
}

const _: () = assert!(std::mem::size_of::<CompactSingleAllele>() == 32);

#[derive(Clone, Debug, Default)]
struct CompactMultiAllele {
    primary: CompactSingleAllele,
    extra: Option<Box<[CompactSingleAllele; 3]>>,
    overlapping_gene_obs: u32,
    ref_base: u8,
    primary_alt: u8,
}

impl CompactMultiAllele {
    #[inline]
    fn from_single(
        ref_base: u8,
        alt_2b: u8,
        q: u8,
        end_dist: u32,
        is_fwd: bool,
        frag_hash: u32,
        overlapping_gene_tie: bool,
    ) -> Self {
        Self {
            primary: CompactSingleAllele::from_single(q, end_dist, is_fwd, frag_hash),
            extra: None,
            overlapping_gene_obs: u32::from(overlapping_gene_tie),
            ref_base,
            primary_alt: alt_2b,
        }
    }

    #[inline]
    fn record_obs(
        &mut self,
        alt_2b: u8,
        q: u8,
        end_dist: u32,
        is_fwd: bool,
        frag_hash: u32,
        overlapping_gene_tie: bool,
    ) {
        if alt_2b == self.primary_alt {
            self.primary.record(q, end_dist, is_fwd, frag_hash);
        } else {
            let slot = extra_allele_slot(alt_2b, self.primary_alt);
            let extras = self
                .extra
                .get_or_insert_with(|| Box::new(std::array::from_fn(|_| CompactSingleAllele::default())));
            extras[slot].record(q, end_dist, is_fwd, frag_hash);
        }
        if overlapping_gene_tie {
            self.overlapping_gene_obs = self.overlapping_gene_obs.saturating_add(1);
        }
    }

    #[inline]
    fn merge_allele_owned(&mut self, alt_2b: u8, other: CompactSingleAllele) {
        if other.cnt() == 0 {
            return;
        }
        if alt_2b == self.primary_alt {
            self.primary.merge_owned(other);
        } else {
            let slot = extra_allele_slot(alt_2b, self.primary_alt);
            let extras = self
                .extra
                .get_or_insert_with(|| Box::new(std::array::from_fn(|_| CompactSingleAllele::default())));
            extras[slot].merge_owned(other);
        }
    }

    fn merge_owned(&mut self, other: Self) {
        if self.ref_base == 0 {
            self.ref_base = other.ref_base;
        }
        self.merge_allele_owned(other.primary_alt, other.primary);
        if let Some(other_extra) = other.extra {
            if self.extra.is_none() && other.primary_alt == self.primary_alt {
                self.extra = Some(other_extra);
            } else {
                for (slot, a) in other_extra.into_iter().enumerate() {
                    if a.cnt() > 0 {
                        let b = extra_allele_base(slot, other.primary_alt) as u8;
                        self.merge_allele_owned(b, a);
                    }
                }
            }
        }
        self.overlapping_gene_obs = self
            .overlapping_gene_obs
            .saturating_add(other.overlapping_gene_obs);
    }

    #[inline]
    fn summary(&self) -> AlleleObsSummary {
        let mut best_b = self.primary_alt;
        let mut best_a = &self.primary;
        let mut best_cnt = best_a.cnt();
        let mut tot_alt = best_cnt;
        if let Some(ref extras) = self.extra {
            for (slot, a) in extras.iter().enumerate() {
                let c = a.cnt();
                if c == 0 {
                    continue;
                }
                tot_alt = tot_alt.saturating_add(c);
                let b = extra_allele_base(slot, self.primary_alt) as u8;
                if c > best_cnt || (c == best_cnt && b < best_b) {
                    best_cnt = c;
                    best_b = b;
                    best_a = a;
                }
            }
        }
        AlleleObsSummary {
            ref_base: self.ref_base,
            best_b,
            best_cnt,
            tot_alt,
            best_fwd: best_a.alt_fwd,
            best_rev: best_a.alt_rev,
            best_bq_sum: best_a.alt_bq_sum,
            best_end_dist_sum: best_a.alt_end_dist_sum,
            best_uniq_starts: best_a.starts.count(),
            overlapping_gene_obs: self.overlapping_gene_obs,
        }
    }

    #[inline]
    fn alt_counts(&self) -> [u32; 4] {
        let mut counts = [0u32; 4];
        counts[self.primary_alt as usize] = self.primary.cnt();
        if let Some(ref extras) = self.extra {
            for (slot, a) in extras.iter().enumerate() {
                let c = a.cnt();
                if c > 0 {
                    counts[extra_allele_base(slot, self.primary_alt)] = c;
                }
            }
        }
        counts
    }

    fn into_allele_obs(self) -> AlleleObs {
        let mut obs = AlleleObs {
            ref_base: self.ref_base,
            overlapping_gene_obs: self.overlapping_gene_obs,
            ..AlleleObs::default()
        };
        let pb = self.primary_alt as usize;
        obs.alt_cnt[pb] = self.primary.cnt();
        obs.alt_fwd[pb] = self.primary.alt_fwd;
        obs.alt_rev[pb] = self.primary.alt_rev;
        obs.alt_bq_sum[pb] = self.primary.alt_bq_sum;
        obs.alt_end_dist_sum[pb] = self.primary.alt_end_dist_sum;
        obs.alt_starts[pb] = self.primary.starts;
        if let Some(extras) = self.extra {
            for (slot, a) in extras.into_iter().enumerate() {
                if a.cnt() > 0 {
                    let b = extra_allele_base(slot, self.primary_alt);
                    obs.alt_cnt[b] = a.cnt();
                    obs.alt_fwd[b] = a.alt_fwd;
                    obs.alt_rev[b] = a.alt_rev;
                    obs.alt_bq_sum[b] = a.alt_bq_sum;
                    obs.alt_end_dist_sum[b] = a.alt_end_dist_sum;
                    obs.alt_starts[b] = a.starts;
                }
            }
        }
        obs
    }
}

/// Compact singleton-inlined sparse SNV observation table.
///
/// Entries with `bit 63 == 0` pack a single observation (`cnt == 1`) inline in 8 bytes inside
/// `slots`; entries with `bit 63 == 1` index a primary-allele `CompactMultiAllele` in `multi`
/// (allocating `extra` only at multiallelic sites).
#[derive(Clone, Debug, Default)]
pub struct CompactAlleleObsMap {
    slots: FxHashMap<u64, u64>,
    multi: Vec<CompactMultiAllele>,
}

impl CompactAlleleObsMap {
    #[inline]
    pub fn len(&self) -> usize {
        self.slots.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.slots.is_empty()
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn record(
        &mut self,
        key: u64,
        ref_canon: u8,
        alt_2b: u8,
        q: u8,
        end_dist: u32,
        is_fwd_orient: bool,
        frag_hash: u32,
        overlapping_gene_tie: bool,
    ) {
        use std::collections::hash_map::Entry;
        match self.slots.entry(key) {
            Entry::Vacant(v) => {
                if end_dist <= MAX_INLINE_END_DIST {
                    if let Some(ref_2b) = encode_upper_base_2bit(ref_canon) {
                        v.insert(pack_singleton_obs(
                            ref_2b,
                            alt_2b,
                            q,
                            end_dist,
                            is_fwd_orient,
                            frag_hash,
                            overlapping_gene_tie,
                        ));
                        return;
                    }
                }
                let idx = self.multi.len() as u64;
                self.multi.push(CompactMultiAllele::from_single(
                    ref_canon,
                    alt_2b,
                    q,
                    end_dist,
                    is_fwd_orient,
                    frag_hash,
                    overlapping_gene_tie,
                ));
                v.insert(MULTI_ALLELE_TAG | idx);
            }
            Entry::Occupied(mut o) => {
                let cur = *o.get();
                if (cur & MULTI_ALLELE_TAG) == 0 {
                    let (r2, a2, q0, ed0, fwd0, h0, ov0) = unpack_singleton_obs(cur);
                    let mut m = CompactMultiAllele::from_single(
                        decode_base_2bit(r2),
                        a2,
                        q0,
                        ed0,
                        fwd0,
                        h0,
                        ov0,
                    );
                    m.record_obs(
                        alt_2b,
                        q,
                        end_dist,
                        is_fwd_orient,
                        frag_hash,
                        overlapping_gene_tie,
                    );
                    let idx = self.multi.len() as u64;
                    self.multi.push(m);
                    o.insert(MULTI_ALLELE_TAG | idx);
                } else {
                    let idx = (cur & !MULTI_ALLELE_TAG) as usize;
                    self.multi[idx].record_obs(
                        alt_2b,
                        q,
                        end_dist,
                        is_fwd_orient,
                        frag_hash,
                        overlapping_gene_tie,
                    );
                }
            }
        }
    }

    #[inline]
    fn merge_singleton(&mut self, k: u64, other_val: u64) {
        use std::collections::hash_map::Entry;
        match self.slots.entry(k) {
            Entry::Vacant(v) => {
                v.insert(other_val);
            }
            Entry::Occupied(mut o) => {
                let self_val = *o.get();
                if (self_val & MULTI_ALLELE_TAG) == 0 {
                    let (r2, a0, q0, ed0, fwd0, h0, ov0) = unpack_singleton_obs(self_val);
                    let (_, a1, q1, ed1, fwd1, h1, ov1) = unpack_singleton_obs(other_val);
                    let mut m = CompactMultiAllele::from_single(
                        decode_base_2bit(r2),
                        a0,
                        q0,
                        ed0,
                        fwd0,
                        h0,
                        ov0,
                    );
                    m.record_obs(a1, q1, ed1, fwd1, h1, ov1);
                    let new_idx = self.multi.len() as u64;
                    self.multi.push(m);
                    o.insert(MULTI_ALLELE_TAG | new_idx);
                } else {
                    let sidx = (self_val & !MULTI_ALLELE_TAG) as usize;
                    let (r1, a1, q1, ed1, fwd1, h1, ov1) = unpack_singleton_obs(other_val);
                    let m = &mut self.multi[sidx];
                    if m.ref_base == 0 {
                        m.ref_base = decode_base_2bit(r1);
                    }
                    m.record_obs(a1, q1, ed1, fwd1, h1, ov1);
                }
            }
        }
    }

    #[inline]
    fn merge_multi(&mut self, k: u64, mut other_m: CompactMultiAllele) {
        use std::collections::hash_map::Entry;
        match self.slots.entry(k) {
            Entry::Vacant(v) => {
                let new_idx = self.multi.len() as u64;
                self.multi.push(other_m);
                v.insert(MULTI_ALLELE_TAG | new_idx);
            }
            Entry::Occupied(mut o) => {
                let self_val = *o.get();
                if (self_val & MULTI_ALLELE_TAG) == 0 {
                    let (r0, a0, q0, ed0, fwd0, h0, ov0) = unpack_singleton_obs(self_val);
                    if other_m.ref_base == 0 {
                        other_m.ref_base = decode_base_2bit(r0);
                    }
                    other_m.record_obs(a0, q0, ed0, fwd0, h0, ov0);
                    let new_idx = self.multi.len() as u64;
                    self.multi.push(other_m);
                    o.insert(MULTI_ALLELE_TAG | new_idx);
                } else {
                    let sidx = (self_val & !MULTI_ALLELE_TAG) as usize;
                    self.multi[sidx].merge_owned(other_m);
                }
            }
        }
    }

    /// Materialize this compact table into an expanded `FxHashMap<u64, AlleleObs>`.
    pub fn into_expanded_map(mut self) -> FxHashMap<u64, AlleleObs> {
        let mut out = FxHashMap::with_capacity_and_hasher(self.slots.len(), Default::default());
        for (k, val) in self.slots {
            let obs = if (val & MULTI_ALLELE_TAG) == 0 {
                let (ref_2b, alt_2b, q, end_dist, is_fwd, frag_hash, overlap_tie) =
                    unpack_singleton_obs(val);
                let mut obs = AlleleObs {
                    ref_base: decode_base_2bit(ref_2b),
                    overlapping_gene_obs: u32::from(overlap_tie),
                    ..AlleleObs::default()
                };
                let b = alt_2b as usize;
                obs.alt_cnt[b] = 1;
                if is_fwd {
                    obs.alt_fwd[b] = 1;
                } else {
                    obs.alt_rev[b] = 1;
                }
                obs.alt_bq_sum[b] = q as u32;
                obs.alt_end_dist_sum[b] = end_dist;
                obs.alt_starts[b].record(frag_hash);
                obs
            } else {
                let idx = (val & !MULTI_ALLELE_TAG) as usize;
                std::mem::take(&mut self.multi[idx]).into_allele_obs()
            };
            out.insert(k, obs);
        }
        out
    }
}

impl AlleleObsStore for CompactAlleleObsMap {
    #[inline]
    fn obs_len(&self) -> usize {
        self.slots.len()
    }

    #[inline]
    fn contains_genomic_key(&self, key: u64) -> bool {
        self.slots.contains_key(&key)
    }

    #[inline]
    fn get_ref_and_counts(&self, key: u64) -> Option<(u8, [u32; 4])> {
        let &val = self.slots.get(&key)?;
        if (val & MULTI_ALLELE_TAG) == 0 {
            let (ref_2b, alt_2b, _, _, _, _, _) = unpack_singleton_obs(val);
            let mut counts = [0u32; 4];
            counts[alt_2b as usize] = 1;
            Some((decode_base_2bit(ref_2b), counts))
        } else {
            let idx = (val & !MULTI_ALLELE_TAG) as usize;
            let m = &self.multi[idx];
            Some((m.ref_base, m.alt_counts()))
        }
    }

    #[inline]
    fn for_each_summary(&self, min_alt: u32, mut f: impl FnMut(u64, AlleleObsSummary)) {
        for (&key, &val) in &self.slots {
            if (val & MULTI_ALLELE_TAG) == 0 {
                if min_alt > 1 {
                    continue;
                }
                let (ref_2b, alt_2b, q, end_dist, is_fwd, _frag_hash, overlap_tie) =
                    unpack_singleton_obs(val);
                f(
                    key,
                    AlleleObsSummary {
                        ref_base: decode_base_2bit(ref_2b),
                        best_b: alt_2b,
                        best_cnt: 1,
                        tot_alt: 1,
                        best_fwd: u32::from(is_fwd),
                        best_rev: u32::from(!is_fwd),
                        best_bq_sum: q as u32,
                        best_end_dist_sum: end_dist,
                        best_uniq_starts: 1,
                        overlapping_gene_obs: u32::from(overlap_tie),
                    },
                );
            } else {
                let idx = (val & !MULTI_ALLELE_TAG) as usize;
                let s = self.multi[idx].summary();
                if s.best_cnt >= min_alt {
                    f(key, s);
                }
            }
        }
    }
}

/// Exact overlap-deduplicated counts at one pre-registered `.lann` SNP site (`FpSnp` or `CommonBaf`).
#[derive(Copy, Clone, Debug, Default)]
pub struct TrackedSiteCounts {
    pub ref_fwd: u32,
    pub ref_rev: u32,
    pub alt_fwd: u32,
    pub alt_rev: u32,
    pub other_cnt: u32,
}

impl TrackedSiteCounts {
    #[inline]
    pub fn ref_total(&self) -> u32 {
        self.ref_fwd + self.ref_rev
    }

    #[inline]
    pub fn alt_total(&self) -> u32 {
        self.alt_fwd + self.alt_rev
    }

    #[inline]
    pub fn depth(&self) -> u32 {
        self.ref_fwd + self.ref_rev + self.alt_fwd + self.alt_rev
    }

    #[inline]
    pub fn merge_from(&mut self, other: &Self) {
        self.ref_fwd = self.ref_fwd.saturating_add(other.ref_fwd);
        self.ref_rev = self.ref_rev.saturating_add(other.ref_rev);
        self.alt_fwd = self.alt_fwd.saturating_add(other.alt_fwd);
        self.alt_rev = self.alt_rev.saturating_add(other.alt_rev);
        self.other_cnt = self.other_cnt.saturating_add(other.other_cnt);
    }
}

/// Mapping of `.lann` `FpSnps` onto `.lidx` per-gene CSG offsets for O(log k) in-stream tracking.
#[derive(Copy, Clone, Debug)]
struct GeneTrackedSite {
    /// 0-based offset inside `idx.gene_seq(gene_id)`.
    csg_off: u32,
    /// Index into `fp_counts` (0..num_fp_snps).
    fp_idx: u32,
    /// Canonical `+`-strand REF base (`A/C/G/T`).
    ref_base: u8,
    /// Canonical `+`-strand ALT base (`A/C/G/T`).
    alt_base: u8,
}

/// Per-gene CSG-coordinate entry for a common-BAF / FP SNP tracked by single-pass CSG-WASP.
#[derive(Copy, Clone, Debug)]
struct GeneWaspSite {
    /// 0-based offset inside `idx.gene_seq(gene_id)`.
    csg_off: u32,
    /// Index into `TrackedSiteIndex::wasp_meta` and `GeneDepthStore::wasp_counts`.
    wasp_idx: u32,
    /// Gene 5'->3' CSG-strand REF base (`A/C/G/T`).
    ref_csg_base: u8,
    /// Gene 5'->3' CSG-strand ALT base (`A/C/G/T`).
    alt_csg_base: u8,
}

/// Precomputed lookup table mapping `.lann` fingerprint SNPs and common-BAF WASP SNPs onto `.lidx`
/// gene CSG coordinates.
pub struct TrackedSiteIndex {
    /// Per-gene sorted slices of `GeneTrackedSite` (sorted by `csg_off`).
    per_gene: Vec<Vec<GeneTrackedSite>>,
    /// Per-gene sorted slices of `GeneWaspSite` (sorted by `csg_off`) for single-pass CSG-WASP.
    wasp_per_gene: Vec<Vec<GeneWaspSite>>,
    /// Metadata per `wasp_idx`: `(genomic_key, canonical_ref_base, canonical_alt_2b)`.
    wasp_meta: Vec<(u64, u8, u8)>,
    pub num_fp_snps: usize,
    pub num_mapped_fp_snps: usize,
}

impl TrackedSiteIndex {
    pub fn empty() -> Self {
        Self {
            per_gene: Vec::new(),
            wasp_per_gene: Vec::new(),
            wasp_meta: Vec::new(),
            num_fp_snps: 0,
            num_mapped_fp_snps: 0,
        }
    }

    /// Map every `.gann`/`.lann`/`.sann` `FpSnp` and `GNOMAD_FLAG_COMMON_BAF` SNP onto all covering
    /// `.lidx` genes' CSG coordinates for exact overlap-deduplicated fingerprinting and CSG-WASP.
    pub fn build(idx: &MmapIndex, ann: &MmapAnn, binding: &LannBinding) -> Self {
        let n_genes = idx.genes().len();
        let mut per_gene: Vec<Vec<GeneTrackedSite>> = vec![Vec::new(); n_genes];
        let mut wasp_per_gene: Vec<Vec<GeneWaspSite>> = vec![Vec::new(); n_genes];
        let mut wasp_meta: Vec<(u64, u8, u8)> = Vec::new();
        let mut seen_wasp: FxHashSet<(u64, u8)> = FxHashSet::default();
        let fp_snps = ann.fp_snps();
        let mut mapped_count = 0usize;

        for (fp_idx, fp) in fp_snps.iter().enumerate() {
            let Some(lidx_cid) = binding.ann_to_lidx_chrom[fp.chrom_id as usize] else {
                continue;
            };
            let ref_b = fp.ref_base();
            let alt_b = fp.alt_base();
            if Self::map_site_into_per_gene(
                idx,
                lidx_cid,
                fp.pos,
                fp_idx as u32,
                ref_b,
                alt_b,
                &mut per_gene,
            ) {
                mapped_count += 1;
                if let Some(alt_2b) = encode_base_2bit(alt_b) {
                    let gkey = pack_genomic_key(lidx_cid, fp.pos);
                    if seen_wasp.insert((gkey, alt_2b)) {
                        let widx = wasp_meta.len() as u32;
                        if Self::map_wasp_site_into_per_gene(
                            idx,
                            lidx_cid,
                            fp.pos,
                            widx,
                            ref_b,
                            alt_b,
                            &mut wasp_per_gene,
                        ) {
                            wasp_meta.push((gkey, ref_b, alt_2b));
                        }
                    }
                }
            }
        }

        // Index all `GNOMAD_FLAG_COMMON_BAF` SNPs from `.gann`/`.lann` for single-pass CSG-WASP
        // allele-flip verification on both ASE and cis-ASTS.
        for (aid, &lidx_opt) in binding.ann_to_lidx_chrom.iter().enumerate() {
            let Some(lidx_cid) = lidx_opt else {
                continue;
            };
            let gsnps = ann.chrom_gnomad_snps(aid as u32);
            for rec in gsnps {
                if (rec.alleles_flags & GNOMAD_FLAG_COMMON_BAF) == 0 {
                    continue;
                }
                let ref_b = rec.ref_base();
                let alt_b = rec.alt_base();
                if ref_b == alt_b || ann.lookup_redi(aid as u32, rec.pos, alt_b).is_some() {
                    continue;
                }
                let Some(alt_2b) = encode_base_2bit(alt_b) else {
                    continue;
                };
                let gkey = pack_genomic_key(lidx_cid, rec.pos);
                if !seen_wasp.insert((gkey, alt_2b)) {
                    continue;
                }
                let widx = wasp_meta.len() as u32;
                if Self::map_wasp_site_into_per_gene(
                    idx,
                    lidx_cid,
                    rec.pos,
                    widx,
                    ref_b,
                    alt_b,
                    &mut wasp_per_gene,
                ) {
                    wasp_meta.push((gkey, ref_b, alt_2b));
                }
            }
        }

        for list in &mut per_gene {
            list.sort_unstable_by_key(|s| (s.csg_off, s.fp_idx));
        }
        for list in &mut wasp_per_gene {
            list.sort_unstable_by_key(|s| (s.csg_off, s.wasp_idx));
        }

        Self {
            per_gene,
            wasp_per_gene,
            wasp_meta,
            num_fp_snps: fp_snps.len(),
            num_mapped_fp_snps: mapped_count,
        }
    }

    /// Map every SNP in an owned `.fpdb` panel (such as
    /// [`genomics_qc::fingerprint::builtin_depmap_panel`]) onto all covering `.lidx` genes' CSG
    /// coordinates. Cleanly produces 0 mapped sites on non-human or synthetic genomes whose
    /// chromosomes/coordinates do not overlap the panel.
    ///
    /// Note: intentionally leaves `wasp_per_gene` / `wasp_meta` empty (matching
    /// [`TrackedSiteIndex::empty`]) because built-in forensic QC only reads `fp_counts` and must
    /// not trigger CSG-WASP allele-flip re-alignment on housekeeping FP SNPs when `-d <.gann>` is
    /// omitted.
    pub fn build_from_owned_panel(
        idx: &MmapIndex,
        panel: &genomics_qc::fingerprint::OwnedFpPanel,
    ) -> Self {
        let mut lidx_by_canon: FxHashMap<String, u32> = FxHashMap::default();
        for (cid, c) in idx.chroms().iter().enumerate() {
            lidx_by_canon.insert(
                crate::lann::format::canonical_chrom(idx.get_str(c.name)),
                cid as u32,
            );
        }

        let n_genes = idx.genes().len();
        let mut per_gene: Vec<Vec<GeneTrackedSite>> = vec![Vec::new(); n_genes];
        let fp_snps = panel.fp_snps();
        let mut mapped_count = 0usize;

        for (fp_idx, fp) in fp_snps.iter().enumerate() {
            let canon = panel.chrom_canonical_name(fp.chrom_id);
            let Some(&lidx_cid) = lidx_by_canon.get(canon) else {
                continue;
            };
            let ref_b = fp.ref_base();
            let alt_b = fp.alt_base();
            if Self::map_site_into_per_gene(
                idx,
                lidx_cid,
                fp.pos,
                fp_idx as u32,
                ref_b,
                alt_b,
                &mut per_gene,
            ) {
                mapped_count += 1;
            }
        }

        for list in &mut per_gene {
            list.sort_unstable_by_key(|s| (s.csg_off, s.fp_idx));
        }

        Self {
            per_gene,
            wasp_per_gene: Vec::new(),
            wasp_meta: Vec::new(),
            num_fp_snps: fp_snps.len(),
            num_mapped_fp_snps: mapped_count,
        }
    }

    /// Map the lazy-loaded built-in GRCh38 DepMap/CCLE 8,000-SNP panel onto `.lidx` CSG coordinates.
    pub fn build_from_builtin_depmap(idx: &MmapIndex) -> Self {
        Self::build_from_owned_panel(idx, genomics_qc::fingerprint::builtin_depmap_panel())
    }

    /// Number of unique common-BAF / FP SNPs indexed for single-pass CSG-WASP flip verification.
    #[inline]
    pub fn num_wasp_snps(&self) -> usize {
        self.wasp_meta.len()
    }

    #[inline]
    fn gene_wasp_sites(&self, gene_id: u32) -> &[GeneWaspSite] {
        self.wasp_per_gene
            .get(gene_id as usize)
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    fn map_wasp_site_into_per_gene(
        idx: &MmapIndex,
        lidx_cid: u32,
        pos: u32,
        wasp_idx: u32,
        ref_base: u8,
        alt_base: u8,
        wasp_per_gene: &mut [Vec<GeneWaspSite>],
    ) -> bool {
        let genes = idx.genes();
        let pmax = idx.gene_prefix_max_end();
        let chrom = &idx.chroms()[lidx_cid as usize];
        let g_start = chrom.first_gene as usize;
        let g_end = g_start + chrom.num_genes as usize;

        let mut lo = g_start;
        let mut hi = g_end;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if pmax[mid] < pos {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }

        let mut hit_any = false;
        for (gid, g) in genes.iter().enumerate().take(g_end).skip(lo) {
            if g.genomic_start > pos {
                break;
            }
            if g.genomic_end < pos {
                continue;
            }
            let is_pos = g.is_pos_strand();
            let ref_csg = if is_pos {
                ref_base
            } else {
                complement_base(ref_base)
            };
            let alt_csg = if is_pos {
                alt_base
            } else {
                complement_base(alt_base)
            };
            let gseq = idx.gene_seq(gid as u32);
            for nd in idx.gene_nodes(gid as u32) {
                if nd.len == 0 {
                    continue;
                }
                let nd_end = nd.genomic_coord + nd.len - 1;
                if pos >= nd.genomic_coord && pos <= nd_end {
                    let off = if is_pos {
                        pos - nd.genomic_coord
                    } else {
                        nd_end - pos
                    };
                    let csg_off = nd.gene_seq_offset + off;
                    if (csg_off as usize) < gseq.len() && gseq[csg_off as usize] == ref_csg {
                        wasp_per_gene[gid].push(GeneWaspSite {
                            csg_off,
                            wasp_idx,
                            ref_csg_base: ref_csg,
                            alt_csg_base: alt_csg,
                        });
                        hit_any = true;
                    }
                    break;
                }
            }
        }
        hit_any
    }

    fn map_site_into_per_gene(
        idx: &MmapIndex,
        lidx_cid: u32,
        pos: u32,
        fp_idx: u32,
        ref_base: u8,
        alt_base: u8,
        per_gene: &mut [Vec<GeneTrackedSite>],
    ) -> bool {
        let genes = idx.genes();
        let pmax = idx.gene_prefix_max_end();
        let chrom = &idx.chroms()[lidx_cid as usize];
        let g_start = chrom.first_gene as usize;
        let g_end = g_start + chrom.num_genes as usize;

        let mut lo = g_start;
        let mut hi = g_end;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if pmax[mid] < pos {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }

        let mut hit_any = false;
        for (gid, g) in genes.iter().enumerate().take(g_end).skip(lo) {
            if g.genomic_start > pos {
                break;
            }
            if g.genomic_end < pos {
                continue;
            }
            let is_pos = g.is_pos_strand();
            for nd in idx.gene_nodes(gid as u32) {
                if nd.len == 0 {
                    continue;
                }
                let nd_end = nd.genomic_coord + nd.len - 1;
                if pos >= nd.genomic_coord && pos <= nd_end {
                    let off = if is_pos {
                        pos - nd.genomic_coord
                    } else {
                        nd_end - pos
                    };
                    per_gene[gid].push(GeneTrackedSite {
                        csg_off: nd.gene_seq_offset + off,
                        fp_idx,
                        ref_base,
                        alt_base,
                    });
                    hit_any = true;
                    break;
                }
            }
        }
        hit_any
    }

    #[inline]
    fn gene_sites(&self, gene_id: u32) -> &[GeneTrackedSite] {
        self.per_gene
            .get(gene_id as usize)
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }
}

/// Block size (in CSG bases, power of 2) for lazy paged per-gene depth arrays.
const DEPTH_BLOCK_SHIFT: usize = 8;
const DEPTH_BLOCK_LEN: usize = 1 << DEPTH_BLOCK_SHIFT;
const DEPTH_BLOCK_MASK: usize = DEPTH_BLOCK_LEN - 1;

/// Per-block write-op threshold before promoting a narrow `AtomicI16` block to `AtomicI32`.
/// Strictly below `i16::MAX` (32,767) so neither any individual difference slot nor any
/// intra-block prefix sum can overflow `i16` before promotion.
const DEPTH_PROMOTE_OPS: u32 = 15_000;

struct DepthBlock {
    wide: OnceLock<Box<[AtomicI32; DEPTH_BLOCK_LEN]>>,
    narrow: Box<[AtomicI16]>,
    ops: AtomicU32,
}

impl DepthBlock {
    #[inline]
    fn new(block_len: usize) -> Self {
        let narrow = (0..block_len)
            .map(|_| AtomicI16::new(0))
            .collect::<Vec<_>>()
            .into_boxed_slice();
        Self {
            wide: OnceLock::new(),
            narrow,
            ops: AtomicU32::new(0),
        }
    }

    #[inline]
    fn alloc_wide() -> Box<[AtomicI32; DEPTH_BLOCK_LEN]> {
        let slice: Box<[AtomicI32]> = (0..DEPTH_BLOCK_LEN)
            .map(|_| AtomicI32::new(0))
            .collect::<Vec<_>>()
            .into_boxed_slice();
        slice
            .try_into()
            .unwrap_or_else(|_| unreachable!("wide depth block length matches DEPTH_BLOCK_LEN"))
    }

    #[inline]
    fn len(&self) -> usize {
        self.narrow.len()
    }

    #[inline]
    fn add_local_i32(
        wide: &[AtomicI32; DEPTH_BLOCK_LEN],
        l_start: usize,
        l_end: usize,
        len: usize,
    ) {
        wide[l_start].fetch_add(1, Ordering::Relaxed);
        if l_end < len {
            wide[l_end].fetch_sub(1, Ordering::Relaxed);
        }
    }

    #[inline]
    fn add_local_i16(narrow: &[AtomicI16], l_start: usize, l_end: usize) {
        narrow[l_start].fetch_add(1, Ordering::Relaxed);
        if l_end < narrow.len() {
            narrow[l_end].fetch_sub(1, Ordering::Relaxed);
        }
    }

    #[inline]
    fn resolve_wide_for_op(&self) -> Option<&[AtomicI32; DEPTH_BLOCK_LEN]> {
        if let Some(wide) = self.wide.get() {
            return Some(wide);
        }
        if self.ops.fetch_add(1, Ordering::Relaxed) >= DEPTH_PROMOTE_OPS {
            Some(self.wide.get_or_init(Self::alloc_wide))
        } else {
            None
        }
    }

    #[inline]
    fn add_local(&self, l_start: usize, l_end: usize) {
        if let Some(wide) = self.resolve_wide_for_op() {
            Self::add_local_i32(wide, l_start, l_end, self.len());
        } else {
            Self::add_local_i16(&self.narrow, l_start, l_end);
        }
    }
}

type DepthBlockSlot = OnceLock<Box<DepthBlock>>;

#[derive(Copy, Clone)]
struct GeneDepthView<'a> {
    blocks: &'a [DepthBlockSlot],
    seq_len: usize,
}

const SWAR_H64: u64 = 0x8080_8080_8080_8080;
const SWAR_L64: u64 = 0x0101_0101_0101_0101;

#[inline(always)]
fn read_u64_le(s: &[u8]) -> u64 {
    u64::from_le_bytes([s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]])
}

/// Per-byte MSB mask (`0x80` in each byte lane where `byte < min_q_ascii`) for `min_q_ascii < 128`.
/// Exact for all unsigned byte values `0..=255`: `(x | 0x80) >= 0x80 > min_q_ascii` prevents
/// cross-lane borrow and `!x & 0x80` clears bytes `>= 128`.
#[inline(always)]
fn swar_lt_mask_lt128(x: u64, t_splat: u64) -> u64 {
    !(x | ((x | SWAR_H64).wrapping_sub(t_splat))) & SWAR_H64
}

/// True iff every byte in `slice` is `>= min_q_ascii` (exact for all `u8` thresholds).
#[inline(always)]
fn all_bytes_ge_u8(slice: &[u8], min_q_ascii: u8) -> bool {
    let len = slice.len();
    if len >= 16 {
        let mut m = [255u8; 16];
        for c in slice.chunks_exact(16) {
            for j in 0..16 {
                m[j] = m[j].min(c[j]);
            }
        }
        let tail = &slice[len - 16..];
        for j in 0..16 {
            m[j] = m[j].min(tail[j]);
        }
        let mut mv = 255u8;
        for &v in &m {
            mv = mv.min(v);
        }
        return mv >= min_q_ascii;
    }
    if min_q_ascii < 128 && len >= 8 {
        let t_splat = (min_q_ascii as u64) * SWAR_L64;
        let lo = swar_lt_mask_lt128(read_u64_le(&slice[..8]), t_splat);
        let hi = swar_lt_mask_lt128(read_u64_le(&slice[len - 8..]), t_splat);
        return (lo | hi) == 0;
    }
    slice.iter().all(|&q| q >= min_q_ascii)
}

/// True iff all 8 aligned bases at `[k..k+8)` of an overlap region have
/// `max(q1, q2) >= min_q_ascii` (requires `min_q_ascii < 128`).
#[inline(always)]
fn check_overlap_word_q_ok(
    q5_sub: &[u8],
    rev5: bool,
    q3_sub: &[u8],
    rev3: bool,
    ov_len: usize,
    k: usize,
    t_splat: u64,
) -> bool {
    let q1_raw = if rev5 {
        read_u64_le(&q5_sub[ov_len - k - 8..ov_len - k])
    } else {
        read_u64_le(&q5_sub[k..k + 8])
    };
    let lt1 = swar_lt_mask_lt128(q1_raw, t_splat);
    if lt1 == 0 {
        return true;
    }
    let q2_raw = if rev3 {
        read_u64_le(&q3_sub[ov_len - k - 8..ov_len - k])
    } else {
        read_u64_le(&q3_sub[k..k + 8])
    };
    let lt2 = swar_lt_mask_lt128(q2_raw, t_splat);
    if lt2 == 0 {
        return true;
    }
    let lt1_aligned = if rev5 { lt1.swap_bytes() } else { lt1 };
    let lt2_aligned = if rev3 { lt2.swap_bytes() } else { lt2 };
    (lt1_aligned & lt2_aligned) == 0
}

impl<'a> GeneDepthView<'a> {
    #[inline]
    fn get_or_alloc_block(&self, bi: usize, block_len: usize) -> &'a DepthBlock {
        self.blocks[bi].get_or_init(|| Box::new(DepthBlock::new(block_len)))
    }

    #[inline]
    fn add_interval(&self, start: usize, end: usize) {
        if start >= end || end > self.seq_len {
            return;
        }
        let mut cur = start;
        while cur < end {
            let bi = cur >> DEPTH_BLOCK_SHIFT;
            let block_start = bi << DEPTH_BLOCK_SHIFT;
            let block_end = (block_start + DEPTH_BLOCK_LEN).min(self.seq_len);
            let hi = end.min(block_end);
            let block = self.get_or_alloc_block(bi, block_end - block_start);
            block.add_local(cur - block_start, hi - block_start);
            cur = hi;
        }
    }

    /// Record `+1` depth for all bases in CSG `[start, end)` whose Phred quality `>= min_bq`,
    /// emitting maximal contiguous high-BQ runs per block so low-BQ tails/bases require zero
    /// per-base notching and at most one `ops` check/increment per touched block.
    #[inline]
    fn add_interval_filtered_by_bq(
        &self,
        start: usize,
        end: usize,
        read: &OrientedRead<'_>,
        r0: usize,
        min_bq: u8,
    ) {
        if start >= end || end > self.seq_len || min_bq > 222 {
            return;
        }
        if min_bq == 0 {
            self.add_interval(start, end);
            return;
        }
        let min_q_ascii = min_bq + 33;
        let qlen = read.qual.len();

        let mut cur = start;
        while cur < end {
            let bi = cur >> DEPTH_BLOCK_SHIFT;
            let block_start = bi << DEPTH_BLOCK_SHIFT;
            let block_end = (block_start + DEPTH_BLOCK_LEN).min(self.seq_len);
            let hi = end.min(block_end);
            let l_start = cur - block_start;
            let l_end = hi - block_start;
            let read_off = r0 + (cur - start);
            let seg_len = hi - cur;

            let q_slice = if read.is_rev {
                &read.qual[qlen - read_off - seg_len..qlen - read_off]
            } else {
                &read.qual[read_off..read_off + seg_len]
            };

            if all_bytes_ge_u8(q_slice, min_q_ascii) {
                let block = self.get_or_alloc_block(bi, block_end - block_start);
                block.add_local(l_start, l_end);
            } else if min_q_ascii < 128 {
                let t_splat = (min_q_ascii as u64) * SWAR_L64;
                let mut block_state: Option<(&'a DepthBlock, Option<&'a [AtomicI32; DEPTH_BLOCK_LEN]>)> = None;
                let mut emit_run = |rs: usize, re: usize| {
                    let (block, wide_opt) = *block_state.get_or_insert_with(|| {
                        let b = self.get_or_alloc_block(bi, block_end - block_start);
                        (b, b.resolve_wide_for_op())
                    });
                    if let Some(wide) = wide_opt {
                        DepthBlock::add_local_i32(wide, l_start + rs, l_start + re, block.len());
                    } else {
                        DepthBlock::add_local_i16(&block.narrow, l_start + rs, l_start + re);
                    }
                };
                let mut run_start: Option<usize> = None;
                let mut i = 0usize;
                while i + 8 <= seg_len {
                    let w = if read.is_rev {
                        read_u64_le(&q_slice[seg_len - i - 8..seg_len - i])
                    } else {
                        read_u64_le(&q_slice[i..i + 8])
                    };
                    let lt = swar_lt_mask_lt128(w, t_splat);
                    if lt == 0 {
                        if run_start.is_none() {
                            run_start = Some(i);
                        }
                    } else {
                        let mut lt_aligned = if read.is_rev { lt.swap_bytes() } else { lt };
                        let mut pos = 0usize;
                        while lt_aligned != 0 {
                            let lane = (lt_aligned.trailing_zeros() >> 3) as usize;
                            if lane > pos && run_start.is_none() {
                                run_start = Some(i + pos);
                            }
                            if let Some(rs) = run_start.take() {
                                emit_run(rs, i + lane);
                            }
                            lt_aligned &= !(0x80u64 << (lane << 3));
                            pos = lane + 1;
                        }
                        if pos < 8 && run_start.is_none() {
                            run_start = Some(i + pos);
                        }
                    }
                    i += 8;
                }
                for ii in i..seg_len {
                    let q_raw = if read.is_rev {
                        q_slice[seg_len - 1 - ii]
                    } else {
                        q_slice[ii]
                    };
                    if q_raw >= min_q_ascii {
                        if run_start.is_none() {
                            run_start = Some(ii);
                        }
                    } else if let Some(rs) = run_start.take() {
                        emit_run(rs, ii);
                    }
                }
                if let Some(rs) = run_start {
                    emit_run(rs, seg_len);
                }
            } else if q_slice.iter().any(|&q| q >= min_q_ascii) {
                let block = self.get_or_alloc_block(bi, block_end - block_start);
                // Disjoint maximal high-BQ runs have >= 1 low-BQ base between them, so each
                // diff slot changes by at most +-1 and each prefix sum by 0 or +1; a single
                // `ops` check/increment guarantees `narrow` cannot overflow `i16`.
                let wide_opt = block.resolve_wide_for_op();
                let blen = block.len();
                let mut run_start: Option<usize> = None;
                for i in 0..seg_len {
                    let q_raw = if read.is_rev {
                        q_slice[seg_len - 1 - i]
                    } else {
                        q_slice[i]
                    };
                    if q_raw >= min_q_ascii {
                        if run_start.is_none() {
                            run_start = Some(i);
                        }
                    } else if let Some(rs) = run_start.take() {
                        if let Some(wide) = wide_opt {
                            DepthBlock::add_local_i32(wide, l_start + rs, l_start + i, blen);
                        } else {
                            DepthBlock::add_local_i16(&block.narrow, l_start + rs, l_start + i);
                        }
                    }
                }
                if let Some(rs) = run_start {
                    if let Some(wide) = wide_opt {
                        DepthBlock::add_local_i32(wide, l_start + rs, l_end, blen);
                    } else {
                        DepthBlock::add_local_i16(&block.narrow, l_start + rs, l_end);
                    }
                }
            }
            cur = hi;
        }
    }
}

/// Shared, thread-safe, lazily-allocated paged prefix-sum difference blocks per gene.
///
/// Each gene's CSG sequence is partitioned into self-contained `DEPTH_BLOCK_LEN`-base blocks
/// backed by `AtomicI16` (2 B/base) that lazily allocate only on touched windows and promote
/// lock-free to `AtomicI32` once a block reaches `DEPTH_PROMOTE_OPS` writes, guaranteeing
/// 100% exact coverage from read #1 and bit-for-bit `-t 1` vs `-t N` determinism.
pub struct GeneDepthStore {
    gene_blocks: Vec<OnceLock<Box<[DepthBlockSlot]>>>,
    gene_seq_lens: Vec<u32>,
    /// Lock-free WASP-verified `(ref_cnt, alt_cnt)` pairs (`2 * num_wasp_snps`, 8 B/site).
    wasp_counts: Vec<AtomicU32>,
}

impl GeneDepthStore {
    pub fn new(idx: &MmapIndex) -> Self {
        Self::new_with_wasp(idx, 0)
    }

    pub fn new_with_wasp(idx: &MmapIndex, num_wasp_snps: usize) -> Self {
        let genes = idx.genes();
        let n = genes.len();
        let mut gene_blocks = Vec::with_capacity(n);
        let mut gene_seq_lens = Vec::with_capacity(n);
        for g in genes {
            gene_blocks.push(OnceLock::new());
            gene_seq_lens.push(g.seq_len);
        }
        let wasp_counts = (0..num_wasp_snps.saturating_mul(2))
            .map(|_| AtomicU32::new(0))
            .collect();
        Self {
            gene_blocks,
            gene_seq_lens,
            wasp_counts,
        }
    }

    #[inline]
    pub(crate) fn record_wasp(&self, wasp_idx: u32, is_alt: bool) {
        let slot = (wasp_idx as usize) * 2 + (is_alt as usize);
        if let Some(a) = self.wasp_counts.get(slot) {
            a.fetch_add(1, Ordering::Relaxed);
        }
    }

    /// Collect all non-trivial WASP-verified `(ref_cnt, alt_cnt)` counts keyed by `(gkey, alt_2b)`.
    pub(crate) fn finalize_wasp_counts(
        &self,
        tracked: &TrackedSiteIndex,
    ) -> FxHashMap<(u64, u8), (u32, u32)> {
        let mut out: FxHashMap<(u64, u8), (u32, u32)> = FxHashMap::default();
        for (i, &(gkey, _ref_c, alt_2b)) in tracked.wasp_meta.iter().enumerate() {
            let slot = i * 2;
            if slot + 1 >= self.wasp_counts.len() {
                break;
            }
            let r = self.wasp_counts[slot].load(Ordering::Relaxed);
            let a = self.wasp_counts[slot + 1].load(Ordering::Relaxed);
            if r >= 1 && a >= 1 {
                out.insert((gkey, alt_2b), (r, a));
            }
        }
        out
    }

    /// Return `gene_id`'s paged block directory, allocating lazily on first access.
    #[inline]
    fn get_or_alloc_gene(&self, gene_id: u32) -> Option<GeneDepthView<'_>> {
        let gid = gene_id as usize;
        let seq_len = self.gene_seq_lens[gid] as usize;
        if seq_len == 0 {
            return None;
        }
        let n_blocks = seq_len.div_ceil(DEPTH_BLOCK_LEN);
        let blocks = self.gene_blocks[gid].get_or_init(|| {
            (0..n_blocks)
                .map(|_| OnceLock::new())
                .collect::<Vec<_>>()
                .into_boxed_slice()
        });
        Some(GeneDepthView { blocks, seq_len })
    }

    /// Add `+1` coverage across half-open CSG interval `[start, end)` for `gene_id`.
    #[inline]
    pub fn add_csg_interval(&self, gene_id: u32, start: usize, end: usize) {
        if let Some(view) = self.get_or_alloc_gene(gene_id) {
            view.add_interval(start, end);
        }
    }

    /// Reconstruct exact per-base total coverage for every allocated block in-place via prefix sums.
    pub fn finalize_depths(self) -> ReconstructedDepths {
        let gene_seq_lens = self.gene_seq_lens;
        let per_gene: Vec<Option<Box<[DepthBlockSlot]>>> = self
            .gene_blocks
            .into_par_iter()
            .map(|cell| {
                let mut blocks = cell.into_inner()?;
                for bcell in blocks.iter_mut() {
                    let Some(block) = bcell.get_mut() else {
                        continue;
                    };
                    let block_len = block.narrow.len();
                    if let Some(wide) = block.wide.get_mut() {
                        let mut running: i32 = 0;
                        for (w_slot, n_slot) in
                            wide[..block_len].iter_mut().zip(block.narrow.iter_mut())
                        {
                            let w = w_slot.get_mut();
                            let n = *n_slot.get_mut() as i32;
                            running += *w + n;
                            *w = running.max(0);
                        }
                        block.narrow = Box::new([]);
                    } else {
                        let mut running: i32 = 0;
                        for slot in block.narrow.iter_mut() {
                            let val = slot.get_mut();
                            running += *val as i32;
                            *val = running.max(0) as i16;
                        }
                    }
                }
                Some(blocks)
            })
            .collect();
        let allocated_genes = per_gene.iter().filter(|x| x.is_some()).count();
        ReconstructedDepths {
            per_gene,
            gene_seq_lens,
            allocated_genes,
        }
    }
}

/// Finalized exact per-base total depth blocks for all expressed genes.
pub struct ReconstructedDepths {
    /// Per-gene paged depth blocks reused completely in-place from `GeneDepthStore`.
    per_gene: Vec<Option<Box<[DepthBlockSlot]>>>,
    gene_seq_lens: Vec<u32>,
    pub allocated_genes: usize,
}

impl ReconstructedDepths {
    /// Exact canonical genomic total coverage at 1-based `(lidx_chrom_id, pos)`, summing across
    /// all `.lidx` genes whose CSG nodes cover `pos` (exact even on overlapping sense/antisense exons).
    pub fn genomic_depth(&self, idx: &MmapIndex, lidx_chrom_id: u32, pos: u32) -> u32 {
        let chrom = &idx.chroms()[lidx_chrom_id as usize];
        let g_start = chrom.first_gene as usize;
        let g_end = g_start + chrom.num_genes as usize;
        let genes = idx.genes();
        let pmax = idx.gene_prefix_max_end();

        let mut lo = g_start;
        let mut hi = g_end;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if pmax[mid] < pos {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }

        let mut total = 0u32;
        for (gid, g) in genes.iter().enumerate().take(g_end).skip(lo) {
            if g.genomic_start > pos {
                break;
            }
            if g.genomic_end < pos {
                continue;
            }
            let Some(ref blocks) = self.per_gene[gid] else {
                continue;
            };
            let seq_len = self.gene_seq_lens[gid] as usize;
            let is_pos = g.is_pos_strand();
            for nd in idx.gene_nodes(gid as u32) {
                if nd.len == 0 {
                    continue;
                }
                let nd_end = nd.genomic_coord + nd.len - 1;
                if pos >= nd.genomic_coord && pos <= nd_end {
                    let off = if is_pos {
                        pos - nd.genomic_coord
                    } else {
                        nd_end - pos
                    };
                    let csg_off = (nd.gene_seq_offset + off) as usize;
                    if csg_off < seq_len {
                        let bi = csg_off >> DEPTH_BLOCK_SHIFT;
                        let boff = csg_off & DEPTH_BLOCK_MASK;
                        if let Some(block) = blocks.get(bi).and_then(OnceLock::get) {
                            let dp = if let Some(wide) = block.wide.get() {
                                wide[boff].load(Ordering::Relaxed) as u32
                            } else {
                                block.narrow[boff].load(Ordering::Relaxed) as u32
                            };
                            total = total.saturating_add(dp);
                        }
                    }
                    break;
                }
            }
        }
        total
    }
    /// Build a compact 1-bit-per-base mask (`~10 MB` per sample vs `~1.5 GB` for full `u32` depths)
    /// marking every CSG base with `depth >= min_dp`, enabling bounded-memory cohort HomRef backfilling.
    pub fn to_covered_bitset(&self, min_dp: u32) -> CompactCoverageMask {
        let per_gene = self
            .per_gene
            .iter()
            .zip(self.gene_seq_lens.iter().copied())
            .map(|(opt, seq_len)| {
                let blocks = opt.as_ref()?;
                let seq_len = seq_len as usize;
                if seq_len == 0 {
                    return None;
                }
                if min_dp == 0 {
                    let n_words = seq_len.div_ceil(64);
                    let mut words = vec![!0u64; n_words].into_boxed_slice();
                    let rem = seq_len & 63;
                    if rem != 0 {
                        words[n_words - 1] = (1u64 << rem) - 1;
                    }
                    return Some(words);
                }
                let any_cov = blocks.iter().enumerate().any(|(bi, bcell)| {
                    let Some(block) = bcell.get() else {
                        return false;
                    };
                    let base = bi << DEPTH_BLOCK_SHIFT;
                    let blk_len = (seq_len - base).min(DEPTH_BLOCK_LEN);
                    if let Some(wide) = block.wide.get() {
                        wide[..blk_len]
                            .iter()
                            .any(|d| (d.load(Ordering::Relaxed) as u32) >= min_dp)
                    } else {
                        min_dp <= i16::MAX as u32
                            && block.narrow[..blk_len]
                                .iter()
                                .any(|d| (d.load(Ordering::Relaxed) as u32) >= min_dp)
                    }
                });
                if !any_cov {
                    return None;
                }
                let n_words = seq_len.div_ceil(64);
                let mut words = vec![0u64; n_words].into_boxed_slice();
                for (bi, bcell) in blocks.iter().enumerate() {
                    let Some(block) = bcell.get() else {
                        continue;
                    };
                    let base = bi << DEPTH_BLOCK_SHIFT;
                    let blk_len = (seq_len - base).min(DEPTH_BLOCK_LEN);
                    if let Some(wide) = block.wide.get() {
                        for (j, d) in wide[..blk_len].iter().enumerate() {
                            if (d.load(Ordering::Relaxed) as u32) >= min_dp {
                                let i = base + j;
                                words[i >> 6] |= 1u64 << (i & 63);
                            }
                        }
                    } else if min_dp <= i16::MAX as u32 {
                        for (j, d) in block.narrow[..blk_len].iter().enumerate() {
                            if (d.load(Ordering::Relaxed) as u32) >= min_dp {
                                let i = base + j;
                                words[i >> 6] |= 1u64 << (i & 63);
                            }
                        }
                    }
                }
                Some(words)
            })
            .collect();
        CompactCoverageMask { per_gene }
    }
}

/// Compact 1-bit-per-base coverage mask (`~8-12 MB` per human sample) for bounded-memory cohort QC.
pub struct CompactCoverageMask {
    per_gene: Vec<Option<Box<[u64]>>>,
}

impl CompactCoverageMask {
    /// Returns `true` iff any `.lidx` gene covering `(lidx_chrom_id, pos)` had `depth >= min_dp`.
    pub fn is_covered(&self, idx: &MmapIndex, lidx_chrom_id: u32, pos: u32) -> bool {
        let chrom = &idx.chroms()[lidx_chrom_id as usize];
        let g_start = chrom.first_gene as usize;
        let g_end = g_start + chrom.num_genes as usize;
        let genes = idx.genes();
        let pmax = idx.gene_prefix_max_end();

        let mut lo = g_start;
        let mut hi = g_end;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if pmax[mid] < pos {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }

        for (gid, g) in genes.iter().enumerate().take(g_end).skip(lo) {
            if g.genomic_start > pos {
                break;
            }
            if g.genomic_end < pos {
                continue;
            }
            let Some(ref words) = self.per_gene[gid] else {
                continue;
            };
            let is_pos = g.is_pos_strand();
            for nd in idx.gene_nodes(gid as u32) {
                if nd.len == 0 {
                    continue;
                }
                let nd_end = nd.genomic_coord + nd.len - 1;
                if pos >= nd.genomic_coord && pos <= nd_end {
                    let off = if is_pos {
                        pos - nd.genomic_coord
                    } else {
                        nd_end - pos
                    };
                    let csg_off = (nd.gene_seq_offset + off) as usize;
                    let w = csg_off >> 6;
                    if w < words.len() && ((words[w] >> (csg_off & 63)) & 1) != 0 {
                        return true;
                    }
                    break;
                }
            }
        }
        false
    }

    /// Clear mask bits at any genomic site carrying non-trivial alt support (`best_alt / dp > max_alt_vaf`),
    /// preventing `backfill_homref_from_mask` from misclassifying uncalled HomAlt or ASE-skewed Het
    /// sites as `HomRef`.
    pub fn clear_alt_sites<A: AlleleObsStore>(
        &mut self,
        idx: &MmapIndex,
        allele_obs: &A,
        depths: &ReconstructedDepths,
        min_dp: u32,
        max_alt_vaf: f32,
    ) {
        let chroms = idx.chroms();
        let genes = idx.genes();
        let pmax = idx.gene_prefix_max_end();
        allele_obs.for_each_summary(1, |key, obs| {
            let (cid, pos) = unpack_genomic_key(key);
            let dp = depths.genomic_depth(idx, cid, pos);
            if dp < min_dp || dp == 0 {
                return;
            }
            if (obs.best_cnt as f32) / (dp as f32) <= max_alt_vaf {
                return;
            }
            let chrom = &chroms[cid as usize];
            let g_start = chrom.first_gene as usize;
            let g_end = g_start + chrom.num_genes as usize;
            let mut lo = g_start;
            let mut hi = g_end;
            while lo < hi {
                let mid = lo + (hi - lo) / 2;
                if pmax[mid] < pos {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            for (gid, g) in genes.iter().enumerate().take(g_end).skip(lo) {
                if g.genomic_start > pos {
                    break;
                }
                if g.genomic_end < pos {
                    continue;
                }
                let Some(ref mut words) = self.per_gene[gid] else {
                    continue;
                };
                let is_pos = g.is_pos_strand();
                for nd in idx.gene_nodes(gid as u32) {
                    if nd.len == 0 {
                        continue;
                    }
                    let nd_end = nd.genomic_coord + nd.len - 1;
                    if pos >= nd.genomic_coord && pos <= nd_end {
                        let off = if is_pos {
                            pos - nd.genomic_coord
                        } else {
                            nd_end - pos
                        };
                        let csg_off = (nd.gene_seq_offset + off) as usize;
                        let w = csg_off >> 6;
                        if w < words.len() {
                            words[w] &= !(1u64 << (csg_off & 63));
                        }
                        break;
                    }
                }
            }
        });
    }
}

/// Summary counters and outputs produced by a single-pass Loris run.
pub struct ProfileResult<A = FxHashMap<u64, AlleleObs>> {
    pub total_reads: u64,
    pub mapped_reads: u64,
    pub variant_pass_reads: u64,
    pub paralog_filtered_reads: u64,
    pub decoy_filtered_reads: u64,
    pub xspecies_filtered_reads: u64,
    pub overlapping_gene_tie_reads: u64,
    pub resolved_strand_mode: StrandMode,
    pub mean_read_len: f64,
    pub mean_frag_len: Option<f64>,
    pub elapsed_secs: f64,
    /// Exact DNA-level canonical genomic non-REF SNV observations keyed by `((chrom_id as u64) << 32) | pos`.
    pub allele_obs: A,
    /// Exact DNA-level canonical left-normalized indel observations (realigned via `±40 bp` Gotoh).
    pub indel_obs: FxHashMap<IndelKey, IndelObs>,
    /// Per-junction distance-binned fragment reach histograms (`~15 MB` on human GRCh38).
    pub jnc_reach: FxHashMap<SpliceJncKey, JncReachHist>,
    /// Single-pass cis-phased ALT allele × splice-junction fragment observations.
    pub cis_alt_jnc: CompactCisAltMap,
    /// Single-pass WASP-verified matched REF allele × splice-junction fragment observations.
    pub cis_ref_jnc: CompactCisAltMap,
    /// Single-pass CSG-WASP flip-verified `(ref_cnt, alt_cnt)` counts for common-BAF / FP SNPs
    /// keyed by `(genomic_key, canonical_alt_2b)`.
    pub wasp_counts: FxHashMap<(u64, u8), (u32, u32)>,
    /// Soft-clip consensus clusters (`>= 15 bp` clips) for long ITD (`24–180 bp`) & `±20 bp` splice-flank rescue.
    pub clip_clusters: FxHashMap<ClipBreakKey, ClipCluster>,
    /// Exact overlap-deduplicated REF/ALT counts for every `.lann` fingerprint SNP (`len == num_fp_snps`).
    pub fp_counts: Vec<TrackedSiteCounts>,
    /// Deterministic unmapped-read microbial, viral, and cross-species contamination hits.
    pub microbial: MicrobialAccum,
    /// Deterministic unmapped-read discordant spanning & split-junction gene fusion evidence.
    pub fusions: FusionAccum,
    /// Reconstructed exact per-base total depths across all expressed genes.
    pub depths: ReconstructedDepths,
    /// Converged single-pass transcript & gene VBEM counts and TPMs.
    pub vbem: VbemResult,
}

impl<A: AlleleObsStore> ProfileResult<A> {
    /// Build a compact 1-bit-per-base HomRef-eligible coverage mask (`depth >= min_dp` AND
    /// alt VAF `<= 0.10`), safe for bounded-memory cohort HomRef backfilling.
    pub fn to_homref_eligible_mask(&self, idx: &MmapIndex, min_dp: u32) -> CompactCoverageMask {
        let mut mask = self.depths.to_covered_bitset(min_dp);
        mask.clear_alt_sites(idx, &self.allele_obs, &self.depths, min_dp, 0.10);
        mask
    }
}

#[inline]
pub const fn pack_genomic_key(lidx_chrom_id: u32, pos: u32) -> u64 {
    ((lidx_chrom_id as u64) << 32) | (pos as u64)
}

#[inline]
pub const fn unpack_genomic_key(key: u64) -> (u32, u32) {
    ((key >> 32) as u32, key as u32)
}

/// Number of independent lock-striped shards in `ShardedGlobalAccum` (power of two).
const NUM_ACCUM_SHARDS: usize = 64;

/// Per-worker local accumulator flush thresholds chosen below each map's power-of-2
/// hashbrown growth trigger (`7/8 * buckets`) so multi-threaded workers stay bounded (~3-4 MB each).
const CLIP_FLUSH_THRESHOLD: usize = 1_024;
const JNC_FLUSH_THRESHOLD: usize = 4_096;
const EC_FLUSH_THRESHOLD: usize = 8_192;
const ALLELE_SLOTS_FLUSH_THRESHOLD: usize = 8_192;
const ALLELE_MULTI_FLUSH_THRESHOLD: usize = 2_048;
const CIS_FLUSH_THRESHOLD: usize = 4_096;
const CIS_MULTI_FLUSH_THRESHOLD: usize = 1_024;
const INDEL_FLUSH_THRESHOLD: usize = 2_048;
const FUSION_FLUSH_THRESHOLD: usize = 2_048;
const MICROBIAL_FLUSH_THRESHOLD: usize = 4_096;
const MICROBIAL_CHECK_CHUNK_MASK: usize = 7;

/// Independent SplitMix64 mixer mapping any 64-bit value uniformly to `0..NUM_ACCUM_SHARDS`,
/// uncorrelated with both hashbrown's low bucket-index bits and top-7 H2 control-byte bits.
#[inline]
const fn shard_from_u64(mut x: u64) -> usize {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    ((x ^ (x >> 31)) as usize) & (NUM_ACCUM_SHARDS - 1)
}

#[inline]
fn shard_from_fxhash<K: Hash>(key: &K) -> usize {
    let mut h = FxHasher::default();
    key.hash(&mut h);
    shard_from_u64(h.finish())
}

#[inline]
const fn shard_for_jnc(k: &SpliceJncKey) -> usize {
    shard_from_u64(
        ((k.gene_id as u64) << 32) | ((k.src_node as u64) << 16) | (k.dst_node as u64),
    )
}

#[inline]
const fn shard_for_clip(k: &ClipBreakKey) -> usize {
    shard_from_u64(
        ((k.gene_id as u64) << 33) | ((k.csg_pos as u64) << 1) | (k.is_right_clip as u64),
    )
}

#[inline]
const fn shard_for_cis(k: &CisAltKey) -> usize {
    let j = ((k.jnc.gene_id as u64) << 32)
        | ((k.jnc.src_node as u64) << 16)
        | (k.jnc.dst_node as u64);
    shard_from_u64(k.var_key() ^ j.rotate_left(17) ^ ((k.alt_2b() as u64) << 61))
}

#[inline]
const fn shard_for_fusion_span(k: &(u32, u32)) -> usize {
    shard_from_u64(((k.0 as u64) << 32) | (k.1 as u64))
}

/// Per-worker bounded local accumulator flushed periodically into `ShardedGlobalAccum` (when
/// `n_threads > 1`) or accumulated directly (when `n_threads == 1`).
pub(crate) struct ChunkAccum {
    total_reads: u64,
    mapped_reads: u64,
    variant_pass_reads: u64,
    paralog_filtered_reads: u64,
    decoy_filtered_reads: u64,
    xspecies_filtered_reads: u64,
    overlapping_gene_tie_reads: u64,
    read_len_sum: u64,
    fld: FragLenAccum,
    ec_counts: FxHashMap<SmallVec<[u32; 4]>, f64>,
    allele_obs: CompactAlleleObsMap,
    indel_obs: FxHashMap<IndelKey, IndelObs>,
    jnc_reach: CompactJncReachMap,
    cis_alt_jnc: CompactCisAltMap,
    cis_ref_jnc: CompactCisAltMap,
    clip_clusters: FxHashMap<ClipBreakKey, ClipCluster>,
    fp_counts: Vec<TrackedSiteCounts>,
    microbial: MicrobialAccum,
    fusions: FusionAccum,
}

impl ChunkAccum {
    pub(crate) fn new(num_fp_snps: usize, num_microbial_taxa: usize) -> Self {
        Self {
            total_reads: 0,
            mapped_reads: 0,
            variant_pass_reads: 0,
            paralog_filtered_reads: 0,
            decoy_filtered_reads: 0,
            xspecies_filtered_reads: 0,
            overlapping_gene_tie_reads: 0,
            read_len_sum: 0,
            fld: FragLenAccum::default(),
            ec_counts: FxHashMap::default(),
            allele_obs: CompactAlleleObsMap::default(),
            indel_obs: FxHashMap::default(),
            jnc_reach: CompactJncReachMap::default(),
            cis_alt_jnc: CompactCisAltMap::default(),
            cis_ref_jnc: CompactCisAltMap::default(),
            clip_clusters: FxHashMap::default(),
            fp_counts: vec![TrackedSiteCounts::default(); num_fp_snps],
            microbial: MicrobialAccum::new(num_microbial_taxa),
            fusions: FusionAccum::default(),
        }
    }
}

/// One key-partitioned shard inside `ShardedGlobalAccum`.
#[derive(Default)]
struct AccumShard {
    ec_counts: FxHashMap<SmallVec<[u32; 4]>, f64>,
    allele_obs: CompactAlleleObsMap,
    indel_obs: FxHashMap<IndelKey, IndelObs>,
    jnc_reach: CompactJncReachMap,
    cis_alt_jnc: CompactCisAltMap,
    cis_ref_jnc: CompactCisAltMap,
    clip_clusters: FxHashMap<ClipBreakKey, ClipCluster>,
    fusion_spanning: FxHashMap<(u32, u32), FusionSpanObs>,
    fusion_splits: FxHashMap<FusionSplitKey, FusionSplitObs>,
}

/// Small fixed-size / scalar global accumulators merged on worker exit (and periodic microbial flush).
struct GlobalScalars {
    total_reads: u64,
    mapped_reads: u64,
    variant_pass_reads: u64,
    paralog_filtered_reads: u64,
    decoy_filtered_reads: u64,
    xspecies_filtered_reads: u64,
    overlapping_gene_tie_reads: u64,
    read_len_sum: u64,
    fld: FragLenAccum,
    fp_counts: Vec<TrackedSiteCounts>,
    microbial: MicrobialAccum,
}

impl GlobalScalars {
    fn new(num_fp_snps: usize, num_microbial_taxa: usize) -> Self {
        Self {
            total_reads: 0,
            mapped_reads: 0,
            variant_pass_reads: 0,
            paralog_filtered_reads: 0,
            decoy_filtered_reads: 0,
            xspecies_filtered_reads: 0,
            overlapping_gene_tie_reads: 0,
            read_len_sum: 0,
            fld: FragLenAccum::default(),
            fp_counts: vec![TrackedSiteCounts::default(); num_fp_snps],
            microbial: MicrobialAccum::new(num_microbial_taxa),
        }
    }
}

/// Shared 64-shard global accumulator eliminating `N`-worker HashMap replication and merge spikes.
pub(crate) struct ShardedGlobalAccum {
    shards: [Mutex<AccumShard>; NUM_ACCUM_SHARDS],
    scalars: Mutex<GlobalScalars>,
    num_microbial_taxa: usize,
}

fn flush_fxmap_to_shards<K, V>(
    local: &mut FxHashMap<K, V>,
    max_retained_cap: usize,
    worker_id: usize,
    shards: &[Mutex<AccumShard>; NUM_ACCUM_SHARDS],
    mut key_shard: impl FnMut(&K) -> usize,
    mut shard_map: impl FnMut(&mut AccumShard) -> &mut FxHashMap<K, V>,
    mut merge_val: impl FnMut(&mut V, V),
) where
    K: Eq + Hash,
{
    if local.is_empty() {
        return;
    }
    let est_per_shard = if local.len() >= NUM_ACCUM_SHARDS * 2 {
        (local.len() / NUM_ACCUM_SHARDS) + (local.len() / (NUM_ACCUM_SHARDS * 4)).max(2)
    } else {
        0
    };
    let mut buckets: [Vec<(K, V)>; NUM_ACCUM_SHARDS] =
        std::array::from_fn(|_| Vec::with_capacity(est_per_shard));
    for (k, v) in local.drain() {
        let sh = key_shard(&k);
        buckets[sh].push((k, v));
    }
    if max_retained_cap == 0 || local.capacity() > max_retained_cap {
        *local = FxHashMap::default();
    }
    let start_shard = (worker_id.wrapping_mul(8)) & (NUM_ACCUM_SHARDS - 1);
    for step in 0..NUM_ACCUM_SHARDS {
        let sh = (start_shard + step) & (NUM_ACCUM_SHARDS - 1);
        let bucket = std::mem::take(&mut buckets[sh]);
        if bucket.is_empty() {
            continue;
        }
        let mut guard = shards[sh].lock().unwrap();
        let dst = shard_map(&mut guard);
        for (k, v) in bucket {
            use std::collections::hash_map::Entry;
            match dst.entry(k) {
                Entry::Occupied(mut o) => merge_val(o.get_mut(), v),
                Entry::Vacant(vac) => {
                    vac.insert(v);
                }
            }
        }
    }
}

fn flush_allele_obs_to_shards(
    local: &mut CompactAlleleObsMap,
    keep_cap: bool,
    worker_id: usize,
    shards: &[Mutex<AccumShard>; NUM_ACCUM_SHARDS],
) {
    if local.is_empty() {
        return;
    }
    let est_single = if local.slots.len() >= NUM_ACCUM_SHARDS * 2 {
        (local.slots.len() / NUM_ACCUM_SHARDS) + (local.slots.len() / (NUM_ACCUM_SHARDS * 4)).max(2)
    } else {
        0
    };
    let est_multi = if local.multi.len() >= NUM_ACCUM_SHARDS * 2 {
        (local.multi.len() / NUM_ACCUM_SHARDS) + 2
    } else {
        0
    };
    let mut single_buckets: [Vec<(u64, u64)>; NUM_ACCUM_SHARDS] =
        std::array::from_fn(|_| Vec::with_capacity(est_single));
    let mut multi_buckets: [Vec<(u64, CompactMultiAllele)>; NUM_ACCUM_SHARDS] =
        std::array::from_fn(|_| Vec::with_capacity(est_multi));

    let mut multi = std::mem::take(&mut local.multi);
    for (k, v) in local.slots.drain() {
        let sh = shard_from_u64(k);
        if (v & MULTI_ALLELE_TAG) == 0 {
            single_buckets[sh].push((k, v));
        } else {
            let idx = (v & !MULTI_ALLELE_TAG) as usize;
            let m = std::mem::take(&mut multi[idx]);
            multi_buckets[sh].push((k, m));
        }
    }
    multi.clear();
    if keep_cap && multi.capacity() <= ALLELE_MULTI_FLUSH_THRESHOLD * 2 {
        local.multi = multi;
    } else {
        drop(multi);
    }
    if !keep_cap || local.slots.capacity() > ALLELE_SLOTS_FLUSH_THRESHOLD * 2 {
        local.slots = FxHashMap::default();
    }

    let start_shard = (worker_id.wrapping_mul(8)) & (NUM_ACCUM_SHARDS - 1);
    for step in 0..NUM_ACCUM_SHARDS {
        let sh = (start_shard + step) & (NUM_ACCUM_SHARDS - 1);
        let singles = std::mem::take(&mut single_buckets[sh]);
        let multis = std::mem::take(&mut multi_buckets[sh]);
        if singles.is_empty() && multis.is_empty() {
            continue;
        }
        let mut guard = shards[sh].lock().unwrap();
        for (k, v) in singles {
            guard.allele_obs.merge_singleton(k, v);
        }
        for (k, m) in multis {
            guard.allele_obs.merge_multi(k, m);
        }
    }
}

fn flush_cis_map_to_shards(
    local: &mut CompactCisAltMap,
    keep_cap: bool,
    worker_id: usize,
    shards: &[Mutex<AccumShard>; NUM_ACCUM_SHARDS],
    get_dst: fn(&mut AccumShard) -> &mut CompactCisAltMap,
) {
    if local.is_empty() {
        return;
    }
    let est_single = if local.slots.len() >= NUM_ACCUM_SHARDS * 2 {
        (local.slots.len() / NUM_ACCUM_SHARDS) + (local.slots.len() / (NUM_ACCUM_SHARDS * 4)).max(2)
    } else {
        0
    };
    let est_multi = if local.multi.len() >= NUM_ACCUM_SHARDS * 2 {
        (local.multi.len() / NUM_ACCUM_SHARDS) + 2
    } else {
        0
    };
    let mut single_buckets: [Vec<(CisAltKey, u64)>; NUM_ACCUM_SHARDS] =
        std::array::from_fn(|_| Vec::with_capacity(est_single));
    let mut multi_buckets: [Vec<(CisAltKey, CisAltObs)>; NUM_ACCUM_SHARDS] =
        std::array::from_fn(|_| Vec::with_capacity(est_multi));

    let mut multi = std::mem::take(&mut local.multi);
    for (k, v) in local.slots.drain() {
        let sh = shard_for_cis(&k);
        if !CompactCisAltMap::is_multi_val(v) {
            single_buckets[sh].push((k, v));
        } else {
            let idx = CompactCisAltMap::multi_index(v);
            let m = std::mem::take(&mut multi[idx]);
            multi_buckets[sh].push((k, m));
        }
    }
    multi.clear();
    if keep_cap && multi.capacity() <= CIS_MULTI_FLUSH_THRESHOLD * 2 {
        local.multi = multi;
    } else {
        drop(multi);
    }
    if !keep_cap || local.slots.capacity() > CIS_FLUSH_THRESHOLD * 2 {
        local.slots = FxHashMap::default();
    }

    let start_shard = (worker_id.wrapping_mul(8)) & (NUM_ACCUM_SHARDS - 1);
    for step in 0..NUM_ACCUM_SHARDS {
        let sh = (start_shard + step) & (NUM_ACCUM_SHARDS - 1);
        let singles = std::mem::take(&mut single_buckets[sh]);
        let multis = std::mem::take(&mut multi_buckets[sh]);
        if singles.is_empty() && multis.is_empty() {
            continue;
        }
        let mut guard = shards[sh].lock().unwrap();
        let dst = get_dst(&mut guard);
        for (k, v) in singles {
            dst.merge_one_start(k, v);
        }
        for (k, m) in multis {
            dst.merge_multi(k, m);
        }
    }
}

fn flush_jnc_reach_to_shards(
    local: &mut CompactJncReachMap,
    keep_cap: bool,
    worker_id: usize,
    shards: &[Mutex<AccumShard>; NUM_ACCUM_SHARDS],
) {
    if local.is_empty() {
        return;
    }
    let est = if local.len() >= NUM_ACCUM_SHARDS * 2 {
        (local.len() / NUM_ACCUM_SHARDS) + (local.len() / (NUM_ACCUM_SHARDS * 4)).max(2)
    } else {
        0
    };
    let mut narrow_buckets: [Vec<(SpliceJncKey, NarrowJncReach)>; NUM_ACCUM_SHARDS] =
        std::array::from_fn(|_| Vec::with_capacity(est));
    let mut wide_buckets: [Vec<(SpliceJncKey, JncReachHist)>; NUM_ACCUM_SHARDS] =
        std::array::from_fn(|_| Vec::new());

    let mut narrow = std::mem::take(&mut local.narrow);
    let mut wide = std::mem::take(&mut local.wide);
    for (k, tag) in local.slots.drain() {
        let sh = shard_for_jnc(&k);
        if CompactJncReachMap::is_wide_tag(tag) {
            wide_buckets[sh].push((k, wide[CompactJncReachMap::tag_index(tag)]));
        } else {
            narrow_buckets[sh].push((k, narrow[CompactJncReachMap::tag_index(tag)]));
        }
    }
    narrow.clear();
    wide.clear();
    if keep_cap && narrow.capacity() <= JNC_FLUSH_THRESHOLD * 2 {
        local.narrow = narrow;
    }
    if keep_cap && wide.capacity() <= 128 {
        local.wide = wide;
    }
    if !keep_cap || local.slots.capacity() > JNC_FLUSH_THRESHOLD * 2 {
        local.slots = FxHashMap::default();
    }

    let start_shard = (worker_id.wrapping_mul(8)) & (NUM_ACCUM_SHARDS - 1);
    for step in 0..NUM_ACCUM_SHARDS {
        let sh = (start_shard + step) & (NUM_ACCUM_SHARDS - 1);
        let nb = std::mem::take(&mut narrow_buckets[sh]);
        let wb = std::mem::take(&mut wide_buckets[sh]);
        if nb.is_empty() && wb.is_empty() {
            continue;
        }
        let mut guard = shards[sh].lock().unwrap();
        for (k, n) in nb {
            guard.jnc_reach.merge_narrow(k, n);
        }
        for (k, w) in wb {
            guard.jnc_reach.merge_wide(k, w);
        }
    }
}

impl ShardedGlobalAccum {
    pub(crate) fn new(num_fp_snps: usize, num_microbial_taxa: usize) -> Self {
        Self {
            shards: std::array::from_fn(|_| Mutex::new(AccumShard::default())),
            scalars: Mutex::new(GlobalScalars::new(num_fp_snps, num_microbial_taxa)),
            num_microbial_taxa,
        }
    }

    pub(crate) fn maybe_flush_worker(&self, ws: &mut WorkerState, worker_id: usize) {
        ws.chunks_processed += 1;
        let acc = &mut ws.acc;
        if acc.clip_clusters.len() >= CLIP_FLUSH_THRESHOLD {
            flush_fxmap_to_shards(
                &mut acc.clip_clusters,
                CLIP_FLUSH_THRESHOLD * 2,
                worker_id,
                &self.shards,
                shard_for_clip,
                |s| &mut s.clip_clusters,
                |e, v| e.merge_owned(v),
            );
        }
        if acc.jnc_reach.len() >= JNC_FLUSH_THRESHOLD {
            flush_jnc_reach_to_shards(&mut acc.jnc_reach, true, worker_id, &self.shards);
        }
        if acc.ec_counts.len() >= EC_FLUSH_THRESHOLD {
            flush_fxmap_to_shards(
                &mut acc.ec_counts,
                EC_FLUSH_THRESHOLD * 2,
                worker_id,
                &self.shards,
                shard_from_fxhash,
                |s| &mut s.ec_counts,
                |e, v| *e += v,
            );
        }
        if acc.allele_obs.slots.len() >= ALLELE_SLOTS_FLUSH_THRESHOLD
            || acc.allele_obs.multi.len() >= ALLELE_MULTI_FLUSH_THRESHOLD
        {
            flush_allele_obs_to_shards(&mut acc.allele_obs, true, worker_id, &self.shards);
        }
        if acc.cis_alt_jnc.len() >= CIS_FLUSH_THRESHOLD {
            flush_cis_map_to_shards(
                &mut acc.cis_alt_jnc,
                true,
                worker_id,
                &self.shards,
                |s| &mut s.cis_alt_jnc,
            );
        }
        if acc.cis_ref_jnc.len() >= CIS_FLUSH_THRESHOLD {
            flush_cis_map_to_shards(
                &mut acc.cis_ref_jnc,
                true,
                worker_id,
                &self.shards,
                |s| &mut s.cis_ref_jnc,
            );
        }
        if acc.indel_obs.len() >= INDEL_FLUSH_THRESHOLD {
            flush_fxmap_to_shards(
                &mut acc.indel_obs,
                INDEL_FLUSH_THRESHOLD * 2,
                worker_id,
                &self.shards,
                shard_from_fxhash,
                |s| &mut s.indel_obs,
                |e, v| e.merge_owned(v),
            );
        }
        if acc.fusions.spanning.len() >= FUSION_FLUSH_THRESHOLD {
            flush_fxmap_to_shards(
                &mut acc.fusions.spanning,
                FUSION_FLUSH_THRESHOLD * 2,
                worker_id,
                &self.shards,
                shard_for_fusion_span,
                |s| &mut s.fusion_spanning,
                |e, v| e.merge_owned(v),
            );
        }
        if acc.fusions.splits.len() >= FUSION_FLUSH_THRESHOLD {
            flush_fxmap_to_shards(
                &mut acc.fusions.splits,
                FUSION_FLUSH_THRESHOLD * 2,
                worker_id,
                &self.shards,
                shard_from_fxhash,
                |s| &mut s.fusion_splits,
                |e, v| e.merge_owned(v),
            );
        }
        if self.num_microbial_taxa > 0 && (ws.chunks_processed & MICROBIAL_CHECK_CHUNK_MASK) == 0 {
            let kmer_cnt: usize = acc
                .microbial
                .taxon_unique_kmers
                .iter()
                .map(FxHashSet::len)
                .sum::<usize>()
                + acc
                    .microbial
                    .shared_unique_kmers
                    .iter()
                    .map(FxHashSet::len)
                    .sum::<usize>();
            if kmer_cnt >= MICROBIAL_FLUSH_THRESHOLD {
                let m = std::mem::replace(
                    &mut acc.microbial,
                    MicrobialAccum::new(self.num_microbial_taxa),
                );
                let mut sg = self.scalars.lock().unwrap();
                sg.microbial.merge_from(m);
            }
        }
    }

    fn flush_all_worker(&self, mut acc: ChunkAccum, worker_id: usize) {
        flush_fxmap_to_shards(
            &mut acc.clip_clusters,
            0,
            worker_id,
            &self.shards,
            shard_for_clip,
            |s| &mut s.clip_clusters,
            |e, v| e.merge_owned(v),
        );
        flush_jnc_reach_to_shards(&mut acc.jnc_reach, false, worker_id, &self.shards);
        flush_fxmap_to_shards(
            &mut acc.ec_counts,
            0,
            worker_id,
            &self.shards,
            shard_from_fxhash,
            |s| &mut s.ec_counts,
            |e, v| *e += v,
        );
        flush_allele_obs_to_shards(&mut acc.allele_obs, false, worker_id, &self.shards);
        flush_cis_map_to_shards(
            &mut acc.cis_alt_jnc,
            false,
            worker_id,
            &self.shards,
            |s| &mut s.cis_alt_jnc,
        );
        flush_cis_map_to_shards(
            &mut acc.cis_ref_jnc,
            false,
            worker_id,
            &self.shards,
            |s| &mut s.cis_ref_jnc,
        );
        flush_fxmap_to_shards(
            &mut acc.indel_obs,
            0,
            worker_id,
            &self.shards,
            shard_from_fxhash,
            |s| &mut s.indel_obs,
            |e, v| e.merge_owned(v),
        );
        flush_fxmap_to_shards(
            &mut acc.fusions.spanning,
            0,
            worker_id,
            &self.shards,
            shard_for_fusion_span,
            |s| &mut s.fusion_spanning,
            |e, v| e.merge_owned(v),
        );
        flush_fxmap_to_shards(
            &mut acc.fusions.splits,
            0,
            worker_id,
            &self.shards,
            shard_from_fxhash,
            |s| &mut s.fusion_splits,
            |e, v| e.merge_owned(v),
        );

        let mut sg = self.scalars.lock().unwrap();
        sg.total_reads += acc.total_reads;
        sg.mapped_reads += acc.mapped_reads;
        sg.variant_pass_reads += acc.variant_pass_reads;
        sg.paralog_filtered_reads += acc.paralog_filtered_reads;
        sg.decoy_filtered_reads += acc.decoy_filtered_reads;
        sg.xspecies_filtered_reads += acc.xspecies_filtered_reads;
        sg.overlapping_gene_tie_reads += acc.overlapping_gene_tie_reads;
        sg.read_len_sum += acc.read_len_sum;
        sg.fld.merge_from(&acc.fld);
        for (dst, src) in sg.fp_counts.iter_mut().zip(acc.fp_counts.iter()) {
            dst.merge_from(src);
        }
        sg.microbial.merge_from(acc.microbial);
    }
}

/// Drain per-chunk soft-clip clusters into the persistent worker accumulator, preserving the exact
/// per-chunk `MAX_CLIPS_PER_BREAKPOINT` voting cap before associative `ClipCluster::merge_from`.
#[inline]
fn flush_chunk_clips(
    chunk_clips: &mut FxHashMap<ClipBreakKey, ClipCluster>,
    dst: &mut FxHashMap<ClipBreakKey, ClipCluster>,
) {
    use std::collections::hash_map::Entry;
    for (k, v) in chunk_clips.drain() {
        match dst.entry(k) {
            Entry::Occupied(mut o) => o.get_mut().merge_owned(v),
            Entry::Vacant(vac) => {
                vac.insert(v);
            }
        }
    }
    if chunk_clips.capacity() > CLIP_FLUSH_THRESHOLD * 2 {
        *chunk_clips = FxHashMap::default();
    }
}

/// Oriented read base + Phred quality (`Q = qual - 33`) view for a single aligned mate.
///
/// `seq` may be empty (`&[]`) when sequence orientation was deferred for an exact / 0-mismatch
/// mate; in that case `raw_seq` supplies on-demand normalized base lookup for isolated tracked
/// sites via [`Self::base_and_q_lazy`].
struct OrientedRead<'a> {
    seq: &'a [u8],
    raw_seq: &'a [u8],
    qual: &'a [u8],
    is_rev: bool,
}

impl<'a> OrientedRead<'a> {
    #[inline]
    fn len(&self) -> usize {
        self.qual.len()
    }

    #[inline]
    fn qual_at(&self, oriented_pos: usize) -> u8 {
        let q_raw = if self.is_rev {
            self.qual[self.qual.len() - 1 - oriented_pos]
        } else {
            self.qual[oriented_pos]
        };
        q_raw.saturating_sub(33)
    }

    #[inline]
    fn base_and_q(&self, oriented_pos: usize) -> (u8, u8) {
        let q_raw = if self.is_rev {
            self.qual[self.qual.len() - 1 - oriented_pos]
        } else {
            self.qual[oriented_pos]
        };
        (self.seq[oriented_pos], q_raw.saturating_sub(33))
    }

    #[inline]
    fn base_and_q_lazy(&self, oriented_pos: usize) -> (u8, u8) {
        let idx = if self.is_rev {
            self.qual.len() - 1 - oriented_pos
        } else {
            oriented_pos
        };
        let q = self.qual[idx].saturating_sub(33);
        let b = if !self.seq.is_empty() {
            self.seq[oriented_pos]
        } else if self.is_rev {
            ASCII_RC_NORM[self.raw_seq[idx] as usize]
        } else {
            ASCII_NORM[self.raw_seq[idx] as usize]
        };
        (b, q)
    }

    #[inline]
    fn end_dist(&self, oriented_pos: usize) -> u32 {
        let len = self.len();
        oriented_pos.min(len.saturating_sub(1 + oriented_pos)) as u32
    }
}

/// One ungapped CSG-aligned interval belonging to a mate.
#[derive(Copy, Clone, Debug)]
struct MateCsgSpan {
    csg_start: u32,
    csg_end: u32,
    read_start: u32,
    node_id: u16,
    node_offset: u32,
    mismatches: u32,
}

/// Margin (bp) masked on each side of a gap inside a gapped segment's `CigarOp::M` blocks
/// so gap-edge misalignment noise never leaks into SNV/ASE/depth pileup.
const GAPPED_SEG_GAP_MARGIN: usize = 2;

/// Reusable scratch buffers for [`align_gapped_seg_cigar`], persisted inside [`WorkerState`] so
/// gapped segments incur zero per-read heap allocations.
#[derive(Default)]
pub(crate) struct GappedCigarScratch {
    prev_m: Vec<i32>,
    prev_d: Vec<i32>,
    prev_i: Vec<i32>,
    cur_m: Vec<i32>,
    cur_d: Vec<i32>,
    cur_i: Vec<i32>,
    trace: Vec<u8>,
}

/// Global banded affine-gap DP aligning `qry[0..qlen]` to `ref_s[0..rlen]` for a single gapped
/// `AlignSeg` (`seg.indels > 0 || seg.ref_len != seg.read_len`). Runs only on `< 0.5%` of reads.
fn align_gapped_seg_cigar(
    qry: &[u8],
    ref_s: &[u8],
    dp: &mut GappedCigarScratch,
) -> SmallVec<[CigarOp; 8]> {
    let qlen_full = qry.len();
    let rlen_full = ref_s.len();
    if qlen_full == 0 || rlen_full == 0 {
        return SmallVec::new();
    }

    // Trim identical prefix/suffix outside a 4-bp guard band so single-indel segments collapse
    // from full read length (~150 bp) down to ~9 bp for the affine-gap DP.
    let min_len = qlen_full.min(rlen_full);
    let mut pref = 0usize;
    while pref < min_len && qry[pref] == ref_s[pref] {
        pref += 1;
    }
    let rem_min = min_len - pref;
    let mut suff = 0usize;
    while suff < rem_min && qry[qlen_full - 1 - suff] == ref_s[rlen_full - 1 - suff] {
        suff += 1;
    }
    let trim_p = pref.saturating_sub(4);
    let trim_s = suff.saturating_sub(4);
    let qry = &qry[trim_p..qlen_full - trim_s];
    let ref_s = &ref_s[trim_p..rlen_full - trim_s];
    let qlen = qry.len();
    let rlen = ref_s.len();
    if qlen == 0 || rlen == 0 {
        let mut ops: SmallVec<[CigarOp; 8]> = SmallVec::new();
        if trim_p > 0 {
            ops.push(CigarOp::M(trim_p as u32));
        }
        if qlen > 0 {
            ops.push(CigarOp::I(qlen as u32));
        } else if rlen > 0 {
            ops.push(CigarOp::D(rlen as u32));
        }
        if trim_s > 0 {
            if let Some(CigarOp::M(m)) = ops.last_mut() {
                *m += trim_s as u32;
            } else {
                ops.push(CigarOp::M(trim_s as u32));
            }
        }
        return ops;
    }

    let hb = qlen.abs_diff(rlen).saturating_add(8).max(12);
    let bw = 2 * hb + 1;
    let neg_inf: i32 = -1_000_000;

    let ensure_row = |v: &mut Vec<i32>, len: usize, val: i32| {
        if v.len() < len {
            v.resize(len, val);
        }
        v[..len].fill(val);
    };
    ensure_row(&mut dp.prev_m, bw, neg_inf);
    ensure_row(&mut dp.prev_d, bw, neg_inf);
    ensure_row(&mut dp.prev_i, bw, neg_inf);
    if dp.cur_m.len() < bw {
        dp.cur_m.resize(bw, neg_inf);
    }
    if dp.cur_d.len() < bw {
        dp.cur_d.resize(bw, neg_inf);
    }
    if dp.cur_i.len() < bw {
        dp.cur_i.resize(bw, neg_inf);
    }
    let trace_need = (qlen + 1) * bw;
    if dp.trace.len() < trace_need {
        dp.trace.resize(trace_need, 0);
    }

    let mut prev_m = &mut dp.prev_m[..bw];
    let mut prev_d = &mut dp.prev_d[..bw];
    let mut prev_i = &mut dp.prev_i[..bw];
    let mut cur_m = &mut dp.cur_m[..bw];
    let mut cur_d = &mut dp.cur_d[..bw];
    let mut cur_i = &mut dp.cur_i[..bw];
    let trace = &mut dp.trace[..trace_need];

    prev_m[hb] = 0;
    for j in 1..=hb.min(rlen) {
        prev_d[hb + j] = -6 - ((j as i32) - 1);
        trace[hb + j] = if j > 1 { 1 << 2 } else { 0 };
    }

    for i in 1..=qlen {
        cur_m.fill(neg_inf);
        cur_d.fill(neg_inf);
        cur_i.fill(neg_inf);
        let row_off = i * bw;
        let qb = qry[i - 1];
        let j_lo = i.saturating_sub(hb);
        let j_hi = (i + hb).min(rlen);
        for j in j_lo..=j_hi {
            let off = j + hb - i;
            let mut tb = 0u8;

            // I(i, j): gap in ref (consume query base i-1), comes from (i-1, j) => prev off = off + 1
            if off + 1 < bw {
                let open_i = prev_m[off + 1] - 6;
                let ext_i = prev_i[off + 1] - 1;
                if ext_i >= open_i {
                    cur_i[off] = ext_i;
                    tb |= 1 << 3;
                } else {
                    cur_i[off] = open_i;
                }
            }

            // D(i, j): gap in query (consume ref base j-1), comes from (i, j-1) => cur off = off - 1
            if j > 0 && off > 0 {
                let open_d = cur_m[off - 1] - 6;
                let ext_d = cur_d[off - 1] - 1;
                if ext_d >= open_d {
                    cur_d[off] = ext_d;
                    tb |= 1 << 2;
                } else {
                    cur_d[off] = open_d;
                }
            }

            // M(i, j): align qry[i-1] with ref_s[j-1], comes from (i-1, j-1) => prev off = off
            if j > 0 {
                let rb = ref_s[j - 1];
                let sub = if qb == rb {
                    2
                } else if qb == b'N' || rb == b'N' {
                    0
                } else {
                    -4
                };
                let mut best = prev_m[off];
                let mut src = 0u8;
                if prev_d[off] > best {
                    best = prev_d[off];
                    src = 1;
                }
                if prev_i[off] > best {
                    best = prev_i[off];
                    src = 2;
                }
                cur_m[off] = best + sub;
                tb |= src;
            }
            trace[row_off + off] = tb;
        }
        std::mem::swap(&mut prev_m, &mut cur_m);
        std::mem::swap(&mut prev_d, &mut cur_d);
        std::mem::swap(&mut prev_i, &mut cur_i);
    }

    let end_off = rlen + hb - qlen;
    if end_off >= bw {
        return SmallVec::new();
    }
    let mut state = 0u8;
    let mut best_end = prev_m[end_off];
    if prev_d[end_off] > best_end {
        best_end = prev_d[end_off];
        state = 1;
    }
    if prev_i[end_off] > best_end {
        state = 2;
    }

    let mut ops_rev: SmallVec<[CigarOp; 8]> = SmallVec::new();
    if trim_s > 0 {
        ops_rev.push(CigarOp::M(trim_s as u32));
    }
    let mut ci = qlen;
    let mut cj = rlen;
    while ci > 0 || cj > 0 {
        let off = cj + hb - ci;
        let tb = trace[ci * bw + off];
        let op = match state {
            0 => {
                if ci == 0 || cj == 0 {
                    break;
                }
                state = tb & 3;
                ci -= 1;
                cj -= 1;
                CigarOp::M(1)
            }
            1 => {
                if cj == 0 {
                    break;
                }
                state = if (tb & (1 << 2)) != 0 { 1 } else { 0 };
                cj -= 1;
                CigarOp::D(1)
            }
            _ => {
                if ci == 0 {
                    break;
                }
                state = if (tb & (1 << 3)) != 0 { 2 } else { 0 };
                ci -= 1;
                CigarOp::I(1)
            }
        };
        if let Some(last) = ops_rev.last_mut() {
            match (last, op) {
                (CigarOp::M(a), CigarOp::M(b))
                | (CigarOp::I(a), CigarOp::I(b))
                | (CigarOp::D(a), CigarOp::D(b)) => {
                    *a += b;
                    continue;
                }
                _ => {}
            }
        }
        ops_rev.push(op);
    }
    if trim_p > 0 {
        if let Some(CigarOp::M(a)) = ops_rev.last_mut() {
            *a += trim_p as u32;
        } else {
            ops_rev.push(CigarOp::M(trim_p as u32));
        }
    }
    ops_rev.reverse();
    ops_rev
}

/// Expand a gapped segment's `(qry, ref_s)` into trimmed `(q_off, r_off, len)` `CigarOp::M` blocks,
/// skipping `gap_margin` bp on any side adjacent to an insertion or deletion.
fn expand_gapped_seg_m_blocks(
    qry: &[u8],
    ref_s: &[u8],
    gap_margin: usize,
    dp: &mut GappedCigarScratch,
) -> SmallVec<[(usize, usize, usize); 4]> {
    let ops = align_gapped_seg_cigar(qry, ref_s, dp);
    let mut out: SmallVec<[(usize, usize, usize); 4]> = SmallVec::new();
    let mut q_off = 0usize;
    let mut r_off = 0usize;
    for (idx_op, &op) in ops.iter().enumerate() {
        match op {
            CigarOp::M(len) => {
                let len = len as usize;
                let left_trim = if idx_op > 0 { gap_margin } else { 0 };
                let right_trim = if idx_op + 1 < ops.len() { gap_margin } else { 0 };
                if len > left_trim + right_trim {
                    out.push((
                        q_off + left_trim,
                        r_off + left_trim,
                        len - left_trim - right_trim,
                    ));
                }
                q_off += len;
                r_off += len;
            }
            CigarOp::I(len) => {
                q_off += len as usize;
            }
            CigarOp::D(len) => {
                r_off += len as usize;
            }
        }
    }
    out
}

/// Collect aligned CSG spans for `aln`, expanding any gapped segment (`seg.indels > 0` or
/// `seg.ref_len != seg.read_len`) into gap-margin-trimmed `CigarOp::M` sub-blocks so SNVs,
/// depths, and ASE counts near cis-indels are never dropped.
///
/// Returns `(has_mismatches, all_exact)` where `all_exact` is `true` iff every emitted span is
/// ungapped with `seg.matches == seg.ref_len` (proving 100% `N`-free exact identity with `gene_seq`).
fn collect_ungapped_spans(
    nodes: &[langur_core::index::NodeRecord],
    gene_seq: &[u8],
    aln: &ReadAlignment,
    raw_seq: &[u8],
    scratch_buf: &mut Vec<u8>,
    gapped_scratch: &mut GappedCigarScratch,
    out: &mut SmallVec<[MateCsgSpan; 4]>,
) -> (bool, bool) {
    out.clear();
    let has_gapped = aln
        .segs
        .iter()
        .any(|s| s.ref_len > 0 && s.read_len > 0 && (s.indels > 0 || s.ref_len != s.read_len));
    let oriented_opt: Option<&[u8]> = if has_gapped {
        if aln.read_is_sense {
            if is_clean_upper_acgt(raw_seq) {
                Some(raw_seq)
            } else {
                scratch_buf.clear();
                append_normalized(raw_seq, scratch_buf);
                Some(scratch_buf.as_slice())
            }
        } else {
            scratch_buf.clear();
            append_revcomp_normalized(raw_seq, scratch_buf);
            Some(scratch_buf.as_slice())
        }
    } else {
        None
    };

    let mut rpos = aln.soft_left;
    let mut has_mm = false;
    let mut all_exact = true;
    for seg in &aln.segs {
        if seg.indels == 0 && seg.ref_len == seg.read_len && seg.ref_len > 0 {
            let nd = &nodes[seg.node_id as usize];
            let csg_start = nd.gene_seq_offset + seg.node_offset;
            if seg.mismatches > 0 {
                has_mm = true;
            }
            if seg.matches != seg.ref_len {
                all_exact = false;
            }
            out.push(MateCsgSpan {
                csg_start,
                csg_end: csg_start + seg.ref_len,
                read_start: rpos,
                node_id: seg.node_id,
                node_offset: seg.node_offset,
                mismatches: seg.mismatches,
            });
        } else if seg.ref_len > 0 && seg.read_len > 0 {
            all_exact = false;
            if let Some(oriented) = oriented_opt {
                let nd = &nodes[seg.node_id as usize];
                let csg0 = (nd.gene_seq_offset + seg.node_offset) as usize;
                let r0 = rpos as usize;
                let csg1 = csg0 + (seg.ref_len as usize);
                let r1 = r0 + (seg.read_len as usize);
                if csg1 <= gene_seq.len() && r1 <= oriented.len() {
                    let blocks = expand_gapped_seg_m_blocks(
                        &oriented[r0..r1],
                        &gene_seq[csg0..csg1],
                        GAPPED_SEG_GAP_MARGIN,
                        gapped_scratch,
                    );
                    for (q_off, ref_off, blen) in blocks {
                        let mut mm = 0u32;
                        for k in 0..blen {
                            let qb = oriented[r0 + q_off + k];
                            let rb = gene_seq[csg0 + ref_off + k];
                            if qb != rb && qb != b'N' && rb != b'N' {
                                mm += 1;
                            }
                        }
                        if mm > 0 {
                            has_mm = true;
                        }
                        let cs = (csg0 + ref_off) as u32;
                        out.push(MateCsgSpan {
                            csg_start: cs,
                            csg_end: cs + (blen as u32),
                            read_start: rpos + (q_off as u32),
                            node_id: seg.node_id,
                            node_offset: seg.node_offset + (ref_off as u32),
                            mismatches: mm,
                        });
                    }
                }
            }
        }
        rpos += seg.read_len;
    }
    (has_mm, all_exact)
}

#[inline]
fn csg_to_genomic(
    nd: &langur_core::index::NodeRecord,
    node_off: u32,
    is_pos_strand: bool,
) -> u32 {
    if is_pos_strand {
        nd.genomic_coord + node_off
    } else {
        nd.genomic_coord + nd.len - 1 - node_off
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn record_obs_at_base(
    chrom_id: u32,
    genomic_pos: u32,
    ref_canon: u8,
    obs_canon: u8,
    q: u8,
    end_dist: u32,
    is_fwd_orient: bool,
    frag_hash: u32,
    overlapping_gene_tie: bool,
    allele_obs: &mut CompactAlleleObsMap,
) {
    if obs_canon == ref_canon {
        return;
    }
    let Some(alt_2b) = encode_base_2bit(obs_canon) else {
        return;
    };
    let key = pack_genomic_key(chrom_id, genomic_pos);
    allele_obs.record(
        key,
        ref_canon,
        alt_2b,
        q,
        end_dist,
        is_fwd_orient,
        frag_hash,
        overlapping_gene_tie,
    );
}

#[inline]
fn record_tracked_site(
    site: GeneTrackedSite,
    obs_canon: u8,
    is_fwd_orient: bool,
    fp_counts: &mut [TrackedSiteCounts],
) {
    let slot = &mut fp_counts[site.fp_idx as usize];
    if obs_canon == site.ref_base {
        if is_fwd_orient {
            slot.ref_fwd = slot.ref_fwd.saturating_add(1);
        } else {
            slot.ref_rev = slot.ref_rev.saturating_add(1);
        }
    } else if obs_canon == site.alt_base {
        if is_fwd_orient {
            slot.alt_fwd = slot.alt_fwd.saturating_add(1);
        } else {
            slot.alt_rev = slot.alt_rev.saturating_add(1);
        }
    } else {
        slot.other_cnt = slot.other_cnt.saturating_add(1);
    }
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn record_nonoverlap_mismatch_at(
    span: MateCsgSpan,
    sub_start_rel: u32,
    i: usize,
    r0: usize,
    rb: u8,
    qb: u8,
    chrom_id: u32,
    is_pos_strand: bool,
    is_fwd_orient: bool,
    nd: &langur_core::index::NodeRecord,
    read: &OrientedRead<'_>,
    min_bq: u8,
    frag_hash: u32,
    overlapping_gene_tie: bool,
    acc: &mut ChunkAccum,
) {
    if qb == b'N' || rb == b'N' {
        return;
    }
    let (_, q) = read.base_and_q(r0 + i);
    if q < min_bq {
        return;
    }
    let node_off = span.node_offset + sub_start_rel + (i as u32);
    let gpos = csg_to_genomic(nd, node_off, is_pos_strand);
    let ref_canon = if is_pos_strand { rb } else { complement_base(rb) };
    let obs_canon = if is_pos_strand { qb } else { complement_base(qb) };
    let end_dist = read.end_dist(r0 + i);
    record_obs_at_base(
        chrom_id,
        gpos,
        ref_canon,
        obs_canon,
        q,
        end_dist,
        is_fwd_orient,
        frag_hash,
        overlapping_gene_tie,
        &mut acc.allele_obs,
    );
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn process_overlap_base_scalar(
    k: usize,
    ov_lo: u32,
    r5_base: usize,
    r3_base: usize,
    sp5: MateCsgSpan,
    chrom_id: u32,
    is_pos_strand: bool,
    is_fwd_orient: bool,
    nd: &langur_core::index::NodeRecord,
    gene_seq: &[u8],
    or_5p: &OrientedRead<'_>,
    or_3p: &OrientedRead<'_>,
    diff: Option<GeneDepthView<'_>>,
    min_bq: u8,
    min_overlap_diff_q: u8,
    check_mm: bool,
    frag_hash: u32,
    overlapping_gene_tie: bool,
    ov_run_start: &mut Option<usize>,
    acc: &mut ChunkAccum,
) {
    let csg_pos = (ov_lo as usize) + k;
    let (b1, q1) = or_5p.base_and_q(r5_base + k);
    let (b2, q2) = or_3p.base_and_q(r3_base + k);

    let merged: Option<(u8, u8, u32)> = if b1 == b2 {
        let q_eff = q1.max(q2);
        if q_eff >= min_bq {
            let ed = or_5p.end_dist(r5_base + k).max(or_3p.end_dist(r3_base + k));
            Some((b1, q_eff, ed))
        } else {
            None
        }
    } else {
        let q_diff = q1.abs_diff(q2);
        if q_diff >= min_overlap_diff_q && q_diff >= min_bq {
            if q1 > q2 {
                Some((b1, q_diff, or_5p.end_dist(r5_base + k)))
            } else {
                Some((b2, q_diff, or_3p.end_dist(r3_base + k)))
            }
        } else {
            None
        }
    };

    let Some((qb, q_eff, end_dist)) = merged else {
        if let Some(rs) = ov_run_start.take() {
            if let Some(d) = diff {
                d.add_interval(rs, csg_pos);
            }
        }
        return;
    };
    if ov_run_start.is_none() {
        *ov_run_start = Some(csg_pos);
    }

    if check_mm {
        let rb = gene_seq[csg_pos];
        if qb != rb && qb != b'N' && rb != b'N' {
            let node_off = sp5.node_offset + (ov_lo - sp5.csg_start) + (k as u32);
            let gpos = csg_to_genomic(nd, node_off, is_pos_strand);
            let ref_canon = if is_pos_strand { rb } else { complement_base(rb) };
            let obs_canon = if is_pos_strand { qb } else { complement_base(qb) };
            record_obs_at_base(
                chrom_id,
                gpos,
                ref_canon,
                obs_canon,
                q_eff,
                end_dist,
                is_fwd_orient,
                frag_hash,
                overlapping_gene_tie,
                &mut acc.allele_obs,
            );
        }
    }
}

/// Process a single non-overlapping span `(csg_start..csg_end)` for depth, mismatches, and tracked sites.
#[allow(clippy::too_many_arguments)]
fn process_nonoverlap_span(
    span: MateCsgSpan,
    sub_start_rel: u32,
    sub_end_rel: u32,
    chrom_id: u32,
    is_pos_strand: bool,
    is_fwd_orient: bool,
    nd: &langur_core::index::NodeRecord,
    gene_seq: &[u8],
    read: &OrientedRead<'_>,
    tracked_sites: &[GeneTrackedSite],
    diff: Option<GeneDepthView<'_>>,
    min_bq: u8,
    frag_hash: u32,
    overlapping_gene_tie: bool,
    acc: &mut ChunkAccum,
) {
    if sub_start_rel >= sub_end_rel {
        return;
    }
    let csg_lo = (span.csg_start + sub_start_rel) as usize;
    let csg_hi = (span.csg_start + sub_end_rel) as usize;

    if let Some(d) = diff {
        let r0 = (span.read_start + sub_start_rel) as usize;
        d.add_interval_filtered_by_bq(csg_lo, csg_hi, read, r0, min_bq);
    }

    // Tracked .lann fingerprint SNPs inside [csg_lo..csg_hi) via O(log k) binary search
    if !tracked_sites.is_empty() {
        let mut ti = tracked_sites.partition_point(|s| (s.csg_off as usize) < csg_lo);
        while ti < tracked_sites.len() && (tracked_sites[ti].csg_off as usize) < csg_hi {
            let site = tracked_sites[ti];
            let rel = (site.csg_off as usize) - csg_lo;
            let rpos = (span.read_start + sub_start_rel) as usize + rel;
            let (qb, q) = read.base_and_q_lazy(rpos);
            if q >= min_bq {
                let obs_canon = if is_pos_strand { qb } else { complement_base(qb) };
                record_tracked_site(site, obs_canon, is_fwd_orient, &mut acc.fp_counts);
            }
            ti += 1;
        }
    }

    // Scan mismatches ONLY when this segment actually contains >= 1 mismatch!
    // Compare 8 bytes at a time via SWAR XOR so matching words skip quality/rev loads entirely.
    if span.mismatches > 0 {
        let r0 = (span.read_start + sub_start_rel) as usize;
        let len = (sub_end_rel - sub_start_rel) as usize;
        let ref_sub = &gene_seq[csg_lo..csg_lo + len];
        let read_sub = &read.seq[r0..r0 + len];
        let mut r_chunks = ref_sub.chunks_exact(8);
        let mut q_chunks = read_sub.chunks_exact(8);
        let mut base_i = 0usize;
        for (rc, qc) in (&mut r_chunks).zip(&mut q_chunks) {
            let mut diff = read_u64_le(rc) ^ read_u64_le(qc);
            while diff != 0 {
                let lane = (diff.trailing_zeros() >> 3) as usize;
                diff &= !(0xFFu64 << (lane << 3));
                record_nonoverlap_mismatch_at(
                    span,
                    sub_start_rel,
                    base_i + lane,
                    r0,
                    rc[lane],
                    qc[lane],
                    chrom_id,
                    is_pos_strand,
                    is_fwd_orient,
                    nd,
                    read,
                    min_bq,
                    frag_hash,
                    overlapping_gene_tie,
                    acc,
                );
            }
            base_i += 8;
        }
        for (j, (&rb, &qb)) in r_chunks.remainder().iter().zip(q_chunks.remainder().iter()).enumerate() {
            if qb != rb {
                record_nonoverlap_mismatch_at(
                    span,
                    sub_start_rel,
                    base_i + j,
                    r0,
                    rb,
                    qb,
                    chrom_id,
                    is_pos_strand,
                    is_fwd_orient,
                    nd,
                    read,
                    min_bq,
                    frag_hash,
                    overlapping_gene_tie,
                    acc,
                );
            }
        }
    }
}

/// Record an overlap-deduplicated paired-end alignment into `GeneDepthStore` and `ChunkAccum`.
#[allow(clippy::too_many_arguments)]
fn record_paired_pileup(
    idx: &MmapIndex,
    tracked: &TrackedSiteIndex,
    depths: &GeneDepthStore,
    pa: &PairedAlignment,
    overlapping_gene_tie: bool,
    r1_raw: &[u8],
    r1_qual: &[u8],
    r2_raw: &[u8],
    r2_qual: &[u8],
    min_bq: u8,
    min_overlap_diff_q: u8,
    acc: &mut ChunkAccum,
    buf_5p: &mut Vec<u8>,
    buf_3p: &mut Vec<u8>,
    gapped_scratch: &mut GappedCigarScratch,
) {
    let gene_id = pa.gene_id;
    let g = &idx.genes()[gene_id as usize];
    let chrom_id = g.chrom_id;
    let is_pos_strand = g.is_pos_strand();
    let nodes = idx.gene_nodes(gene_id);
    let gene_seq = idx.gene_seq(gene_id);
    let tracked_sites = tracked.gene_sites(gene_id);
    let diff = depths.get_or_alloc_gene(gene_id);

    let (raw_5p, qual_5p, raw_3p, qual_3p) = if pa.r1_is_5p {
        (r1_raw, r1_qual, r2_raw, r2_qual)
    } else {
        (r2_raw, r2_qual, r1_raw, r1_qual)
    };

    // Collect aligned spans BEFORE orienting read sequences so clean exact / 0-mismatch ungapped
    // mates skip `is_clean_upper_acgt` and `append_revcomp_normalized` completely.
    let mut spans_5p: SmallVec<[MateCsgSpan; 4]> = SmallVec::new();
    let mut spans_3p: SmallVec<[MateCsgSpan; 4]> = SmallVec::new();
    let (has_mm_5p, exact_5p) = collect_ungapped_spans(
        nodes,
        gene_seq,
        &pa.mate_5p,
        raw_5p,
        buf_5p,
        gapped_scratch,
        &mut spans_5p,
    );
    let (has_mm_3p, exact_3p) = collect_ungapped_spans(
        nodes,
        gene_seq,
        &pa.mate_3p,
        raw_3p,
        buf_3p,
        gapped_scratch,
        &mut spans_3p,
    );
    if spans_5p.is_empty() && spans_3p.is_empty() {
        return;
    }

    // Fast path: non-overlapping mates (max(5p) <= min(3p) or max(3p) <= min(5p))
    let mates_overlap = !spans_5p.is_empty()
        && !spans_3p.is_empty()
        && spans_5p.last().unwrap().csg_end > spans_3p.first().unwrap().csg_start
        && spans_3p.last().unwrap().csg_end > spans_5p.first().unwrap().csg_start;

    let both_exact = exact_5p && exact_3p && !has_mm_5p && !has_mm_3p;
    let need_seq_5p = has_mm_5p || (mates_overlap && !both_exact);
    let need_seq_3p = has_mm_3p || (mates_overlap && !both_exact);

    // Orient mate_5p and mate_3p sequences to the gene's 5'->3' CSG strand only when needed.

    let seq_5p: &[u8] = if !need_seq_5p {
        &[]
    } else if pa.mate_5p.read_is_sense {
        if is_clean_upper_acgt(raw_5p) {
            raw_5p
        } else {
            buf_5p.clear();
            append_normalized(raw_5p, buf_5p);
            buf_5p
        }
    } else {
        buf_5p.clear();
        append_revcomp_normalized(raw_5p, buf_5p);
        buf_5p
    };
    let seq_3p: &[u8] = if !need_seq_3p {
        &[]
    } else if pa.mate_3p.read_is_sense {
        if is_clean_upper_acgt(raw_3p) {
            raw_3p
        } else {
            buf_3p.clear();
            append_normalized(raw_3p, buf_3p);
            buf_3p
        }
    } else {
        buf_3p.clear();
        append_revcomp_normalized(raw_3p, buf_3p);
        buf_3p
    };

    let or_5p = OrientedRead {
        seq: seq_5p,
        raw_seq: raw_5p,
        qual: qual_5p,
        is_rev: !pa.mate_5p.read_is_sense,
    };
    let or_3p = OrientedRead {
        seq: seq_3p,
        raw_seq: raw_3p,
        qual: qual_3p,
        is_rev: !pa.mate_3p.read_is_sense,
    };

    // Orientation bit: F1R2 on genomic '+' = r1_is_5p ^ !is_pos_strand
    let is_fwd_orient = pa.r1_is_5p == is_pos_strand;

    // Fragment coordinate fingerprint for PCR-stack detection
    let start_coord = spans_5p
        .first()
        .or_else(|| spans_3p.first())
        .map(|s| s.csg_start)
        .unwrap_or(0);
    let end_coord = spans_3p
        .last()
        .or_else(|| spans_5p.last())
        .map(|s| s.csg_end)
        .unwrap_or(0);
    let frag_hash = start_coord
        .wrapping_mul(0x9E37_79B1)
        ^ end_coord.rotate_left(16);

    if !mates_overlap {
        for &sp in &spans_5p {
            let nd = &nodes[sp.node_id as usize];
            process_nonoverlap_span(
                sp,
                0,
                sp.csg_end - sp.csg_start,
                chrom_id,
                is_pos_strand,
                is_fwd_orient,
                nd,
                gene_seq,
                &or_5p,
                tracked_sites,
                diff,
                min_bq,
                frag_hash,
                overlapping_gene_tie,
                acc,
            );
        }
        for &sp in &spans_3p {
            let nd = &nodes[sp.node_id as usize];
            process_nonoverlap_span(
                sp,
                0,
                sp.csg_end - sp.csg_start,
                chrom_id,
                is_pos_strand,
                is_fwd_orient,
                nd,
                gene_seq,
                &or_3p,
                tracked_sites,
                diff,
                min_bq,
                frag_hash,
                overlapping_gene_tie,
                acc,
            );
        }
        return;
    }

    // Overlapping mates: two-pointer sweep over sorted CSG spans so every overlapping base
    // is deduplicated ONCE with exact quality merging (`max(Q1, Q2)` on agree; `|Q1 - Q2|` on disagree).
    let mut i5 = 0usize;
    let mut i3 = 0usize;
    let mut cur5 = spans_5p[0].csg_start;
    let mut cur3 = spans_3p[0].csg_start;

    while i5 < spans_5p.len() || i3 < spans_3p.len() {
        let has5 = i5 < spans_5p.len();
        let has3 = i3 < spans_3p.len();

        if has5 && (!has3 || spans_5p[i5].csg_end <= cur3) {
            let sp = spans_5p[i5];
            let nd = &nodes[sp.node_id as usize];
            process_nonoverlap_span(
                sp,
                cur5 - sp.csg_start,
                sp.csg_end - sp.csg_start,
                chrom_id,
                is_pos_strand,
                is_fwd_orient,
                nd,
                gene_seq,
                &or_5p,
                tracked_sites,
                diff,
                min_bq,
                frag_hash,
                overlapping_gene_tie,
                acc,
            );
            i5 += 1;
            if i5 < spans_5p.len() {
                cur5 = spans_5p[i5].csg_start;
            }
        } else if has3 && (!has5 || spans_3p[i3].csg_end <= cur5) {
            let sp = spans_3p[i3];
            let nd = &nodes[sp.node_id as usize];
            process_nonoverlap_span(
                sp,
                cur3 - sp.csg_start,
                sp.csg_end - sp.csg_start,
                chrom_id,
                is_pos_strand,
                is_fwd_orient,
                nd,
                gene_seq,
                &or_3p,
                tracked_sites,
                diff,
                min_bq,
                frag_hash,
                overlapping_gene_tie,
                acc,
            );
            i3 += 1;
            if i3 < spans_3p.len() {
                cur3 = spans_3p[i3].csg_start;
            }
        } else if cur5 < cur3 {
            let sp = spans_5p[i5];
            let nd = &nodes[sp.node_id as usize];
            process_nonoverlap_span(
                sp,
                cur5 - sp.csg_start,
                cur3 - sp.csg_start,
                chrom_id,
                is_pos_strand,
                is_fwd_orient,
                nd,
                gene_seq,
                &or_5p,
                tracked_sites,
                diff,
                min_bq,
                frag_hash,
                overlapping_gene_tie,
                acc,
            );
            cur5 = cur3;
        } else if cur3 < cur5 {
            let sp = spans_3p[i3];
            let nd = &nodes[sp.node_id as usize];
            process_nonoverlap_span(
                sp,
                cur3 - sp.csg_start,
                cur5 - sp.csg_start,
                chrom_id,
                is_pos_strand,
                is_fwd_orient,
                nd,
                gene_seq,
                &or_3p,
                tracked_sites,
                diff,
                min_bq,
                frag_hash,
                overlapping_gene_tie,
                acc,
            );
            cur3 = cur5;
        } else {
            // Exact overlap region `[ov_lo .. ov_hi)` where `cur5 == cur3`!
            let sp5 = spans_5p[i5];
            let sp3 = spans_3p[i3];
            let ov_lo = cur5;
            let ov_hi = sp5.csg_end.min(sp3.csg_end);
            let nd = &nodes[sp5.node_id as usize];

            let mut ti = if !tracked_sites.is_empty() {
                tracked_sites.partition_point(|s| s.csg_off < ov_lo)
            } else {
                0
            };

            let ov_len = (ov_hi - ov_lo) as usize;
            let r5_base = (sp5.read_start + (ov_lo - sp5.csg_start)) as usize;
            let r3_base = (sp3.read_start + (ov_lo - sp3.csg_start)) as usize;
            let check_mm = sp5.mismatches > 0 || sp3.mismatches > 0;
            let has_tracked_in_ov = ti < tracked_sites.len() && tracked_sites[ti].csg_off < ov_hi;

            if both_exact {
                // Both mates are provably 100% N-free exact matches to `gene_seq`, so
                // `b1 == b2 == gene_seq[csg_pos]` everywhere in `[ov_lo..ov_hi)` and
                // neither mate's sequence was materialized.
                if !has_tracked_in_ov && min_bq <= 94 {
                    let q5_len = or_5p.qual.len();
                    let q3_len = or_3p.qual.len();
                    let q5_sub = if or_5p.is_rev {
                        &or_5p.qual[q5_len - r5_base - ov_len..q5_len - r5_base]
                    } else {
                        &or_5p.qual[r5_base..r5_base + ov_len]
                    };
                    let q3_sub = if or_3p.is_rev {
                        &or_3p.qual[q3_len - r3_base - ov_len..q3_len - r3_base]
                    } else {
                        &or_3p.qual[r3_base..r3_base + ov_len]
                    };
                    let min_q_ascii = min_bq + 33;
                    if min_bq == 0
                        || all_bytes_ge_u8(q5_sub, min_q_ascii)
                        || all_bytes_ge_u8(q3_sub, min_q_ascii)
                    {
                        if let Some(d) = diff {
                            d.add_interval(ov_lo as usize, ov_hi as usize);
                        }
                    } else {
                        let t_splat = (min_q_ascii as u64) * SWAR_L64;
                        let mut ov_run_start: Option<usize> = None;
                        let mut k = 0usize;
                        while k + 8 <= ov_len {
                            if check_overlap_word_q_ok(
                                q5_sub,
                                or_5p.is_rev,
                                q3_sub,
                                or_3p.is_rev,
                                ov_len,
                                k,
                                t_splat,
                            ) {
                                if ov_run_start.is_none() {
                                    ov_run_start = Some((ov_lo as usize) + k);
                                }
                            } else {
                                for j in 0..8 {
                                    let kk = k + j;
                                    let csg_pos = (ov_lo as usize) + kk;
                                    let q_eff = or_5p
                                        .qual_at(r5_base + kk)
                                        .max(or_3p.qual_at(r3_base + kk));
                                    if q_eff >= min_bq {
                                        if ov_run_start.is_none() {
                                            ov_run_start = Some(csg_pos);
                                        }
                                    } else if let Some(rs) = ov_run_start.take() {
                                        if let Some(d) = diff {
                                            d.add_interval(rs, csg_pos);
                                        }
                                    }
                                }
                            }
                            k += 8;
                        }
                        if k < ov_len {
                            let mut tail_fast = false;
                            if ov_len >= 8 {
                                let tk = ov_len - 8;
                                if check_overlap_word_q_ok(
                                    q5_sub,
                                    or_5p.is_rev,
                                    q3_sub,
                                    or_3p.is_rev,
                                    ov_len,
                                    tk,
                                    t_splat,
                                ) {
                                    if ov_run_start.is_none() {
                                        ov_run_start = Some((ov_lo as usize) + k);
                                    }
                                    tail_fast = true;
                                }
                            }
                            if !tail_fast {
                                for kk in k..ov_len {
                                    let csg_pos = (ov_lo as usize) + kk;
                                    let q_eff = or_5p
                                        .qual_at(r5_base + kk)
                                        .max(or_3p.qual_at(r3_base + kk));
                                    if q_eff >= min_bq {
                                        if ov_run_start.is_none() {
                                            ov_run_start = Some(csg_pos);
                                        }
                                    } else if let Some(rs) = ov_run_start.take() {
                                        if let Some(d) = diff {
                                            d.add_interval(rs, csg_pos);
                                        }
                                    }
                                }
                            }
                        }
                        if let Some(rs) = ov_run_start {
                            if let Some(d) = diff {
                                d.add_interval(rs, ov_hi as usize);
                            }
                        }
                    }
                } else {
                    let mut ov_run_start: Option<usize> = None;
                    for k in 0..ov_len {
                        let csg_pos = (ov_lo as usize) + k;
                        let q_eff = or_5p
                            .qual_at(r5_base + k)
                            .max(or_3p.qual_at(r3_base + k));
                        if q_eff < min_bq {
                            if let Some(rs) = ov_run_start.take() {
                                if let Some(d) = diff {
                                    d.add_interval(rs, csg_pos);
                                }
                            }
                            continue;
                        }
                        if ov_run_start.is_none() {
                            ov_run_start = Some(csg_pos);
                        }
                        while ti < tracked_sites.len()
                            && (tracked_sites[ti].csg_off as usize) < csg_pos
                        {
                            ti += 1;
                        }
                        while ti < tracked_sites.len()
                            && (tracked_sites[ti].csg_off as usize) == csg_pos
                        {
                            let qb = gene_seq[csg_pos];
                            let obs_canon = if is_pos_strand { qb } else { complement_base(qb) };
                            record_tracked_site(
                                tracked_sites[ti],
                                obs_canon,
                                is_fwd_orient,
                                &mut acc.fp_counts,
                            );
                            ti += 1;
                        }
                    }
                    if let Some(rs) = ov_run_start {
                        if let Some(d) = diff {
                            d.add_interval(rs, ov_hi as usize);
                        }
                    }
                }
            } else if !has_tracked_in_ov && min_bq <= 94 {
                let s5 = &or_5p.seq[r5_base..r5_base + ov_len];
                let s3 = &or_3p.seq[r3_base..r3_base + ov_len];
                let q5_len = or_5p.qual.len();
                let q3_len = or_3p.qual.len();
                let q5_sub = if or_5p.is_rev {
                    &or_5p.qual[q5_len - r5_base - ov_len..q5_len - r5_base]
                } else {
                    &or_5p.qual[r5_base..r5_base + ov_len]
                };
                let q3_sub = if or_3p.is_rev {
                    &or_3p.qual[q3_len - r3_base - ov_len..q3_len - r3_base]
                } else {
                    &or_3p.qual[r3_base..r3_base + ov_len]
                };
                let min_q_ascii = min_bq + 33;

                // Fast whole-overlap path when no mismatches/tracked sites and mates agree with high BQ.
                if !check_mm
                    && s5 == s3
                    && (min_bq == 0
                        || all_bytes_ge_u8(q5_sub, min_q_ascii)
                        || all_bytes_ge_u8(q3_sub, min_q_ascii))
                {
                    if let Some(d) = diff {
                        d.add_interval(ov_lo as usize, ov_hi as usize);
                    }
                } else {
                    let ref_sub = &gene_seq[(ov_lo as usize)..(ov_hi as usize)];
                    let t_splat = (min_q_ascii as u64) * SWAR_L64;
                    let mut ov_run_start: Option<usize> = None;
                    let mut k = 0usize;
                    while k + 8 <= ov_len {
                        let w1 = read_u64_le(&s5[k..k + 8]);
                        let w2 = read_u64_le(&s3[k..k + 8]);
                        if w1 == w2
                            && (min_bq == 0
                                || check_overlap_word_q_ok(
                                    q5_sub,
                                    or_5p.is_rev,
                                    q3_sub,
                                    or_3p.is_rev,
                                    ov_len,
                                    k,
                                    t_splat,
                                ))
                        {
                            if ov_run_start.is_none() {
                                ov_run_start = Some((ov_lo as usize) + k);
                            }
                            if check_mm {
                                let wr = read_u64_le(&ref_sub[k..k + 8]);
                                let mut diff_w = w1 ^ wr;
                                while diff_w != 0 {
                                    let lane = (diff_w.trailing_zeros() >> 3) as usize;
                                    diff_w &= !(0xFFu64 << (lane << 3));
                                    let kk = k + lane;
                                    let qb = s5[kk];
                                    let rb = ref_sub[kk];
                                    if qb != b'N' && rb != b'N' {
                                        let (_, q1) = or_5p.base_and_q(r5_base + kk);
                                        let (_, q2) = or_3p.base_and_q(r3_base + kk);
                                        let q_eff = q1.max(q2);
                                        let end_dist = or_5p
                                            .end_dist(r5_base + kk)
                                            .max(or_3p.end_dist(r3_base + kk));
                                        let node_off =
                                            sp5.node_offset + (ov_lo - sp5.csg_start) + (kk as u32);
                                        let gpos = csg_to_genomic(nd, node_off, is_pos_strand);
                                        let ref_canon =
                                            if is_pos_strand { rb } else { complement_base(rb) };
                                        let obs_canon =
                                            if is_pos_strand { qb } else { complement_base(qb) };
                                        record_obs_at_base(
                                            chrom_id,
                                            gpos,
                                            ref_canon,
                                            obs_canon,
                                            q_eff,
                                            end_dist,
                                            is_fwd_orient,
                                            frag_hash,
                                            overlapping_gene_tie,
                                            &mut acc.allele_obs,
                                        );
                                    }
                                }
                            }
                        } else {
                            for j in 0..8 {
                                process_overlap_base_scalar(
                                    k + j,
                                    ov_lo,
                                    r5_base,
                                    r3_base,
                                    sp5,
                                    chrom_id,
                                    is_pos_strand,
                                    is_fwd_orient,
                                    nd,
                                    gene_seq,
                                    &or_5p,
                                    &or_3p,
                                    diff,
                                    min_bq,
                                    min_overlap_diff_q,
                                    check_mm,
                                    frag_hash,
                                    overlapping_gene_tie,
                                    &mut ov_run_start,
                                    acc,
                                );
                            }
                        }
                        k += 8;
                    }
                    if k < ov_len {
                        let mut tail_fast = false;
                        if ov_len >= 8 {
                            let tk = ov_len - 8;
                            let w1 = read_u64_le(&s5[tk..ov_len]);
                            let w2 = read_u64_le(&s3[tk..ov_len]);
                            let seq_ok = if check_mm {
                                let wr = read_u64_le(&ref_sub[tk..ov_len]);
                                ((w1 ^ w2) | (w1 ^ wr)) == 0
                            } else {
                                w1 == w2
                            };
                            if seq_ok
                                && (min_bq == 0
                                    || check_overlap_word_q_ok(
                                        q5_sub,
                                        or_5p.is_rev,
                                        q3_sub,
                                        or_3p.is_rev,
                                        ov_len,
                                        tk,
                                        t_splat,
                                    ))
                            {
                                if ov_run_start.is_none() {
                                    ov_run_start = Some((ov_lo as usize) + k);
                                }
                                tail_fast = true;
                            }
                        }
                        if !tail_fast {
                            for kk in k..ov_len {
                                process_overlap_base_scalar(
                                    kk,
                                    ov_lo,
                                    r5_base,
                                    r3_base,
                                    sp5,
                                    chrom_id,
                                    is_pos_strand,
                                    is_fwd_orient,
                                    nd,
                                    gene_seq,
                                    &or_5p,
                                    &or_3p,
                                    diff,
                                    min_bq,
                                    min_overlap_diff_q,
                                    check_mm,
                                    frag_hash,
                                    overlapping_gene_tie,
                                    &mut ov_run_start,
                                    acc,
                                );
                            }
                        }
                    }
                    if let Some(rs) = ov_run_start {
                        if let Some(d) = diff {
                            d.add_interval(rs, ov_hi as usize);
                        }
                    }
                }
            } else {
                let mut ov_run_start: Option<usize> = None;

                for k in 0..ov_len {
                    let csg_pos = (ov_lo as usize) + k;
                    let (b1, q1) = or_5p.base_and_q(r5_base + k);
                    let (b2, q2) = or_3p.base_and_q(r3_base + k);

                    let merged: Option<(u8, u8, u32)> = if b1 == b2 {
                        let q_eff = q1.max(q2);
                        if q_eff >= min_bq {
                            let ed = or_5p.end_dist(r5_base + k).max(or_3p.end_dist(r3_base + k));
                            Some((b1, q_eff, ed))
                        } else {
                            None
                        }
                    } else {
                        let q_diff = q1.abs_diff(q2);
                        if q_diff >= min_overlap_diff_q && q_diff >= min_bq {
                            if q1 > q2 {
                                Some((b1, q_diff, or_5p.end_dist(r5_base + k)))
                            } else {
                                Some((b2, q_diff, or_3p.end_dist(r3_base + k)))
                            }
                        } else {
                            None
                        }
                    };

                    let Some((qb, q_eff, end_dist)) = merged else {
                        if let Some(rs) = ov_run_start.take() {
                            if let Some(d) = diff {
                                d.add_interval(rs, csg_pos);
                            }
                        }
                        continue;
                    };
                    if ov_run_start.is_none() {
                        ov_run_start = Some(csg_pos);
                    }

                    while ti < tracked_sites.len() && (tracked_sites[ti].csg_off as usize) < csg_pos {
                        ti += 1;
                    }
                    while ti < tracked_sites.len() && (tracked_sites[ti].csg_off as usize) == csg_pos {
                        let obs_canon = if is_pos_strand { qb } else { complement_base(qb) };
                        record_tracked_site(tracked_sites[ti], obs_canon, is_fwd_orient, &mut acc.fp_counts);
                        ti += 1;
                    }

                    if check_mm {
                        let rb = gene_seq[csg_pos];
                        if qb != rb && qb != b'N' && rb != b'N' {
                            let node_off = sp5.node_offset + (ov_lo - sp5.csg_start) + (k as u32);
                            let gpos = csg_to_genomic(nd, node_off, is_pos_strand);
                            let ref_canon = if is_pos_strand { rb } else { complement_base(rb) };
                            let obs_canon = if is_pos_strand { qb } else { complement_base(qb) };
                            record_obs_at_base(
                                chrom_id,
                                gpos,
                                ref_canon,
                                obs_canon,
                                q_eff,
                                end_dist,
                                is_fwd_orient,
                                frag_hash,
                                overlapping_gene_tie,
                                &mut acc.allele_obs,
                            );
                        }
                    }
                }
                if let Some(rs) = ov_run_start {
                    if let Some(d) = diff {
                        d.add_interval(rs, ov_hi as usize);
                    }
                }
            }

            cur5 = ov_hi;
            cur3 = ov_hi;
            if cur5 >= sp5.csg_end {
                i5 += 1;
                if i5 < spans_5p.len() {
                    cur5 = spans_5p[i5].csg_start;
                }
            }
            if cur3 >= sp3.csg_end {
                i3 += 1;
                if i3 < spans_3p.len() {
                    cur3 = spans_3p[i3].csg_start;
                }
            }
        }
    }
}

/// Record a single-end alignment into `GeneDepthStore` and `ChunkAccum`.
#[allow(clippy::too_many_arguments)]
fn record_single_pileup(
    idx: &MmapIndex,
    tracked: &TrackedSiteIndex,
    depths: &GeneDepthStore,
    aln: &ReadAlignment,
    overlapping_gene_tie: bool,
    raw_seq: &[u8],
    raw_qual: &[u8],
    min_bq: u8,
    acc: &mut ChunkAccum,
    buf: &mut Vec<u8>,
    gapped_scratch: &mut GappedCigarScratch,
) {
    let gene_id = aln.gene_id;
    let g = &idx.genes()[gene_id as usize];
    let chrom_id = g.chrom_id;
    let is_pos_strand = g.is_pos_strand();
    let nodes = idx.gene_nodes(gene_id);
    let gene_seq = idx.gene_seq(gene_id);
    let tracked_sites = tracked.gene_sites(gene_id);
    let diff = depths.get_or_alloc_gene(gene_id);

    let mut spans: SmallVec<[MateCsgSpan; 4]> = SmallVec::new();
    let (has_mm, _all_exact) =
        collect_ungapped_spans(nodes, gene_seq, aln, raw_seq, buf, gapped_scratch, &mut spans);
    if spans.is_empty() {
        return;
    }

    let seq: &[u8] = if !has_mm {
        &[]
    } else if aln.read_is_sense {
        if is_clean_upper_acgt(raw_seq) {
            raw_seq
        } else {
            buf.clear();
            append_normalized(raw_seq, buf);
            buf
        }
    } else {
        buf.clear();
        append_revcomp_normalized(raw_seq, buf);
        buf
    };

    let or = OrientedRead {
        seq,
        raw_seq,
        qual: raw_qual,
        is_rev: !aln.read_is_sense,
    };
    let is_fwd_orient = aln.read_is_sense == is_pos_strand;

    let frag_hash = spans[0].csg_start.wrapping_mul(0x9E37_79B1)
        ^ spans.last().unwrap().csg_end.rotate_left(16);

    for &sp in &spans {
        let nd = &nodes[sp.node_id as usize];
        process_nonoverlap_span(
            sp,
            0,
            sp.csg_end - sp.csg_start,
            chrom_id,
            is_pos_strand,
            is_fwd_orient,
            nd,
            gene_seq,
            &or,
            tracked_sites,
            diff,
            min_bq,
            frag_hash,
            overlapping_gene_tie,
            acc,
        );
    }
}

fn classify_auto_strand(n_sense: u64, n_anti: u64) -> StrandMode {
    let tot = n_sense + n_anti;
    if tot < 20 {
        return StrandMode::Unstranded;
    }
    let frac = (n_sense as f64) / (tot as f64);
    if frac >= 0.85 {
        StrandMode::ForwardFR
    } else if frac <= 0.15 {
        StrandMode::ReverseRF
    } else {
        StrandMode::Unstranded
    }
}

pub(crate) fn probe_strand_paired(
    idx: &MmapIndex,
    wave: &[(QualFastqChunk, QualFastqChunk)],
    base_cfg: &AlignConfig,
) -> StrandMode {
    let mut probe_cfg = base_cfg.clone();
    probe_cfg.strand_mode = StrandMode::Unstranded;
    let mut rem = 50_000usize;
    let mut budgets = Vec::with_capacity(wave.len());
    for (c1, _) in wave {
        let take = c1.len().min(rem);
        budgets.push(take);
        rem -= take;
    }
    let counts: Vec<(u64, u64)> = wave
        .par_iter()
        .zip(budgets.par_iter())
        .map_init(
            || AlignScratch::new(&probe_cfg),
            |scratch, ((c1, c2), &take)| {
                let mut ns = 0u64;
                let mut na = 0u64;
                for i in 0..take {
                    if let PairedAlignOutcome::Mapped(pairs) =
                        align_paired_reads(idx, c1.seq(i), c2.seq(i), &probe_cfg, scratch)
                    {
                        if pairs.len() == 1 {
                            let p = &pairs[0];
                            let r1_sense = if probe_cfg.pair_is_rc {
                                p.r1_is_5p
                            } else {
                                p.mate_5p.read_is_sense
                            };
                            if r1_sense {
                                ns += 1;
                            } else {
                                na += 1;
                            }
                        }
                    }
                }
                (ns, na)
            },
        )
        .collect();
    let (mut ts, mut ta) = (0u64, 0u64);
    for (s, a) in counts {
        ts += s;
        ta += a;
    }
    classify_auto_strand(ts, ta)
}

pub(crate) fn probe_strand_single(
    idx: &MmapIndex,
    wave: &[QualFastqChunk],
    base_cfg: &AlignConfig,
) -> StrandMode {
    let mut probe_cfg = base_cfg.clone();
    probe_cfg.strand_mode = StrandMode::Unstranded;
    let mut rem = 50_000usize;
    let mut budgets = Vec::with_capacity(wave.len());
    for c in wave {
        let take = c.len().min(rem);
        budgets.push(take);
        rem -= take;
    }
    let counts: Vec<(u64, u64)> = wave
        .par_iter()
        .zip(budgets.par_iter())
        .map_init(
            || AlignScratch::new(&probe_cfg),
            |scratch, (c, &take)| {
                let mut ns = 0u64;
                let mut na = 0u64;
                for i in 0..take {
                    if let SingleAlignOutcome::Mapped(alns) =
                        align_single_read(idx, c.seq(i), &probe_cfg, scratch)
                    {
                        if alns.len() == 1 {
                            if alns[0].read_is_sense {
                                ns += 1;
                            } else {
                                na += 1;
                            }
                        }
                    }
                }
                (ns, na)
            },
        )
        .collect();
    let (mut ts, mut ta) = (0u64, 0u64);
    for (s, a) in counts {
        ts += s;
        ta += a;
    }
    classify_auto_strand(ts, ta)
}

fn record_paired_ec(pairs: &[PairedAlignment], acc: &mut ChunkAccum) {
    if pairs.len() == 1 {
        let p = &pairs[0];
        if let Some(fl) = p.frag_len {
            acc.fld.record(fl);
        }
        if !p.compat_txs.is_empty() {
            if let Some(cnt) = acc.ec_counts.get_mut(&p.compat_txs) {
                *cnt += 1.0;
            } else {
                acc.ec_counts.insert(p.compat_txs.clone(), 1.0);
            }
        }
    } else {
        let mut union_txs: SmallVec<[u32; 4]> = SmallVec::new();
        let mut all_anno = true;
        for p in pairs {
            if p.compat_txs.is_empty() {
                all_anno = false;
            } else {
                union_txs.extend_from_slice(&p.compat_txs);
            }
        }
        if all_anno && !union_txs.is_empty() {
            union_txs.sort_unstable();
            union_txs.dedup();
            *acc.ec_counts.entry(union_txs).or_insert(0.0) += 1.0;
        }
    }
}

fn record_single_ec(idx: &MmapIndex, alns: &[ReadAlignment], acc: &mut ChunkAccum) {
    if alns.len() == 1 {
        let compat = compatible_txs_for_single(idx, &alns[0]);
        if !compat.is_empty() {
            *acc.ec_counts.entry(compat).or_insert(0.0) += 1.0;
        }
    } else {
        let mut union_txs: SmallVec<[u32; 4]> = SmallVec::new();
        let mut all_anno = true;
        for a in alns {
            let txs = compatible_txs_for_single(idx, a);
            if txs.is_empty() {
                all_anno = false;
            } else {
                union_txs.extend_from_slice(&txs);
            }
        }
        if all_anno && !union_txs.is_empty() {
            union_txs.sort_unstable();
            union_txs.dedup();
            *acc.ec_counts.entry(union_txs).or_insert(0.0) += 1.0;
        }
    }
}

#[inline]
fn nodes_contiguous_cis(
    prev: &langur_core::index::NodeRecord,
    next: &langur_core::index::NodeRecord,
    is_pos: bool,
) -> bool {
    if is_pos {
        prev.genomic_coord + prev.len == next.genomic_coord
    } else {
        next.genomic_coord + next.len == prev.genomic_coord
    }
}

/// Record per-junction fragment reach histograms AND cis-phased ALT allele × splice-junction
/// observations directly from an aligned PE pair (runs only when at least one mate is spliced!).
/// Look up a read's oriented base and Phred quality at CSG offset `target_csg` inside `aln`'s
/// aligned segments (including gap-margin-trimmed `CigarOp::M` blocks of gapped segments),
/// returning `(raw_pos, csg_base, phred_q)`.
#[inline]
fn lookup_mate_base_at_csg(
    nodes: &[langur_core::index::NodeRecord],
    gene_seq: &[u8],
    aln: &ReadAlignment,
    raw_seq: &[u8],
    raw_qual: &[u8],
    target_csg: u32,
    gapped_scratch: &mut GappedCigarScratch,
) -> Option<(usize, u8, u8)> {
    let mut rpos = aln.soft_left as usize;
    let raw_len = raw_seq.len();
    for seg in &aln.segs {
        let nd = &nodes[seg.node_id as usize];
        let s0 = nd.gene_seq_offset + seg.node_offset;
        let s1 = s0 + seg.ref_len;
        if target_csg >= s0 && target_csg < s1 {
            if seg.indels == 0 && seg.ref_len == seg.read_len {
                let op = rpos + (target_csg - s0) as usize;
                let raw_pos = if aln.read_is_sense {
                    op
                } else {
                    raw_len.checked_sub(1 + op)?
                };
                if raw_pos >= raw_len || raw_pos >= raw_qual.len() {
                    return None;
                }
                let raw_b = raw_seq[raw_pos].to_ascii_uppercase();
                let csg_b = if aln.read_is_sense {
                    raw_b
                } else {
                    complement_base(raw_b)
                };
                let q = raw_qual[raw_pos].saturating_sub(33);
                return Some((raw_pos, csg_b, q));
            } else if seg.ref_len > 0 && seg.read_len > 0 {
                let csg0 = s0 as usize;
                let csg1 = s1 as usize;
                if csg1 <= gene_seq.len() && rpos + (seg.read_len as usize) <= raw_len {
                    let mut seg_qry: SmallVec<[u8; 256]> =
                        SmallVec::with_capacity(seg.read_len as usize);
                    for k in 0..(seg.read_len as usize) {
                        let op = rpos + k;
                        let rp = if aln.read_is_sense {
                            op
                        } else {
                            raw_len - 1 - op
                        };
                        let b = raw_seq[rp].to_ascii_uppercase();
                        seg_qry.push(if aln.read_is_sense {
                            b
                        } else {
                            complement_base(b)
                        });
                    }
                    let blocks = expand_gapped_seg_m_blocks(
                        &seg_qry,
                        &gene_seq[csg0..csg1],
                        GAPPED_SEG_GAP_MARGIN,
                        gapped_scratch,
                    );
                    let rel_r = (target_csg - s0) as usize;
                    for (q_off, ref_off, blen) in blocks {
                        if rel_r >= ref_off && rel_r < ref_off + blen {
                            let op = rpos + q_off + (rel_r - ref_off);
                            let raw_pos = if aln.read_is_sense {
                                op
                            } else {
                                raw_len.checked_sub(1 + op)?
                            };
                            if raw_pos >= raw_len || raw_pos >= raw_qual.len() {
                                return None;
                            }
                            let raw_b = raw_seq[raw_pos].to_ascii_uppercase();
                            let csg_b = if aln.read_is_sense {
                                raw_b
                            } else {
                                complement_base(raw_b)
                            };
                            let q = raw_qual[raw_pos].saturating_sub(33);
                            return Some((raw_pos, csg_b, q));
                        }
                    }
                }
                return None;
            }
        }
        rpos += seg.read_len as usize;
    }
    None
}

/// Single-pass CSG-WASP allele-flip verification for paired-end alignments overlapping tracked
/// common-BAF / FP SNPs. Records overlap-deduplicated WASP-verified `(ref, alt)` counts directly
/// into `depths` (lock-free, bitwise-deterministic) and returns any `gkey`s that failed WASP so
/// downstream `record_cis_junctions_for_pair` excludes them cleanly.
#[allow(clippy::too_many_arguments)]
fn verify_and_record_paired_wasp(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    tracked: &TrackedSiteIndex,
    depths: &GeneDepthStore,
    pa: &PairedAlignment,
    wasp_risky_competitor: bool,
    r1_raw: &[u8],
    r1_qual: &[u8],
    r2_raw: &[u8],
    r2_qual: &[u8],
    align_cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    min_bq: u8,
    min_overlap_diff_q: u8,
    align_scratch: &mut AlignScratch,
    wasp_scratch: &mut WaspFlipScratch,
    gapped_scratch: &mut GappedCigarScratch,
) -> SmallVec<[u64; 4]> {
    let mut failed: SmallVec<[u64; 4]> = SmallVec::new();
    let gene_wasp = tracked.gene_wasp_sites(pa.gene_id);
    if gene_wasp.is_empty() || pa.mate_5p.segs.is_empty() || pa.mate_3p.segs.is_empty() {
        return failed;
    }
    let nodes = idx.gene_nodes(pa.gene_id);
    let gene_seq = idx.gene_seq(pa.gene_id);
    let csg_min = {
        let s5 = &pa.mate_5p.segs[0];
        let s3 = &pa.mate_3p.segs[0];
        let c5 = nodes[s5.node_id as usize].gene_seq_offset + s5.node_offset;
        let c3 = nodes[s3.node_id as usize].gene_seq_offset + s3.node_offset;
        c5.min(c3)
    };
    let csg_max = {
        let s5 = pa.mate_5p.segs.last().unwrap();
        let s3 = pa.mate_3p.segs.last().unwrap();
        let c5 = nodes[s5.node_id as usize].gene_seq_offset + s5.node_offset + s5.ref_len;
        let c3 = nodes[s3.node_id as usize].gene_seq_offset + s3.node_offset + s3.ref_len;
        c5.max(c3)
    };
    let lo = gene_wasp.partition_point(|s| s.csg_off < csg_min);
    if lo >= gene_wasp.len() || gene_wasp[lo].csg_off >= csg_max {
        return failed;
    }

    let (aln_r1, aln_r2) = if pa.r1_is_5p {
        (&pa.mate_5p, &pa.mate_3p)
    } else {
        (&pa.mate_3p, &pa.mate_5p)
    };

    // Collect up to 4 covered biallelic sites and their R1/R2 flip positions.
    // (wasp_idx, gkey, is_alt)
    let mut covered: SmallVec<[(u32, u64, bool); 4]> = SmallVec::new();
    let mut r1_flips: SmallVec<[(usize, u8); 4]> = SmallVec::new();
    let mut r2_flips: SmallVec<[(usize, u8); 4]> = SmallVec::new();
    let mut overflow = false;

    for site in &gene_wasp[lo..] {
        if site.csg_off >= csg_max {
            break;
        }
        let m1 = lookup_mate_base_at_csg(
            nodes,
            gene_seq,
            aln_r1,
            r1_raw,
            r1_qual,
            site.csg_off,
            gapped_scratch,
        );
        let m2 = lookup_mate_base_at_csg(
            nodes,
            gene_seq,
            aln_r2,
            r2_raw,
            r2_qual,
            site.csg_off,
            gapped_scratch,
        );
        let obs_b = match (m1, m2) {
            (Some((_, b1, q1)), None) => {
                if q1 < min_bq {
                    continue;
                }
                b1
            }
            (None, Some((_, b2, q2))) => {
                if q2 < min_bq {
                    continue;
                }
                b2
            }
            (Some((_, b1, q1)), Some((_, b2, q2))) => {
                if b1 == b2 {
                    if q1.max(q2) < min_bq {
                        continue;
                    }
                    b1
                } else if q1 >= q2.saturating_add(min_overlap_diff_q) && q1.saturating_sub(q2) >= min_bq {
                    b1
                } else if q2 >= q1.saturating_add(min_overlap_diff_q) && q2.saturating_sub(q1) >= min_bq {
                    b2
                } else {
                    continue;
                }
            }
            (None, None) => continue,
        };

        let (is_alt, target_csg) = if obs_b == site.ref_csg_base {
            (false, site.alt_csg_base)
        } else if obs_b == site.alt_csg_base {
            (true, site.ref_csg_base)
        } else {
            continue;
        };

        let gkey = tracked.wasp_meta[site.wasp_idx as usize].0;
        if covered.len() >= 4 {
            overflow = true;
            if !failed.contains(&gkey) {
                failed.push(gkey);
            }
            continue;
        }
        covered.push((site.wasp_idx, gkey, is_alt));
        if let Some((rp1, _, _)) = m1 {
            let flip_b = if aln_r1.read_is_sense {
                target_csg
            } else {
                complement_base(target_csg)
            };
            r1_flips.push((rp1, flip_b));
        }
        if let Some((rp2, _, _)) = m2 {
            let flip_b = if aln_r2.read_is_sense {
                target_csg
            } else {
                complement_base(target_csg)
            };
            r2_flips.push((rp2, flip_b));
        }
    }

    if covered.is_empty() {
        return failed;
    }
    if overflow {
        for &(_, gkey, _) in &covered {
            if !failed.contains(&gkey) {
                failed.push(gkey);
            }
        }
        return failed;
    }

    let ok = wasp_verify_paired_flips_strict(
        idx,
        decoy_mask,
        pa,
        r1_raw,
        r2_raw,
        &r1_flips,
        &r2_flips,
        wasp_risky_competitor,
        align_cfg,
        paralog_margin,
        decoy_margin,
        align_scratch,
        wasp_scratch,
    );
    if ok {
        for &(widx, _, is_alt) in &covered {
            depths.record_wasp(widx, is_alt);
        }
    } else {
        for &(_, gkey, _) in &covered {
            if !failed.contains(&gkey) {
                failed.push(gkey);
            }
        }
    }
    failed
}

/// Single-pass CSG-WASP allele-flip verification for single-end alignments overlapping tracked
/// common-BAF / FP SNPs.
#[allow(clippy::too_many_arguments)]
fn verify_and_record_single_wasp(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    tracked: &TrackedSiteIndex,
    depths: &GeneDepthStore,
    aln: &ReadAlignment,
    wasp_risky_competitor: bool,
    raw_seq: &[u8],
    raw_qual: &[u8],
    align_cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    min_bq: u8,
    align_scratch: &mut AlignScratch,
    wasp_scratch: &mut WaspFlipScratch,
    gapped_scratch: &mut GappedCigarScratch,
) -> SmallVec<[u64; 4]> {
    let mut failed: SmallVec<[u64; 4]> = SmallVec::new();
    let gene_wasp = tracked.gene_wasp_sites(aln.gene_id);
    if gene_wasp.is_empty() || aln.segs.is_empty() {
        return failed;
    }
    let nodes = idx.gene_nodes(aln.gene_id);
    let gene_seq = idx.gene_seq(aln.gene_id);
    let first = &aln.segs[0];
    let last = aln.segs.last().unwrap();
    let csg_min = nodes[first.node_id as usize].gene_seq_offset + first.node_offset;
    let csg_max = nodes[last.node_id as usize].gene_seq_offset + last.node_offset + last.ref_len;
    let lo = gene_wasp.partition_point(|s| s.csg_off < csg_min);
    if lo >= gene_wasp.len() || gene_wasp[lo].csg_off >= csg_max {
        return failed;
    }

    let mut covered: SmallVec<[(u32, u64, bool); 4]> = SmallVec::new();
    let mut flips: SmallVec<[(usize, u8); 4]> = SmallVec::new();
    let mut overflow = false;

    for site in &gene_wasp[lo..] {
        if site.csg_off >= csg_max {
            break;
        }
        let Some((rp, obs_b, q)) = lookup_mate_base_at_csg(
            nodes,
            gene_seq,
            aln,
            raw_seq,
            raw_qual,
            site.csg_off,
            gapped_scratch,
        ) else {
            continue;
        };
        if q < min_bq {
            continue;
        }
        let (is_alt, target_csg) = if obs_b == site.ref_csg_base {
            (false, site.alt_csg_base)
        } else if obs_b == site.alt_csg_base {
            (true, site.ref_csg_base)
        } else {
            continue;
        };
        let gkey = tracked.wasp_meta[site.wasp_idx as usize].0;
        if covered.len() >= 4 {
            overflow = true;
            if !failed.contains(&gkey) {
                failed.push(gkey);
            }
            continue;
        }
        covered.push((site.wasp_idx, gkey, is_alt));
        let flip_b = if aln.read_is_sense {
            target_csg
        } else {
            complement_base(target_csg)
        };
        flips.push((rp, flip_b));
    }

    if covered.is_empty() {
        return failed;
    }
    if overflow {
        for &(_, gkey, _) in &covered {
            if !failed.contains(&gkey) {
                failed.push(gkey);
            }
        }
        return failed;
    }

    let ok = wasp_verify_single_flips_strict(
        idx,
        decoy_mask,
        aln,
        raw_seq,
        &flips,
        wasp_risky_competitor,
        align_cfg,
        paralog_margin,
        decoy_margin,
        align_scratch,
        wasp_scratch,
    );
    if ok {
        for &(widx, _, is_alt) in &covered {
            depths.record_wasp(widx, is_alt);
        }
    } else {
        for &(_, gkey, _) in &covered {
            if !failed.contains(&gkey) {
                failed.push(gkey);
            }
        }
    }
    failed
}

#[allow(clippy::too_many_arguments)]
fn record_cis_junctions_for_pair(
    idx: &MmapIndex,
    tracked: &TrackedSiteIndex,
    wasp_failed: &[u64],
    pa: &PairedAlignment,
    r1_raw: &[u8],
    r1_qual: &[u8],
    r2_raw: &[u8],
    r2_qual: &[u8],
    min_bq: u8,
    min_overlap_diff_q: u8,
    acc: &mut ChunkAccum,
    buf_5p: &mut Vec<u8>,
    buf_3p: &mut Vec<u8>,
    gapped_scratch: &mut GappedCigarScratch,
) {
    if pa.mate_5p.segs.len() < 2 && pa.mate_3p.segs.len() < 2 {
        return;
    }
    let gene_id = pa.gene_id;
    let g = &idx.genes()[gene_id as usize];
    let chrom_id = g.chrom_id;
    let is_pos = g.is_pos_strand();
    let nodes = idx.gene_nodes(gene_id);

    // Collect distinct non-contiguous splice junctions traversed by this fragment
    let mut jncs: SmallVec<[SpliceJncKey; 4]> = SmallVec::new();
    for aln in [&pa.mate_5p, &pa.mate_3p] {
        for w in aln.segs.windows(2) {
            let s = w[0].node_id;
            let d = w[1].node_id;
            if s < d && !nodes_contiguous_cis(&nodes[s as usize], &nodes[d as usize], is_pos) {
                let jk = SpliceJncKey {
                    gene_id,
                    src_node: s,
                    dst_node: d,
                };
                if !jncs.contains(&jk) {
                    jncs.push(jk);
                }
            }
        }
    }
    if jncs.is_empty() {
        return;
    }

    // Fragment CSG bounds for distance-binned junction reach histograms
    let frag_csg_min = {
        let s5 = &pa.mate_5p.segs[0];
        let s3 = &pa.mate_3p.segs[0];
        let c5 = nodes[s5.node_id as usize].gene_seq_offset + s5.node_offset;
        let c3 = nodes[s3.node_id as usize].gene_seq_offset + s3.node_offset;
        c5.min(c3)
    };
    let frag_csg_max = {
        let s5 = pa.mate_5p.segs.last().unwrap();
        let s3 = pa.mate_3p.segs.last().unwrap();
        let c5 = nodes[s5.node_id as usize].gene_seq_offset + s5.node_offset + s5.ref_len;
        let c3 = nodes[s3.node_id as usize].gene_seq_offset + s3.node_offset + s3.ref_len;
        c5.max(c3)
    };

    for &jk in &jncs {
        let src_nd = &nodes[jk.src_node as usize];
        let dst_nd = &nodes[jk.dst_node as usize];
        let src_end = src_nd.gene_seq_offset + src_nd.len;
        let dst_start = dst_nd.gene_seq_offset;
        let left_bp = src_end.saturating_sub(frag_csg_min);
        let right_bp = frag_csg_max.saturating_sub(dst_start);
        acc.jnc_reach.record_reach(jk, left_bp, right_bp);
    }

    let frag_hash = frag_csg_min.wrapping_mul(0x9E37_79B1) ^ frag_csg_max.rotate_left(16);

    // Track exact WASP-verified matched REF observations on spliced fragments overlapping common-BAF SNPs
    let gene_wasp = tracked.gene_wasp_sites(gene_id);
    if !gene_wasp.is_empty() {
        let gene_seq = idx.gene_seq(gene_id);
        let lo = gene_wasp.partition_point(|s| s.csg_off < frag_csg_min);
        if lo < gene_wasp.len() && gene_wasp[lo].csg_off < frag_csg_max {
            let (aln_r1, aln_r2) = if pa.r1_is_5p {
                (&pa.mate_5p, &pa.mate_3p)
            } else {
                (&pa.mate_3p, &pa.mate_5p)
            };
            for site in &gene_wasp[lo..] {
                if site.csg_off >= frag_csg_max {
                    break;
                }
                let (gkey, ref_canon, alt_2b) = tracked.wasp_meta[site.wasp_idx as usize];
                if wasp_failed.contains(&gkey) {
                    continue;
                }
                let m1 = lookup_mate_base_at_csg(
                    nodes,
                    gene_seq,
                    aln_r1,
                    r1_raw,
                    r1_qual,
                    site.csg_off,
                    gapped_scratch,
                );
                let m2 = lookup_mate_base_at_csg(
                    nodes,
                    gene_seq,
                    aln_r2,
                    r2_raw,
                    r2_qual,
                    site.csg_off,
                    gapped_scratch,
                );
                let obs_b = match (m1, m2) {
                    (Some((_, b1, q1)), None) if q1 >= min_bq => b1,
                    (None, Some((_, b2, q2))) if q2 >= min_bq => b2,
                    (Some((_, b1, q1)), Some((_, b2, q2))) => {
                        if (b1 == b2 && q1.max(q2) >= min_bq)
                            || (q1 >= q2.saturating_add(min_overlap_diff_q)
                                && q1.saturating_sub(q2) >= min_bq)
                        {
                            b1
                        } else if q2 >= q1.saturating_add(min_overlap_diff_q)
                            && q2.saturating_sub(q1) >= min_bq
                        {
                            b2
                        } else {
                            continue;
                        }
                    }
                    _ => continue,
                };
                if obs_b == site.ref_csg_base {
                    for &jk in &jncs {
                        let src_nd = &nodes[jk.src_node as usize];
                        let dst_nd = &nodes[jk.dst_node as usize];
                        let src_end = src_nd.gene_seq_offset + src_nd.len;
                        let dst_start = dst_nd.gene_seq_offset;
                        let signed_dist: i16 = if site.csg_off < src_end {
                            -((src_end - site.csg_off).min(300) as i16)
                        } else if site.csg_off >= dst_start {
                            (site.csg_off - dst_start).min(300) as i16
                        } else {
                            continue;
                        };
                        acc.cis_ref_jnc.record(
                            CisAltKey::new(gkey, alt_2b, jk),
                            signed_dist,
                            ref_canon,
                            frag_hash,
                        );
                    }
                }
            }
        }
    }

    // Fast exit: only ~2-3% of spliced pairs also carry a mismatch on the fragment!
    if pa.mate_5p.total_mismatches() == 0 && pa.mate_3p.total_mismatches() == 0 {
        return;
    }

    let gene_seq = idx.gene_seq(gene_id);
    let (raw_5p, qual_5p, raw_3p, qual_3p) = if pa.r1_is_5p {
        (r1_raw, r1_qual, r2_raw, r2_qual)
    } else {
        (r2_raw, r2_qual, r1_raw, r1_qual)
    };

    let mut seen_vars: SmallVec<[(u64, u8, u32); 4]> = SmallVec::new(); // (gkey, alt_2b, csg_pos)

    for (aln, raw_s, raw_q, buf) in [
        (&pa.mate_5p, raw_5p, qual_5p, buf_5p),
        (&pa.mate_3p, raw_3p, qual_3p, buf_3p),
    ] {
        let has_gapped = aln
            .segs
            .iter()
            .any(|s| s.ref_len > 0 && s.read_len > 0 && (s.indels > 0 || s.ref_len != s.read_len));
        if aln.total_mismatches() == 0 && !has_gapped {
            continue;
        }
        let seq: &[u8] = if aln.read_is_sense {
            if is_clean_upper_acgt(raw_s) {
                raw_s
            } else {
                buf.clear();
                append_normalized(raw_s, buf);
                buf
            }
        } else {
            buf.clear();
            append_revcomp_normalized(raw_s, buf);
            buf
        };
        let or = OrientedRead {
            seq,
            raw_seq: raw_s,
            qual: raw_q,
            is_rev: !aln.read_is_sense,
        };
        let mut rpos = aln.soft_left as usize;
        for seg in &aln.segs {
            let nd = &nodes[seg.node_id as usize];
            let csg0 = (nd.gene_seq_offset + seg.node_offset) as usize;
            if seg.indels == 0 && seg.ref_len == seg.read_len && seg.mismatches > 0 {
                for i in 0..(seg.ref_len as usize) {
                    let rb = gene_seq[csg0 + i];
                    let (qb, q) = or.base_and_q(rpos + i);
                    if qb == rb || q < min_bq || qb == b'N' || rb == b'N' {
                        continue;
                    }
                    let ref_canon = if is_pos { rb } else { complement_base(rb) };
                    let obs_canon = if is_pos { qb } else { complement_base(qb) };
                    let Some(alt_2b) = encode_base_2bit(obs_canon) else {
                        continue;
                    };
                    let gpos = csg_to_genomic(nd, seg.node_offset + (i as u32), is_pos);
                    let gkey = pack_genomic_key(chrom_id, gpos);
                    if wasp_failed.contains(&gkey) {
                        continue;
                    }
                    let csg_pos = (csg0 + i) as u32;
                    if !seen_vars.iter().any(|&(k, a, _)| k == gkey && a == alt_2b) {
                        seen_vars.push((gkey, alt_2b, csg_pos));
                        for &jk in &jncs {
                            let src_nd = &nodes[jk.src_node as usize];
                            let dst_nd = &nodes[jk.dst_node as usize];
                            let src_end = src_nd.gene_seq_offset + src_nd.len;
                            let dst_start = dst_nd.gene_seq_offset;
                            let signed_dist: i16 = if csg_pos < src_end {
                                -((src_end - csg_pos).min(300) as i16)
                            } else if csg_pos >= dst_start {
                                (csg_pos - dst_start).min(300) as i16
                            } else {
                                continue;
                            };
                            acc.cis_alt_jnc.record(
                                CisAltKey::new(gkey, alt_2b, jk),
                                signed_dist,
                                ref_canon,
                                frag_hash,
                            );
                        }
                    }
                }
            } else if (seg.indels > 0 || seg.ref_len != seg.read_len)
                && seg.ref_len > 0
                && seg.read_len > 0
                && csg0 + (seg.ref_len as usize) <= gene_seq.len()
                && rpos + (seg.read_len as usize) <= seq.len()
            {
                let blocks = expand_gapped_seg_m_blocks(
                    &seq[rpos..rpos + (seg.read_len as usize)],
                    &gene_seq[csg0..csg0 + (seg.ref_len as usize)],
                    GAPPED_SEG_GAP_MARGIN,
                    gapped_scratch,
                );
                for (q_off, ref_off, blen) in blocks {
                    for k in 0..blen {
                        let rb = gene_seq[csg0 + ref_off + k];
                        let (qb, q) = or.base_and_q(rpos + q_off + k);
                        if qb == rb || q < min_bq || qb == b'N' || rb == b'N' {
                            continue;
                        }
                        let ref_canon = if is_pos { rb } else { complement_base(rb) };
                        let obs_canon = if is_pos { qb } else { complement_base(qb) };
                        let Some(alt_2b) = encode_base_2bit(obs_canon) else {
                            continue;
                        };
                        let gpos =
                            csg_to_genomic(nd, seg.node_offset + ((ref_off + k) as u32), is_pos);
                        let gkey = pack_genomic_key(chrom_id, gpos);
                        if wasp_failed.contains(&gkey) {
                            continue;
                        }
                        let csg_pos = (csg0 + ref_off + k) as u32;
                        if !seen_vars.iter().any(|&(k, a, _)| k == gkey && a == alt_2b) {
                            seen_vars.push((gkey, alt_2b, csg_pos));
                            for &jk in &jncs {
                                let src_nd = &nodes[jk.src_node as usize];
                                let dst_nd = &nodes[jk.dst_node as usize];
                                let src_end = src_nd.gene_seq_offset + src_nd.len;
                                let dst_start = dst_nd.gene_seq_offset;
                                let signed_dist: i16 = if csg_pos < src_end {
                                    -((src_end - csg_pos).min(300) as i16)
                                } else if csg_pos >= dst_start {
                                    (csg_pos - dst_start).min(300) as i16
                                } else {
                                    continue;
                                };
                                acc.cis_alt_jnc.record(
                                    CisAltKey::new(gkey, alt_2b, jk),
                                    signed_dist,
                                    ref_canon,
                                    frag_hash,
                                );
                            }
                        }
                    }
                }
            }
            rpos += seg.read_len as usize;
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn record_cis_junctions_for_single(
    idx: &MmapIndex,
    tracked: &TrackedSiteIndex,
    wasp_failed: &[u64],
    aln: &ReadAlignment,
    raw_s: &[u8],
    raw_q: &[u8],
    min_bq: u8,
    acc: &mut ChunkAccum,
    buf: &mut Vec<u8>,
    gapped_scratch: &mut GappedCigarScratch,
) {
    if aln.segs.len() < 2 {
        return;
    }
    let gene_id = aln.gene_id;
    let g = &idx.genes()[gene_id as usize];
    let chrom_id = g.chrom_id;
    let is_pos = g.is_pos_strand();
    let nodes = idx.gene_nodes(gene_id);

    let mut jncs: SmallVec<[SpliceJncKey; 4]> = SmallVec::new();
    for w in aln.segs.windows(2) {
        let s = w[0].node_id;
        let d = w[1].node_id;
        if s < d && !nodes_contiguous_cis(&nodes[s as usize], &nodes[d as usize], is_pos) {
            let jk = SpliceJncKey {
                gene_id,
                src_node: s,
                dst_node: d,
            };
            if !jncs.contains(&jk) {
                jncs.push(jk);
            }
        }
    }
    if jncs.is_empty() {
        return;
    }

    let first = &aln.segs[0];
    let last = aln.segs.last().unwrap();
    let frag_csg_min = nodes[first.node_id as usize].gene_seq_offset + first.node_offset;
    let frag_csg_max = nodes[last.node_id as usize].gene_seq_offset + last.node_offset + last.ref_len;

    for &jk in &jncs {
        let src_nd = &nodes[jk.src_node as usize];
        let dst_nd = &nodes[jk.dst_node as usize];
        let left_bp = (src_nd.gene_seq_offset + src_nd.len).saturating_sub(frag_csg_min);
        let right_bp = frag_csg_max.saturating_sub(dst_nd.gene_seq_offset);
        acc.jnc_reach.record_reach(jk, left_bp, right_bp);
    }

    let frag_hash = frag_csg_min.wrapping_mul(0x9E37_79B1) ^ frag_csg_max.rotate_left(16);

    let gene_seq = idx.gene_seq(gene_id);
    let gene_wasp = tracked.gene_wasp_sites(gene_id);
    if !gene_wasp.is_empty() {
        let gene_seq = idx.gene_seq(gene_id);
        let lo = gene_wasp.partition_point(|s| s.csg_off < frag_csg_min);
        if lo < gene_wasp.len() && gene_wasp[lo].csg_off < frag_csg_max {
            for site in &gene_wasp[lo..] {
                if site.csg_off >= frag_csg_max {
                    break;
                }
                let (gkey, ref_canon, alt_2b) = tracked.wasp_meta[site.wasp_idx as usize];
                if wasp_failed.contains(&gkey) {
                    continue;
                }
                if let Some((_, obs_b, q)) = lookup_mate_base_at_csg(
                    nodes,
                    gene_seq,
                    aln,
                    raw_s,
                    raw_q,
                    site.csg_off,
                    gapped_scratch,
                ) {
                    if q >= min_bq && obs_b == site.ref_csg_base {
                        for &jk in &jncs {
                            let src_nd = &nodes[jk.src_node as usize];
                            let dst_nd = &nodes[jk.dst_node as usize];
                            let src_end = src_nd.gene_seq_offset + src_nd.len;
                            let dst_start = dst_nd.gene_seq_offset;
                            let signed_dist: i16 = if site.csg_off < src_end {
                                -((src_end - site.csg_off).min(300) as i16)
                            } else if site.csg_off >= dst_start {
                                (site.csg_off - dst_start).min(300) as i16
                            } else {
                                continue;
                            };
                            acc.cis_ref_jnc.record(
                                CisAltKey::new(gkey, alt_2b, jk),
                                signed_dist,
                                ref_canon,
                                frag_hash,
                            );
                        }
                    }
                }
            }
        }
    }

    let has_gapped = aln
        .segs
        .iter()
        .any(|s| s.ref_len > 0 && s.read_len > 0 && (s.indels > 0 || s.ref_len != s.read_len));
    if aln.total_mismatches() == 0 && !has_gapped {
        return;
    }

    let seq: &[u8] = if aln.read_is_sense {
        if is_clean_upper_acgt(raw_s) {
            raw_s
        } else {
            buf.clear();
            append_normalized(raw_s, buf);
            buf
        }
    } else {
        buf.clear();
        append_revcomp_normalized(raw_s, buf);
        buf
    };
    let or = OrientedRead {
        seq,
        raw_seq: raw_s,
        qual: raw_q,
        is_rev: !aln.read_is_sense,
    };
    let mut rpos = aln.soft_left as usize;
    for seg in &aln.segs {
        let nd = &nodes[seg.node_id as usize];
        let csg0 = (nd.gene_seq_offset + seg.node_offset) as usize;
        if seg.indels == 0 && seg.ref_len == seg.read_len && seg.mismatches > 0 {
            for i in 0..(seg.ref_len as usize) {
                let rb = gene_seq[csg0 + i];
                let (qb, q) = or.base_and_q(rpos + i);
                if qb == rb || q < min_bq || qb == b'N' || rb == b'N' {
                    continue;
                }
                let ref_canon = if is_pos { rb } else { complement_base(rb) };
                let obs_canon = if is_pos { qb } else { complement_base(qb) };
                let Some(alt_2b) = encode_base_2bit(obs_canon) else {
                    continue;
                };
                let gpos = csg_to_genomic(nd, seg.node_offset + (i as u32), is_pos);
                let gkey = pack_genomic_key(chrom_id, gpos);
                if wasp_failed.contains(&gkey) {
                    continue;
                }
                let csg_pos = (csg0 + i) as u32;
                for &jk in &jncs {
                    let src_nd = &nodes[jk.src_node as usize];
                    let dst_nd = &nodes[jk.dst_node as usize];
                    let src_end = src_nd.gene_seq_offset + src_nd.len;
                    let dst_start = dst_nd.gene_seq_offset;
                    let signed_dist: i16 = if csg_pos < src_end {
                        -((src_end - csg_pos).min(300) as i16)
                    } else if csg_pos >= dst_start {
                        (csg_pos - dst_start).min(300) as i16
                    } else {
                        continue;
                    };
                    acc.cis_alt_jnc.record(
                        CisAltKey::new(gkey, alt_2b, jk),
                        signed_dist,
                        ref_canon,
                        frag_hash,
                    );
                }
            }
        } else if (seg.indels > 0 || seg.ref_len != seg.read_len)
            && seg.ref_len > 0
            && seg.read_len > 0
            && csg0 + (seg.ref_len as usize) <= gene_seq.len()
            && rpos + (seg.read_len as usize) <= seq.len()
        {
            let blocks = expand_gapped_seg_m_blocks(
                &seq[rpos..rpos + (seg.read_len as usize)],
                &gene_seq[csg0..csg0 + (seg.ref_len as usize)],
                GAPPED_SEG_GAP_MARGIN,
                gapped_scratch,
            );
            for (q_off, ref_off, blen) in blocks {
                for k in 0..blen {
                    let rb = gene_seq[csg0 + ref_off + k];
                    let (qb, q) = or.base_and_q(rpos + q_off + k);
                    if qb == rb || q < min_bq || qb == b'N' || rb == b'N' {
                        continue;
                    }
                    let ref_canon = if is_pos { rb } else { complement_base(rb) };
                    let obs_canon = if is_pos { qb } else { complement_base(qb) };
                    let Some(alt_2b) = encode_base_2bit(obs_canon) else {
                        continue;
                    };
                    let gpos =
                        csg_to_genomic(nd, seg.node_offset + ((ref_off + k) as u32), is_pos);
                    let gkey = pack_genomic_key(chrom_id, gpos);
                    if wasp_failed.contains(&gkey) {
                        continue;
                    }
                    let csg_pos = (csg0 + ref_off + k) as u32;
                    for &jk in &jncs {
                        let src_nd = &nodes[jk.src_node as usize];
                        let dst_nd = &nodes[jk.dst_node as usize];
                        let src_end = src_nd.gene_seq_offset + src_nd.len;
                        let dst_start = dst_nd.gene_seq_offset;
                        let signed_dist: i16 = if csg_pos < src_end {
                            -((src_end - csg_pos).min(300) as i16)
                        } else if csg_pos >= dst_start {
                            (csg_pos - dst_start).min(300) as i16
                        } else {
                            continue;
                        };
                        acc.cis_alt_jnc.record(
                            CisAltKey::new(gkey, alt_2b, jk),
                            signed_dist,
                            ref_canon,
                            frag_hash,
                        );
                    }
                }
            }
        }
        rpos += seg.read_len as usize;
    }
}

fn orient_seq_and_qual<'a>(
    raw_seq: &'a [u8],
    raw_qual: &'a [u8],
    read_is_sense: bool,
    seq_buf: &'a mut Vec<u8>,
    qual_buf: &'a mut Vec<u8>,
) -> (&'a [u8], &'a [u8]) {
    if read_is_sense {
        let s = if is_clean_upper_acgt(raw_seq) {
            raw_seq
        } else {
            seq_buf.clear();
            append_normalized(raw_seq, seq_buf);
            seq_buf.as_slice()
        };
        (s, raw_qual)
    } else {
        seq_buf.clear();
        append_revcomp_normalized(raw_seq, seq_buf);
        qual_buf.clear();
        qual_buf.extend(raw_qual.iter().rev().copied());
        (seq_buf.as_slice(), qual_buf.as_slice())
    }
}

#[allow(clippy::too_many_arguments)]
fn record_indel_hit(
    key: IndelKey,
    mean_bq: u8,
    end_dist: u32,
    homopolymer_len: u8,
    is_fwd_orient: bool,
    frag_hash: u32,
    overlapping_gene_tie: bool,
    min_bq: u8,
    indel_obs: &mut FxHashMap<IndelKey, IndelObs>,
) {
    if mean_bq < min_bq {
        return;
    }
    let entry = indel_obs.entry(key).or_default();
    entry.alt_cnt = entry.alt_cnt.saturating_add(1);
    if is_fwd_orient {
        entry.alt_fwd = entry.alt_fwd.saturating_add(1);
    } else {
        entry.alt_rev = entry.alt_rev.saturating_add(1);
    }
    entry.alt_bq_sum = entry.alt_bq_sum.saturating_add(mean_bq as u32);
    entry.alt_end_dist_sum = entry.alt_end_dist_sum.saturating_add(end_dist);
    entry.alt_starts.record(frag_hash);
    entry.homopolymer_len = entry.homopolymer_len.max(homopolymer_len);
    if overlapping_gene_tie {
        entry.overlapping_gene_obs = entry.overlapping_gene_obs.saturating_add(1);
    }
}

/// Record clean soft-clips from an aligned mate into `clip_clusters` for downstream
/// long-ITD (`>= 15 bp`) and `±20 bp` intronic splice-flank (`>= 8 bp` at exon boundaries,
/// snapping `1..=6 bp` alignment bleed across splice junctions cleanly back to the exon edge).
#[allow(clippy::too_many_arguments)]
fn record_alignment_clips(
    idx: &MmapIndex,
    aln: &ReadAlignment,
    oseq: &[u8],
    oqual: &[u8],
    is_fwd: bool,
    frag_hash: u32,
    min_bq: u8,
    clip_clusters: &mut FxHashMap<ClipBreakKey, ClipCluster>,
) {
    let sl = aln.soft_left as usize;
    let sr = aln.soft_right as usize;
    if (sl < MIN_BOUNDARY_CLIP_LEN && sr < MIN_BOUNDARY_CLIP_LEN) || aln.segs.is_empty() {
        return;
    }
    let nodes = idx.gene_nodes(aln.gene_id);
    let record_one = |clusters: &mut FxHashMap<ClipBreakKey, ClipCluster>,
                      key: ClipBreakKey,
                      outward: &[u8],
                      mean_q: u8| {
        use std::collections::hash_map::Entry;
        match clusters.entry(key) {
            Entry::Occupied(mut o) => {
                o.get_mut()
                    .record_outward_clip(outward, mean_q, is_fwd, frag_hash);
            }
            Entry::Vacant(vac) => {
                vac.insert(ClipCluster::from_single_clip(
                    outward, mean_q, is_fwd, frag_hash,
                ));
            }
        }
    };

    if sr >= MIN_BOUNDARY_CLIP_LEN && sr < oseq.len() {
        let clip_s = oseq.len() - sr;
        let q_slice = &oqual[clip_s..];
        let q_sum: u32 = q_slice.iter().map(|&q| q.saturating_sub(33) as u32).sum();
        let mean_q = (q_sum / (q_slice.len().max(1) as u32)) as u8;
        if mean_q >= min_bq {
            let last = aln.segs.last().unwrap();
            let nd = &nodes[last.node_id as usize];
            let csg_break = nd.gene_seq_offset + last.node_offset + last.ref_len;
            let at_node_end = last.node_offset + last.ref_len == nd.len;

            if sr >= MIN_RESCUE_CLIP_LEN || at_node_end {
                record_one(
                    clip_clusters,
                    ClipBreakKey {
                        gene_id: aln.gene_id,
                        csg_pos: csg_break,
                        is_right_clip: true,
                    },
                    &oseq[clip_s..],
                    mean_q,
                );
            }

            // Snap `1..=MAX_BOUNDARY_BLEED_BP` bleed past a donor exon boundary back to the exact
            // exon end, prepending those bled bases so `outward[0]` aligns to intronic `+1`.
            let bleed_len = last.ref_len as usize;
            if aln.segs.len() >= 2
                && last.node_offset == 0
                && bleed_len > 0
                && bleed_len <= MAX_BOUNDARY_BLEED_BP
                && bleed_len <= clip_s
            {
                let prev = &aln.segs[aln.segs.len() - 2];
                let prev_nd = &nodes[prev.node_id as usize];
                if prev.node_offset + prev.ref_len == prev_nd.len {
                    let bnd_csg = prev_nd.gene_seq_offset + prev_nd.len;
                    record_one(
                        clip_clusters,
                        ClipBreakKey {
                            gene_id: aln.gene_id,
                            csg_pos: bnd_csg,
                            is_right_clip: true,
                        },
                        &oseq[clip_s - bleed_len..],
                        mean_q,
                    );
                }
            } else if !at_node_end
                && last.node_id > 0
                && (last.node_offset + last.ref_len) as usize <= MAX_BOUNDARY_BLEED_BP
            {
                let bleed = (last.node_offset + last.ref_len) as usize;
                if bleed > 0 && bleed <= clip_s {
                    let prev_nd = &nodes[(last.node_id - 1) as usize];
                    let bnd_csg = prev_nd.gene_seq_offset + prev_nd.len;
                    if bnd_csg == nd.gene_seq_offset {
                        record_one(
                            clip_clusters,
                            ClipBreakKey {
                                gene_id: aln.gene_id,
                                csg_pos: bnd_csg,
                                is_right_clip: true,
                            },
                            &oseq[clip_s - bleed..],
                            mean_q,
                        );
                    }
                }
            }
        }
    }

    if sl >= MIN_BOUNDARY_CLIP_LEN && sl < oseq.len() {
        let q_slice = &oqual[..sl];
        let q_sum: u32 = q_slice.iter().map(|&q| q.saturating_sub(33) as u32).sum();
        let mean_q = (q_sum / (q_slice.len().max(1) as u32)) as u8;
        if mean_q >= min_bq {
            let first = &aln.segs[0];
            let nd = &nodes[first.node_id as usize];
            let csg_break = nd.gene_seq_offset + first.node_offset;
            let at_node_start = first.node_offset == 0;

            if sl >= MIN_RESCUE_CLIP_LEN || at_node_start {
                let take_n = sl.min(MAX_RESCUE_CLIP_LEN);
                let mut rev_out = [0u8; MAX_RESCUE_CLIP_LEN];
                for (d, slot) in rev_out.iter_mut().take(take_n).enumerate() {
                    *slot = oseq[sl - 1 - d];
                }
                record_one(
                    clip_clusters,
                    ClipBreakKey {
                        gene_id: aln.gene_id,
                        csg_pos: csg_break,
                        is_right_clip: false,
                    },
                    &rev_out[..take_n],
                    mean_q,
                );
            }

            // Snap `1..=MAX_BOUNDARY_BLEED_BP` bleed before an acceptor exon boundary back to the
            // exact exon start, prepending those bled bases so `outward[0]` aligns to intronic `-1`.
            let bleed_len = first.ref_len as usize;
            if aln.segs.len() >= 2
                && first.node_offset + first.ref_len == nd.len
                && bleed_len > 0
                && bleed_len <= MAX_BOUNDARY_BLEED_BP
                && sl + bleed_len <= oseq.len()
            {
                let next = &aln.segs[1];
                let next_nd = &nodes[next.node_id as usize];
                if next.node_offset == 0 {
                    let bnd_csg = next_nd.gene_seq_offset;
                    let snap_sl = sl + bleed_len;
                    let take_n = snap_sl.min(MAX_RESCUE_CLIP_LEN);
                    let mut rev_out = [0u8; MAX_RESCUE_CLIP_LEN];
                    for (d, slot) in rev_out.iter_mut().take(take_n).enumerate() {
                        *slot = oseq[snap_sl - 1 - d];
                    }
                    record_one(
                        clip_clusters,
                        ClipBreakKey {
                            gene_id: aln.gene_id,
                            csg_pos: bnd_csg,
                            is_right_clip: false,
                        },
                        &rev_out[..take_n],
                        mean_q,
                    );
                }
            } else if !at_node_start
                && (first.node_id as usize) + 1 < nodes.len()
                && (nd.len.saturating_sub(first.node_offset)) as usize <= MAX_BOUNDARY_BLEED_BP
            {
                let bleed = (nd.len.saturating_sub(first.node_offset)) as usize;
                if bleed > 0 && sl + bleed <= oseq.len() {
                    let next_nd = &nodes[(first.node_id as usize) + 1];
                    let bnd_csg = next_nd.gene_seq_offset;
                    if bnd_csg == nd.gene_seq_offset + nd.len {
                        let snap_sl = sl + bleed;
                        let take_n = snap_sl.min(MAX_RESCUE_CLIP_LEN);
                        let mut rev_out = [0u8; MAX_RESCUE_CLIP_LEN];
                        for (d, slot) in rev_out.iter_mut().take(take_n).enumerate() {
                            *slot = oseq[snap_sl - 1 - d];
                        }
                        record_one(
                            clip_clusters,
                            ClipBreakKey {
                                gene_id: aln.gene_id,
                                csg_pos: bnd_csg,
                                is_right_clip: false,
                            },
                            &rev_out[..take_n],
                            mean_q,
                        );
                    }
                }
            }
        }
    }
}

/// Path A: Realign mapped paired-end mates that carry gapped segments or `>= 8 bp` soft-clips,
/// deduplicating identical canonical indels across R1 and R2 on the same fragment.
#[allow(clippy::too_many_arguments)]
fn record_mapped_pair_indels(
    idx: &MmapIndex,
    pa: &PairedAlignment,
    overlapping_gene_tie: bool,
    r1_raw: &[u8],
    r1_qual: &[u8],
    r2_raw: &[u8],
    r2_qual: &[u8],
    cfg: &AlignConfig,
    min_bq: u8,
    acc: &mut ChunkAccum,
    chunk_clips: &mut FxHashMap<ClipBreakKey, ClipCluster>,
    indel_scratch: &mut IndelScratch,
    seq_buf: &mut Vec<u8>,
    qual_buf: &mut Vec<u8>,
) {
    let need_5p = alignment_needs_indel_realign(&pa.mate_5p);
    let need_3p = alignment_needs_indel_realign(&pa.mate_3p);
    if !need_5p && !need_3p {
        return;
    }
    let gene_id = pa.gene_id;
    let is_pos_strand = idx.genes()[gene_id as usize].is_pos_strand();
    let is_fwd_orient = pa.r1_is_5p == is_pos_strand;
    let frag_hash = pa
        .mate_5p
        .start_offset_in_first_node()
        .wrapping_mul(0x9E37_79B1)
        ^ pa.mate_3p.end_offset_in_last_node().rotate_left(16);

    let (raw_5p, q_5p, raw_3p, q_3p) = if pa.r1_is_5p {
        (r1_raw, r1_qual, r2_raw, r2_qual)
    } else {
        (r2_raw, r2_qual, r1_raw, r1_qual)
    };

    let mut seen_keys: SmallVec<[IndelKey; 2]> = SmallVec::new();

    if need_5p {
        let (oseq, oqual) =
            orient_seq_and_qual(raw_5p, q_5p, pa.mate_5p.read_is_sense, seq_buf, qual_buf);
        record_alignment_clips(
            idx,
            &pa.mate_5p,
            oseq,
            oqual,
            is_fwd_orient,
            frag_hash,
            min_bq,
            chunk_clips,
        );
        if let Some((nid, noff, rpos)) = anchor_from_alignment(&pa.mate_5p) {
            if let Some((_, hits)) = realign_oriented_read_for_indels(
                idx,
                gene_id,
                nid,
                noff,
                rpos,
                oseq,
                oqual,
                cfg,
                indel_scratch,
            ) {
                for h in hits {
                    if !seen_keys.contains(&h.key) {
                        seen_keys.push(h.key.clone());
                        record_indel_hit(
                            h.key,
                            h.mean_bq,
                            h.end_dist,
                            h.homopolymer_len,
                            is_fwd_orient,
                            frag_hash,
                            overlapping_gene_tie,
                            min_bq,
                            &mut acc.indel_obs,
                        );
                    }
                }
            }
        }
    }

    if need_3p {
        let (oseq, oqual) =
            orient_seq_and_qual(raw_3p, q_3p, pa.mate_3p.read_is_sense, seq_buf, qual_buf);
        record_alignment_clips(
            idx,
            &pa.mate_3p,
            oseq,
            oqual,
            is_fwd_orient,
            frag_hash,
            min_bq,
            chunk_clips,
        );
        if let Some((nid, noff, rpos)) = anchor_from_alignment(&pa.mate_3p) {
            if let Some((_, hits)) = realign_oriented_read_for_indels(
                idx,
                gene_id,
                nid,
                noff,
                rpos,
                oseq,
                oqual,
                cfg,
                indel_scratch,
            ) {
                for h in hits {
                    if !seen_keys.contains(&h.key) {
                        seen_keys.push(h.key.clone());
                        record_indel_hit(
                            h.key,
                            h.mean_bq,
                            h.end_dist,
                            h.homopolymer_len,
                            is_fwd_orient,
                            frag_hash,
                            overlapping_gene_tie,
                            min_bq,
                            &mut acc.indel_obs,
                        );
                    }
                }
            }
        }
    }
}

/// Path B: Rescue `Unmapped` PE pairs carrying mid-read `15-36 bp` indels (e.g., *EGFR* `E746_A750del`
/// on 101 bp reads) using fresh `scratch.seed.gene_candidates` + `scratch.seed_r2.gene_candidates`.
#[allow(clippy::too_many_arguments)]
fn rescue_unmapped_pair_indels(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    scratch: &AlignScratch,
    r1_raw: &[u8],
    r1_qual: &[u8],
    r2_raw: &[u8],
    r2_qual: &[u8],
    cfg: &AlignConfig,
    min_bq: u8,
    acc: &mut ChunkAccum,
    chunk_clips: &mut FxHashMap<ClipBreakKey, ClipCluster>,
    indel_scratch: &mut IndelScratch,
    seq_buf: &mut Vec<u8>,
    qual_buf: &mut Vec<u8>,
) {
    // Require a clear concordant gene candidate with >= 2 seed hits on at least one mate
    let cands1 = &scratch.seed.gene_candidates;
    let cands2 = &scratch.seed_r2.gene_candidates;
    if cands1.is_empty() && cands2.is_empty() {
        return;
    }

    type Anchor3 = (u16, u32, u32);
    // Find best concordant `(gene_id, r1_sense)` across cands1 & cands2 (or strong unique single-mate >= 4 hits)
    let mut chosen: Option<(u32, bool, Option<Anchor3>, Option<Anchor3>)> = None;

    for c1 in cands1.iter().take(4) {
        let gid = c1.gene_id();
        let r1_sense = c1.read_is_sense();
        let want_r2_sense = if cfg.pair_is_rc { !r1_sense } else { r1_sense };
        if let Some(c2) = cands2
            .iter()
            .take(6)
            .find(|c| c.gene_id() == gid && c.read_is_sense() == want_r2_sense)
        {
            if c1.hit_count() + c2.hit_count() >= 4 {
                let a1 = scratch.seed.candidate_anchors(c1).find_map(|a| match a {
                    GeneAnchor::CsgNode {
                        node_id,
                        node_offset,
                        oriented_read_pos,
                    } => Some((node_id, node_offset, oriented_read_pos)),
                    GeneAnchor::AnnoJunction { .. } => None,
                });
                let a2 = scratch.seed_r2.candidate_anchors(c2).find_map(|a| match a {
                    GeneAnchor::CsgNode {
                        node_id,
                        node_offset,
                        oriented_read_pos,
                    } => Some((node_id, node_offset, oriented_read_pos)),
                    GeneAnchor::AnnoJunction { .. } => None,
                });
                if a1.is_some() || a2.is_some() {
                    chosen = Some((gid, r1_sense, a1, a2));
                    break;
                }
            }
        }
    }

    // Fallback: if no concordant 2-mate seed pair matched, allow a strong unique single-mate
    // candidate (>= 4 minimizer hits and >= 2x runner-up hits) to rescue mid-read indels.
    if chosen.is_none() {
        let pick_unique = |cands: &[langur_core::align::seed::GeneCandidate],
                           seed_s: &langur_core::align::seed::SeedScratch|
         -> Option<(u32, bool, Anchor3)> {
            let top = cands.first()?;
            if top.hit_count() < 4 {
                return None;
            }
            if let Some(second) = cands.get(1) {
                if second.hit_count().saturating_mul(2) > top.hit_count() {
                    return None;
                }
            }
            let anc = seed_s.candidate_anchors(top).find_map(|a| match a {
                GeneAnchor::CsgNode {
                    node_id,
                    node_offset,
                    oriented_read_pos,
                } => Some((node_id, node_offset, oriented_read_pos)),
                GeneAnchor::AnnoJunction { .. } => None,
            })?;
            Some((top.gene_id(), top.read_is_sense(), anc))
        };
        if let Some((gid, s1, a1)) = pick_unique(cands1, &scratch.seed) {
            chosen = Some((gid, s1, Some(a1), None));
        } else if let Some((gid, s2, a2)) = pick_unique(cands2, &scratch.seed_r2) {
            let r1_sense = if cfg.pair_is_rc { !s2 } else { s2 };
            chosen = Some((gid, r1_sense, None, Some(a2)));
        }
    }

    let Some((gene_id, r1_sense, anc1, anc2)) = chosen else {
        return;
    };
    let g = &idx.genes()[gene_id as usize];
    let node_base = g.node_offset as usize;
    // Conservative pseudogene guard on Unmapped rescues: skip if anchor node touches a decoy
    if let Some((nid, _, _)) = anc1 {
        if decoy_mask.node_has_decoy[node_base + (nid as usize)] {
            return;
        }
    }
    if let Some((nid, _, _)) = anc2 {
        if decoy_mask.node_has_decoy[node_base + (nid as usize)] {
            return;
        }
    }

    let is_pos_strand = g.is_pos_strand();
    let is_fwd_orient = r1_sense == is_pos_strand;
    let r2_sense = if cfg.pair_is_rc { !r1_sense } else { r1_sense };
    let frag_hash = anc1.map(|a| a.1).unwrap_or(0).wrapping_mul(0x9E37_79B1)
        ^ anc2.map(|a| a.1).unwrap_or(0).rotate_left(16);

    let mut seen_keys: SmallVec<[IndelKey; 2]> = SmallVec::new();
    let min_rescue_r1 = ((r1_raw.len() as f32) * (cfg.match_score as f32) * 0.68).floor() as i32;
    let min_rescue_r2 = ((r2_raw.len() as f32) * (cfg.match_score as f32) * 0.68).floor() as i32;

    if let Some((nid, noff, rpos)) = anc1 {
        let (oseq, oqual) = orient_seq_and_qual(r1_raw, r1_qual, r1_sense, seq_buf, qual_buf);
        let mut rescued_gotoh = false;
        if let Some((sc, hits)) = realign_oriented_read_for_indels_min_score(
            idx,
            gene_id,
            nid,
            noff,
            rpos,
            oseq,
            oqual,
            cfg,
            Some(min_rescue_r1),
            indel_scratch,
        ) {
            if sc >= min_rescue_r1 {
                rescued_gotoh = true;
                for h in hits {
                    if !seen_keys.contains(&h.key) {
                        seen_keys.push(h.key.clone());
                        record_indel_hit(
                            h.key,
                            h.mean_bq,
                            h.end_dist,
                            h.homopolymer_len,
                            is_fwd_orient,
                            frag_hash,
                            false,
                            min_bq,
                            &mut acc.indel_obs,
                        );
                    }
                }
            }
        }
        if !rescued_gotoh {
            record_seeded_unmapped_clip(
                idx,
                gene_id,
                nid,
                noff,
                rpos,
                oseq,
                oqual,
                is_fwd_orient,
                frag_hash,
                min_bq,
                chunk_clips,
            );
        }
    }
    if let Some((nid, noff, rpos)) = anc2 {
        let (oseq, oqual) = orient_seq_and_qual(r2_raw, r2_qual, r2_sense, seq_buf, qual_buf);
        let mut rescued_gotoh = false;
        if let Some((sc, hits)) = realign_oriented_read_for_indels_min_score(
            idx,
            gene_id,
            nid,
            noff,
            rpos,
            oseq,
            oqual,
            cfg,
            Some(min_rescue_r2),
            indel_scratch,
        ) {
            if sc >= min_rescue_r2 {
                rescued_gotoh = true;
                for h in hits {
                    if !seen_keys.contains(&h.key) {
                        seen_keys.push(h.key.clone());
                        record_indel_hit(
                            h.key,
                            h.mean_bq,
                            h.end_dist,
                            h.homopolymer_len,
                            is_fwd_orient,
                            frag_hash,
                            false,
                            min_bq,
                            &mut acc.indel_obs,
                        );
                    }
                }
            }
        }
        if !rescued_gotoh {
            record_seeded_unmapped_clip(
                idx,
                gene_id,
                nid,
                noff,
                rpos,
                oseq,
                oqual,
                is_fwd_orient,
                frag_hash,
                min_bq,
                chunk_clips,
            );
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn record_mapped_single_indels(
    idx: &MmapIndex,
    aln: &ReadAlignment,
    overlapping_gene_tie: bool,
    raw_seq: &[u8],
    raw_qual: &[u8],
    cfg: &AlignConfig,
    min_bq: u8,
    acc: &mut ChunkAccum,
    chunk_clips: &mut FxHashMap<ClipBreakKey, ClipCluster>,
    indel_scratch: &mut IndelScratch,
    seq_buf: &mut Vec<u8>,
    qual_buf: &mut Vec<u8>,
) {
    if !alignment_needs_indel_realign(aln) {
        return;
    }
    let Some((nid, noff, rpos)) = anchor_from_alignment(aln) else {
        return;
    };
    let gene_id = aln.gene_id;
    let is_pos_strand = idx.genes()[gene_id as usize].is_pos_strand();
    let is_fwd_orient = aln.read_is_sense == is_pos_strand;
    let frag_hash = aln.start_offset_in_first_node().wrapping_mul(0x9E37_79B1)
        ^ aln.end_offset_in_last_node().rotate_left(16);
    let (oseq, oqual) = orient_seq_and_qual(raw_seq, raw_qual, aln.read_is_sense, seq_buf, qual_buf);
    record_alignment_clips(
        idx,
        aln,
        oseq,
        oqual,
        is_fwd_orient,
        frag_hash,
        min_bq,
        chunk_clips,
    );
    if let Some((_, hits)) = realign_oriented_read_for_indels(
        idx,
        gene_id,
        nid,
        noff,
        rpos,
        oseq,
        oqual,
        cfg,
        indel_scratch,
    ) {
        for h in hits {
            record_indel_hit(
                h.key,
                h.mean_bq,
                h.end_dist,
                h.homopolymer_len,
                is_fwd_orient,
                frag_hash,
                overlapping_gene_tie,
                min_bq,
                &mut acc.indel_obs,
            );
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn rescue_unmapped_single_indels(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    scratch: &AlignScratch,
    raw_seq: &[u8],
    raw_qual: &[u8],
    cfg: &AlignConfig,
    min_bq: u8,
    acc: &mut ChunkAccum,
    chunk_clips: &mut FxHashMap<ClipBreakKey, ClipCluster>,
    indel_scratch: &mut IndelScratch,
    seq_buf: &mut Vec<u8>,
    qual_buf: &mut Vec<u8>,
) {
    let Some(top) = scratch.seed.gene_candidates.first() else {
        return;
    };
    if top.hit_count() < 3 {
        return;
    }
    if let Some(second) = scratch.seed.gene_candidates.get(1) {
        if second.gene_id() != top.gene_id() && second.hit_count() * 2 > top.hit_count() {
            return;
        }
    }
    let Some((nid, noff, rpos)) = scratch.seed.candidate_anchors(top).find_map(|a| match a {
        GeneAnchor::CsgNode {
            node_id,
            node_offset,
            oriented_read_pos,
        } => Some((node_id, node_offset, oriented_read_pos)),
        GeneAnchor::AnnoJunction { .. } => None,
    }) else {
        return;
    };
    let gene_id = top.gene_id();
    let g = &idx.genes()[gene_id as usize];
    if decoy_mask.node_has_decoy[(g.node_offset as usize) + (nid as usize)] {
        return;
    }
    let is_fwd_orient = top.read_is_sense() == g.is_pos_strand();
    let frag_hash = noff.wrapping_mul(0x9E37_79B1) ^ (rpos.rotate_left(16));
    let min_rescue = ((raw_seq.len() as f32) * (cfg.match_score as f32) * 0.68).floor() as i32;
    let (oseq, oqual) = orient_seq_and_qual(raw_seq, raw_qual, top.read_is_sense(), seq_buf, qual_buf);
    let mut rescued_gotoh = false;
    if let Some((sc, hits)) = realign_oriented_read_for_indels_min_score(
        idx,
        gene_id,
        nid,
        noff,
        rpos,
        oseq,
        oqual,
        cfg,
        Some(min_rescue),
        indel_scratch,
    ) {
        if sc >= min_rescue {
            rescued_gotoh = true;
            for h in hits {
                record_indel_hit(
                    h.key,
                    h.mean_bq,
                    h.end_dist,
                    h.homopolymer_len,
                    is_fwd_orient,
                    frag_hash,
                    false,
                    min_bq,
                    &mut acc.indel_obs,
                );
            }
        }
    }
    if !rescued_gotoh {
        record_seeded_unmapped_clip(
            idx,
            gene_id,
            nid,
            noff,
            rpos,
            oseq,
            oqual,
            is_fwd_orient,
            frag_hash,
            min_bq,
            chunk_clips,
        );
    }
}

/// Reusable per-worker state persisted across all streamed chunks on one Rayon thread.
pub(crate) struct WorkerState {
    acc: ChunkAccum,
    chunk_clips: FxHashMap<ClipBreakKey, ClipCluster>,
    scratch: AlignScratch,
    indel_scratch: IndelScratch,
    wasp_scratch: WaspFlipScratch,
    gapped_scratch: GappedCigarScratch,
    buf_a: Vec<u8>,
    buf_b: Vec<u8>,
    xspec_k25_buf: Vec<(u64, u64, u32)>,
    chunks_processed: usize,
}

impl WorkerState {
    pub(crate) fn new(
        align_cfg: &AlignConfig,
        num_fp_snps: usize,
        num_microbial_taxa: usize,
    ) -> Self {
        Self {
            acc: ChunkAccum::new(num_fp_snps, num_microbial_taxa),
            chunk_clips: FxHashMap::default(),
            scratch: AlignScratch::new(align_cfg),
            indel_scratch: IndelScratch::default(),
            wasp_scratch: WaspFlipScratch::default(),
            gapped_scratch: GappedCigarScratch::default(),
            buf_a: Vec::with_capacity(256),
            buf_b: Vec::with_capacity(256),
            xspec_k25_buf: Vec::with_capacity(64),
            chunks_processed: 0,
        }
    }

    pub(crate) fn finish_into(
        self,
        sharded: Option<&ShardedGlobalAccum>,
        worker_id: usize,
    ) -> Option<ChunkAccum> {
        let Self {
            acc,
            chunk_clips,
            scratch,
            indel_scratch,
            buf_a,
            buf_b,
            xspec_k25_buf,
            ..
        } = self;
        drop((chunk_clips, scratch, indel_scratch, buf_a, buf_b, xspec_k25_buf));
        if let Some(sh) = sharded {
            sh.flush_all_worker(acc, worker_id);
            None
        } else {
            Some(acc)
        }
    }
}

pub(crate) struct JointQuantChunkCtx<'a> {
    pub(crate) cfg: &'a QuantConfig,
    pub(crate) locked_primer: Option<&'a [f64]>,
    pub(crate) apa_idx: Option<&'a ApaIndex>,
    pub(crate) shard: QuantShard,
}

pub(crate) struct JointDiscoverPairedCtx<'a> {
    pub(crate) cfg: &'a DiscoverConfig,
    pub(crate) align_cfg1: &'a AlignConfig,
    pub(crate) align_cfg2: &'a AlignConfig,
    pub(crate) scratch: &'a mut AlignScratch,
    pub(crate) worker: &'a mut SinglePassDiscoverWorker,
}

pub(crate) struct JointDiscoverSingleCtx<'a> {
    pub(crate) cfg: &'a DiscoverConfig,
    pub(crate) align_cfg: &'a AlignConfig,
    pub(crate) scratch: &'a mut AlignScratch,
    pub(crate) worker: &'a mut SinglePassDiscoverWorker,
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn process_paired_chunk(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    tracked: &TrackedSiteIndex,
    depths: &GeneDepthStore,
    microbial: Option<&MicrobialScreenIndex<'_>>,
    align_cfg: &AlignConfig,
    cfg: &ProfileConfig,
    c1: &QualFastqChunk,
    c2: &QualFastqChunk,
    ws: &mut WorkerState,
) {
    process_paired_chunk_with_joint(
        idx,
        decoy_mask,
        tracked,
        depths,
        microbial,
        align_cfg,
        cfg,
        c1,
        c2,
        ws,
        None,
        None,
    );
}

/// Decide whether an unmapped paired-end mate needs `collect_seeds_from_mins`
/// to repopulate independent per-mate `gene_candidates`, sorting `cands` in
/// place by `sort_key` whenever `align_paired_reads` already populated every
/// candidate that downstream indel rescue and fusion screening can observe.
#[inline]
fn prepare_unmapped_mate_candidates(
    seq_len: usize,
    s_n: u32,
    s_h: u32,
    other_h: u32,
    can_split: bool,
    max_cands: usize,
    cands: &mut [GeneCandidate],
) -> bool {
    let c_len = cands.len();
    // 1. All Pass-1 candidates (and their anchors) are already present from
    //    `align_paired_reads`: sorting in place reproduces `collect_seeds_from_mins`
    //    bit-identically with zero `.lidx` lookups.
    if c_len == s_n as usize {
        if c_len >= 2 && !cands.is_sorted_by_key(|c| c.sort_key) {
            cands.sort_unstable_by_key(|c| c.sort_key);
        }
        return false;
    }
    // 2. If split-fusion is impossible on this mate and `cands` is empty
    //    (`n_matched == 0`), only single-mate indel rescue (`>= 4`) or discordant
    //    spanning fusion (`>= 3` on both mates) can use this mate.
    if !can_split && c_len == 0 {
        return s_h >= 4 || (s_h >= 3 && other_h >= 3);
    }
    // 3. On reads > 85 bp with max hit count < 2 (`!can_split` already holds and
    //    `c_len > 0`): split fusion (`min_seed_hits = 2`), spanning (`>= 3`), and
    //    single-mate indel rescue (`>= 4`) are all impossible; only concordant
    //    2-mate indel rescue (`1 + >=3 >= 4`) can observe full candidate order.
    if seq_len > 85 && s_h < 2 {
        return other_h >= 3;
    }
    // 4. Partial-rescue completeness for `2 <= s_h <= 4` on reads > 85 bp:
    //    when `other_h < 4` and `max_cands >= 4`, `collect_paired_seeds_from_mins`
    //    already populated up to the top 4 candidates with `hit_count >= 2 &&
    //    2 * hit_count >= s_h` (every `hit_count >= 2` candidate in the top 4).
    //    If `1..4` candidates in `cands` have `hit_count >= 2`, then EVERY Pass-1
    //    candidate with `hit_count >= 2` is already present; as long as no 1-hit
    //    matched candidate could pair with `other_h == 3` in concordant indel
    //    rescue (`other_h < 3 || c_len == n_ge2`), sorting in place is exact.
    if seq_len > 85 && (2..=4).contains(&s_h) && other_h < 4 && max_cands >= 4 {
        let n_ge2 = cands.iter().filter(|c| c.hit_count() >= 2).count();
        if (1..4).contains(&n_ge2) && (other_h < 3 || c_len == n_ge2) {
            if c_len >= 2 && !cands.is_sorted_by_key(|c| c.sort_key) {
                cands.sort_unstable_by_key(|c| c.sort_key);
            }
            return false;
        }
    }
    true
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn process_paired_chunk_with_joint(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    tracked: &TrackedSiteIndex,
    depths: &GeneDepthStore,
    microbial: Option<&MicrobialScreenIndex<'_>>,
    align_cfg: &AlignConfig,
    cfg: &ProfileConfig,
    c1: &QualFastqChunk,
    c2: &QualFastqChunk,
    ws: &mut WorkerState,
    mut quant_ctx: Option<&mut JointQuantChunkCtx<'_>>,
    mut disc_ctx: Option<&mut JointDiscoverPairedCtx<'_>>,
) {
    let n = c1.len();
    ws.acc.total_reads += n as u64;
    for i in 0..n {
        let s1 = c1.seq(i);
        let q1 = c1.qual(i);
        let s2 = c2.seq(i);
        let q2 = c2.qual(i);
        ws.acc.read_len_sum += (s1.len() + s2.len()) as u64;

        let outcome = align_paired_reads(idx, s1, s2, align_cfg, &mut ws.scratch);
        if cfg.filter_xspecies || cfg.xeno_filter.is_some() {
            if let PairedAlignOutcome::Mapped(ref pairs) = outcome {
                if let Some(p0) = pairs.first() {
                    let mm5: u32 = p0.mate_5p.segs.iter().map(|s| s.mismatches).sum();
                    let mm3: u32 = p0.mate_3p.segs.iter().map(|s| s.mismatches).sum();
                    if mm5.saturating_add(mm3) >= 2
                        || p0.mate_5p.soft_left >= 8
                        || p0.mate_5p.soft_right >= 8
                        || p0.mate_3p.soft_left >= 8
                        || p0.mate_3p.soft_right >= 8
                    {
                        let hit = match (
                            cfg.filter_xspecies.then_some(microbial).flatten(),
                            cfg.xeno_filter.as_deref(),
                        ) {
                            (Some(ms), Some(xf))
                                if ms.k() == 25
                                    && ms.has_lann_kmers()
                                    && !xf.is_empty()
                                    && ms.stride_shift() == xf.header().stride_shift as u32 =>
                            {
                                let stride_mask = (1u64 << ms.stride_shift()) - 1;
                                ws.xspec_k25_buf.clear();
                                collect_sampled_k25_with_pos(
                                    s1,
                                    stride_mask,
                                    0,
                                    &mut ws.xspec_k25_buf,
                                );
                                collect_sampled_k25_with_pos(
                                    s2,
                                    stride_mask,
                                    1,
                                    &mut ws.xspec_k25_buf,
                                );
                                let hit_lann = ms.filter_mapped_cross_species_from_buf(
                                    &ws.xspec_k25_buf,
                                    &mut ws.acc.microbial,
                                );
                                hit_lann || xf.matches_sampled_k25_buf(&ws.xspec_k25_buf)
                            }
                            (ms_opt, xf_opt) => {
                                let hit_lann = ms_opt.is_some_and(|ms| {
                                    ms.filter_mapped_cross_species_pair(
                                        s1,
                                        s2,
                                        &mut ws.acc.microbial,
                                    )
                                });
                                hit_lann || xf_opt.is_some_and(|xf| xf.matches_pair(s1, s2))
                            }
                        };
                        if hit {
                            ws.acc.xspecies_filtered_reads += 1;
                            continue;
                        }
                    }
                }
            }
        }
        if let Some(qctx) = quant_ctx.as_deref_mut() {
            record_paired_outcome_into_shard(
                idx,
                &outcome,
                s1,
                s2,
                qctx.cfg,
                qctx.locked_primer,
                qctx.apa_idx,
                &mut qctx.shard,
                None,
            );
        }
        if let Some(dctx) = disc_ctx.as_deref_mut() {
            observe_paired_outcome_for_discover(
                idx,
                &outcome,
                s1,
                s2,
                dctx.cfg,
                dctx.align_cfg1,
                dctx.align_cfg2,
                Some((
                    ws.scratch.seed.pass1_gene_count,
                    ws.scratch.seed_r2.pass1_gene_count,
                )),
                dctx.scratch,
                dctx.worker,
            );
        }
        if let PairedAlignOutcome::Mapped(ref pairs) = outcome {
            ws.acc.mapped_reads += 1;
            record_paired_ec(pairs, &mut ws.acc);
        }

        match filter_paired_for_variants(
            idx,
            decoy_mask,
            outcome,
            s1,
            s2,
            align_cfg,
            cfg.paralog_margin,
            cfg.decoy_margin,
            &mut ws.scratch,
        ) {
            VariantFilterOutcome::Pass {
                primary,
                overlapping_gene_tie,
                wasp_risky_competitor,
            } => {
                ws.acc.variant_pass_reads += 1;
                if overlapping_gene_tie {
                    ws.acc.overlapping_gene_tie_reads += 1;
                }
                record_paired_pileup(
                    idx,
                    tracked,
                    depths,
                    &primary,
                    overlapping_gene_tie,
                    s1,
                    q1,
                    s2,
                    q2,
                    cfg.min_bq,
                    cfg.min_overlap_diff_q,
                    &mut ws.acc,
                    &mut ws.buf_a,
                    &mut ws.buf_b,
                    &mut ws.gapped_scratch,
                );
                let wasp_failed = verify_and_record_paired_wasp(
                    idx,
                    decoy_mask,
                    tracked,
                    depths,
                    &primary,
                    wasp_risky_competitor,
                    s1,
                    q1,
                    s2,
                    q2,
                    align_cfg,
                    cfg.paralog_margin,
                    cfg.decoy_margin,
                    cfg.min_bq,
                    cfg.min_overlap_diff_q,
                    &mut ws.scratch,
                    &mut ws.wasp_scratch,
                    &mut ws.gapped_scratch,
                );
                record_cis_junctions_for_pair(
                    idx,
                    tracked,
                    &wasp_failed,
                    &primary,
                    s1,
                    q1,
                    s2,
                    q2,
                    cfg.min_bq,
                    cfg.min_overlap_diff_q,
                    &mut ws.acc,
                    &mut ws.buf_a,
                    &mut ws.buf_b,
                    &mut ws.gapped_scratch,
                );
                record_mapped_pair_indels(
                    idx,
                    &primary,
                    overlapping_gene_tie,
                    s1,
                    q1,
                    s2,
                    q2,
                    align_cfg,
                    cfg.min_bq,
                    &mut ws.acc,
                    &mut ws.chunk_clips,
                    &mut ws.indel_scratch,
                    &mut ws.buf_a,
                    &mut ws.buf_b,
                );
                let (seq_5p, seq_3p) = if primary.r1_is_5p { (s1, s2) } else { (s2, s1) };
                if primary.mate_5p.soft_left >= 20
                    || primary.mate_5p.soft_right >= 20
                    || primary.mate_3p.soft_left >= 20
                    || primary.mate_3p.soft_right >= 20
                {
                    screen_clipped_mapped_pair_for_fusion(
                        idx,
                        decoy_mask,
                        &primary.mate_5p,
                        seq_5p,
                        &primary.mate_3p,
                        seq_3p,
                        align_cfg,
                        cfg.paralog_margin,
                        cfg.decoy_margin,
                        &mut ws.scratch,
                        &mut ws.buf_a,
                        &mut ws.acc.fusions,
                    );
                }
            }
            VariantFilterOutcome::ParalogAmbiguous => {
                ws.acc.paralog_filtered_reads += 1;
            }
            VariantFilterOutcome::DecoyAmbiguous => {
                ws.acc.decoy_filtered_reads += 1;
            }
            VariantFilterOutcome::Unmapped => {
                // Starting in `langur-core 1.6.1`, `align_paired_reads` intersects Pass-1 R1∩R2
                // before Pass-2 anchor building, so `gene_candidates` on discordant/fusion/unmapped
                // pairs omits non-intersecting partner genes (spanning pairs and split-fusion reads).
                // Use `pass1_gene_count`, `pass1_max_hits`, and already-populated `gene_candidates`
                // to skip `.lidx` re-probing (and downstream rescue/fusion calls) whenever no
                // downstream path can trigger or every observable candidate is already present.
                let k = idx.header().minimizer_k as usize;
                if s1.len() >= 12 && s2.len() >= 12 && (s1.len() >= k || s2.len() >= k) {
                    let s1_n = ws.scratch.seed.pass1_gene_count;
                    let s2_n = ws.scratch.seed_r2.pass1_gene_count;
                    let s1_h = ws.scratch.seed.pass1_max_hits;
                    let s2_h = ws.scratch.seed_r2.pass1_max_hits;
                    let can_indel = s1_h.saturating_add(s2_h) >= 4;
                    let can_split_r1 =
                        s1_n >= 2 && s1.len() >= 40 && (s1_h >= 2 || s1.len() <= 85);
                    let can_split_r2 =
                        s2_n >= 2 && s2.len() >= 40 && (s2_h >= 2 || s2.len() <= 85);
                    if can_indel || can_split_r1 || can_split_r2 {
                        let need_r1 = prepare_unmapped_mate_candidates(
                            s1.len(),
                            s1_n,
                            s1_h,
                            s2_h,
                            can_split_r1,
                            align_cfg.max_gene_candidates,
                            &mut ws.scratch.seed.gene_candidates,
                        );
                        let need_r2 = prepare_unmapped_mate_candidates(
                            s2.len(),
                            s2_n,
                            s2_h,
                            s1_h,
                            can_split_r2,
                            align_cfg.max_gene_candidates,
                            &mut ws.scratch.seed_r2.gene_candidates,
                        );
                        if need_r1 || need_r2 {
                            let (r1_s, r1_a, r2_s, r2_a) = match align_cfg.strand_mode {
                                StrandMode::ForwardFR => {
                                    if align_cfg.pair_is_rc {
                                        (true, false, false, true)
                                    } else {
                                        (true, false, true, false)
                                    }
                                }
                                StrandMode::ReverseRF => {
                                    if align_cfg.pair_is_rc {
                                        (false, true, true, false)
                                    } else {
                                        (false, true, false, true)
                                    }
                                }
                                StrandMode::Unstranded | StrandMode::Auto => {
                                    (true, true, true, true)
                                }
                            };
                            if need_r1 && need_r2 {
                                collect_seeds_from_mins_pair(
                                    idx,
                                    s1.len() as u32,
                                    r1_s,
                                    r1_a,
                                    s2.len() as u32,
                                    r2_s,
                                    r2_a,
                                    align_cfg.max_gene_candidates,
                                    &mut ws.scratch.seed,
                                    &mut ws.scratch.seed_r2,
                                );
                            } else if need_r1 {
                                collect_seeds_from_mins(
                                    idx,
                                    s1.len() as u32,
                                    r1_s,
                                    r1_a,
                                    align_cfg.max_gene_candidates,
                                    &mut ws.scratch.seed,
                                );
                            } else {
                                collect_seeds_from_mins(
                                    idx,
                                    s2.len() as u32,
                                    r2_s,
                                    r2_a,
                                    align_cfg.max_gene_candidates,
                                    &mut ws.scratch.seed_r2,
                                );
                            }
                        }
                        if !ws.scratch.seed.gene_candidates.is_empty()
                            || !ws.scratch.seed_r2.gene_candidates.is_empty()
                        {
                            if can_indel {
                                rescue_unmapped_pair_indels(
                                    idx,
                                    decoy_mask,
                                    &ws.scratch,
                                    s1,
                                    q1,
                                    s2,
                                    q2,
                                    align_cfg,
                                    cfg.min_bq,
                                    &mut ws.acc,
                                    &mut ws.chunk_clips,
                                    &mut ws.indel_scratch,
                                    &mut ws.buf_a,
                                    &mut ws.buf_b,
                                );
                            }
                            if can_split_r1 || can_split_r2 || (s1_h >= 3 && s2_h >= 3) {
                                screen_unmapped_pair_for_fusions(
                                    idx,
                                    decoy_mask,
                                    &mut ws.scratch,
                                    s1,
                                    s2,
                                    align_cfg,
                                    cfg.paralog_margin,
                                    cfg.decoy_margin,
                                    &mut ws.buf_a,
                                    &mut ws.acc.fusions,
                                );
                            }
                        }
                    }
                }
                if let Some(ms) = microbial {
                    if !ms.is_empty() {
                        ms.classify_pair(s1, s2, &mut ws.acc.microbial);
                    }
                }
            }
        }
    }
    if !ws.chunk_clips.is_empty() {
        flush_chunk_clips(&mut ws.chunk_clips, &mut ws.acc.clip_clusters);
    }
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn process_single_chunk(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    tracked: &TrackedSiteIndex,
    depths: &GeneDepthStore,
    microbial: Option<&MicrobialScreenIndex<'_>>,
    align_cfg: &AlignConfig,
    cfg: &ProfileConfig,
    ch: &QualFastqChunk,
    ws: &mut WorkerState,
) {
    process_single_chunk_with_joint(
        idx,
        decoy_mask,
        tracked,
        depths,
        microbial,
        align_cfg,
        cfg,
        ch,
        ws,
        None,
        None,
    );
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn process_single_chunk_with_joint(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    tracked: &TrackedSiteIndex,
    depths: &GeneDepthStore,
    microbial: Option<&MicrobialScreenIndex<'_>>,
    align_cfg: &AlignConfig,
    cfg: &ProfileConfig,
    ch: &QualFastqChunk,
    ws: &mut WorkerState,
    mut quant_ctx: Option<&mut JointQuantChunkCtx<'_>>,
    mut disc_ctx: Option<&mut JointDiscoverSingleCtx<'_>>,
) {
    let n = ch.len();
    ws.acc.total_reads += n as u64;
    for i in 0..n {
        let s = ch.seq(i);
        let q = ch.qual(i);
        ws.acc.read_len_sum += s.len() as u64;

        let outcome = align_single_read(idx, s, align_cfg, &mut ws.scratch);
        if cfg.filter_xspecies || cfg.xeno_filter.is_some() {
            if let SingleAlignOutcome::Mapped(ref alns) = outcome {
                if let Some(a0) = alns.first() {
                    let mm: u32 = a0.segs.iter().map(|seg| seg.mismatches).sum();
                    if mm >= 2 || a0.soft_left >= 8 || a0.soft_right >= 8 {
                        let hit = match (
                            cfg.filter_xspecies.then_some(microbial).flatten(),
                            cfg.xeno_filter.as_deref(),
                        ) {
                            (Some(ms), Some(xf))
                                if ms.k() == 25
                                    && ms.has_lann_kmers()
                                    && !xf.is_empty()
                                    && ms.stride_shift() == xf.header().stride_shift as u32 =>
                            {
                                let stride_mask = (1u64 << ms.stride_shift()) - 1;
                                ws.xspec_k25_buf.clear();
                                collect_sampled_k25_with_pos(
                                    s,
                                    stride_mask,
                                    0,
                                    &mut ws.xspec_k25_buf,
                                );
                                let hit_lann = ms.filter_mapped_cross_species_from_buf(
                                    &ws.xspec_k25_buf,
                                    &mut ws.acc.microbial,
                                );
                                hit_lann || xf.matches_sampled_k25_buf(&ws.xspec_k25_buf)
                            }
                            (ms_opt, xf_opt) => {
                                let hit_lann = ms_opt.is_some_and(|ms| {
                                    ms.filter_mapped_cross_species_single(s, &mut ws.acc.microbial)
                                });
                                hit_lann || xf_opt.is_some_and(|xf| xf.matches_single(s))
                            }
                        };
                        if hit {
                            ws.acc.xspecies_filtered_reads += 1;
                            continue;
                        }
                    }
                }
            }
        }
        if let Some(qctx) = quant_ctx.as_deref_mut() {
            record_single_outcome_into_shard(
                idx,
                &outcome,
                s,
                qctx.cfg,
                qctx.locked_primer,
                qctx.apa_idx,
                &mut qctx.shard,
                None,
            );
        }
        if let Some(dctx) = disc_ctx.as_deref_mut() {
            observe_single_outcome_for_discover(
                idx,
                &outcome,
                s,
                dctx.cfg,
                dctx.align_cfg,
                Some(ws.scratch.seed.pass1_gene_count),
                dctx.scratch,
                dctx.worker,
            );
        }
        if let SingleAlignOutcome::Mapped(ref alns) = outcome {
            ws.acc.mapped_reads += 1;
            record_single_ec(idx, alns, &mut ws.acc);
        }

        match filter_single_for_variants(
            idx,
            decoy_mask,
            outcome,
            s,
            align_cfg,
            cfg.paralog_margin,
            cfg.decoy_margin,
            &mut ws.scratch,
        ) {
            VariantFilterOutcome::Pass {
                primary,
                overlapping_gene_tie,
                wasp_risky_competitor,
            } => {
                ws.acc.variant_pass_reads += 1;
                if overlapping_gene_tie {
                    ws.acc.overlapping_gene_tie_reads += 1;
                }
                record_single_pileup(
                    idx,
                    tracked,
                    depths,
                    &primary,
                    overlapping_gene_tie,
                    s,
                    q,
                    cfg.min_bq,
                    &mut ws.acc,
                    &mut ws.buf_a,
                    &mut ws.gapped_scratch,
                );
                let wasp_failed = verify_and_record_single_wasp(
                    idx,
                    decoy_mask,
                    tracked,
                    depths,
                    &primary,
                    wasp_risky_competitor,
                    s,
                    q,
                    align_cfg,
                    cfg.paralog_margin,
                    cfg.decoy_margin,
                    cfg.min_bq,
                    &mut ws.scratch,
                    &mut ws.wasp_scratch,
                    &mut ws.gapped_scratch,
                );
                record_cis_junctions_for_single(
                    idx,
                    tracked,
                    &wasp_failed,
                    &primary,
                    s,
                    q,
                    cfg.min_bq,
                    &mut ws.acc,
                    &mut ws.buf_a,
                    &mut ws.gapped_scratch,
                );
                record_mapped_single_indels(
                    idx,
                    &primary,
                    overlapping_gene_tie,
                    s,
                    q,
                    align_cfg,
                    cfg.min_bq,
                    &mut ws.acc,
                    &mut ws.chunk_clips,
                    &mut ws.indel_scratch,
                    &mut ws.buf_a,
                    &mut ws.buf_b,
                );
                if primary.soft_left >= 20 || primary.soft_right >= 20 {
                    screen_clipped_mapped_read_for_fusion(
                        idx,
                        decoy_mask,
                        &primary,
                        s,
                        align_cfg,
                        cfg.paralog_margin,
                        cfg.decoy_margin,
                        &mut ws.scratch,
                        &mut ws.buf_a,
                        &mut ws.acc.fusions,
                    );
                }
            }
            VariantFilterOutcome::ParalogAmbiguous => {
                ws.acc.paralog_filtered_reads += 1;
            }
            VariantFilterOutcome::DecoyAmbiguous => {
                ws.acc.decoy_filtered_reads += 1;
            }
            VariantFilterOutcome::Unmapped => {
                rescue_unmapped_single_indels(
                    idx,
                    decoy_mask,
                    &ws.scratch,
                    s,
                    q,
                    align_cfg,
                    cfg.min_bq,
                    &mut ws.acc,
                    &mut ws.chunk_clips,
                    &mut ws.indel_scratch,
                    &mut ws.buf_a,
                    &mut ws.buf_b,
                );
                screen_unmapped_single_for_fusions(
                    idx,
                    decoy_mask,
                    &mut ws.scratch,
                    s,
                    align_cfg,
                    cfg.paralog_margin,
                    cfg.decoy_margin,
                    &mut ws.buf_a,
                    &mut ws.acc.fusions,
                );
                if let Some(ms) = microbial {
                    if !ms.is_empty() {
                        ms.classify_single(s, &mut ws.acc.microbial);
                    }
                }
            }
        }
    }
    if !ws.chunk_clips.is_empty() {
        flush_chunk_clips(&mut ws.chunk_clips, &mut ws.acc.clip_clusters);
    }
}

/// Run the single-pass zero-BAM Loris profiling engine on one sample (PE or SE),
/// overlapping background FASTQ gzip decompression with parallel Rayon alignment & indel rescue.
pub fn run_single_pass_profile(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    tracked: &TrackedSiteIndex,
    cfg: &ProfileConfig,
) -> Result<ProfileResult> {
    run_single_pass_profile_with_screen(idx, decoy_mask, tracked, None, cfg)
}

/// Run the single-pass zero-BAM Loris profiling engine with optional unmapped-read
/// Mycoplasma, viral, and cross-species contamination screening, returning an expanded `ProfileResult`.
pub fn run_single_pass_profile_with_screen(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    tracked: &TrackedSiteIndex,
    microbial: Option<&MicrobialScreenIndex<'_>>,
    cfg: &ProfileConfig,
) -> Result<ProfileResult> {
    let compact = run_single_pass_profile_compact(idx, decoy_mask, tracked, microbial, cfg)?;
    Ok(ProfileResult {
        total_reads: compact.total_reads,
        mapped_reads: compact.mapped_reads,
        variant_pass_reads: compact.variant_pass_reads,
        paralog_filtered_reads: compact.paralog_filtered_reads,
        decoy_filtered_reads: compact.decoy_filtered_reads,
        xspecies_filtered_reads: compact.xspecies_filtered_reads,
        overlapping_gene_tie_reads: compact.overlapping_gene_tie_reads,
        resolved_strand_mode: compact.resolved_strand_mode,
        mean_read_len: compact.mean_read_len,
        mean_frag_len: compact.mean_frag_len,
        elapsed_secs: compact.elapsed_secs,
        allele_obs: compact.allele_obs.into_expanded_map(),
        indel_obs: compact.indel_obs,
        jnc_reach: compact.jnc_reach,
        cis_alt_jnc: compact.cis_alt_jnc,
        cis_ref_jnc: compact.cis_ref_jnc,
        wasp_counts: compact.wasp_counts,
        clip_clusters: compact.clip_clusters,
        fp_counts: compact.fp_counts,
        microbial: compact.microbial,
        fusions: compact.fusions,
        depths: compact.depths,
        vbem: compact.vbem,
    })
}

/// Read-only sharded lookup over `CompactJncReachMap` shards, avoiding a ~28 MB assembled copy.
pub struct ShardedJncReach<'a> {
    shards: &'a [CompactJncReachMap],
}

impl JncReachLookup for ShardedJncReach<'_> {
    #[inline]
    fn is_jnc_empty(&self) -> bool {
        self.shards.iter().all(CompactJncReachMap::is_empty)
    }

    fn for_each_expressed_jnc(&self, min_frags: u32, mut f: impl FnMut(SpliceJncKey)) {
        for m in self.shards {
            m.for_each_expressed_jnc(min_frags, &mut f);
        }
    }

    #[inline]
    fn reach_at_dist(&self, key: &SpliceJncKey, signed_dist: i16) -> Option<u32> {
        match self.shards.len() {
            0 => None,
            1 => self.shards[0].reach_at_dist(key, signed_dist),
            _ => self.shards[shard_for_jnc(key)].reach_at_dist(key, signed_dist),
        }
    }
}

fn assemble_disjoint_vec<K, V>(mut parts: Vec<FxHashMap<K, V>>) -> FxHashMap<K, V>
where
    K: Eq + Hash,
{
    if parts.len() == 1 {
        return parts.pop().unwrap();
    }
    let total: usize = parts.iter().map(FxHashMap::len).sum();
    let mut out = FxHashMap::with_capacity_and_hasher(total, Default::default());
    for m in parts {
        out.extend(m);
    }
    out
}

fn assemble_cis_alt_vec(mut parts: Vec<CompactCisAltMap>) -> CompactCisAltMap {
    if parts.len() == 1 {
        return parts.pop().unwrap();
    }
    let total_slots: usize = parts.iter().map(|p| p.slots.len()).sum();
    let total_multi: usize = parts.iter().map(|p| p.multi.len()).sum();
    let mut slots = FxHashMap::with_capacity_and_hasher(total_slots, Default::default());
    let mut multi = Vec::with_capacity(total_multi);
    for part in parts {
        let base = multi.len() as u64;
        multi.extend(part.multi);
        for (k, v) in part.slots {
            let mapped = if CompactCisAltMap::is_multi_val(v) {
                CompactCisAltMap::tag_multi_index((CompactCisAltMap::multi_index(v) as u64) + base)
            } else {
                v
            };
            slots.insert(k, mapped);
        }
    }
    CompactCisAltMap { slots, multi }
}

fn assemble_allele_obs_vec(mut parts: Vec<CompactAlleleObsMap>) -> CompactAlleleObsMap {
    if parts.len() == 1 {
        return parts.pop().unwrap();
    }
    let total_slots: usize = parts.iter().map(|p| p.slots.len()).sum();
    let total_multi: usize = parts.iter().map(|p| p.multi.len()).sum();
    let mut slots = FxHashMap::with_capacity_and_hasher(total_slots, Default::default());
    let mut multi = Vec::with_capacity(total_multi);
    for part in parts {
        let base = multi.len() as u64;
        multi.extend(part.multi);
        for (k, v) in part.slots {
            let mapped = if (v & MULTI_ALLELE_TAG) != 0 {
                MULTI_ALLELE_TAG | ((v & !MULTI_ALLELE_TAG) + base)
            } else {
                v
            };
            slots.insert(k, mapped);
        }
    }
    CompactAlleleObsMap { slots, multi }
}

/// Deferred per-shard accumulators from single-pass streaming so callers can release
/// streaming-only indices (`DecoyNodeMask`, `TrackedSiteIndex`, `MicrobialScreenIndex`),
/// assemble each map just-in-time for its consumer, query sharded `jnc_reach` in-place,
/// and solve `solve_cc_vbem` only after `microbial`, `fusions`, `cis_alt_jnc`, and `jnc_reach`
/// have been freed.
pub struct PendingPostPass {
    ec_shards: Vec<FxHashMap<SmallVec<[u32; 4]>, f64>>,
    fusion_spanning_shards: Vec<FxHashMap<(u32, u32), FusionSpanObs>>,
    fusion_splits_shards: Vec<FxHashMap<FusionSplitKey, FusionSplitObs>>,
    cis_alt_shards: Vec<CompactCisAltMap>,
    cis_ref_shards: Vec<CompactCisAltMap>,
    jnc_reach_shards: Vec<CompactJncReachMap>,
    allele_obs_shards: Vec<CompactAlleleObsMap>,
    indel_obs_shards: Vec<FxHashMap<IndelKey, IndelObs>>,
    clip_clusters_shards: Vec<FxHashMap<ClipBreakKey, ClipCluster>>,
    fld: Option<FragLenDist>,
    mean_read_len: f64,
    vbem_cfg: VbemConfig,
}

impl PendingPostPass {
    pub fn take_fusions(&mut self) -> FusionAccum {
        FusionAccum {
            spanning: assemble_disjoint_vec(std::mem::take(&mut self.fusion_spanning_shards)),
            splits: assemble_disjoint_vec(std::mem::take(&mut self.fusion_splits_shards)),
        }
    }

    pub fn take_allele_obs(&mut self) -> CompactAlleleObsMap {
        assemble_allele_obs_vec(std::mem::take(&mut self.allele_obs_shards))
    }

    pub fn take_cis_alt(&mut self) -> CompactCisAltMap {
        assemble_cis_alt_vec(std::mem::take(&mut self.cis_alt_shards))
    }

    pub fn take_cis_ref(&mut self) -> CompactCisAltMap {
        assemble_cis_alt_vec(std::mem::take(&mut self.cis_ref_shards))
    }

    pub fn jnc_reach_lookup(&self) -> ShardedJncReach<'_> {
        ShardedJncReach {
            shards: &self.jnc_reach_shards,
        }
    }

    pub fn drop_jnc_reach(&mut self) {
        self.jnc_reach_shards = Vec::new();
    }

    pub fn solve_vbem(&mut self, idx: &MmapIndex) -> VbemResult {
        let tx_eff_len: Vec<f64> = if let Some(ref fld) = self.fld {
            idx.transcripts()
                .iter()
                .map(|t| fld.effective_length(t.seq_len))
                .collect()
        } else {
            idx.transcripts()
                .iter()
                .map(|t| single_end_effective_length(t.seq_len, self.mean_read_len))
                .collect()
        };

        let ec_shards = std::mem::take(&mut self.ec_shards);
        let total_ecs: usize = ec_shards.iter().map(FxHashMap::len).sum();
        let mut ecs: Vec<(SmallVec<[u32; 4]>, f64)> = Vec::with_capacity(total_ecs);
        for m in ec_shards {
            ecs.extend(m);
        }
        if ecs.len() >= 2048 && rayon::current_num_threads() > 1 {
            ecs.par_sort_unstable_by(|a, b| a.0.cmp(&b.0));
        } else {
            ecs.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        }

        let vbem = solve_cc_vbem(idx, &ecs, tx_eff_len, &self.vbem_cfg, None);
        drop(ecs);
        vbem
    }

    pub fn take_indel_obs(&mut self) -> FxHashMap<IndelKey, IndelObs> {
        assemble_disjoint_vec(std::mem::take(&mut self.indel_obs_shards))
    }

    pub fn take_clip_clusters(&mut self) -> FxHashMap<ClipBreakKey, ClipCluster> {
        assemble_disjoint_vec(std::mem::take(&mut self.clip_clusters_shards))
    }

    /// Assemble all deferred shard maps (except `jnc_reach`, queried sharded in-place) into
    /// `profile` concurrently across Rayon workers.
    #[doc(hidden)]
    pub fn take_deferred_maps(&mut self, profile: &mut ProfileResult<CompactAlleleObsMap>) {
        let fusion_spanning_shards = std::mem::take(&mut self.fusion_spanning_shards);
        let fusion_splits_shards = std::mem::take(&mut self.fusion_splits_shards);
        let allele_obs_shards = std::mem::take(&mut self.allele_obs_shards);
        let cis_alt_shards = std::mem::take(&mut self.cis_alt_shards);
        let cis_ref_shards = std::mem::take(&mut self.cis_ref_shards);
        let indel_obs_shards = std::mem::take(&mut self.indel_obs_shards);
        let clip_clusters_shards = std::mem::take(&mut self.clip_clusters_shards);

        let ((clip_clusters, indel_obs), (allele_obs, ((cis_alt_jnc, cis_ref_jnc), fusions))) =
            rayon::join(
                || {
                    rayon::join(
                        || assemble_disjoint_vec(clip_clusters_shards),
                        || assemble_disjoint_vec(indel_obs_shards),
                    )
                },
                || {
                    rayon::join(
                        || assemble_allele_obs_vec(allele_obs_shards),
                        || {
                            rayon::join(
                                || {
                                    rayon::join(
                                        || assemble_cis_alt_vec(cis_alt_shards),
                                        || assemble_cis_alt_vec(cis_ref_shards),
                                    )
                                },
                                || FusionAccum {
                                    spanning: assemble_disjoint_vec(fusion_spanning_shards),
                                    splits: assemble_disjoint_vec(fusion_splits_shards),
                                },
                            )
                        },
                    )
                },
            );
        profile.clip_clusters = clip_clusters;
        profile.indel_obs = indel_obs;
        profile.allele_obs = allele_obs;
        profile.cis_alt_jnc = cis_alt_jnc;
        profile.cis_ref_jnc = cis_ref_jnc;
        profile.fusions = fusions;
    }

    pub fn finish_all(mut self, idx: &MmapIndex, profile: &mut ProfileResult<CompactAlleleObsMap>) {
        profile.vbem = self.solve_vbem(idx);
        profile.fusions = self.take_fusions();
        profile.indel_obs = self.take_indel_obs();
        profile.cis_alt_jnc = self.take_cis_alt();
        profile.cis_ref_jnc = self.take_cis_ref();
        profile.allele_obs = self.take_allele_obs();
        let jnc_shards = std::mem::take(&mut self.jnc_reach_shards);
        let total_jnc: usize = jnc_shards.iter().map(CompactJncReachMap::len).sum();
        let mut jnc_out = FxHashMap::with_capacity_and_hasher(total_jnc, Default::default());
        for m in jnc_shards {
            jnc_out.extend(m.into_expanded_map());
        }
        profile.jnc_reach = jnc_out;
        profile.clip_clusters = self.take_clip_clusters();
    }
}

fn empty_vbem_result() -> VbemResult {
    VbemResult {
        tx_counts: Vec::new(),
        tx_tpm: Vec::new(),
        gene_counts: Vec::new(),
        gene_tpm: Vec::new(),
        tx_eff_len: Vec::new(),
        num_components: 0,
        total_iters: 0,
    }
}

/// Run the single-pass zero-BAM Loris profiling engine retaining the compact singleton-inlined
/// `CompactAlleleObsMap` directly without expanding `FxHashMap<u64, AlleleObs>`.
pub fn run_single_pass_profile_compact(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    tracked: &TrackedSiteIndex,
    microbial: Option<&MicrobialScreenIndex<'_>>,
    cfg: &ProfileConfig,
) -> Result<ProfileResult<CompactAlleleObsMap>> {
    let t0 = Instant::now();
    let (mut profile, pending) =
        run_single_pass_profile_compact_deferred(idx, decoy_mask, tracked, microbial, cfg)?;
    pending.finish_all(idx, &mut profile);
    profile.elapsed_secs = t0.elapsed().as_secs_f64();
    Ok(profile)
}

/// Run the single-pass zero-BAM Loris profiling engine returning a skeleton `ProfileResult`
/// alongside a deferred [`PendingPostPass`] handle holding per-shard maps without premature assembly.
pub fn run_single_pass_profile_compact_deferred(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    tracked: &TrackedSiteIndex,
    microbial: Option<&MicrobialScreenIndex<'_>>,
    cfg: &ProfileConfig,
) -> Result<(ProfileResult<CompactAlleleObsMap>, PendingPostPass)> {
    let t0 = Instant::now();
    if cfg.interleaved && cfg.r2.is_some() {
        return Err(LorisError::InvalidParam(
            "cannot combine --interleaved with --r2".into(),
        ));
    }
    if cfg.r1 == Path::new("-") && cfg.r2.as_deref() == Some(Path::new("-")) {
        return Err(LorisError::InvalidParam(
            "cannot read both --r1 and --r2 from stdin ('-'); use --interleaved -1 - instead"
                .into(),
        ));
    }

    let depths = GeneDepthStore::new_with_wasp(idx, tracked.num_wasp_snps());
    let num_microbial_taxa = microbial.map(|m| m.num_taxa()).unwrap_or(0);
    let mut align_cfg = cfg.align.clone();
    align_cfg.allow_circ = false;

    let is_paired = cfg.r2.is_some() || cfg.interleaved;
    let n_threads = rayon::current_num_threads().max(1);
    let chunk_size = cfg.chunk_size.max(256);
    let pool_cap = (n_threads * 2).max(cfg.chunks_per_wave).max(4);
    let sharded = (n_threads > 1)
        .then(|| ShardedGlobalAccum::new(tracked.num_fp_snps, num_microbial_taxa));
    let sharded_ref = sharded.as_ref();

    let worker_accs: Vec<ChunkAccum> = if is_paired {
        let mut reader = if cfg.interleaved {
            PairedQualFastqReader::open_interleaved(&cfg.r1, cfg.force_gz)?
        } else {
            PairedQualFastqReader::open(
                &cfg.r1,
                cfg.r2.as_deref().expect("paired mode has r2"),
                cfg.force_gz,
            )?
        };
        let make_chunk = || {
            (
                QualFastqChunk::with_capacity(chunk_size),
                QualFastqChunk::with_capacity(chunk_size),
            )
        };

        let mut initial_chunks: Vec<(QualFastqChunk, QualFastqChunk)> = Vec::new();
        let mut eof_reached = false;
        if align_cfg.strand_mode == StrandMode::Auto {
            let mut buffered = 0usize;
            while buffered < AUTO_STRAND_PROBE_READS {
                let mut pair = make_chunk();
                reader.fill_chunks(&mut pair.0, &mut pair.1, chunk_size)?;
                if pair.0.is_empty() {
                    eof_reached = true;
                    break;
                }
                buffered += pair.0.len();
                initial_chunks.push(pair);
            }
        }

        if eof_reached {
            if initial_chunks.is_empty() {
                Vec::new()
            } else {
                if align_cfg.strand_mode == StrandMode::Auto {
                    align_cfg.strand_mode = probe_strand_paired(idx, &initial_chunks, &align_cfg);
                }
                let initial_queue = Mutex::new(VecDeque::from(initial_chunks));
                let align_cfg_ref = &align_cfg;
                rayon::broadcast(|ctx| {
                    let worker_id = ctx.index();
                    let mut state: Option<WorkerState> = None;
                    while let Some((c1, c2)) = initial_queue.lock().unwrap().pop_front() {
                        let ws = state.get_or_insert_with(|| {
                            WorkerState::new(
                                align_cfg_ref,
                                tracked.num_fp_snps,
                                num_microbial_taxa,
                            )
                        });
                        process_paired_chunk(
                            idx,
                            decoy_mask,
                            tracked,
                            &depths,
                            microbial,
                            align_cfg_ref,
                            cfg,
                            &c1,
                            &c2,
                            ws,
                        );
                        if let Some(sh) = sharded_ref {
                            sh.maybe_flush_worker(ws, worker_id);
                        }
                    }
                    state.and_then(|ws| ws.finish_into(sharded_ref, worker_id))
                })
                .into_iter()
                .flatten()
                .collect()
            }
        } else {
            let filled_q: BoundedWorkQueue<Result<(usize, (QualFastqChunk, QualFastqChunk))>> =
                BoundedWorkQueue::new(pool_cap);
            let pre_seed = pool_cap.saturating_sub(initial_chunks.len()).max(4);
            let free_cap = pool_cap.max(pre_seed);
            let free_q: BoundedWorkQueue<(QualFastqChunk, QualFastqChunk)> =
                BoundedWorkQueue::new(free_cap);
            for _ in 0..pre_seed {
                let _ = free_q.try_push(make_chunk());
            }

            let accs_res: Result<Vec<ChunkAccum>> = std::thread::scope(|scope| {
                let filled_ref = &filled_q;
                let free_ref = &free_q;
                let producer = scope.spawn(move || {
                    reader.stream_into_queue(chunk_size, free_ref, filled_ref);
                });

                if align_cfg.strand_mode == StrandMode::Auto {
                    align_cfg.strand_mode = probe_strand_paired(idx, &initial_chunks, &align_cfg);
                }

                let has_initial = !initial_chunks.is_empty();
                let initial_queue = Mutex::new(VecDeque::from(initial_chunks));
                let producer_err: Mutex<Option<LorisError>> = Mutex::new(None);
                let abort = AtomicBool::new(false);
                let align_cfg_ref = &align_cfg;

                let worker_opts = rayon::broadcast(|ctx| {
                    let worker_id = ctx.index();
                    let mut state: Option<WorkerState> = None;
                    let mut initial_done = !has_initial;
                    loop {
                        if abort.load(Ordering::Relaxed) {
                            break;
                        }
                        let pair = if !initial_done {
                            match initial_queue.lock().unwrap().pop_front() {
                                Some(p) => p,
                                None => {
                                    initial_done = true;
                                    continue;
                                }
                            }
                        } else {
                            match filled_ref.pop() {
                                Some(Ok((_, p))) => p,
                                Some(Err(e)) => {
                                    let mut eg = producer_err.lock().unwrap();
                                    if eg.is_none() {
                                        *eg = Some(e);
                                    }
                                    abort.store(true, Ordering::Relaxed);
                                    free_ref.close();
                                    filled_ref.close();
                                    break;
                                }
                                None => break,
                            }
                        };

                        let ws = state.get_or_insert_with(|| {
                            WorkerState::new(
                                align_cfg_ref,
                                tracked.num_fp_snps,
                                num_microbial_taxa,
                            )
                        });
                        process_paired_chunk(
                            idx,
                            decoy_mask,
                            tracked,
                            &depths,
                            microbial,
                            align_cfg_ref,
                            cfg,
                            &pair.0,
                            &pair.1,
                            ws,
                        );
                        let _ = free_ref.try_push(pair);
                        if let Some(sh) = sharded_ref {
                            sh.maybe_flush_worker(ws, worker_id);
                        }
                    }
                    if abort.load(Ordering::Relaxed) {
                        None
                    } else {
                        state.and_then(|ws| ws.finish_into(sharded_ref, worker_id))
                    }
                });

                free_q.close();
                filled_q.close();
                if let Err(payload) = producer.join() {
                    std::panic::resume_unwind(payload);
                }

                if let Some(e) = producer_err.into_inner().unwrap() {
                    return Err(e);
                }
                Ok(worker_opts.into_iter().flatten().collect())
            });
            accs_res?
        }
    } else {
        let mut reader = QualFastqReader::open(&cfg.r1, cfg.force_gz)?;
        let make_chunk = || QualFastqChunk::with_capacity(chunk_size);

        let mut initial_chunks: Vec<QualFastqChunk> = Vec::new();
        let mut eof_reached = false;
        if align_cfg.strand_mode == StrandMode::Auto {
            let mut buffered = 0usize;
            while buffered < AUTO_STRAND_PROBE_READS {
                let mut ch = make_chunk();
                reader.fill_chunk(&mut ch, chunk_size)?;
                if ch.is_empty() {
                    eof_reached = true;
                    break;
                }
                buffered += ch.len();
                initial_chunks.push(ch);
            }
        }

        if eof_reached {
            if initial_chunks.is_empty() {
                Vec::new()
            } else {
                if align_cfg.strand_mode == StrandMode::Auto {
                    align_cfg.strand_mode = probe_strand_single(idx, &initial_chunks, &align_cfg);
                }
                let initial_queue = Mutex::new(VecDeque::from(initial_chunks));
                let align_cfg_ref = &align_cfg;
                rayon::broadcast(|ctx| {
                    let worker_id = ctx.index();
                    let mut state: Option<WorkerState> = None;
                    while let Some(ch) = initial_queue.lock().unwrap().pop_front() {
                        let ws = state.get_or_insert_with(|| {
                            WorkerState::new(
                                align_cfg_ref,
                                tracked.num_fp_snps,
                                num_microbial_taxa,
                            )
                        });
                        process_single_chunk(
                            idx,
                            decoy_mask,
                            tracked,
                            &depths,
                            microbial,
                            align_cfg_ref,
                            cfg,
                            &ch,
                            ws,
                        );
                        if let Some(sh) = sharded_ref {
                            sh.maybe_flush_worker(ws, worker_id);
                        }
                    }
                    state.and_then(|ws| ws.finish_into(sharded_ref, worker_id))
                })
                .into_iter()
                .flatten()
                .collect()
            }
        } else {
            let filled_q: BoundedWorkQueue<Result<QualFastqChunk>> = BoundedWorkQueue::new(pool_cap);
            let pre_seed = pool_cap.saturating_sub(initial_chunks.len()).max(4);
            let free_cap = pool_cap.max(pre_seed);
            let free_q: BoundedWorkQueue<QualFastqChunk> = BoundedWorkQueue::new(free_cap);
            for _ in 0..pre_seed {
                let _ = free_q.try_push(make_chunk());
            }

            let accs_res: Result<Vec<ChunkAccum>> = std::thread::scope(|scope| {
                let filled_ref = &filled_q;
                let free_ref = &free_q;
                let producer = scope.spawn(move || {
                    while let Some(mut ch) = free_ref.pop() {
                        match reader.fill_chunk(&mut ch, chunk_size) {
                            Ok(()) => {
                                if ch.is_empty() {
                                    break;
                                }
                                if !filled_ref.push(Ok(ch)) {
                                    break;
                                }
                            }
                            Err(e) => {
                                let _ = filled_ref.push(Err(e));
                                break;
                            }
                        }
                    }
                    filled_ref.close();
                });

                if align_cfg.strand_mode == StrandMode::Auto {
                    align_cfg.strand_mode = probe_strand_single(idx, &initial_chunks, &align_cfg);
                }

                let has_initial = !initial_chunks.is_empty();
                let initial_queue = Mutex::new(VecDeque::from(initial_chunks));
                let producer_err: Mutex<Option<LorisError>> = Mutex::new(None);
                let abort = AtomicBool::new(false);
                let align_cfg_ref = &align_cfg;

                let worker_opts = rayon::broadcast(|ctx| {
                    let worker_id = ctx.index();
                    let mut state: Option<WorkerState> = None;
                    let mut initial_done = !has_initial;
                    loop {
                        if abort.load(Ordering::Relaxed) {
                            break;
                        }
                        let ch = if !initial_done {
                            match initial_queue.lock().unwrap().pop_front() {
                                Some(c) => c,
                                None => {
                                    initial_done = true;
                                    continue;
                                }
                            }
                        } else {
                            match filled_ref.pop() {
                                Some(Ok(c)) => c,
                                Some(Err(e)) => {
                                    let mut eg = producer_err.lock().unwrap();
                                    if eg.is_none() {
                                        *eg = Some(e);
                                    }
                                    abort.store(true, Ordering::Relaxed);
                                    free_ref.close();
                                    filled_ref.close();
                                    break;
                                }
                                None => break,
                            }
                        };

                        let ws = state.get_or_insert_with(|| {
                            WorkerState::new(
                                align_cfg_ref,
                                tracked.num_fp_snps,
                                num_microbial_taxa,
                            )
                        });
                        process_single_chunk(
                            idx,
                            decoy_mask,
                            tracked,
                            &depths,
                            microbial,
                            align_cfg_ref,
                            cfg,
                            &ch,
                            ws,
                        );
                        let _ = free_ref.try_push(ch);
                        if let Some(sh) = sharded_ref {
                            sh.maybe_flush_worker(ws, worker_id);
                        }
                    }
                    if abort.load(Ordering::Relaxed) {
                        None
                    } else {
                        state.and_then(|ws| ws.finish_into(sharded_ref, worker_id))
                    }
                });

                free_q.close();
                filled_q.close();
                if let Err(payload) = producer.join() {
                    std::panic::resume_unwind(payload);
                }

                if let Some(e) = producer_err.into_inner().unwrap() {
                    return Err(e);
                }
                Ok(worker_opts.into_iter().flatten().collect())
            });
            accs_res?
        }
    };

    Ok(finalize_deferred_profile(
        sharded,
        worker_accs,
        depths,
        tracked,
        num_microbial_taxa,
        is_paired,
        align_cfg.strand_mode,
        &cfg.vbem,
        t0,
    ))
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn finalize_deferred_profile(
    sharded: Option<ShardedGlobalAccum>,
    worker_accs: Vec<ChunkAccum>,
    depths: GeneDepthStore,
    tracked: &TrackedSiteIndex,
    num_microbial_taxa: usize,
    is_paired: bool,
    resolved_strand_mode: StrandMode,
    vbem_cfg: &VbemConfig,
    t0: Instant,
) -> (ProfileResult<CompactAlleleObsMap>, PendingPostPass) {
    let num_fp_snps = tracked.num_fp_snps;
    let wasp_counts = depths.finalize_wasp_counts(tracked);
    if let Some(sharded) = sharded {
        let scalars = sharded.scalars.into_inner().unwrap();
        let shards: Vec<AccumShard> = sharded
            .shards
            .into_iter()
            .map(|m| m.into_inner().unwrap())
            .collect();

        let mean_read_len = if scalars.total_reads > 0 {
            let denom = if is_paired {
                (scalars.total_reads * 2) as f64
            } else {
                scalars.total_reads as f64
            };
            (scalars.read_len_sum as f64) / denom
        } else {
            100.0
        };

        let (mean_frag_len, fld_opt) = if is_paired {
            let fld = scalars.fld.finalize(200.0, 50.0);
            (Some(fld.mean), Some(fld))
        } else {
            (None, None)
        };

        let mut ec_shards = Vec::with_capacity(shards.len());
        let mut fusion_spanning_shards = Vec::with_capacity(shards.len());
        let mut fusion_splits_shards = Vec::with_capacity(shards.len());
        let mut cis_alt_shards = Vec::with_capacity(shards.len());
        let mut cis_ref_shards = Vec::with_capacity(shards.len());
        let mut jnc_reach_shards = Vec::with_capacity(shards.len());
        let mut allele_obs_shards = Vec::with_capacity(shards.len());
        let mut indel_obs_shards = Vec::with_capacity(shards.len());
        let mut clip_clusters_shards = Vec::with_capacity(shards.len());
        for s in shards {
            ec_shards.push(s.ec_counts);
            fusion_spanning_shards.push(s.fusion_spanning);
            fusion_splits_shards.push(s.fusion_splits);
            cis_alt_shards.push(s.cis_alt_jnc);
            cis_ref_shards.push(s.cis_ref_jnc);
            jnc_reach_shards.push(s.jnc_reach);
            allele_obs_shards.push(s.allele_obs);
            indel_obs_shards.push(s.indel_obs);
            clip_clusters_shards.push(s.clip_clusters);
        }
        let pending = PendingPostPass {
            ec_shards,
            fusion_spanning_shards,
            fusion_splits_shards,
            cis_alt_shards,
            cis_ref_shards,
            jnc_reach_shards,
            allele_obs_shards,
            indel_obs_shards,
            clip_clusters_shards,
            fld: fld_opt,
            mean_read_len,
            vbem_cfg: vbem_cfg.clone(),
        };
        let reconstructed = depths.finalize_depths();

        return (
            ProfileResult {
                total_reads: scalars.total_reads,
                mapped_reads: scalars.mapped_reads,
                variant_pass_reads: scalars.variant_pass_reads,
                paralog_filtered_reads: scalars.paralog_filtered_reads,
                decoy_filtered_reads: scalars.decoy_filtered_reads,
                xspecies_filtered_reads: scalars.xspecies_filtered_reads,
                overlapping_gene_tie_reads: scalars.overlapping_gene_tie_reads,
                resolved_strand_mode,
                mean_read_len,
                mean_frag_len,
                elapsed_secs: t0.elapsed().as_secs_f64(),
                allele_obs: CompactAlleleObsMap::default(),
                indel_obs: FxHashMap::default(),
                jnc_reach: FxHashMap::default(),
                cis_alt_jnc: CompactCisAltMap::default(),
                cis_ref_jnc: CompactCisAltMap::default(),
                wasp_counts,
                clip_clusters: FxHashMap::default(),
                fp_counts: scalars.fp_counts,
                microbial: scalars.microbial,
                fusions: FusionAccum::default(),
                depths: reconstructed,
                vbem: empty_vbem_result(),
            },
            pending,
        );
    }

    let global_acc = worker_accs
        .into_iter()
        .next()
        .unwrap_or_else(|| ChunkAccum::new(num_fp_snps, num_microbial_taxa));

    let mean_read_len = if global_acc.total_reads > 0 {
        let denom = if is_paired {
            (global_acc.total_reads * 2) as f64
        } else {
            global_acc.total_reads as f64
        };
        (global_acc.read_len_sum as f64) / denom
    } else {
        100.0
    };

    let (mean_frag_len, fld_opt) = if is_paired {
        let fld = global_acc.fld.finalize(200.0, 50.0);
        (Some(fld.mean), Some(fld))
    } else {
        (None, None)
    };

    let pending = PendingPostPass {
        ec_shards: vec![global_acc.ec_counts],
        fusion_spanning_shards: vec![global_acc.fusions.spanning],
        fusion_splits_shards: vec![global_acc.fusions.splits],
        cis_alt_shards: vec![global_acc.cis_alt_jnc],
        cis_ref_shards: vec![global_acc.cis_ref_jnc],
        jnc_reach_shards: vec![global_acc.jnc_reach],
        allele_obs_shards: vec![global_acc.allele_obs],
        indel_obs_shards: vec![global_acc.indel_obs],
        clip_clusters_shards: vec![global_acc.clip_clusters],
        fld: fld_opt,
        mean_read_len,
        vbem_cfg: vbem_cfg.clone(),
    };
    let reconstructed = depths.finalize_depths();

    (
        ProfileResult {
            total_reads: global_acc.total_reads,
            mapped_reads: global_acc.mapped_reads,
            variant_pass_reads: global_acc.variant_pass_reads,
            paralog_filtered_reads: global_acc.paralog_filtered_reads,
            decoy_filtered_reads: global_acc.decoy_filtered_reads,
            xspecies_filtered_reads: global_acc.xspecies_filtered_reads,
            overlapping_gene_tie_reads: global_acc.overlapping_gene_tie_reads,
            resolved_strand_mode,
            mean_read_len,
            mean_frag_len,
            elapsed_secs: t0.elapsed().as_secs_f64(),
            allele_obs: CompactAlleleObsMap::default(),
            indel_obs: FxHashMap::default(),
            jnc_reach: FxHashMap::default(),
            cis_alt_jnc: CompactCisAltMap::default(),
            cis_ref_jnc: CompactCisAltMap::default(),
            wasp_counts,
            clip_clusters: FxHashMap::default(),
            fp_counts: global_acc.fp_counts,
            microbial: global_acc.microbial,
            fusions: FusionAccum::default(),
            depths: reconstructed,
            vbem: empty_vbem_result(),
        },
        pending,
    )
}
