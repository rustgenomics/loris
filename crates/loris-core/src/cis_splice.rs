//! Single-pass cis-linked splice-altering / allele-specific transcript splicing (ASTS) caller.
//!
//! Directly tests whether a variant's `Alt` allele vs `Ref` allele shifts splice-junction choice
//! (`J1` vs competing `J2` sharing the same donor `src_node` or same acceptor `dst_node`) on the
//! exact same aligned RNA-seq fragments, using:
//! - Distance-matched per-junction fragment reach histograms (`25 bp` bins up to `300 bp`, ~15 MB RAM)
//! - Distinct fragment-coordinate PCR-stack soft-capping (`UniqueStartTracker`)
//! - Exact two-sided Fisher's exact test (`ln_gamma` hypergeometric summation) + BH FDR!

use crate::ase::{benjamini_hochberg, find_clustered_and_editing_keys};
use crate::cnv::builtin_masked_loci_label;
use crate::error::Result;
use crate::lann::format::{canonical_chrom, decode_base_2bit};
use crate::pileup::{unpack_genomic_key, AlleleObsStore, ProfileResult, UniqueStartTracker};
use flate2::Compression;
use genomics_core::io::bgzf::BgzfWriter;
use genomics_core::stats::{chi2_sf as core_chi2_sf, log_beta_binomial_pmf};
use langur_core::index::MmapIndex;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::hash::{Hash, Hasher};
use std::io::{BufWriter, Write};
use std::path::Path;

/// Number of `25 bp` distance bins upstream/downstream of a splice junction (`12 * 25 = 300 bp`).
pub const CIS_REACH_BINS: usize = 12;
pub const CIS_REACH_BIN_BP: u32 = 25;

/// Canonical splice junction identifier within a gene's CSG.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub struct SpliceJncKey {
    pub gene_id: u32,
    pub src_node: u16,
    pub dst_node: u16,
}

/// Compact 100-byte fragment reach histogram for one expressed splice junction.
#[derive(Copy, Clone, Debug, Default)]
pub struct JncReachHist {
    pub total_frags: u32,
    /// `left_reach[b]` = fragments traversing `(src, dst)` reaching at least `b * 25` bp upstream of `src_end`.
    pub left_reach: [u32; CIS_REACH_BINS],
    /// `right_reach[b]` = fragments traversing `(src, dst)` reaching at least `b * 25` bp downstream of `dst_start`.
    pub right_reach: [u32; CIS_REACH_BINS],
}

impl JncReachHist {
    #[inline]
    pub fn record_reach(&mut self, left_bp: u32, right_bp: u32) {
        self.total_frags = self.total_frags.saturating_add(1);
        let lb = ((left_bp / CIS_REACH_BIN_BP) as usize).min(CIS_REACH_BINS - 1);
        for slot in self.left_reach.iter_mut().take(lb + 1) {
            *slot = slot.saturating_add(1);
        }
        let rb = ((right_bp / CIS_REACH_BIN_BP) as usize).min(CIS_REACH_BINS - 1);
        for slot in self.right_reach.iter_mut().take(rb + 1) {
            *slot = slot.saturating_add(1);
        }
    }

    pub fn merge_from(&mut self, other: &Self) {
        self.total_frags = self.total_frags.saturating_add(other.total_frags);
        for b in 0..CIS_REACH_BINS {
            self.left_reach[b] = self.left_reach[b].saturating_add(other.left_reach[b]);
            self.right_reach[b] = self.right_reach[b].saturating_add(other.right_reach[b]);
        }
    }

    /// Estimated total fragments traversing this junction that covered signed CSG offset `signed_dist`
    /// (`< 0` upstream of `src_end`, `>= 0` downstream of `dst_start`), using ceiling binning so
    /// fragments shorter than `|signed_dist|` are never falsely included in the denominator.
    #[inline]
    pub fn reach_at_dist(&self, signed_dist: i16) -> u32 {
        let abs_d = signed_dist.unsigned_abs() as u32;
        let bin = (abs_d.div_ceil(CIS_REACH_BIN_BP) as usize).min(CIS_REACH_BINS - 1);
        if signed_dist < 0 {
            self.left_reach[bin]
        } else {
            self.right_reach[bin]
        }
    }
}

const WIDE_JNC_TAG: u32 = 1u32 << 31;

/// Compact 46-byte fragment reach histogram for junctions with `total_frags <= u16::MAX`.
/// Invariant: bin 0 of both `left_reach` and `right_reach` always equals `total_frags`.
#[derive(Copy, Clone, Debug, Default)]
pub struct NarrowJncReach {
    pub total_frags: u16,
    pub left_tail: [u16; CIS_REACH_BINS - 1],
    pub right_tail: [u16; CIS_REACH_BINS - 1],
}

impl NarrowJncReach {
    #[inline]
    pub fn record_reach(&mut self, left_bp: u32, right_bp: u32) -> bool {
        if self.total_frags == u16::MAX {
            return false;
        }
        self.total_frags += 1;
        let lb = ((left_bp / CIS_REACH_BIN_BP) as usize).min(CIS_REACH_BINS - 1);
        for slot in self.left_tail.iter_mut().take(lb) {
            *slot += 1;
        }
        let rb = ((right_bp / CIS_REACH_BIN_BP) as usize).min(CIS_REACH_BINS - 1);
        for slot in self.right_tail.iter_mut().take(rb) {
            *slot += 1;
        }
        true
    }

    #[inline]
    pub fn try_merge_from(&mut self, other: &Self) -> bool {
        let sum = (self.total_frags as u32) + (other.total_frags as u32);
        if sum > (u16::MAX as u32) {
            return false;
        }
        self.total_frags = sum as u16;
        for b in 0..(CIS_REACH_BINS - 1) {
            self.left_tail[b] += other.left_tail[b];
            self.right_tail[b] += other.right_tail[b];
        }
        true
    }

    #[inline]
    pub fn to_full(&self) -> JncReachHist {
        let mut left_reach = [0u32; CIS_REACH_BINS];
        let mut right_reach = [0u32; CIS_REACH_BINS];
        left_reach[0] = self.total_frags as u32;
        right_reach[0] = self.total_frags as u32;
        for b in 1..CIS_REACH_BINS {
            left_reach[b] = self.left_tail[b - 1] as u32;
            right_reach[b] = self.right_tail[b - 1] as u32;
        }
        JncReachHist {
            total_frags: self.total_frags as u32,
            left_reach,
            right_reach,
        }
    }

    #[inline]
    pub fn reach_at_dist(&self, signed_dist: i16) -> u32 {
        let abs_d = signed_dist.unsigned_abs() as u32;
        let bin = (abs_d.div_ceil(CIS_REACH_BIN_BP) as usize).min(CIS_REACH_BINS - 1);
        if bin == 0 {
            self.total_frags as u32
        } else if signed_dist < 0 {
            self.left_tail[bin - 1] as u32
        } else {
            self.right_tail[bin - 1] as u32
        }
    }
}

/// Compact junction reach map storing `u16` histograms densely in `narrow` (46 B/entry,
/// no wasted hash-bucket payload) and promoting only ultra-deep junctions (`> 65,535` frags)
/// into `wide`.
#[derive(Clone, Debug, Default)]
pub struct CompactJncReachMap {
    pub(crate) slots: FxHashMap<SpliceJncKey, u32>,
    pub(crate) narrow: Vec<NarrowJncReach>,
    pub(crate) wide: Vec<JncReachHist>,
}

impl CompactJncReachMap {
    #[inline]
    pub fn len(&self) -> usize {
        self.slots.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.slots.is_empty()
    }

    #[inline]
    pub(crate) fn is_wide_tag(tag: u32) -> bool {
        (tag & WIDE_JNC_TAG) != 0
    }

    #[inline]
    pub(crate) fn tag_index(tag: u32) -> usize {
        (tag & !WIDE_JNC_TAG) as usize
    }

    #[inline]
    pub fn record_reach(&mut self, key: SpliceJncKey, left_bp: u32, right_bp: u32) {
        use std::collections::hash_map::Entry;
        match self.slots.entry(key) {
            Entry::Vacant(v) => {
                let mut n = NarrowJncReach::default();
                let _ = n.record_reach(left_bp, right_bp);
                let idx = self.narrow.len() as u32;
                self.narrow.push(n);
                v.insert(idx);
            }
            Entry::Occupied(mut o) => {
                let tag = *o.get();
                if Self::is_wide_tag(tag) {
                    self.wide[Self::tag_index(tag)].record_reach(left_bp, right_bp);
                } else {
                    let ni = Self::tag_index(tag);
                    if !self.narrow[ni].record_reach(left_bp, right_bp) {
                        let mut full = self.narrow[ni].to_full();
                        full.record_reach(left_bp, right_bp);
                        let wi = self.wide.len() as u32;
                        self.wide.push(full);
                        *o.get_mut() = WIDE_JNC_TAG | wi;
                    }
                }
            }
        }
    }

    #[inline]
    pub fn merge_narrow(&mut self, key: SpliceJncKey, other: NarrowJncReach) {
        use std::collections::hash_map::Entry;
        match self.slots.entry(key) {
            Entry::Vacant(v) => {
                let idx = self.narrow.len() as u32;
                self.narrow.push(other);
                v.insert(idx);
            }
            Entry::Occupied(mut o) => {
                let tag = *o.get();
                if Self::is_wide_tag(tag) {
                    self.wide[Self::tag_index(tag)].merge_from(&other.to_full());
                } else {
                    let ni = Self::tag_index(tag);
                    if !self.narrow[ni].try_merge_from(&other) {
                        let mut full = self.narrow[ni].to_full();
                        full.merge_from(&other.to_full());
                        let wi = self.wide.len() as u32;
                        self.wide.push(full);
                        *o.get_mut() = WIDE_JNC_TAG | wi;
                    }
                }
            }
        }
    }

    #[inline]
    pub fn merge_wide(&mut self, key: SpliceJncKey, other: JncReachHist) {
        use std::collections::hash_map::Entry;
        match self.slots.entry(key) {
            Entry::Vacant(v) => {
                let wi = self.wide.len() as u32;
                self.wide.push(other);
                v.insert(WIDE_JNC_TAG | wi);
            }
            Entry::Occupied(mut o) => {
                let tag = *o.get();
                if Self::is_wide_tag(tag) {
                    self.wide[Self::tag_index(tag)].merge_from(&other);
                } else {
                    let ni = Self::tag_index(tag);
                    let mut full = self.narrow[ni].to_full();
                    full.merge_from(&other);
                    let wi = self.wide.len() as u32;
                    self.wide.push(full);
                    *o.get_mut() = WIDE_JNC_TAG | wi;
                }
            }
        }
    }

    pub fn into_expanded_map(self) -> FxHashMap<SpliceJncKey, JncReachHist> {
        let mut out = FxHashMap::with_capacity_and_hasher(self.slots.len(), Default::default());
        for (k, tag) in self.slots {
            let full = if Self::is_wide_tag(tag) {
                self.wide[Self::tag_index(tag)]
            } else {
                self.narrow[Self::tag_index(tag)].to_full()
            };
            out.insert(k, full);
        }
        out
    }
}

impl JncReachLookup for CompactJncReachMap {
    #[inline]
    fn is_jnc_empty(&self) -> bool {
        self.slots.is_empty()
    }

    #[inline]
    fn for_each_expressed_jnc(&self, min_frags: u32, mut f: impl FnMut(SpliceJncKey)) {
        for (&k, &tag) in &self.slots {
            let tot = if Self::is_wide_tag(tag) {
                self.wide[Self::tag_index(tag)].total_frags
            } else {
                self.narrow[Self::tag_index(tag)].total_frags as u32
            };
            if tot >= min_frags {
                f(k);
            }
        }
    }

    #[inline]
    fn reach_at_dist(&self, key: &SpliceJncKey, signed_dist: i16) -> Option<u32> {
        let &tag = self.slots.get(key)?;
        if Self::is_wide_tag(tag) {
            Some(self.wide[Self::tag_index(tag)].reach_at_dist(signed_dist))
        } else {
            Some(self.narrow[Self::tag_index(tag)].reach_at_dist(signed_dist))
        }
    }
}

/// Compact 16-byte cis-ALT × splice-junction key, packing 2-bit `alt_2b` into the top 2 bits of `var_key`.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub struct CisAltKey {
    var_and_alt: u64,
    pub jnc: SpliceJncKey,
}

impl Hash for CisAltKey {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        (self.var_key(), self.alt_2b(), self.jnc).hash(state);
    }
}

impl CisAltKey {
    #[inline]
    pub const fn new(var_key: u64, alt_2b: u8, jnc: SpliceJncKey) -> Self {
        debug_assert!((var_key >> 62) == 0 && alt_2b < 4);
        Self {
            var_and_alt: (var_key & !(3u64 << 62)) | ((alt_2b as u64) << 62),
            jnc,
        }
    }

    #[inline]
    pub const fn var_key(self) -> u64 {
        self.var_and_alt & !(3u64 << 62)
    }

    #[inline]
    pub const fn alt_2b(self) -> u8 {
        (self.var_and_alt >> 62) as u8
    }

    #[inline]
    pub const fn jnc(self) -> SpliceJncKey {
        self.jnc
    }
}

/// Cis-phased ALT allele support on one splice junction `(var_key, alt_2b, jnc_key)`.
#[derive(Clone, Debug, Default)]
pub struct CisAltObs {
    pub raw_frags: u32,
    pub unique_frags: UniqueStartTracker,
    /// Signed CSG distance from junction (`< 0` upstream of `src_end`, `>= 0` downstream of `dst_start`).
    pub signed_dist: i16,
    pub ref_base: u8,
}

impl CisAltObs {
    pub fn merge_from(&mut self, other: &Self) {
        self.raw_frags = self.raw_frags.saturating_add(other.raw_frags);
        self.unique_frags.merge_from(&other.unique_frags);
        if self.ref_base == 0 {
            self.ref_base = other.ref_base;
            self.signed_dist = other.signed_dist;
        }
    }

    pub(crate) fn merge_owned(&mut self, other: Self) {
        self.raw_frags = self.raw_frags.saturating_add(other.raw_frags);
        self.unique_frags.merge_owned(other.unique_frags);
        if self.ref_base == 0 {
            self.ref_base = other.ref_base;
            self.signed_dist = other.signed_dist;
        }
    }
}

/// Lightweight read-only summary of one `CisAltKey` observation.
#[derive(Copy, Clone, Debug)]
pub struct CisAltSummary {
    pub raw_frags: u32,
    pub unique_count: u32,
    pub signed_dist: i16,
    pub ref_base: u8,
}

const CIS_MULTI_TAG: u64 = 1u64 << 63;
const CIS_SIGNED_DIST_BIAS: i32 = 300;
const CIS_SIGNED_DIST_MASK: u64 = (1u64 << 10) - 1;
const CIS_REF_BASE_MASK: u64 = 0x07;
const CIS_RAW_FRAGS_SHIFT: u32 = 45;
const CIS_MAX_INLINE_RAW_FRAGS: u32 = (1u32 << 18) - 1;

#[inline]
const fn encode_cis_ref_base(b: u8) -> Option<u8> {
    match b {
        0 => Some(0),
        b'A' => Some(1),
        b'C' => Some(2),
        b'G' => Some(3),
        b'T' => Some(4),
        _ => None,
    }
}

#[inline]
const fn decode_cis_ref_base(code: u8) -> u8 {
    match code {
        1 => b'A',
        2 => b'C',
        3 => b'G',
        4 => b'T',
        _ => 0,
    }
}

#[inline]
const fn pack_cis_one_start(
    frag_hash: u32,
    signed_dist: i16,
    ref_code: u8,
    raw_frags: u32,
) -> u64 {
    let dist_u = (signed_dist as i32 + CIS_SIGNED_DIST_BIAS) as u64;
    (frag_hash as u64)
        | ((dist_u & CIS_SIGNED_DIST_MASK) << 32)
        | (((ref_code as u64) & CIS_REF_BASE_MASK) << 42)
        | (((raw_frags & CIS_MAX_INLINE_RAW_FRAGS) as u64) << CIS_RAW_FRAGS_SHIFT)
}

#[inline]
const fn unpack_cis_one_start(val: u64) -> (u32, i16, u8, u32) {
    let frag_hash = val as u32;
    let dist_u = ((val >> 32) & CIS_SIGNED_DIST_MASK) as i32;
    let signed_dist = (dist_u - CIS_SIGNED_DIST_BIAS) as i16;
    let ref_base = decode_cis_ref_base(((val >> 42) & CIS_REF_BASE_MASK) as u8);
    let raw_frags = ((val >> CIS_RAW_FRAGS_SHIFT) as u32) & CIS_MAX_INLINE_RAW_FRAGS;
    (frag_hash, signed_dist, ref_base, raw_frags)
}

#[inline]
const fn try_pack_cis_one_start(
    frag_hash: u32,
    signed_dist: i16,
    ref_base: u8,
    raw_frags: u32,
) -> Option<u64> {
    if signed_dist < -300 || signed_dist > 300 || raw_frags == 0 || raw_frags > CIS_MAX_INLINE_RAW_FRAGS {
        return None;
    }
    match encode_cis_ref_base(ref_base) {
        Some(ref_code) => Some(pack_cis_one_start(frag_hash, signed_dist, ref_code, raw_frags)),
        None => None,
    }
}

/// Compact singleton/one-start-inlined `cis_alt_jnc` map (`25 B/bucket` vs `65 B/bucket`).
///
/// Entries with `bit 63 == 0` pack single-unique-start observations (`~88%` of entries) inline in
/// `8 B` inside `slots`; entries with `>= 2` unique starts (or out-of-range fields) store a `24 B`
/// `CisAltObs` in contiguous `multi`.
#[derive(Clone, Debug, Default)]
pub struct CompactCisAltMap {
    pub(crate) slots: FxHashMap<CisAltKey, u64>,
    pub(crate) multi: Vec<CisAltObs>,
}

impl CompactCisAltMap {
    #[inline]
    pub fn len(&self) -> usize {
        self.slots.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.slots.is_empty()
    }

    #[inline]
    pub fn record(&mut self, key: CisAltKey, signed_dist: i16, ref_base: u8, frag_hash: u32) {
        use std::collections::hash_map::Entry;
        match self.slots.entry(key) {
            Entry::Vacant(v) => {
                if let Some(packed) = try_pack_cis_one_start(frag_hash, signed_dist, ref_base, 1) {
                    v.insert(packed);
                } else {
                    let idx = self.multi.len() as u64;
                    self.multi.push(CisAltObs {
                        raw_frags: 1,
                        unique_frags: UniqueStartTracker::from_single(frag_hash),
                        signed_dist,
                        ref_base,
                    });
                    v.insert(CIS_MULTI_TAG | idx);
                }
            }
            Entry::Occupied(mut o) => {
                let cur = *o.get();
                if (cur & CIS_MULTI_TAG) == 0 {
                    let (h0, dist0, ref0, raw0) = unpack_cis_one_start(cur);
                    if frag_hash == h0 && raw0 < CIS_MAX_INLINE_RAW_FRAGS {
                        *o.get_mut() = cur + (1u64 << CIS_RAW_FRAGS_SHIFT);
                    } else {
                        let mut unique_frags = UniqueStartTracker::from_single(h0);
                        unique_frags.record(frag_hash);
                        let idx = self.multi.len() as u64;
                        self.multi.push(CisAltObs {
                            raw_frags: raw0.saturating_add(1),
                            unique_frags,
                            signed_dist: dist0,
                            ref_base: ref0,
                        });
                        *o.get_mut() = CIS_MULTI_TAG | idx;
                    }
                } else {
                    let m = &mut self.multi[(cur & !CIS_MULTI_TAG) as usize];
                    m.raw_frags = m.raw_frags.saturating_add(1);
                    m.unique_frags.record(frag_hash);
                }
            }
        }
    }

    #[inline]
    pub(crate) fn merge_one_start(&mut self, key: CisAltKey, packed: u64) {
        use std::collections::hash_map::Entry;
        match self.slots.entry(key) {
            Entry::Vacant(v) => {
                v.insert(packed);
            }
            Entry::Occupied(mut o) => {
                let cur = *o.get();
                let (h1, dist1, ref1, raw1) = unpack_cis_one_start(packed);
                if (cur & CIS_MULTI_TAG) == 0 {
                    let (h0, dist0, ref0, raw0) = unpack_cis_one_start(cur);
                    let (dist, ref_b) = if ref0 == 0 {
                        (dist1, ref1)
                    } else {
                        (dist0, ref0)
                    };
                    let new_raw = raw0.saturating_add(raw1);
                    if h0 == h1 {
                        if let Some(p) = try_pack_cis_one_start(h0, dist, ref_b, new_raw) {
                            *o.get_mut() = p;
                            return;
                        }
                    }
                    let mut unique_frags = UniqueStartTracker::from_single(h0);
                    unique_frags.record(h1);
                    let idx = self.multi.len() as u64;
                    self.multi.push(CisAltObs {
                        raw_frags: new_raw,
                        unique_frags,
                        signed_dist: dist,
                        ref_base: ref_b,
                    });
                    *o.get_mut() = CIS_MULTI_TAG | idx;
                } else {
                    let m = &mut self.multi[(cur & !CIS_MULTI_TAG) as usize];
                    m.raw_frags = m.raw_frags.saturating_add(raw1);
                    m.unique_frags.record(h1);
                    if m.ref_base == 0 {
                        m.ref_base = ref1;
                        m.signed_dist = dist1;
                    }
                }
            }
        }
    }

    #[inline]
    pub(crate) fn merge_multi(&mut self, key: CisAltKey, other: CisAltObs) {
        use std::collections::hash_map::Entry;
        match self.slots.entry(key) {
            Entry::Vacant(v) => {
                let idx = self.multi.len() as u64;
                self.multi.push(other);
                v.insert(CIS_MULTI_TAG | idx);
            }
            Entry::Occupied(mut o) => {
                let cur = *o.get();
                if (cur & CIS_MULTI_TAG) == 0 {
                    let (h0, dist0, ref0, raw0) = unpack_cis_one_start(cur);
                    let mut merged = CisAltObs {
                        raw_frags: raw0,
                        unique_frags: UniqueStartTracker::from_single(h0),
                        signed_dist: dist0,
                        ref_base: ref0,
                    };
                    merged.merge_owned(other);
                    let idx = self.multi.len() as u64;
                    self.multi.push(merged);
                    *o.get_mut() = CIS_MULTI_TAG | idx;
                } else {
                    self.multi[(cur & !CIS_MULTI_TAG) as usize].merge_owned(other);
                }
            }
        }
    }

    #[inline]
    pub(crate) fn is_multi_val(val: u64) -> bool {
        (val & CIS_MULTI_TAG) != 0
    }

    #[inline]
    pub(crate) fn multi_index(val: u64) -> usize {
        (val & !CIS_MULTI_TAG) as usize
    }

    #[inline]
    pub(crate) fn tag_multi_index(idx: u64) -> u64 {
        CIS_MULTI_TAG | idx
    }

    pub fn iter_summaries(&self) -> impl Iterator<Item = (CisAltKey, CisAltSummary)> + '_ {
        self.slots.iter().map(|(&key, &val)| {
            let summary = if (val & CIS_MULTI_TAG) == 0 {
                let (_h, signed_dist, ref_base, raw_frags) = unpack_cis_one_start(val);
                CisAltSummary {
                    raw_frags,
                    unique_count: 1,
                    signed_dist,
                    ref_base,
                }
            } else {
                let m = &self.multi[(val & !CIS_MULTI_TAG) as usize];
                CisAltSummary {
                    raw_frags: m.raw_frags,
                    unique_count: m.unique_frags.count(),
                    signed_dist: m.signed_dist,
                    ref_base: m.ref_base,
                }
            };
            (key, summary)
        })
    }
}

const _: () = assert!(std::mem::size_of::<CisAltKey>() == 16);
const _: () = assert!(std::mem::size_of::<CisAltObs>() == 24);

/// Configuration for cis-linked splice-altering variant calling.
#[derive(Clone, Debug)]
pub struct CisSpliceConfig {
    /// Minimum distinct fragment starts supporting the ALT allele across competing junctions (default `3`).
    pub min_unique_alt_frags: u32,
    /// Minimum total fragments covering the variant distance on the primary+alt junctions (default `15`).
    pub min_total_jnc_frags: u32,
    /// Minimum absolute `|DeltaPsi_Cis|` to call a cis splice-altering hit (default `0.15`).
    pub min_abs_dpsi: f64,
    /// Benjamini-Hochberg FDR cutoff (default `0.05`).
    pub fdr_cut: f64,
    /// Maximum PCR amplification factor allowed per distinct fragment coordinate (soft-cap; default `3`).
    pub max_pcr_mult: u32,
    /// Beta-Binomial overdispersion parameter `rho` moderating the 2×2 cis-ASTS LRT (default `0.025`).
    pub overdispersion_rho: f64,
}

impl Default for CisSpliceConfig {
    fn default() -> Self {
        Self {
            min_unique_alt_frags: 3,
            min_total_jnc_frags: 15,
            min_abs_dpsi: 0.15,
            fdr_cut: 0.05,
            max_pcr_mult: 3,
            overdispersion_rho: 0.025,
        }
    }
}

/// One tested cis-linked variant × competing splice-junction association.
#[derive(Clone, Debug)]
pub struct CisSpliceCall {
    pub chrom: String,
    pub pos: u32,
    pub ref_base: char,
    pub alt_base: char,
    pub gene_id: String,
    pub gene_name: String,
    pub anchor_kind: &'static str, // "Shared_Donor" or "Shared_Acceptor"
    pub jnc1_coords: String,
    pub jnc2_coords: String,
    pub ref_j1: u32,
    pub alt_j1: u32,
    pub ref_j2: u32,
    pub alt_j2: u32,
    pub psi_ref: f64,
    pub psi_alt: f64,
    pub delta_psi_cis: f64,
    pub pvalue: f64,
    pub fdr: f64,
    pub significant: bool,
}

/// Exact two-sided Fisher's exact test p-value for a 2×2 contingency table `[[a, b], [c, d]]`
/// (backed by `genomics_core::stats::fisher_exact_2x2`).
#[inline]
pub fn fisher_exact_2x2(a: u32, b: u32, c: u32, d: u32) -> f64 {
    genomics_core::stats::fisher_exact_2x2(a, b, c, d).clamp(1e-300, 1.0)
}

/// Overdispersion-moderated Beta-Binomial LRT comparing `psi_ref = ref_j1 / n_ref` vs
/// `psi_alt = alt_j1 / n_alt` against pooled `psi_pool`, bounded below by exact Fisher's test.
#[inline]
pub fn betabinom_cis_splice_pvalue(
    ref_j1: u32,
    ref_j2: u32,
    alt_j1: u32,
    alt_j2: u32,
    rho: f64,
) -> f64 {
    let p_fisher = fisher_exact_2x2(ref_j1, alt_j1, ref_j2, alt_j2);
    let n_ref = ref_j1.saturating_add(ref_j2);
    let n_alt = alt_j1.saturating_add(alt_j2);
    if n_ref == 0 || n_alt == 0 || rho <= 0.0 {
        return p_fisher;
    }
    let p_ref = ((ref_j1 as f64) / (n_ref as f64)).clamp(1e-6, 1.0 - 1e-6);
    let p_alt = ((alt_j1 as f64) / (n_alt as f64)).clamp(1e-6, 1.0 - 1e-6);
    let p_pool = (((ref_j1 + alt_j1) as f64) / ((n_ref + n_alt) as f64)).clamp(1e-6, 1.0 - 1e-6);
    let ll1 = log_beta_binomial_pmf(ref_j1, n_ref, p_ref, rho)
        + log_beta_binomial_pmf(alt_j1, n_alt, p_alt, rho);
    let ll0 = log_beta_binomial_pmf(ref_j1, n_ref, p_pool, rho)
        + log_beta_binomial_pmf(alt_j1, n_alt, p_pool, rho);
    let lrt = (2.0 * (ll1 - ll0)).max(0.0);
    let p_bb = core_chi2_sf(lrt, 1.0).clamp(1e-300, 1.0);
    p_bb.max(p_fisher)
}

fn format_jnc_genomic(idx: &MmapIndex, jnc: SpliceJncKey) -> String {
    let g = &idx.genes()[jnc.gene_id as usize];
    let nodes = idx.gene_nodes(jnc.gene_id);
    let n_src = &nodes[jnc.src_node as usize];
    let n_dst = &nodes[jnc.dst_node as usize];
    if g.is_pos_strand() {
        format!("{}-{}", n_src.genomic_coord + n_src.len - 1, n_dst.genomic_coord)
    } else {
        format!("{}-{}", n_dst.genomic_coord + n_dst.len - 1, n_src.genomic_coord)
    }
}

/// Read-only lookup interface over junction reach histograms, allowing `call_cis_splice_variants_with_jnc`
/// to query either an assembled `FxHashMap`, a `CompactJncReachMap`, or sharded tables directly.
pub trait JncReachLookup {
    fn is_jnc_empty(&self) -> bool;
    fn for_each_expressed_jnc(&self, min_frags: u32, f: impl FnMut(SpliceJncKey));
    fn reach_at_dist(&self, key: &SpliceJncKey, signed_dist: i16) -> Option<u32>;
}

impl JncReachLookup for FxHashMap<SpliceJncKey, JncReachHist> {
    #[inline]
    fn is_jnc_empty(&self) -> bool {
        self.is_empty()
    }

    #[inline]
    fn for_each_expressed_jnc(&self, min_frags: u32, mut f: impl FnMut(SpliceJncKey)) {
        for (&k, v) in self {
            if v.total_frags >= min_frags {
                f(k);
            }
        }
    }

    #[inline]
    fn reach_at_dist(&self, key: &SpliceJncKey, signed_dist: i16) -> Option<u32> {
        self.get(key).map(|h| h.reach_at_dist(signed_dist))
    }
}

/// Identify cis-linked splice-altering / ASTS variants directly from single-pass `ProfileResult`.
pub fn call_cis_splice_variants<A: AlleleObsStore>(
    idx: &MmapIndex,
    profile: &ProfileResult<A>,
    cfg: &CisSpliceConfig,
) -> Vec<CisSpliceCall> {
    call_cis_splice_variants_with_jnc(idx, profile, &profile.jnc_reach, cfg)
}

/// Identify cis-linked splice-altering / ASTS variants using any [`JncReachLookup`] backing store.
pub fn call_cis_splice_variants_with_jnc<A: AlleleObsStore, J: JncReachLookup>(
    idx: &MmapIndex,
    profile: &ProfileResult<A>,
    jnc_reach: &J,
    cfg: &CisSpliceConfig,
) -> Vec<CisSpliceCall> {
    if profile.cis_alt_jnc.is_empty() || jnc_reach.is_jnc_empty() {
        return Vec::new();
    }

    // Index all expressed junctions by shared donor `(gene_id, src_node)` and shared acceptor `(gene_id, dst_node)`
    let mut by_donor: FxHashMap<(u32, u16), Vec<SpliceJncKey>> = FxHashMap::default();
    let mut by_acceptor: FxHashMap<(u32, u16), Vec<SpliceJncKey>> = FxHashMap::default();
    jnc_reach.for_each_expressed_jnc(5, |jnc| {
        by_donor.entry((jnc.gene_id, jnc.src_node)).or_default().push(jnc);
        by_acceptor
            .entry((jnc.gene_id, jnc.dst_node))
            .or_default()
            .push(jnc);
    });
    by_donor.retain(|_, v| v.len() >= 2);
    by_acceptor.retain(|_, v| v.len() >= 2);
    for v in by_donor.values_mut() {
        v.sort_unstable();
    }
    for v in by_acceptor.values_mut() {
        v.sort_unstable();
    }

    if by_donor.is_empty() && by_acceptor.is_empty() {
        return Vec::new();
    }

    let (clustered_35bp, adar_150bp) = find_clustered_and_editing_keys(idx, profile);

    // Group observed ALT-junction associations by `(var_key, alt_2b, gene_id)` (skipping
    // constitutive junctions that have no competing shared-donor or shared-acceptor partner).
    type CisVarMap = FxHashMap<(u64, u8, u32), Vec<(SpliceJncKey, CisAltSummary)>>;
    let mut by_var: CisVarMap = FxHashMap::default();
    for (key, obs) in profile.cis_alt_jnc.iter_summaries() {
        let var_key = key.var_key();
        if clustered_35bp.contains(&var_key) || adar_150bp.contains(&var_key) {
            continue;
        }
        let jnc = key.jnc();
        if !by_donor.contains_key(&(jnc.gene_id, jnc.src_node))
            && !by_acceptor.contains_key(&(jnc.gene_id, jnc.dst_node))
        {
            continue;
        }
        by_var
            .entry((var_key, key.alt_2b(), jnc.gene_id))
            .or_default()
            .push((jnc, obs));
    }
    for v in by_var.values_mut() {
        v.sort_unstable_by_key(|(j, _)| *j);
    }

    // Also group exact WASP-verified matched REF-junction observations when tracked.
    let mut ref_by_var: CisVarMap = FxHashMap::default();
    for (key, obs) in profile.cis_ref_jnc.iter_summaries() {
        let var_key = key.var_key();
        if clustered_35bp.contains(&var_key) || adar_150bp.contains(&var_key) {
            continue;
        }
        let jnc = key.jnc();
        if !by_donor.contains_key(&(jnc.gene_id, jnc.src_node))
            && !by_acceptor.contains_key(&(jnc.gene_id, jnc.dst_node))
        {
            continue;
        }
        ref_by_var
            .entry((var_key, key.alt_2b(), jnc.gene_id))
            .or_default()
            .push((jnc, obs));
    }

    let chroms = idx.chroms();
    let genes = idx.genes();
    let mut calls: Vec<CisSpliceCall> = Vec::new();
    let mut seen_tests: rustc_hash::FxHashSet<(u64, u8, SpliceJncKey, SpliceJncKey)> =
        rustc_hash::FxHashSet::default();

    let mut var_keys: Vec<(u64, u8, u32)> = by_var.keys().copied().collect();
    var_keys.sort_unstable();

    for (var_key, alt_2b, gene_id) in var_keys {
        let hits = &by_var[&(var_key, alt_2b, gene_id)];
        let (cid, pos) = unpack_genomic_key(var_key);
        let cname = idx.get_str(chroms[cid as usize].name);
        let canon = canonical_chrom(cname);
        if builtin_masked_loci_label(&canon, pos).is_some() {
            continue;
        }
        let g = &genes[gene_id as usize];
        let g_nodes = idx.gene_nodes(gene_id);
        let is_pos_strand = g.is_pos_strand();
        let g_id_s = idx.get_str(g.gene_id);
        let g_name_s = idx.get_str(g.gene_name);
        let alt_char = decode_base_2bit(alt_2b) as char;

        // Helper: genomic intron interval `(lo, hi)` spanned by splice junction `jk`
        let jnc_intron_span = |jk: SpliceJncKey| -> (u32, u32) {
            let s = &g_nodes[jk.src_node as usize];
            let d = &g_nodes[jk.dst_node as usize];
            let a = if is_pos_strand {
                s.genomic_coord + s.len.saturating_sub(1)
            } else {
                s.genomic_coord
            };
            let b = if is_pos_strand {
                d.genomic_coord
            } else {
                d.genomic_coord + d.len.saturating_sub(1)
            };
            if a <= b { (a, b) } else { (b, a) }
        };

        // Build lookup from jnc -> CisAltSummary for this variant (ALT + matched REF if tracked)
        let mut alt_map: FxHashMap<SpliceJncKey, CisAltSummary> = FxHashMap::default();
        for &(j, o) in hits {
            alt_map.insert(j, o);
        }
        let mut ref_map: FxHashMap<SpliceJncKey, CisAltSummary> = FxHashMap::default();
        if let Some(rhits) = ref_by_var.get(&(var_key, alt_2b, gene_id)) {
            for &(j, o) in rhits {
                ref_map.insert(j, o);
            }
        }

        for &(jnc_hit, obs_hit) in hits {
            let ref_char = obs_hit.ref_base as char;
            // Enforce exact shared-flank geometry so BOTH competing junctions physically span
            // the variant position at the exact same CSG distance from the shared splice anchor:
            // - Shared_Donor (src1 == src2): variant MUST lie upstream of the shared donor (signed_dist < 0)
            // - Shared_Acceptor (dst1 == dst2): variant MUST lie downstream of the shared acceptor (signed_dist >= 0)
            let candidate_groups: [(&'static str, Option<&Vec<SpliceJncKey>>); 2] = [
                (
                    "Shared_Donor",
                    if obs_hit.signed_dist < 0 {
                        by_donor.get(&(gene_id, jnc_hit.src_node))
                    } else {
                        None
                    },
                ),
                (
                    "Shared_Acceptor",
                    if obs_hit.signed_dist >= 0 {
                        by_acceptor.get(&(gene_id, jnc_hit.dst_node))
                    } else {
                        None
                    },
                ),
            ];

            for (anchor_kind, group_opt) in candidate_groups {
                let Some(group) = group_opt else {
                    continue;
                };
                if group.len() < 2 {
                    continue;
                }
                for &jnc_other in group {
                    if jnc_other == jnc_hit {
                        continue;
                    }
                    let (j1, j2) = if jnc_hit < jnc_other {
                        (jnc_hit, jnc_other)
                    } else {
                        (jnc_other, jnc_hit)
                    };
                    if !seen_tests.insert((var_key, alt_2b, j1, j2)) {
                        continue;
                    }
                    // Reject if variant lies inside either junction's spliced-out intron interval!
                    let (i1_lo, i1_hi) = jnc_intron_span(j1);
                    let (i2_lo, i2_hi) = jnc_intron_span(j2);
                    if (pos > i1_lo && pos < i1_hi) || (pos > i2_lo && pos < i2_hi) {
                        continue;
                    }

                    // Symmetric PCR-soft-capped counts using UniqueStartTracker
                    let soft_cap = |o_opt: Option<&CisAltSummary>| -> (u32, u32, u32) {
                        match o_opt {
                            Some(o) => {
                                let u = o.unique_count;
                                let capped = if u >= 32 {
                                    o.raw_frags
                                } else {
                                    o.raw_frags.min(u.saturating_mul(cfg.max_pcr_mult))
                                };
                                (capped, u, o.raw_frags)
                            }
                            None => (0, 0, 0),
                        }
                    };

                    let (alt_j1, u1, raw_alt_j1) = soft_cap(alt_map.get(&j1));
                    let (alt_j2, u2, raw_alt_j2) = soft_cap(alt_map.get(&j2));
                    if u1 + u2 < cfg.min_unique_alt_frags {
                        continue;
                    }

                    // Prefer directly tracked, WASP-verified matched REF observations under identical
                    // PCR-capping rules when available; otherwise fall back to ceiling-binned
                    // `jnc_reach` with symmetric PCR-dedup scaling (never subtracting capped ALT from
                    // uncapped totals).
                    let (ref_j1, ref_j2) = if ref_map.contains_key(&j1) || ref_map.contains_key(&j2)
                    {
                        let (r1_cap, _, _) = soft_cap(ref_map.get(&j1));
                        let (r2_cap, _, _) = soft_cap(ref_map.get(&j2));
                        if r1_cap + r2_cap + alt_j1 + alt_j2 < cfg.min_total_jnc_frags {
                            continue;
                        }
                        (r1_cap, r2_cap)
                    } else {
                        let dist1 = alt_map
                            .get(&j1)
                            .map(|o| o.signed_dist)
                            .unwrap_or(obs_hit.signed_dist);
                        let dist2 = alt_map
                            .get(&j2)
                            .map(|o| o.signed_dist)
                            .unwrap_or(obs_hit.signed_dist);

                        let Some(r1) = jnc_reach.reach_at_dist(&j1, dist1) else {
                            continue;
                        };
                        let Some(r2) = jnc_reach.reach_at_dist(&j2, dist2) else {
                            continue;
                        };
                        let tot_j1 = r1.max(raw_alt_j1);
                        let tot_j2 = r2.max(raw_alt_j2);
                        if tot_j1 + tot_j2 < cfg.min_total_jnc_frags {
                            continue;
                        }
                        let raw_ref_j1 = tot_j1.saturating_sub(raw_alt_j1);
                        let raw_ref_j2 = tot_j2.saturating_sub(raw_alt_j2);
                        let raw_alt_tot = raw_alt_j1.saturating_add(raw_alt_j2);
                        let cap_alt_tot = alt_j1.saturating_add(alt_j2);
                        if raw_alt_tot > cap_alt_tot && raw_alt_tot > 0 {
                            let scale = (cap_alt_tot as f64) / (raw_alt_tot as f64);
                            (
                                ((raw_ref_j1 as f64) * scale).round() as u32,
                                ((raw_ref_j2 as f64) * scale).round() as u32,
                            )
                        } else {
                            (raw_ref_j1, raw_ref_j2)
                        }
                    };
                    if ref_j1 + ref_j2 < 5 {
                        continue;
                    }

                    let psi_ref = (ref_j1 as f64) / ((ref_j1 + ref_j2) as f64);
                    let psi_alt = (alt_j1 as f64) / ((alt_j1 + alt_j2) as f64);
                    let delta_psi = psi_alt - psi_ref;
                    let pval = betabinom_cis_splice_pvalue(
                        ref_j1,
                        ref_j2,
                        alt_j1,
                        alt_j2,
                        cfg.overdispersion_rho,
                    );

                    calls.push(CisSpliceCall {
                        chrom: cname.to_owned(),
                        pos,
                        ref_base: ref_char,
                        alt_base: alt_char,
                        gene_id: g_id_s.to_owned(),
                        gene_name: g_name_s.to_owned(),
                        anchor_kind,
                        jnc1_coords: format_jnc_genomic(idx, j1),
                        jnc2_coords: format_jnc_genomic(idx, j2),
                        ref_j1,
                        alt_j1,
                        ref_j2,
                        alt_j2,
                        psi_ref,
                        psi_alt,
                        delta_psi_cis: delta_psi,
                        pvalue: pval,
                        fdr: 1.0,
                        significant: false,
                    });
                }
            }
        }
    }

    let pvals: Vec<f64> = calls.iter().map(|c| c.pvalue).collect();
    let fdrs = benjamini_hochberg(&pvals);
    for (c, q) in calls.iter_mut().zip(fdrs) {
        c.fdr = q;
        c.significant = q <= cfg.fdr_cut && c.delta_psi_cis.abs() >= cfg.min_abs_dpsi;
    }

    calls.sort_by(|a, b| {
        a.pvalue
            .total_cmp(&b.pvalue)
            .then_with(|| a.chrom.cmp(&b.chrom))
            .then_with(|| a.pos.cmp(&b.pos))
            .then_with(|| a.alt_base.cmp(&b.alt_base))
            .then_with(|| a.gene_id.cmp(&b.gene_id))
            .then_with(|| a.anchor_kind.cmp(b.anchor_kind))
            .then_with(|| a.jnc1_coords.cmp(&b.jnc1_coords))
            .then_with(|| a.jnc2_coords.cmp(&b.jnc2_coords))
    });
    calls
}

/// Write tabix-indexable BGZF cis-linked splice-altering variant table (`<prefix>.cis_splice.tsv.gz`).
pub fn write_cis_splice_tsv_gz(path: &Path, calls: &[CisSpliceCall]) -> Result<()> {
    write_cis_splice_tsv_gz_with_compression(path, calls, Compression::fast())
}

/// Write tabix-indexable BGZF cis-linked splice-altering variant table (`<prefix>.cis_splice.tsv.gz`)
/// with configurable BGZF compression level.
pub fn write_cis_splice_tsv_gz_with_compression(
    path: &Path,
    calls: &[CisSpliceCall],
    compression: Compression,
) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BgzfWriter::new(BufWriter::new(f), compression);
    writeln!(
        w,
        "Chrom\tPos\tRef\tAlt\tGene_ID\tGene_Name\tAnchor_Kind\tJnc1\tJnc2\tRef_J1\tAlt_J1\tRef_J2\tAlt_J2\tPSI_Ref\tPSI_Alt\tDeltaPsi_Cis\tPvalue\tFDR\tSignificant"
    )?;
    for c in calls {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.3e}\t{:.3e}\t{}",
            c.chrom,
            c.pos,
            c.ref_base,
            c.alt_base,
            c.gene_id,
            c.gene_name,
            c.anchor_kind,
            c.jnc1_coords,
            c.jnc2_coords,
            c.ref_j1,
            c.alt_j1,
            c.ref_j2,
            c.alt_j2,
            c.psi_ref,
            c.psi_alt,
            c.delta_psi_cis,
            c.pvalue,
            c.fdr,
            c.significant,
        )?;
    }
    w.finish()?;
    Ok(())
}
