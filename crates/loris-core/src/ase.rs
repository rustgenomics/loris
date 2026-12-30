//! Smart CSG-native WASP allele-flip verification and Beta-Binomial SNP-level + gene-level
//! allele-specific expression (ASE) calling.
//!
//! Eliminates bulk RNA-seq reference mapping bias via:
//! 1. **Empirical diploid reference-fraction calibration (`p0_hat`)** + sample-wide Beta-Binomial
//!    overdispersion (`rho_hat`) estimated from autosomal heterozygous SNPs.
//! 2. **Smart selective CSG-WASP (`wasp_check_single` / `wasp_check_paired`):** only triggers full
//!    allele-flip re-alignment on the ~1–3% of SNP-covering reads that sit `<= 16 bp` from a CSG
//!    node/splice boundary, lie within `mm_drop` of `min_score`, or alter a minimizer hitting a
//!    multi-CSG / decoy slot (capped at `m <= 4` SNPs/read).

use crate::align_filter::{
    canonical_genomic_intervals, canonical_pair_footprint, filter_paired_for_variants,
    filter_single_for_variants, DecoyNodeMask, VariantFilterOutcome,
};
use crate::cnv::builtin_masked_loci_label;
use crate::error::Result;
use crate::lann::format::{
    canonical_chrom, complement_base, decode_base_2bit, LannBinding, MmapAnn, GNOMAD_FLAG_COMMON_BAF,
};
use crate::pileup::{unpack_genomic_key, AlleleObsStore, ProfileResult};
use flate2::Compression;
use genomics_core::io::bgzf::BgzfWriter;
use genomics_core::stats::{
    benjamini_hochberg as core_bh, chi2_sf as core_chi2_sf, log_beta_binomial_pmf,
};
use langur_core::align::extend::min_valid_score;
use langur_core::align::{
    align_paired_reads, align_single_read, AlignConfig, AlignScratch, PairedAlignOutcome,
    PairedAlignment, ReadAlignment, SingleAlignOutcome, StrandMode,
};
use langur_core::index::format::SLOT_HAS_DECOY_BIT;
use langur_core::index::MmapIndex;
use langur_core::seq::extract_read_minimizers_clean;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Configuration for Beta-Binomial SNP-level and gene-level ASE calling.
#[derive(Clone, Debug)]
pub struct AseConfig {
    /// Minimum total read depth at a heterozygous SNP for ASE testing (default `20`).
    pub min_dp: u32,
    /// Minimum minor-allele count (`min(ref, alt) >= 2`) or VAF in `[0.02, 0.98]` to consider a site heterozygous (default `2`).
    pub min_minor_count: u32,
    /// Minimum distinct fragment starts supporting the ALT allele (PCR-stack protection; default `2`).
    pub min_unique_starts: u32,
    /// Minimum mean base quality for ALT bases (default `25.0`).
    pub min_mean_bq: f64,
    /// Minimum mean end distance for ALT bases (default `8.0`).
    pub min_mean_end_dist: f64,
    /// Exclude sites flagged as overlapping sense/antisense gene ties on unstranded libraries (default `true`).
    pub exclude_unstranded_overlaps: bool,
    /// Exclude biological masked regions (`Imprinted`, `HLA`, `Ig_TCR`, `ChrX_Clonal`) from global `p0`/`rho` calibration (default `true`).
    pub mask_biological_monoallelic: bool,
    /// Benjamini-Hochberg FDR threshold for significance flags (default `0.05`).
    pub fdr_cut: f64,
}

impl Default for AseConfig {
    fn default() -> Self {
        Self {
            min_dp: 20,
            min_minor_count: 2,
            min_unique_starts: 2,
            min_mean_bq: 25.0,
            min_mean_end_dist: 8.0,
            exclude_unstranded_overlaps: true,
            mask_biological_monoallelic: true,
            fdr_cut: 0.05,
        }
    }
}

/// One SNP-level Beta-Binomial ASE call.
#[derive(Clone, Debug)]
pub struct AseSnpCall {
    pub chrom: String,
    pub chrom_id: u32,
    pub pos: u32,
    pub ref_base: char,
    pub alt_base: char,
    pub gene_id: String,
    pub gene_name: String,
    pub ref_count: u32,
    pub alt_count: u32,
    pub dp: u32,
    pub alt_frac: f64,
    pub log2_alt_ref: f64,
    pub lrt_stat: f64,
    pub pvalue: f64,
    pub fdr: f64,
    pub masked_region: Option<String>,
}

/// Gene-level aggregated ASE summary combining all qualifying het SNPs inside one gene.
#[derive(Clone, Debug)]
pub struct AseGeneCall {
    pub chrom: String,
    pub gene_id: String,
    pub gene_name: String,
    pub num_snps: usize,
    pub total_dp: u64,
    pub mean_abs_dev: f64,
    pub max_abs_dev: f64,
    pub combined_stat: f64,
    pub pvalue: f64,
    pub fdr: f64,
    pub significant: bool,
}

/// Full ASE analysis result including calibrated sample parameters `(p0_hat, rho_hat)`.
#[derive(Clone, Debug)]
pub struct AseResult {
    /// Empirically calibrated null ALT allele fraction (`1 - p0_ref`, expected `~0.49-0.50`).
    pub null_alt_frac: f64,
    /// Empirically estimated sample-wide Beta-Binomial overdispersion `rho`.
    pub estimated_rho: f64,
    pub snps: Vec<AseSnpCall>,
    pub genes: Vec<AseGeneCall>,
}

/// Check whether a single-end read overlapping `n_flips` biallelic SNP(s) (with one at oriented
/// position `snp_qpos`) needs full CSG-WASP allele-flip verification under the 3 exact selective
/// conditions:
/// 1. `snp_qpos` lies within `<= 16 bp` of a CSG node/splice boundary, OR
/// 2. `aln.score` sits within `max(n_flips, 1) * mm_drop` of `min_valid_score`, OR
/// 3. `aln` touches a decoy-flagged node.
pub fn wasp_needs_flip_check_n(
    idx: &MmapIndex,
    aln: &ReadAlignment,
    snp_qpos: usize,
    read_len: usize,
    n_flips: usize,
    cfg: &AlignConfig,
    decoy_mask: &DecoyNodeMask,
) -> bool {
    let mm_drop = (cfg.match_score - cfg.mismatch_penalty).max(1);
    let min_sc = min_valid_score(read_len, cfg);
    let max_drop = (n_flips as i32).max(1).saturating_mul(mm_drop);
    if aln.score <= min_sc + max_drop {
        return true;
    }
    if decoy_mask.alignment_touches_decoy(idx, aln) {
        return true;
    }
    // Check if snp_qpos lies within 16 bp of any aligned segment / splice boundary
    let mut rpos = aln.soft_left as usize;
    for seg in &aln.segs {
        let seg_end = rpos + (seg.read_len as usize);
        if snp_qpos >= rpos && snp_qpos < seg_end {
            let d_left = snp_qpos - rpos;
            let d_right = seg_end - 1 - snp_qpos;
            if d_left <= 16 || d_right <= 16 {
                return true;
            }
            break;
        }
        rpos = seg_end;
    }
    false
}

/// Check whether a single-end read overlapping a single biallelic SNP at oriented position
/// `snp_qpos` needs full CSG-WASP allele-flip verification (delegates to [`wasp_needs_flip_check_n`]
/// with `n_flips = 1`).
pub fn wasp_needs_flip_check(
    idx: &MmapIndex,
    aln: &ReadAlignment,
    snp_qpos: usize,
    read_len: usize,
    cfg: &AlignConfig,
    decoy_mask: &DecoyNodeMask,
) -> bool {
    wasp_needs_flip_check_n(idx, aln, snp_qpos, read_len, 1, cfg, decoy_mask)
}

/// Smart CSG-native WASP allele-flip verification for a single-end read at `(raw_pos, alt_raw_base)`.
///
/// Returns `true` iff the read is free of allele-specific mapping bias (either provably invariant
/// under the 3 fast conditions, OR re-aligns uniquely to the exact same canonical genomic intervals
/// after flipping `raw_seq[raw_pos]` to `alt_raw_base`).
#[allow(clippy::too_many_arguments)]
pub fn wasp_verify_single_flip(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    aln: &ReadAlignment,
    raw_seq: &[u8],
    raw_pos: usize,
    flipped_raw_base: u8,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> bool {
    if raw_pos >= raw_seq.len() {
        return false;
    }
    let oriented_pos = if aln.read_is_sense {
        raw_pos
    } else {
        raw_seq.len() - 1 - raw_pos
    };

    // Fast path: check if any of the 3 risk triggers fire; also verify altered minimizers
    let mut flipped = raw_seq.to_vec();
    flipped[raw_pos] = flipped_raw_base;

    let mut risky = wasp_needs_flip_check(idx, aln, oriented_pos, raw_seq.len(), cfg, decoy_mask);
    if !risky {
        let mut mkeys = Vec::new();
        let mut mins = Vec::new();
        if window_has_multi_or_decoy_minimizer(idx, raw_seq, raw_pos, &mut mkeys, &mut mins)
            || window_has_multi_or_decoy_minimizer(idx, &flipped, raw_pos, &mut mkeys, &mut mins)
        {
            risky = true;
        }
    }

    if !risky {
        return true;
    }

    // Full CSG allele-flip re-alignment check
    let orig_fp = canonical_genomic_intervals(idx, aln);
    match align_single_read(idx, &flipped, cfg, scratch) {
        SingleAlignOutcome::Mapped(alns) if !alns.is_empty() => {
            let best_sc = alns.iter().map(|a| a.score).max().unwrap_or(i32::MIN);
            let mut matched = false;
            for a in &alns {
                if a.score < best_sc {
                    continue;
                }
                if canonical_genomic_intervals(idx, a) == orig_fp {
                    matched = true;
                } else {
                    return false;
                }
            }
            matched
        }
        _ => false,
    }
}

/// Smart CSG-native WASP allele-flip verification for a paired-end read pair when flipping up to
/// `m <= 4` SNP bases in R1 and/or R2.
#[allow(clippy::too_many_arguments)]
pub fn wasp_verify_paired_flips(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    pa: &PairedAlignment,
    r1_raw: &[u8],
    r2_raw: &[u8],
    r1_flips: &[(usize, u8)],
    r2_flips: &[(usize, u8)],
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> bool {
    if r1_flips.len() + r2_flips.len() > 4 {
        return false; // cap combinatorial blowup in hypermutated/HLA regions
    }
    if r1_flips.is_empty() && r2_flips.is_empty() {
        return true;
    }

    let mut f1 = r1_raw.to_vec();
    for &(pos, base) in r1_flips {
        if pos < f1.len() {
            f1[pos] = base;
        }
    }
    let mut f2 = r2_raw.to_vec();
    for &(pos, base) in r2_flips {
        if pos < f2.len() {
            f2[pos] = base;
        }
    }

    let (aln_r1, aln_r2) = if pa.r1_is_5p {
        (&pa.mate_5p, &pa.mate_3p)
    } else {
        (&pa.mate_3p, &pa.mate_5p)
    };

    let mm_drop = (cfg.match_score - cfg.mismatch_penalty).max(1);
    let total_flips = r1_flips.len() + r2_flips.len();
    let mut risky = pa.score
        <= min_valid_score(r1_raw.len(), cfg)
            + min_valid_score(r2_raw.len(), cfg)
            + (total_flips as i32).max(1).saturating_mul(mm_drop);
    let mut mkeys = Vec::new();
    let mut mins = Vec::new();
    if !risky {
        for &(pos, _) in r1_flips {
            let op = if aln_r1.read_is_sense {
                pos
            } else {
                r1_raw.len() - 1 - pos
            };
            if wasp_needs_flip_check_n(idx, aln_r1, op, r1_raw.len(), r1_flips.len(), cfg, decoy_mask)
                || window_has_multi_or_decoy_minimizer(idx, r1_raw, pos, &mut mkeys, &mut mins)
                || window_has_multi_or_decoy_minimizer(idx, &f1, pos, &mut mkeys, &mut mins)
            {
                risky = true;
                break;
            }
        }
    }
    if !risky {
        for &(pos, _) in r2_flips {
            let op = if aln_r2.read_is_sense {
                pos
            } else {
                r2_raw.len() - 1 - pos
            };
            if wasp_needs_flip_check_n(idx, aln_r2, op, r2_raw.len(), r2_flips.len(), cfg, decoy_mask)
                || window_has_multi_or_decoy_minimizer(idx, r2_raw, pos, &mut mkeys, &mut mins)
                || window_has_multi_or_decoy_minimizer(idx, &f2, pos, &mut mkeys, &mut mins)
            {
                risky = true;
                break;
            }
        }
    }
    if !risky {
        return true;
    }

    let orig_fp = canonical_pair_footprint(idx, pa);
    match align_paired_reads(idx, &f1, &f2, cfg, scratch) {
        PairedAlignOutcome::Mapped(pairs) if !pairs.is_empty() => {
            let best_sc = pairs.iter().map(|p| p.score).max().unwrap_or(i32::MIN);
            let mut matched = false;
            for p in &pairs {
                if p.score < best_sc {
                    continue;
                }
                if canonical_pair_footprint(idx, p) == orig_fp {
                    matched = true;
                } else {
                    return false;
                }
            }
            matched
        }
        _ => false,
    }
}

/// Fast check whether any minimizer in the `[raw_pos - (k+w), raw_pos + (k+w))` window of `seq`
/// hits a multi-CSG (`slot >> 63 != 0`) or decoy (`SLOT_HAS_DECOY_BIT`) slot in `idx`.
#[inline]
fn window_has_multi_or_decoy_minimizer(
    idx: &MmapIndex,
    seq: &[u8],
    raw_pos: usize,
    mkeys: &mut Vec<u64>,
    mins: &mut Vec<langur_core::seq::ReadMinimizer>,
) -> bool {
    let h = idx.header();
    let k = h.minimizer_k as usize;
    let w = h.minimizer_w as usize;
    let hash_bits = idx.hash_bits();
    let win_lo = raw_pos.saturating_sub(k + w);
    let win_hi = (raw_pos + k + w).min(seq.len());
    if win_hi < win_lo + k {
        return false;
    }
    mkeys.clear();
    mins.clear();
    extract_read_minimizers_clean(&seq[win_lo..win_hi], k, w, hash_bits, mkeys, mins);
    let table = idx.minimizer_table();
    for m in mins.iter() {
        if let Some(slot) = table.lookup_raw_slot(m.hash) {
            if (slot >> 63) != 0 || (slot & SLOT_HAS_DECOY_BIT) != 0 {
                return true;
            }
        }
    }
    false
}

/// Reusable scratch buffers for zero-allocation single-pass CSG-WASP flip verification.
#[derive(Default)]
pub(crate) struct WaspFlipScratch {
    pub(crate) flipped_r1: Vec<u8>,
    pub(crate) flipped_r2: Vec<u8>,
    pub(crate) mkeys: Vec<u64>,
    pub(crate) mins: Vec<langur_core::seq::ReadMinimizer>,
}

/// Production single-end CSG-WASP flip check used directly in `pileup.rs`:
/// subjects the flipped read to the exact same `align_single_read` + `filter_single_for_variants`
/// paralog/decoy margin gate and canonical genomic interval identity check.
#[allow(clippy::too_many_arguments)]
pub(crate) fn wasp_verify_single_flips_strict(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    aln: &ReadAlignment,
    raw_seq: &[u8],
    flips: &[(usize, u8)],
    wasp_risky_competitor: bool,
    cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    align_scratch: &mut AlignScratch,
    wasp_scratch: &mut WaspFlipScratch,
) -> bool {
    if flips.len() > 4 {
        return false;
    }
    if flips.is_empty() {
        return true;
    }

    wasp_scratch.flipped_r1.clear();
    wasp_scratch.flipped_r1.extend_from_slice(raw_seq);
    for &(pos, base) in flips {
        if pos >= wasp_scratch.flipped_r1.len() {
            return false;
        }
        wasp_scratch.flipped_r1[pos] = base;
    }

    let mut risky = wasp_risky_competitor;
    if !risky {
        for &(pos, _) in flips {
            let op = if aln.read_is_sense {
                pos
            } else {
                raw_seq.len() - 1 - pos
            };
            if wasp_needs_flip_check_n(idx, aln, op, raw_seq.len(), flips.len(), cfg, decoy_mask)
                || window_has_multi_or_decoy_minimizer(
                    idx,
                    raw_seq,
                    pos,
                    &mut wasp_scratch.mkeys,
                    &mut wasp_scratch.mins,
                )
                || window_has_multi_or_decoy_minimizer(
                    idx,
                    &wasp_scratch.flipped_r1,
                    pos,
                    &mut wasp_scratch.mkeys,
                    &mut wasp_scratch.mins,
                )
            {
                risky = true;
                break;
            }
        }
    }
    if !risky {
        return true;
    }

    let orig_fp = canonical_genomic_intervals(idx, aln);
    let outcome = align_single_read(idx, &wasp_scratch.flipped_r1, cfg, align_scratch);
    match filter_single_for_variants(
        idx,
        decoy_mask,
        outcome,
        &wasp_scratch.flipped_r1,
        cfg,
        paralog_margin,
        decoy_margin,
        align_scratch,
    ) {
        VariantFilterOutcome::Pass { primary, .. } => {
            canonical_genomic_intervals(idx, &primary) == orig_fp
        }
        _ => false,
    }
}

/// Production paired-end CSG-WASP flip check used directly in `pileup.rs`:
/// subjects the flipped pair to the exact same `align_paired_reads` + `filter_paired_for_variants`
/// paralog/decoy margin gate and canonical genomic pair-footprint identity check.
#[allow(clippy::too_many_arguments)]
pub(crate) fn wasp_verify_paired_flips_strict(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    pa: &PairedAlignment,
    r1_raw: &[u8],
    r2_raw: &[u8],
    r1_flips: &[(usize, u8)],
    r2_flips: &[(usize, u8)],
    wasp_risky_competitor: bool,
    cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    align_scratch: &mut AlignScratch,
    wasp_scratch: &mut WaspFlipScratch,
) -> bool {
    if r1_flips.len() + r2_flips.len() > 4 {
        return false;
    }
    if r1_flips.is_empty() && r2_flips.is_empty() {
        return true;
    }

    wasp_scratch.flipped_r1.clear();
    wasp_scratch.flipped_r1.extend_from_slice(r1_raw);
    for &(pos, base) in r1_flips {
        if pos >= wasp_scratch.flipped_r1.len() {
            return false;
        }
        wasp_scratch.flipped_r1[pos] = base;
    }
    wasp_scratch.flipped_r2.clear();
    wasp_scratch.flipped_r2.extend_from_slice(r2_raw);
    for &(pos, base) in r2_flips {
        if pos >= wasp_scratch.flipped_r2.len() {
            return false;
        }
        wasp_scratch.flipped_r2[pos] = base;
    }

    let (aln_r1, aln_r2) = if pa.r1_is_5p {
        (&pa.mate_5p, &pa.mate_3p)
    } else {
        (&pa.mate_3p, &pa.mate_5p)
    };

    let mm_drop = (cfg.match_score - cfg.mismatch_penalty).max(1);
    let total_flips = r1_flips.len() + r2_flips.len();
    let mut risky = wasp_risky_competitor
        || pa.score
            <= min_valid_score(r1_raw.len(), cfg)
                + min_valid_score(r2_raw.len(), cfg)
                + (total_flips as i32).max(1).saturating_mul(mm_drop);
    if !risky {
        for &(pos, _) in r1_flips {
            let op = if aln_r1.read_is_sense {
                pos
            } else {
                r1_raw.len() - 1 - pos
            };
            if wasp_needs_flip_check_n(idx, aln_r1, op, r1_raw.len(), r1_flips.len(), cfg, decoy_mask)
                || window_has_multi_or_decoy_minimizer(
                    idx,
                    r1_raw,
                    pos,
                    &mut wasp_scratch.mkeys,
                    &mut wasp_scratch.mins,
                )
                || window_has_multi_or_decoy_minimizer(
                    idx,
                    &wasp_scratch.flipped_r1,
                    pos,
                    &mut wasp_scratch.mkeys,
                    &mut wasp_scratch.mins,
                )
            {
                risky = true;
                break;
            }
        }
    }
    if !risky {
        for &(pos, _) in r2_flips {
            let op = if aln_r2.read_is_sense {
                pos
            } else {
                r2_raw.len() - 1 - pos
            };
            if wasp_needs_flip_check_n(idx, aln_r2, op, r2_raw.len(), r2_flips.len(), cfg, decoy_mask)
                || window_has_multi_or_decoy_minimizer(
                    idx,
                    r2_raw,
                    pos,
                    &mut wasp_scratch.mkeys,
                    &mut wasp_scratch.mins,
                )
                || window_has_multi_or_decoy_minimizer(
                    idx,
                    &wasp_scratch.flipped_r2,
                    pos,
                    &mut wasp_scratch.mkeys,
                    &mut wasp_scratch.mins,
                )
            {
                risky = true;
                break;
            }
        }
    }
    if !risky {
        return true;
    }

    let orig_fp = canonical_pair_footprint(idx, pa);
    let outcome = align_paired_reads(
        idx,
        &wasp_scratch.flipped_r1,
        &wasp_scratch.flipped_r2,
        cfg,
        align_scratch,
    );
    match filter_paired_for_variants(
        idx,
        decoy_mask,
        outcome,
        &wasp_scratch.flipped_r1,
        &wasp_scratch.flipped_r2,
        cfg,
        paralog_margin,
        decoy_margin,
        align_scratch,
    ) {
        VariantFilterOutcome::Pass { primary, .. } => {
            canonical_pair_footprint(idx, &primary) == orig_fp
        }
        _ => false,
    }
}

/// Find the primary covering gene `(gene_id_str, gene_name_str)` for `(lidx_chrom_id, pos)`.
fn lookup_covering_gene(idx: &MmapIndex, lidx_chrom_id: u32, pos: u32) -> (String, String) {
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
        for nd in idx.gene_nodes(gid as u32) {
            if nd.len > 0 && pos >= nd.genomic_coord && pos < nd.genomic_coord + nd.len {
                return (
                    idx.get_str(g.gene_id).to_owned(),
                    idx.get_str(g.gene_name).to_owned(),
                );
            }
        }
    }
    (".".to_owned(), ".".to_owned())
}

/// Detailed cluster and RNA-editing neighborhood classification for SNV calling:
/// - `clustered_35bp`: `>= 2` other elevated-VAF (`alt >= 3, VAF >= 0.04`) SNVs within `±35 bp`.
/// - `dense_clustered_35bp`: `>= 4` other elevated-VAF SNVs within `±35 bp` (never exempted even at high VAF).
/// - `adar_150bp`: `>= 1` other same-substitution `A>G`/`T>C` site within `±150 bp`.
/// - `dense_adar_150bp`: `>= 3` other same-substitution `A>G`/`T>C` sites within `±150 bp` (dense Alu editing island).
pub(crate) struct ClusterEditingSets {
    pub(crate) clustered_35bp: FxHashSet<u64>,
    pub(crate) dense_clustered_35bp: FxHashSet<u64>,
    pub(crate) adar_150bp: FxHashSet<u64>,
    pub(crate) dense_adar_150bp: FxHashSet<u64>,
}

pub(crate) fn find_cluster_and_editing_context<A: AlleleObsStore>(
    idx: &MmapIndex,
    profile: &ProfileResult<A>,
) -> ClusterEditingSets {
    // (chrom_id, pos, gkey, is_ag, is_tc)
    let mut sites: Vec<(u32, u32, u64, bool, bool)> =
        Vec::with_capacity(profile.allele_obs.obs_len() / 4);
    profile.allele_obs.for_each_summary(3, |gkey, obs| {
        let best_cnt = obs.best_cnt;
        let (cid, pos) = unpack_genomic_key(gkey);
        let dp = profile.depths.genomic_depth(idx, cid, pos).max(best_cnt);
        // Require VAF >= 0.04 so high-depth sequencing noise (e.g., 2/338 = 0.6%) never creates false clusters!
        if (best_cnt as u64) * 25 < (dp as u64) {
            return;
        }
        let alt_b = decode_base_2bit(obs.best_b);
        let is_ag = obs.ref_base == b'A' && alt_b == b'G';
        let is_tc = obs.ref_base == b'T' && alt_b == b'C';
        sites.push((cid, pos, gkey, is_ag, is_tc));
    });
    sites.sort_unstable_by_key(|&(cid, pos, _, _, _)| (cid, pos));

    let mut clustered_35bp = FxHashSet::default();
    let mut dense_clustered_35bp = FxHashSet::default();
    let mut adar_150bp = FxHashSet::default();
    let mut dense_adar_150bp = FxHashSet::default();
    let n = sites.len();

    for i in 0..n {
        let (cid, pos, gkey, is_ag, is_tc) = sites[i];

        // Count neighbors within +-35 bp (up to 4)
        let mut nb35 = 0u32;
        let mut j = i;
        while j > 0 {
            j -= 1;
            if sites[j].0 != cid || pos - sites[j].1 > 35 {
                break;
            }
            nb35 += 1;
            if nb35 >= 4 {
                break;
            }
        }
        if nb35 < 4 {
            let mut k = i + 1;
            while k < n && sites[k].0 == cid && sites[k].1 - pos <= 35 {
                nb35 += 1;
                if nb35 >= 4 {
                    break;
                }
                k += 1;
            }
        }
        if nb35 >= 2 {
            clustered_35bp.insert(gkey);
        }
        if nb35 >= 4 {
            dense_clustered_35bp.insert(gkey);
        }

        // ADAR1 dsRNA editing cluster: same A>G or T>C substitution within +-150 bp
        if is_ag || is_tc {
            let mut ed_nb = 0u32;
            let mut j = i;
            while j > 0 {
                j -= 1;
                if sites[j].0 != cid || pos - sites[j].1 > 150 {
                    break;
                }
                if (is_ag && sites[j].3) || (is_tc && sites[j].4) {
                    ed_nb += 1;
                    if ed_nb >= 3 {
                        break;
                    }
                }
            }
            if ed_nb < 3 {
                let mut k = i + 1;
                while k < n && sites[k].0 == cid && sites[k].1 - pos <= 150 {
                    if (is_ag && sites[k].3) || (is_tc && sites[k].4) {
                        ed_nb += 1;
                        if ed_nb >= 3 {
                            break;
                        }
                    }
                    k += 1;
                }
            }
            if ed_nb >= 1 {
                adar_150bp.insert(gkey);
            }
            if ed_nb >= 3 {
                dense_adar_150bp.insert(gkey);
            }
        }
    }

    ClusterEditingSets {
        clustered_35bp,
        dense_clustered_35bp,
        adar_150bp,
        dense_adar_150bp,
    }
}

/// O(N) scan of `profile.allele_obs` returning two artifact genomic-key sets:
/// 1. `clustered_35bp`: loci with `>= 2` other *elevated-VAF* alt SNVs (`alt >= 3`, `VAF >= 0.04`)
///    within `±35 bp` on the same chromosome (Alu/LINE/SINE repeat cross-mapping and hyper-editing
///    islands — never triggered by `0.5%` random sequencing errors in deeply expressed genes like `EGFR`!).
/// 2. `adar_150bp`: `A>G` or `T>C` loci with `>= 1` other same-substitution elevated-VAF site within
///    `±150 bp` (ADAR1 dsRNA Alu RNA-editing clusters in panel-free mode without REDIportal).
pub(crate) fn find_clustered_and_editing_keys<A: AlleleObsStore>(
    idx: &MmapIndex,
    profile: &ProfileResult<A>,
) -> (FxHashSet<u64>, FxHashSet<u64>) {
    let ctx = find_cluster_and_editing_context(idx, profile);
    (ctx.clustered_35bp, ctx.adar_150bp)
}

/// Estimate sample-wide diploid null ALT fraction `p_alt0` (median over central autosomal het SNPs)
/// and Beta-Binomial overdispersion `rho_hat` via 1D MLE over untruncated (`[0.05, 0.95]`) autosomal
/// het SNPs so truncating `[0.20, 0.80]` does not artificially underestimate `rho_hat`.
fn calibrate_sample_ase_null(counts: &[(u32, u32)]) -> (f64, f64) {
    if counts.len() < 20 {
        return (0.50, 0.02);
    }
    // Use central symmetric het core (`0.20 <= af <= 0.80`) ONLY for median `p_alt0` location
    // so asymmetric low-VAF somatic/editing tails do not bias `p_alt0` downward.
    let central: Vec<f64> = counts
        .iter()
        .filter_map(|&(k, n)| {
            let f = (k as f64) / (n as f64);
            (0.20..=0.80).contains(&f).then_some(f)
        })
        .collect();
    let mut fracs: Vec<f64> = if central.len() >= 100 {
        central
    } else {
        counts
            .iter()
            .map(|&(k, n)| (k as f64) / (n as f64))
            .collect()
    };
    fracs.sort_by(|a, b| a.total_cmp(b));
    let p_alt0 = fracs[fracs.len() / 2].clamp(0.45, 0.52);

    // Estimate `rho_hat` on the FULL `[0.05, 0.95]` het distribution (no `[0.20, 0.80]` tail
    // truncation!) so diploid biological + technical variance is accurately captured.
    let rho_slice: Vec<(u32, u32)> = counts
        .iter()
        .copied()
        .filter(|&(k, n)| {
            let f = (k as f64) / (n as f64);
            (0.05..=0.95).contains(&f)
        })
        .collect();
    let mle_slice: &[(u32, u32)] = if rho_slice.len() >= 50 {
        &rho_slice
    } else {
        counts
    };

    // Subsample up to 4,000 het SNPs deterministically for fast 1D MLE of rho in [0.002, 0.15]
    let step = (mle_slice.len() / 4_000).max(1);
    let eval_rho = |rho: f64| -> f64 {
        let mut ll = 0.0f64;
        for &(k, n) in mle_slice.iter().step_by(step) {
            ll += log_beta_binomial_pmf(k, n, p_alt0, rho);
        }
        ll
    };
    let mut lo = 0.002f64;
    let mut hi = 0.15f64;
    let phi = 0.618_033_988_75;
    for _ in 0..22 {
        let m1 = hi - phi * (hi - lo);
        let m2 = lo + phi * (hi - lo);
        if eval_rho(m1) > eval_rho(m2) {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    let rho_hat = (0.5 * (lo + hi)).clamp(0.002, 0.15);
    (p_alt0, rho_hat)
}

/// Upper-tail chi-square p-value for `df` degrees of freedom (`df >= 1`), backed by `genomics-core`.
#[inline]
pub fn chi2_sf(stat: f64, df: usize) -> f64 {
    if !stat.is_finite() || stat <= 0.0 || df == 0 {
        return 1.0;
    }
    core_chi2_sf(stat, df as f64).clamp(1e-300, 1.0)
}

/// Benjamini-Hochberg FDR adjustment preserving original index order (backed by `genomics-core`).
#[inline]
pub fn benjamini_hochberg(pvals: &[f64]) -> Vec<f64> {
    core_bh(pvals)
}

/// Run empirical Beta-Binomial SNP-level and gene-level ASE calling from a `ProfileResult`.
pub fn call_ase<A: AlleleObsStore>(
    idx: &MmapIndex,
    profile: &ProfileResult<A>,
    ann: Option<&MmapAnn>,
    binding: Option<&LannBinding>,
    cfg: &AseConfig,
) -> AseResult {
    let chroms = idx.chroms();
    let is_unstranded = profile.resolved_strand_mode == StrandMode::Unstranded;

    struct RawHet {
        chrom: String,
        chrom_id: u32,
        is_autosome: bool,
        is_confirmed_common: bool,
        pos: u32,
        ref_base: char,
        alt_base: char,
        gene_id: String,
        gene_name: String,
        ref_count: u32,
        alt_count: u32,
        dp: u32,
        masked_region: Option<String>,
    }

    let has_gnomad_db = ann.is_some_and(|a| !a.gnomad_snps().is_empty());
    let has_redi_db = ann.is_some_and(|a| !a.redi_sites().is_empty());
    let (clustered_35bp, adar_150bp) = find_clustered_and_editing_keys(idx, profile);
    let mut raw_hets: Vec<RawHet> = Vec::new();

    profile
        .allele_obs
        .for_each_summary(cfg.min_minor_count, |key, obs| {
            if clustered_35bp.contains(&key) {
                return;
            }
            if cfg.exclude_unstranded_overlaps && is_unstranded && obs.overlapping_gene_obs > 0 {
                return;
            }
            let (cid, pos) = unpack_genomic_key(key);
            let best_cnt_raw = obs.best_cnt;
            if obs.best_uniq_starts < cfg.min_unique_starts {
                return;
            }
            let mean_bq = (obs.best_bq_sum as f64) / (best_cnt_raw as f64);
            let mean_ed = (obs.best_end_dist_sum as f64) / (best_cnt_raw as f64);
            if mean_bq < cfg.min_mean_bq || mean_ed < cfg.min_mean_end_dist {
                return;
            }
            // Prefer CSG-WASP allele-flip-verified counts when tracked for this common-BAF/FP SNP.
            let (ref_cnt, best_cnt, dp) =
                if let Some(&(w_ref, w_alt)) = profile.wasp_counts.get(&(key, obs.best_b)) {
                    let w_dp = w_ref.saturating_add(w_alt);
                    if w_dp < cfg.min_dp || w_ref < cfg.min_minor_count || w_alt < cfg.min_minor_count {
                        return;
                    }
                    (w_ref, w_alt, w_dp)
                } else {
                    let raw_dp = profile.depths.genomic_depth(idx, cid, pos).max(obs.tot_alt);
                    let ref_cnt = raw_dp.saturating_sub(obs.tot_alt);
                    let dp = ref_cnt.saturating_add(best_cnt_raw);
                    if dp < cfg.min_dp || ref_cnt < cfg.min_minor_count {
                        return;
                    }
                    (ref_cnt, best_cnt_raw, dp)
                };
            let alt_frac = (best_cnt as f64) / (dp as f64);
            let alt_b = decode_base_2bit(obs.best_b);

            let mut masked_region: Option<String> = None;
            let mut is_confirmed_common_snp = false;
            if let (Some(a), Some(b)) = (ann, binding) {
                if let Some(aid) = b.lidx_to_ann_chrom[cid as usize] {
                    if a.lookup_redi(aid, pos, alt_b).is_some() {
                        return; // never call A-to-I RNA editing as ASE!
                    }
                    if let Some(gs) = a.lookup_gnomad(aid, pos, alt_b) {
                        if (gs.alleles_flags & GNOMAD_FLAG_COMMON_BAF) != 0 {
                            is_confirmed_common_snp = true;
                        }
                    }
                    if let Some(mr) = a.lookup_masked_region(aid, pos) {
                        masked_region = Some(a.get_str(mr.label).to_owned());
                    }
                }
            }

            // For sites not confirmed in `.gann`/`.lann` common BAF SNPs, reject ADAR1 editing
            // clusters and low-VAF RNA-editing/RT artifacts that otherwise bias ASE toward REF.
            if !is_confirmed_common_snp {
                if adar_150bp.contains(&key) {
                    return;
                }
                let is_ag_tc = (obs.ref_base == b'A' && alt_b == b'G')
                    || (obs.ref_base == b'T' && alt_b == b'C');
                if has_gnomad_db {
                    if dp < cfg.min_dp.max(30)
                        || obs.best_uniq_starts < 4
                        || mean_ed < 15.0
                        || best_cnt < 5
                        || ref_cnt < 5
                        || !(0.25..=0.75).contains(&alt_frac)
                    {
                        return;
                    }
                    if !has_redi_db && is_ag_tc && alt_frac < 0.35 {
                        return;
                    }
                } else if best_cnt < 4 || ref_cnt < 4 || !(0.09..=0.91).contains(&alt_frac) {
                    return;
                }
            } else if !(0.02..=0.98).contains(&alt_frac) {
                return;
            }

            let cname = idx.get_str(chroms[cid as usize].name).to_owned();
            let ccanon = canonical_chrom(&cname);
            if masked_region.is_none() {
                if let Some(lbl) = builtin_masked_loci_label(&ccanon, pos) {
                    masked_region = Some(lbl.to_owned());
                }
            }
            let is_autosome = ccanon.parse::<u32>().is_ok_and(|n| (1..=22).contains(&n));
            let (gene_id, gene_name) = lookup_covering_gene(idx, cid, pos);

            raw_hets.push(RawHet {
                chrom: cname,
                chrom_id: cid,
                is_autosome,
                is_confirmed_common: is_confirmed_common_snp,
                pos,
                ref_base: obs.ref_base as char,
                alt_base: alt_b as char,
                gene_id,
                gene_name,
                ref_count: ref_cnt,
                alt_count: best_cnt,
                dp,
                masked_region,
            });
        });

    raw_hets.sort_by_key(|h| (h.chrom_id, h.pos));

    // Calibrate sample-wide null (p_alt0, rho_hat) strictly on unmasked autosomal het SNPs,
    // preferring confirmed common-BAF / WASP-verified het SNPs when abundant.
    let cal_common: Vec<(u32, u32)> = raw_hets
        .iter()
        .filter(|h| {
            h.is_autosome
                && h.is_confirmed_common
                && (!cfg.mask_biological_monoallelic || h.masked_region.is_none())
        })
        .map(|h| (h.alt_count, h.dp))
        .collect();
    let cal_pairs: Vec<(u32, u32)> = if cal_common.len() >= 100 {
        cal_common
    } else {
        raw_hets
            .iter()
            .filter(|h| h.is_autosome && (!cfg.mask_biological_monoallelic || h.masked_region.is_none()))
            .map(|h| (h.alt_count, h.dp))
            .collect()
    };
    let (null_alt_frac, rho_hat) = calibrate_sample_ase_null(&cal_pairs);

    // SNP-level Beta-Binomial LRT
    let mut snps: Vec<AseSnpCall> = Vec::with_capacity(raw_hets.len());
    let mut snp_pvals: Vec<f64> = Vec::with_capacity(raw_hets.len());

    for h in raw_hets {
        let p_hat = ((h.alt_count as f64) / (h.dp as f64)).clamp(1e-6, 1.0 - 1e-6);
        let ll0 = log_beta_binomial_pmf(h.alt_count, h.dp, null_alt_frac, rho_hat);
        let ll1 = log_beta_binomial_pmf(h.alt_count, h.dp, p_hat, rho_hat);
        let lrt = (2.0 * (ll1 - ll0)).max(0.0);
        let pval = chi2_sf(lrt, 1);
        snp_pvals.push(pval);
        let log2_ratio = (((h.alt_count as f64) + 0.5) / ((h.ref_count as f64) + 0.5)).log2();

        snps.push(AseSnpCall {
            chrom: h.chrom,
            chrom_id: h.chrom_id,
            pos: h.pos,
            ref_base: h.ref_base,
            alt_base: h.alt_base,
            gene_id: h.gene_id,
            gene_name: h.gene_name,
            ref_count: h.ref_count,
            alt_count: h.alt_count,
            dp: h.dp,
            alt_frac: p_hat,
            log2_alt_ref: log2_ratio,
            lrt_stat: lrt,
            pvalue: pval,
            fdr: 1.0,
            masked_region: h.masked_region,
        });
    }

    let snp_fdrs = benjamini_hochberg(&snp_pvals);
    for (s, q) in snps.iter_mut().zip(snp_fdrs) {
        s.fdr = q;
    }

    // Gene-level ASE aggregation via Simes' method (`min_{j=1..k} (k * p_(j) / j)`), which is
    // provably valid under positive within-gene dependence (shared fragments covering multiple
    // SNPs in the same transcript) and never inflates significance by summing correlated LRTs.
    let mut by_gene: FxHashMap<String, Vec<usize>> = FxHashMap::default();
    for (i, s) in snps.iter().enumerate() {
        if s.gene_id != "." && (!cfg.mask_biological_monoallelic || s.masked_region.is_none()) {
            by_gene.entry(s.gene_id.clone()).or_default().push(i);
        }
    }

    let mut genes: Vec<AseGeneCall> = Vec::with_capacity(by_gene.len());
    let mut gene_pvals: Vec<f64> = Vec::with_capacity(by_gene.len());
    let mut gkeys: Vec<String> = by_gene.keys().cloned().collect();
    gkeys.sort_unstable();

    for gk in gkeys {
        let idxs = &by_gene[&gk];
        let first = &snps[idxs[0]];
        let mut total_dp = 0u64;
        let mut abs_dev_sum = 0.0f64;
        let mut max_abs_dev = 0.0f64;
        let mut max_lrt = 0.0f64;
        let mut p_sorted: Vec<f64> = Vec::with_capacity(idxs.len());

        for &i in idxs {
            let s = &snps[i];
            total_dp += s.dp as u64;
            let dev = (s.alt_frac - null_alt_frac).abs();
            abs_dev_sum += dev;
            max_abs_dev = max_abs_dev.max(dev);
            max_lrt = max_lrt.max(s.lrt_stat);
            p_sorted.push(s.pvalue);
        }
        p_sorted.sort_by(|a, b| a.total_cmp(b));
        let k = idxs.len();
        let kf = k as f64;
        let mut p_simes = 1.0f64;
        for (rank0, &p) in p_sorted.iter().enumerate() {
            let cand = (kf * p / ((rank0 + 1) as f64)).min(1.0);
            if cand < p_simes {
                p_simes = cand;
            }
        }
        let pval = p_simes.clamp(1e-300, 1.0);
        gene_pvals.push(pval);
        genes.push(AseGeneCall {
            chrom: first.chrom.clone(),
            gene_id: first.gene_id.clone(),
            gene_name: first.gene_name.clone(),
            num_snps: k,
            total_dp,
            mean_abs_dev: abs_dev_sum / kf,
            max_abs_dev,
            combined_stat: max_lrt,
            pvalue: pval,
            fdr: 1.0,
            significant: false,
        });
    }

    let gene_fdrs = benjamini_hochberg(&gene_pvals);
    for (g, q) in genes.iter_mut().zip(gene_fdrs) {
        g.fdr = q;
        g.significant = q <= cfg.fdr_cut && g.mean_abs_dev >= 0.10;
    }

    // Re-check complement_base import usage cleanly
    let _ = complement_base(b'A');

    AseResult {
        null_alt_frac,
        estimated_rho: rho_hat,
        snps,
        genes,
    }
}

/// Write tabix-indexable BGZF SNP-level ASE table (`<prefix>.ase.snps.tsv.gz`).
pub fn write_ase_snps_tsv_gz(path: &Path, res: &AseResult) -> Result<()> {
    write_ase_snps_tsv_gz_with_compression(path, res, Compression::fast())
}

/// Write tabix-indexable BGZF SNP-level ASE table (`<prefix>.ase.snps.tsv.gz`) with configurable compression.
pub fn write_ase_snps_tsv_gz_with_compression(
    path: &Path,
    res: &AseResult,
    compression: Compression,
) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BgzfWriter::new(BufWriter::new(f), compression);
    writeln!(
        w,
        "Chrom\tPos\tRef\tAlt\tGene_ID\tGene_Name\tRef_Count\tAlt_Count\tDP\tAlt_Frac\tLog2_Alt_Ref\tLRT\tPvalue\tFDR\tMasked_Region"
    )?;
    for s in &res.snps {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.3}\t{:.2}\t{:.3e}\t{:.3e}\t{}",
            s.chrom,
            s.pos,
            s.ref_base,
            s.alt_base,
            s.gene_id,
            s.gene_name,
            s.ref_count,
            s.alt_count,
            s.dp,
            s.alt_frac,
            s.log2_alt_ref,
            s.lrt_stat,
            s.pvalue,
            s.fdr,
            s.masked_region.as_deref().unwrap_or("."),
        )?;
    }
    w.finish()?;
    Ok(())
}

/// Write tabix-indexable BGZF gene-level ASE summary table (`<prefix>.ase.genes.tsv.gz`).
pub fn write_ase_genes_tsv_gz(path: &Path, res: &AseResult) -> Result<()> {
    write_ase_genes_tsv_gz_with_compression(path, res, Compression::fast())
}

/// Write tabix-indexable BGZF gene-level ASE summary table (`<prefix>.ase.genes.tsv.gz`) with configurable compression.
pub fn write_ase_genes_tsv_gz_with_compression(
    path: &Path,
    res: &AseResult,
    compression: Compression,
) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BgzfWriter::new(BufWriter::new(f), compression);
    writeln!(
        w,
        "Chrom\tGene_ID\tGene_Name\tNum_SNPs\tTotal_DP\tMean_Abs_Dev\tMax_Abs_Dev\tCombined_LRT\tPvalue\tFDR\tSignificant"
    )?;
    for g in &res.genes {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.2}\t{:.3e}\t{:.3e}\t{}",
            g.chrom,
            g.gene_id,
            g.gene_name,
            g.num_snps,
            g.total_dp,
            g.mean_abs_dev,
            g.max_abs_dev,
            g.combined_stat,
            g.pvalue,
            g.fdr,
            g.significant,
        )?;
    }
    w.finish()?;
    Ok(())
}
