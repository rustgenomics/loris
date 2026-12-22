//! Single-pass zero-BAM canonical/exonic gene fusion detector (`<prefix>.fusions.tsv`).
//!
//! Operates strictly on `VariantFilterOutcome::Unmapped` reads already carrying L1-resident
//! `langur-core` seed hits (`scratch.seed.gene_candidates` / `scratch.seed_r2.gene_candidates`):
//! 1. **Discordant Inter-Genic Spanning Mate Pairs:** independently verifies each mate with
//!    Loris's strict `paralog_margin` & `decoy_margin` single-mate filter; transcript-sense
//!    orientation (`read_is_sense == true`) identifies the 5' partner (`Gene A`) and antisense
//!    orientation (`read_is_sense == false`) identifies the 3' partner (`Gene B`).
//! 2. **Split-Junction Breakpoint Reads:** detects single unmapped reads whose 5' and 3' halves
//!    seed cleanly in two different genes on matching transcript strand, locates the exact
//!    breakpoint maximizing `prefix(GeneA) + suffix(GeneB)` (preferring annotated CSG exon
//!    boundaries), and requires the split alignment to strictly beat both parent genes alone.
//! 3. **Specificity Guards:** two-layer sequence homology paralog filter (Layer 1: `±250 bp`
//!    breakpoint-window seed-and-extend banded local Smith-Waterman in forward + reverse-complement
//!    orientations; Layer 2: synthesized `±50 bp` chimeric probe scored against `langur-core`'s
//!    spliced CSG aligner) plus compact explicit pseudogene guard (`HOMOLOGOUS_PARTNERS`),
//!    same-strand cis-neighbor guard (`READTHROUGH`), `chrM`/rRNA/HLA/Ig/TCR filter
//!    (`IMMUNE_OR_RIBO`), promiscuous partner cap (`PROMISCUOUS_PARTNER`), distinct start-coordinate
//!    deduplication (`PCR_STACK`), and optional `OrfAnnotator` reading-frame classification
//!    (`In_Frame`, `Out_of_Frame`, `5UTR_to_CDS`).

use crate::align_filter::{filter_single_for_variants, DecoyNodeMask, VariantFilterOutcome};
use crate::error::{LorisError, Result};
use crate::lann::format::canonical_chrom;
use crate::orf::OrfAnnotator;
use crate::pileup::UniqueStartTracker;
use langur_core::align::seed::GeneAnchor;
use langur_core::align::{
    align_single_read, AlignConfig, AlignScratch, SingleAlignOutcome, StrandMode,
};
use langur_core::index::MmapIndex;
use langur_core::seq::{append_normalized, append_revcomp_normalized};
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Minimum single-side anchor length (bp) for a split-junction fusion read.
const MIN_SPLIT_ANCHOR: usize = 20;
/// Maximum allowed mismatches on each side of a split-junction fusion read.
const MAX_SPLIT_SIDE_MM: usize = 2;
/// Minimum match advantage of the split fusion over continuing end-to-end in either parent gene.
const MIN_SPLIT_ADVANTAGE_OVER_PARENT: i32 = 6;
/// Maximum genomic distance (bp) for same-strand cis-neighbor readthrough tagging.
const READTHROUGH_MAX_DIST_BP: u32 = 250_000;

/// Configuration for post-pass fusion calling & filtering.
#[derive(Clone, Debug)]
pub struct FusionConfig {
    /// Minimum split-junction reads when no spanning pairs exist (default `2`).
    pub min_split_only_reads: u32,
    /// Minimum distinct split positions when no spanning pairs exist (default `2`).
    pub min_split_only_starts: u32,
    /// Minimum spanning pairs when `>= 1` split read confirms the breakpoint (default `2`).
    pub min_span_with_split: u32,
    /// Minimum spanning pairs (and distinct starts) for spanning-only calls without split reads (default `8`).
    pub min_span_only_pairs: u32,
    /// Maximum shared 17-mers allowed between `GeneA` and `GeneB` breakpoint exons (default `2`).
    pub max_shared_17mers: usize,
    /// Maximum distinct fusion partners allowed per gene before tagging `PROMISCUOUS_PARTNER` (default `4`).
    pub max_partners_per_gene: usize,
}

impl Default for FusionConfig {
    fn default() -> Self {
        Self {
            min_split_only_reads: 2,
            min_split_only_starts: 2,
            min_span_with_split: 2,
            min_span_only_pairs: 8,
            max_shared_17mers: 2,
            max_partners_per_gene: 4,
        }
    }
}

/// Spanning discordant-mate evidence for one ordered `(gene_5p, gene_3p)` pair.
#[derive(Clone, Debug, Default)]
pub struct FusionSpanObs {
    pub spanning_pairs: u32,
    pub unique_starts: UniqueStartTracker,
    /// Furthest 3' CSG offset reached in `gene_5p` by sense mates.
    pub a_max_csg_off: u32,
    /// Earliest 5' CSG offset reached in `gene_3p` by antisense mates.
    pub b_min_csg_off: u32,
}

impl FusionSpanObs {
    pub fn merge_from(&mut self, other: &Self) {
        if self.spanning_pairs == 0 {
            self.a_max_csg_off = other.a_max_csg_off;
            self.b_min_csg_off = other.b_min_csg_off;
        } else if other.spanning_pairs > 0 {
            self.a_max_csg_off = self.a_max_csg_off.max(other.a_max_csg_off);
            self.b_min_csg_off = self.b_min_csg_off.min(other.b_min_csg_off);
        }
        self.spanning_pairs = self.spanning_pairs.saturating_add(other.spanning_pairs);
        self.unique_starts.merge_from(&other.unique_starts);
    }

    pub(crate) fn merge_owned(&mut self, other: Self) {
        if self.spanning_pairs == 0 {
            self.a_max_csg_off = other.a_max_csg_off;
            self.b_min_csg_off = other.b_min_csg_off;
        } else if other.spanning_pairs > 0 {
            self.a_max_csg_off = self.a_max_csg_off.max(other.a_max_csg_off);
            self.b_min_csg_off = self.b_min_csg_off.min(other.b_min_csg_off);
        }
        self.spanning_pairs = self.spanning_pairs.saturating_add(other.spanning_pairs);
        self.unique_starts.merge_owned(other.unique_starts);
    }
}

const _: () = assert!(std::mem::size_of::<FusionSpanObs>() == 32);

/// Breakpoint key for split-junction fusion reads: `(gene_5p, gene_3p, genomic_bp_5p, genomic_bp_3p)`.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub struct FusionSplitKey {
    pub gene_a: u32,
    pub gene_b: u32,
    pub bp_a: u32,
    pub bp_b: u32,
}

/// Split-junction evidence at one exact `(gene_5p, gene_3p, bp_5p, bp_3p)` breakpoint.
#[derive(Clone, Debug, Default)]
pub struct FusionSplitObs {
    pub split_reads: u32,
    pub unique_starts: UniqueStartTracker,
    pub max_min_anchor: u16,
    pub is_exon_boundary: bool,
    pub a_csg_off: u32,
    pub b_csg_off: u32,
}

impl FusionSplitObs {
    pub fn merge_from(&mut self, other: &Self) {
        self.split_reads = self.split_reads.saturating_add(other.split_reads);
        self.unique_starts.merge_from(&other.unique_starts);
        self.max_min_anchor = self.max_min_anchor.max(other.max_min_anchor);
        self.is_exon_boundary |= other.is_exon_boundary;
        if self.a_csg_off == 0 {
            self.a_csg_off = other.a_csg_off;
        }
        if self.b_csg_off == 0 {
            self.b_csg_off = other.b_csg_off;
        }
    }

    pub(crate) fn merge_owned(&mut self, other: Self) {
        self.split_reads = self.split_reads.saturating_add(other.split_reads);
        self.unique_starts.merge_owned(other.unique_starts);
        self.max_min_anchor = self.max_min_anchor.max(other.max_min_anchor);
        self.is_exon_boundary |= other.is_exon_boundary;
        if self.a_csg_off == 0 {
            self.a_csg_off = other.a_csg_off;
        }
        if self.b_csg_off == 0 {
            self.b_csg_off = other.b_csg_off;
        }
    }
}

const _: () = assert!(std::mem::size_of::<FusionSplitObs>() == 32);

/// Per-chunk / global deterministic accumulator for fusion evidence.
#[derive(Clone, Debug, Default)]
pub struct FusionAccum {
    pub spanning: FxHashMap<(u32, u32), FusionSpanObs>,
    pub splits: FxHashMap<FusionSplitKey, FusionSplitObs>,
}

impl FusionAccum {
    pub fn merge_from(&mut self, other: Self) {
        for (k, v) in other.spanning {
            self.spanning
                .entry(k)
                .and_modify(|e| e.merge_from(&v))
                .or_insert(v);
        }
        for (k, v) in other.splits {
            self.splits
                .entry(k)
                .and_modify(|e| e.merge_from(&v))
                .or_insert(v);
        }
    }
}

/// One called & annotated gene fusion record.
#[derive(Clone, Debug)]
pub struct FusionCall {
    pub gene_5p: String,
    pub gene_3p: String,
    pub chrom_5p: String,
    pub breakpoint_5p: u32,
    pub strand_5p: char,
    pub chrom_3p: String,
    pub breakpoint_3p: u32,
    pub strand_3p: char,
    pub split_reads: u32,
    pub split_unique_starts: u32,
    pub spanning_pairs: u32,
    pub span_unique_starts: u32,
    pub max_min_anchor: u16,
    pub exon_boundary: bool,
    pub reading_frame: &'static str,
    pub confidence: &'static str,
    pub filters: Vec<&'static str>,
}

impl FusionCall {
    #[inline]
    pub fn is_pass(&self) -> bool {
        self.filters.is_empty()
    }

    pub fn filter_string(&self) -> String {
        if self.filters.is_empty() {
            "PASS".to_owned()
        } else {
            self.filters.join(";")
        }
    }
}

#[inline]
fn genes_overlap_or_same(idx: &MmapIndex, g1: u32, g2: u32) -> bool {
    if g1 == g2 {
        return true;
    }
    let a = &idx.genes()[g1 as usize];
    let b = &idx.genes()[g2 as usize];
    a.chrom_id == b.chrom_id && a.genomic_start <= b.genomic_end && b.genomic_start <= a.genomic_end
}

#[inline]
fn is_excluded_chrom_or_gene(idx: &MmapIndex, gid: u32) -> bool {
    let g = &idx.genes()[gid as usize];
    let cname = idx.get_str(idx.chroms()[g.chrom_id as usize].name);
    if canonical_chrom(cname) == "MT" {
        return true;
    }
    let gname = idx.get_str(g.gene_name);
    is_immune_or_ribo_name(gname)
}

fn is_immune_or_ribo_name(gname: &str) -> bool {
    let u = gname.to_ascii_uppercase();
    u.starts_with("HLA-")
        || u.starts_with("IGH")
        || u.starts_with("IGK")
        || u.starts_with("IGL")
        || u.starts_with("TRAV")
        || u.starts_with("TRBV")
        || u.starts_with("TRGV")
        || u.starts_with("TRDV")
        || u.starts_with("TRAC")
        || u.starts_with("TRBC")
        || u.starts_with("RPL")
        || u.starts_with("RPS")
        || u.starts_with("MRPL")
        || u.starts_with("MRPS")
        || u.starts_with("MT-")
        || u.starts_with("RNA18")
        || u.starts_with("RNA28")
        || u.starts_with("RNA5S")
}

/// Returns `true` if `s` is an explicit pseudogene suffix `P<digits>` (e.g. `P1`, `P5`, `P12`).
#[inline]
fn is_pseudogene_suffix(s: &str) -> bool {
    let b = s.as_bytes();
    b.len() >= 2 && b[0] == b'P' && b[1..].iter().all(u8::is_ascii_digit)
}

/// Strip a trailing `P<digits>` pseudogene suffix if present, returning the parent stem.
#[inline]
fn strip_pseudogene_suffix(s: &str) -> Option<&str> {
    let p_pos = s.rfind('P')?;
    if p_pos >= 3 && is_pseudogene_suffix(&s[p_pos..]) {
        Some(&s[..p_pos])
    } else {
        None
    }
}

/// Compact explicit parent/pseudogene symbol guard (`PTEN::PTENP1`, `FTL::FTLP3`, `UBB::UBBP4`,
/// `B2M::B2MP1`, `PTENP1::PTENP2`), catching diverged processed pseudogenes even when breakpoint
/// exons fall below sequence-alignment identity thresholds.
///
/// - Branch 1 (`PARENT::PARENTP<digits>`): requires `parent.len() >= 4` or one of the canonical
///   3-letter pseudogene parents (`FTL`, `UBB`, `B2M`, `HBA`, `HBB`) so non-pseudogene 3-letter
///   collisions like `DAP::DAPP1` are never falsely filtered.
/// - Branch 2 (`PARENTP<m>::PARENTP<n>`): requires the stripped parent stem `pa` to actually exist
///   as a gene symbol in the loaded index (so real protein-coding families like `ARHGAP1::ARHGAP26`,
///   `AKAP1::AKAP9`, `RANBP1::RANBP2`, `PARP1::PARP14`, `CASP1::CASP3`, etc. are never falsely
///   filtered, while `PTENP1::PTENP2` is caught whenever `PTEN` is annotated).
fn is_pseudogene_pair(idx: &MmapIndex, name_a: &str, name_b: &str) -> bool {
    let a_up = name_a.to_ascii_uppercase();
    let b_up = name_b.to_ascii_uppercase();
    let root_a = a_up.split('-').next().unwrap_or(&a_up);
    let root_b = b_up.split('-').next().unwrap_or(&b_up);
    if root_a.len() < 3 || root_b.len() < 3 {
        return false;
    }
    let valid_parent_len = |p: &str| {
        p.len() >= 4 || matches!(p, "FTL" | "UBB" | "B2M" | "HBA" | "HBB")
    };
    if (valid_parent_len(root_b) && root_a.strip_prefix(root_b).is_some_and(is_pseudogene_suffix))
        || (valid_parent_len(root_a)
            && root_b.strip_prefix(root_a).is_some_and(is_pseudogene_suffix))
    {
        return true;
    }
    if let (Some(pa), Some(pb)) = (
        strip_pseudogene_suffix(root_a),
        strip_pseudogene_suffix(root_b),
    ) {
        if pa == pb
            && valid_parent_len(pa)
            && idx
                .genes()
                .iter()
                .any(|g| idx.get_str(g.gene_name).eq_ignore_ascii_case(pa))
        {
            return true;
        }
    }
    false
}

/// Canonical molecule-start hash shared across both clipped-mapped and unmapped-split paths:
/// hashes the 5' start coordinate of the fragment in `gene_a` together with the split `cut`,
/// independent of CSG node IDs or which detection path observed the read.
#[inline]
fn fusion_split_start_hash(a_csg_off: u32, cut: usize) -> u32 {
    let frag_5p_a = a_csg_off.saturating_sub(cut as u32);
    frag_5p_a.wrapping_mul(0x9E37_79B1) ^ (cut as u32).wrapping_mul(0x85EB_CA6B)
}

/// Inspect a single mapped read carrying a large (`>= 20 bp`) soft-clip for a split-junction
/// fusion whose clipped tail aligns cleanly into a second non-overlapping gene.
#[allow(clippy::too_many_arguments)]
fn detect_clipped_mapped_read_fusion(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    aln: &langur_core::align::ReadAlignment,
    raw_seq: &[u8],
    cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    scratch: &mut AlignScratch,
    orient_buf: &mut Vec<u8>,
) -> Option<PendingSplitCandidate> {
    let rlen = raw_seq.len();
    let left_clip = aln.soft_left as usize;
    let right_clip = aln.soft_right as usize;
    if left_clip < MIN_SPLIT_ANCHOR && right_clip < MIN_SPLIT_ANCHOR {
        return None;
    }
    let read_end = rlen.saturating_sub(right_clip);
    let aligned_len = read_end.saturating_sub(left_clip);
    if aligned_len < MIN_SPLIT_ANCHOR {
        return None;
    }
    // Require the aligned primary anchor itself to be high-identity (`>= 85%` of `aligned_len`)
    // so lowered-threshold clipped-split fallback alignments never admit noisy anchors.
    let min_primary_sc = ((aligned_len as f32) * (cfg.match_score as f32) * 0.85).floor() as i32;
    if aln.score < min_primary_sc {
        return None;
    }
    let primary_gid = aln.gene_id;
    if is_excluded_chrom_or_gene(idx, primary_gid) {
        return None;
    }
    orient_buf.clear();
    if aln.read_is_sense {
        append_normalized(raw_seq, orient_buf);
    } else {
        append_revcomp_normalized(raw_seq, orient_buf);
    }
    if orient_buf.len() != rlen {
        return None;
    }

    // Align ONLY the clipped tail (>= 20 bp) to find the partner gene (fast, only triggers on large clips!).
    // Reject 3-piece junk chimeras whose primary anchor carries a large soft-clip (`> 8 bp`) on the
    // opposite end from the fusion breakpoint.
    let (clip_is_right, clip_slice, other_clip) = if right_clip >= left_clip {
        (true, &orient_buf[read_end..], left_clip)
    } else {
        (false, &orient_buf[..left_clip], right_clip)
    };
    if clip_slice.len() < MIN_SPLIT_ANCHOR || other_clip > 8 {
        return None;
    }

    let mut se_cfg = cfg.clone();
    se_cfg.strand_mode = StrandMode::ForwardFR;
    se_cfg.adapter_rescue = false;
    let min_clip_sc = ((clip_slice.len() as f32) * (cfg.match_score as f32) * 0.85).floor() as i32;
    let out = align_single_read(idx, clip_slice, &se_cfg, scratch);
    let VariantFilterOutcome::Pass { primary: partner, .. } = filter_single_for_variants(
        idx,
        decoy_mask,
        out,
        clip_slice,
        &se_cfg,
        paralog_margin,
        decoy_margin,
        scratch,
    ) else {
        return None;
    };
    if partner.score < min_clip_sc || !partner.read_is_sense {
        return None;
    }
    // Require partner alignment to abut the breakpoint (no large unaligned gap/adapter at junction),
    // have no large distal junk clip (`partner_outer_clip <= 8`), and retain >= MIN_SPLIT_ANCHOR
    // aligned bases inside the clipped tail.
    let (partner_jnc_gap, partner_outer_clip) = if clip_is_right {
        (partner.soft_left as usize, partner.soft_right as usize)
    } else {
        (partner.soft_right as usize, partner.soft_left as usize)
    };
    let partner_aligned_len = clip_slice
        .len()
        .saturating_sub(partner.soft_left as usize)
        .saturating_sub(partner.soft_right as usize);
    if partner_jnc_gap > 4 || partner_outer_clip > 8 || partner_aligned_len < MIN_SPLIT_ANCHOR {
        return None;
    }
    let partner_gid = partner.gene_id;
    if genes_overlap_or_same(idx, primary_gid, partner_gid)
        || is_excluded_chrom_or_gene(idx, partner_gid)
    {
        return None;
    }

    // Order (5' partner = gene_a, 3' partner = gene_b) and slide cut across microhomology
    // strictly inside each partner's terminal `AlignSeg` CSG node (so spliced reads that skipped
    // an alternative exon never slide across a splice junction into a skipped exon).
    let (
        ga,
        gb,
        a_csg_off_approx,
        b_csg_off_approx,
        cut_approx,
        a_start,
        b_start,
        a_node_lo,
        a_node_hi,
        b_node_lo,
        b_node_hi,
    ) = if clip_is_right {
        let n_a = idx.gene_nodes(primary_gid);
        let n_b = idx.gene_nodes(partner_gid);
        let nd_a = &n_a[aln.last_node() as usize];
        let nd_b = &n_b[partner.first_node() as usize];
        let a_end = nd_a.gene_seq_offset + aln.end_offset_in_last_node();
        let b_beg = nd_b.gene_seq_offset + partner.start_offset_in_first_node();
        let a_off = a_end.saturating_sub(1);
        let a_st = (a_off as i64) + 1 - (read_end as i64);
        let b_st = (b_beg as i64) - ((read_end + partner.soft_left as usize) as i64);
        (
            primary_gid,
            partner_gid,
            a_off,
            b_beg,
            read_end,
            a_st,
            b_st,
            nd_a.gene_seq_offset as i64,
            (nd_a.gene_seq_offset + nd_a.len) as i64,
            nd_b.gene_seq_offset as i64,
            (nd_b.gene_seq_offset + nd_b.len) as i64,
        )
    } else {
        let n_a = idx.gene_nodes(partner_gid);
        let n_b = idx.gene_nodes(primary_gid);
        let nd_a = &n_a[partner.last_node() as usize];
        let nd_b = &n_b[aln.first_node() as usize];
        let a_end = nd_a.gene_seq_offset + partner.end_offset_in_last_node();
        let b_beg = nd_b.gene_seq_offset + aln.start_offset_in_first_node();
        let a_off = a_end.saturating_sub(1);
        let cut_a = left_clip.saturating_sub(partner.soft_right as usize);
        let a_st = (a_off as i64) + 1 - (cut_a as i64);
        let b_st = (b_beg as i64) - (left_clip as i64);
        (
            partner_gid,
            primary_gid,
            a_off,
            b_beg,
            left_clip,
            a_st,
            b_st,
            nd_a.gene_seq_offset as i64,
            (nd_a.gene_seq_offset + nd_a.len) as i64,
            nd_b.gene_seq_offset as i64,
            (nd_b.gene_seq_offset + nd_b.len) as i64,
        )
    };

    let mut best_cut = cut_approx;
    let mut best_a_csg = a_csg_off_approx;
    let mut best_b_csg = b_csg_off_approx;
    let (mut best_bp_a, _, _, mut best_da) = csg_off_to_genomic(idx, ga, a_csg_off_approx)?;
    let (mut best_bp_b, _, mut best_db, _) = csg_off_to_genomic(idx, gb, b_csg_off_approx)?;
    let mut best_is_bnd = best_da <= 2 && best_db <= 2;

    if partner_jnc_gap == 0 && rlen >= 2 * MIN_SPLIT_ANCHOR {
        let seq_a = idx.gene_seq(ga);
        let seq_b = idx.gene_seq(gb);
        let lo_cut = cut_approx.saturating_sub(8).max(MIN_SPLIT_ANCHOR);
        let hi_cut = (cut_approx + 8).min(rlen - MIN_SPLIT_ANCHOR);
        let win_lo = lo_cut
            .saturating_sub(6)
            .max((a_node_lo - a_start).max(0) as usize);
        let win_hi = (hi_cut + 6)
            .min(rlen)
            .min((b_node_hi - b_start).max(0) as usize);
        let mut best_win_score = i32::MIN;
        for cut in lo_cut..=hi_cut {
            let a_end_i = a_start + (cut as i64) - 1;
            let b_beg_i = b_start + (cut as i64);
            if a_end_i < a_node_lo
                || a_end_i >= a_node_hi
                || b_beg_i < b_node_lo
                || b_beg_i >= b_node_hi
                || (a_end_i as usize) >= seq_a.len()
                || (b_beg_i as usize) >= seq_b.len()
            {
                continue;
            }
            let Some((bp_a, _, _, da)) = csg_off_to_genomic(idx, ga, a_end_i as u32) else {
                continue;
            };
            let Some((bp_b, _, db, _)) = csg_off_to_genomic(idx, gb, b_beg_i as u32) else {
                continue;
            };
            let mut sc = 0i32;
            for (p, &ob) in orient_buf.iter().enumerate().take(cut).skip(win_lo) {
                let ai = a_start + (p as i64);
                if ai >= a_node_lo && ai < a_node_hi && (ai as usize) < seq_a.len() && seq_a[ai as usize] == ob {
                    sc += 1;
                }
            }
            for (p, &ob) in orient_buf.iter().enumerate().take(win_hi).skip(cut) {
                let bi = b_start + (p as i64);
                if bi >= b_node_lo && bi < b_node_hi && (bi as usize) < seq_b.len() && seq_b[bi as usize] == ob {
                    sc += 1;
                }
            }
            let is_bnd = da <= 2 && db <= 2;
            let cand_rank = (
                sc,
                is_bnd,
                std::cmp::Reverse(da.saturating_add(db)),
                std::cmp::Reverse(cut.abs_diff(cut_approx)),
            );
            let cur_rank = (
                best_win_score,
                best_is_bnd,
                std::cmp::Reverse(best_da.saturating_add(best_db)),
                std::cmp::Reverse(best_cut.abs_diff(cut_approx)),
            );
            if cand_rank > cur_rank {
                best_win_score = sc;
                best_cut = cut;
                best_a_csg = a_end_i as u32;
                best_b_csg = b_beg_i as u32;
                best_bp_a = bp_a;
                best_bp_b = bp_b;
                best_da = da;
                best_db = db;
                best_is_bnd = is_bnd;
            }
        }
    }

    let is_bnd = best_da <= 4 && best_db <= 4;
    let min_anchor = best_cut.min(rlen - best_cut) as u16;
    if (min_anchor as usize) < MIN_SPLIT_ANCHOR {
        return None;
    }

    Some(PendingSplitCandidate {
        key: FusionSplitKey {
            gene_a: ga,
            gene_b: gb,
            bp_a: best_bp_a,
            bp_b: best_bp_b,
        },
        start_hash: fusion_split_start_hash(best_a_csg, best_cut),
        min_anchor,
        is_exon_boundary: is_bnd,
        a_csg_off: best_a_csg,
        b_csg_off: best_b_csg,
        cut: best_cut,
        is_sense: aln.read_is_sense,
        need_decoy_a: false,
        need_decoy_b: false,
    })
}

/// Screen a single-end mapped read carrying a large (`>= 20 bp`) soft-clip for a split-junction fusion.
#[allow(clippy::too_many_arguments)]
pub fn screen_clipped_mapped_read_for_fusion(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    aln: &langur_core::align::ReadAlignment,
    raw_seq: &[u8],
    cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    scratch: &mut AlignScratch,
    orient_buf: &mut Vec<u8>,
    acc: &mut FusionAccum,
) {
    if let Some(cand) = detect_clipped_mapped_read_fusion(
        idx,
        decoy_mask,
        aln,
        raw_seq,
        cfg,
        paralog_margin,
        decoy_margin,
        scratch,
        orient_buf,
    ) {
        record_pending_split(&cand, acc);
    }
}

/// Screen a mapped paired-end fragment whose mates carry large (`>= 20 bp`) soft-clips,
/// deduplicating overlapping R1+R2 mates so one chimeric cDNA molecule contributes at most
/// 1 split fragment and 1 unique start (preventing 1-molecule RT-ligation chimeras from
/// double-counting as `2s(2)`).
#[allow(clippy::too_many_arguments)]
pub fn screen_clipped_mapped_pair_for_fusion(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    mate_5p: &langur_core::align::ReadAlignment,
    seq_5p: &[u8],
    mate_3p: &langur_core::align::ReadAlignment,
    seq_3p: &[u8],
    cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    scratch: &mut AlignScratch,
    orient_buf: &mut Vec<u8>,
    acc: &mut FusionAccum,
) {
    let c5 = if mate_5p.soft_left >= 20 || mate_5p.soft_right >= 20 {
        detect_clipped_mapped_read_fusion(
            idx,
            decoy_mask,
            mate_5p,
            seq_5p,
            cfg,
            paralog_margin,
            decoy_margin,
            scratch,
            orient_buf,
        )
    } else {
        None
    };
    let c3 = if mate_3p.soft_left >= 20 || mate_3p.soft_right >= 20 {
        detect_clipped_mapped_read_fusion(
            idx,
            decoy_mask,
            mate_3p,
            seq_3p,
            cfg,
            paralog_margin,
            decoy_margin,
            scratch,
            orient_buf,
        )
    } else {
        None
    };
    record_pair_split_candidates(c5, c3, acc);
}

/// Convert a 0-based `csg_off` inside `gene_id` to `(genomic_pos, node_idx, dist_to_node_start, dist_to_node_end)`.
fn csg_off_to_genomic(idx: &MmapIndex, gene_id: u32, csg_off: u32) -> Option<(u32, u16, u32, u32)> {
    let g = &idx.genes()[gene_id as usize];
    let nodes = idx.gene_nodes(gene_id);
    let ni = nodes.partition_point(|n| n.gene_seq_offset + n.len <= csg_off);
    let nd = nodes.get(ni)?;
    if csg_off < nd.gene_seq_offset || csg_off >= nd.gene_seq_offset + nd.len {
        return None;
    }
    let rel = csg_off - nd.gene_seq_offset;
    let dist_start = rel;
    let dist_end = (nd.len - 1).saturating_sub(rel);
    let gpos = if g.is_pos_strand() {
        nd.genomic_coord + rel
    } else {
        nd.genomic_coord + nd.len - 1 - rel
    };
    Some((gpos, ni as u16, dist_start, dist_end))
}

#[derive(Clone, Copy)]
struct PendingSplitCandidate {
    key: FusionSplitKey,
    start_hash: u32,
    min_anchor: u16,
    is_exon_boundary: bool,
    a_csg_off: u32,
    b_csg_off: u32,
    cut: usize,
    is_sense: bool,
    need_decoy_a: bool,
    need_decoy_b: bool,
}

#[allow(clippy::too_many_arguments)]
fn verify_split_half_clears_decoys(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    half_sense_seq: &[u8],
    expected_gid: u32,
    cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    scratch: &mut AlignScratch,
) -> bool {
    let mut se_cfg = cfg.clone();
    se_cfg.strand_mode = StrandMode::ForwardFR;
    se_cfg.adapter_rescue = false;
    let out = align_single_read(idx, half_sense_seq, &se_cfg, scratch);
    matches!(
        filter_single_for_variants(
            idx,
            decoy_mask,
            out,
            half_sense_seq,
            &se_cfg,
            paralog_margin,
            decoy_margin,
            scratch,
        ),
        VariantFilterOutcome::Pass { primary, .. }
            if primary.gene_id == expected_gid && primary.read_is_sense
    )
}

#[inline]
fn record_pending_split(cand: &PendingSplitCandidate, acc: &mut FusionAccum) {
    let entry = acc.splits.entry(cand.key).or_default();
    entry.split_reads = entry.split_reads.saturating_add(1);
    entry.unique_starts.record(cand.start_hash);
    entry.max_min_anchor = entry.max_min_anchor.max(cand.min_anchor);
    entry.is_exon_boundary |= cand.is_exon_boundary;
    entry.a_csg_off = cand.a_csg_off;
    entry.b_csg_off = cand.b_csg_off;
}

/// Deduplicate split candidates from the two mates of a single paired-end fragment.
/// If both mates detect the same gene pair (overlapping mates spanning one chimeric molecule),
/// record ONE fragment observation with a single deterministic start hash (`first.start_hash`)
/// and the stronger anchor / exon-boundary evidence.
#[inline]
fn record_pair_split_candidates(
    first: Option<PendingSplitCandidate>,
    second: Option<PendingSplitCandidate>,
    acc: &mut FusionAccum,
) {
    match (first, second) {
        (Some(c1), Some(c2))
            if (c1.key.gene_a == c2.key.gene_a && c1.key.gene_b == c2.key.gene_b)
                || (c1.key.gene_a == c2.key.gene_b && c1.key.gene_b == c2.key.gene_a) =>
        {
            let mut merged = if (c2.is_exon_boundary, c2.min_anchor) > (c1.is_exon_boundary, c1.min_anchor) {
                c2
            } else {
                c1
            };
            merged.min_anchor = merged.min_anchor.max(c1.min_anchor.max(c2.min_anchor));
            merged.is_exon_boundary = c1.is_exon_boundary || c2.is_exon_boundary;
            merged.start_hash = c1.start_hash;
            record_pending_split(&merged, acc);
        }
        (Some(c1), Some(c2)) => {
            record_pending_split(&c1, acc);
            record_pending_split(&c2, acc);
        }
        (Some(c), None) | (None, Some(c)) => record_pending_split(&c, acc),
        (None, None) => {}
    }
}

/// Inspect one unmapped read's fresh `seed` candidates for a split inter-genic fusion junction.
/// Pure function: returns `Some(PendingSplitCandidate)` when a split passes end-to-end DP.
fn detect_split_fusion_on_read(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    cands: &[langur_core::align::seed::GeneCandidate],
    seed_workspace: &langur_core::align::seed::SeedScratch,
    raw_seq: &[u8],
    orient_buf: &mut Vec<u8>,
) -> Option<PendingSplitCandidate> {
    let rlen = raw_seq.len();
    if rlen < 2 * MIN_SPLIT_ANCHOR || cands.len() < 2 {
        return None;
    }

    // Extract top <= 4 distinct-gene candidates with clean CsgNode anchors.
    // On short reads (<= 85 bp), requiring >= 2 minimizers (k=17, w=8) on BOTH halves leaves
    // only a ~5-15 bp central split window; relaxing to >= 1 seed hit on <= 85 bp unmapped reads
    // widens split-fusion sensitivity ~4-5x while keeping all downstream MIN_SPLIT_ANCHOR (20 bp),
    // end-to-end match, MIN_SPLIT_ADVANTAGE_OVER_PARENT (6), and exon-boundary guards intact.
    let min_seed_hits: u32 = if rlen <= 85 { 1 } else { 2 };
    let max_cands_scan: usize = if rlen <= 85 { 8 } else { 6 };
    struct AnchorCand {
        gene_id: u32,
        is_sense: bool,
        csg_anchor_off: u32,
        read_pos: u32,
        node_id: u16,
    }
    let mut top: Vec<AnchorCand> = Vec::with_capacity(4);
    for c in cands.iter().take(max_cands_scan) {
        if c.hit_count() < min_seed_hits {
            continue;
        }
        let gid = c.gene_id();
        if is_excluded_chrom_or_gene(idx, gid) {
            continue;
        }
        if top.iter().any(|t| t.gene_id == gid) {
            continue;
        }
        let anchor = seed_workspace.candidate_anchors(c).find_map(|a| match a {
            GeneAnchor::CsgNode {
                node_id,
                node_offset,
                oriented_read_pos,
            } => Some((node_id, node_offset, oriented_read_pos)),
            GeneAnchor::AnnoJunction { .. } => None,
        });
        let Some((nid, noff, rpos)) = anchor else {
            continue;
        };
        let nd = &idx.gene_nodes(gid)[nid as usize];
        top.push(AnchorCand {
            gene_id: gid,
            is_sense: c.read_is_sense(),
            csg_anchor_off: nd.gene_seq_offset + noff,
            read_pos: rpos,
            node_id: nid,
        });
        if top.len() >= 4 {
            break;
        }
    }
    if top.len() < 2 {
        return None;
    }

    // Find best pair `(left, right)` on the SAME transcript strand with non-overlapping genes
    let mut best_pair: Option<(usize, usize)> = None;
    let mut best_sep: u32 = 0;
    for i in 0..top.len() {
        for j in (i + 1)..top.len() {
            if top[i].is_sense != top[j].is_sense {
                continue;
            }
            if genes_overlap_or_same(idx, top[i].gene_id, top[j].gene_id) {
                continue;
            }
            let (li, ri) = if top[i].read_pos <= top[j].read_pos {
                (i, j)
            } else {
                (j, i)
            };
            let sep = top[ri].read_pos.saturating_sub(top[li].read_pos);
            if sep >= 18 && sep > best_sep {
                best_sep = sep;
                best_pair = Some((li, ri));
            }
        }
    }
    let (li, ri) = best_pair?;
    let left = &top[li];
    let right = &top[ri];

    orient_buf.clear();
    if left.is_sense {
        append_normalized(raw_seq, orient_buf);
    } else {
        append_revcomp_normalized(raw_seq, orient_buf);
    }
    if orient_buf.len() != rlen {
        return None;
    }

    let seq_a = idx.gene_seq(left.gene_id);
    let seq_b = idx.gene_seq(right.gene_id);
    let a_start = (left.csg_anchor_off as i64) - (left.read_pos as i64);
    let b_start = (right.csg_anchor_off as i64) - (right.read_pos as i64);

    // Prefix match counts in Gene A and suffix match counts in Gene B (stack-allocated for <=511 bp)
    let mut pref_stack = [0i32; 512];
    let mut suff_stack = [0i32; 512];
    let mut pref_heap: Vec<i32>;
    let mut suff_heap: Vec<i32>;
    let (pref_a, suff_b): (&mut [i32], &mut [i32]) = if rlen < 512 {
        (&mut pref_stack[..=rlen], &mut suff_stack[..=rlen])
    } else {
        pref_heap = vec![0i32; rlen + 1];
        suff_heap = vec![0i32; rlen + 1];
        (&mut pref_heap[..], &mut suff_heap[..])
    };
    pref_a[0] = 0;
    let mut full_a_matches = 0i32;
    for p in 0..rlen {
        let ai = a_start + (p as i64);
        let m = if ai >= 0 && (ai as usize) < seq_a.len() && seq_a[ai as usize] == orient_buf[p] {
            1
        } else {
            0
        };
        pref_a[p + 1] = pref_a[p] + m;
        full_a_matches += m;
    }

    suff_b[rlen] = 0;
    let mut full_b_matches = 0i32;
    for p in (0..rlen).rev() {
        let bi = b_start + (p as i64);
        let m = if bi >= 0 && (bi as usize) < seq_b.len() && seq_b[bi as usize] == orient_buf[p] {
            1
        } else {
            0
        };
        suff_b[p] = suff_b[p + 1] + m;
        full_b_matches += m;
    }

    // Sweep cut in MIN_SPLIT_ANCHOR..=(rlen - MIN_SPLIT_ANCHOR), breaking ties by exact CSG exon boundary!
    let mut best_cut = 0usize;
    let mut best_score = -1i32;
    let mut best_is_boundary = false;
    let mut best_bp_a = 0u32;
    let mut best_bp_b = 0u32;
    let mut best_csg_a = 0u32;
    let mut best_csg_b = 0u32;

    for cut in MIN_SPLIT_ANCHOR..=(rlen - MIN_SPLIT_ANCHOR) {
        let lm = pref_a[cut];
        let rm = suff_b[cut];
        let l_mm = (cut as i32) - lm;
        let r_mm = ((rlen - cut) as i32) - rm;
        if l_mm > (MAX_SPLIT_SIDE_MM as i32) || r_mm > (MAX_SPLIT_SIDE_MM as i32) {
            continue;
        }
        let a_end_i = a_start + (cut as i64) - 1;
        let b_beg_i = b_start + (cut as i64);
        if a_end_i < 0
            || (a_end_i as usize) >= seq_a.len()
            || b_beg_i < 0
            || (b_beg_i as usize) >= seq_b.len()
        {
            continue;
        }
        let Some((bp_a, _, _, dist_a_end)) = csg_off_to_genomic(idx, left.gene_id, a_end_i as u32) else {
            continue;
        };
        let Some((bp_b, _, dist_b_start, _)) = csg_off_to_genomic(idx, right.gene_id, b_beg_i as u32) else {
            continue;
        };
        let is_bnd = dist_a_end <= 2 && dist_b_start <= 2;
        let total = lm + rm;
        // Prefer higher match count; break ties within 0 mismatches in favor of exact exon boundary
        if total > best_score || (total == best_score && is_bnd && !best_is_boundary) {
            best_score = total;
            best_cut = cut;
            best_is_boundary = is_bnd;
            best_bp_a = bp_a;
            best_bp_b = bp_b;
            best_csg_a = a_end_i as u32;
            best_csg_b = b_beg_i as u32;
        }
    }

    if best_cut == 0 {
        return None;
    }
    // Critical paralog guard: split must beat BOTH parent genes end-to-end by >= MIN_SPLIT_ADVANTAGE_OVER_PARENT
    let best_single = full_a_matches.max(full_b_matches);
    if best_score < best_single + MIN_SPLIT_ADVANTAGE_OVER_PARENT {
        return None;
    }
    let min_anchor = best_cut.min(rlen - best_cut) as u16;
    let key = FusionSplitKey {
        gene_a: left.gene_id,
        gene_b: right.gene_id,
        bp_a: best_bp_a,
        bp_b: best_bp_b,
    };
    let start_hash = fusion_split_start_hash(best_csg_a, best_cut);
    let ga = &idx.genes()[left.gene_id as usize];
    let gb = &idx.genes()[right.gene_id as usize];
    let need_decoy_a = decoy_mask.node_has_decoy[(ga.node_offset as usize) + (left.node_id as usize)];
    let need_decoy_b = decoy_mask.node_has_decoy[(gb.node_offset as usize) + (right.node_id as usize)];
    Some(PendingSplitCandidate {
        key,
        start_hash,
        min_anchor,
        is_exon_boundary: best_is_boundary,
        a_csg_off: best_csg_a,
        b_csg_off: best_csg_b,
        cut: best_cut,
        is_sense: left.is_sense,
        need_decoy_a,
        need_decoy_b,
    })
}

/// Fallback for unmapped mates with `>= 2` seeded gene candidates where single-diagonal
/// `detect_split_fusion_on_read` failed (e.g., split-fusion read crossing an alternative-splicing
/// exon-skipping junction inside the 5' or 3' partner): aligns the read via CSG spliced alignment
/// and routes any primary hit carrying `soft_left >= 20 || soft_right >= 20` through
/// `detect_clipped_mapped_read_fusion`.
#[allow(clippy::too_many_arguments)]
fn try_clipped_split_fallback(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    raw_seq: &[u8],
    expected_sense: Option<bool>,
    cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    scratch: &mut AlignScratch,
    orient_buf: &mut Vec<u8>,
) -> Option<PendingSplitCandidate> {
    if raw_seq.len() < 2 * MIN_SPLIT_ANCHOR {
        return None;
    }
    let mut se_cfg = cfg.clone();
    se_cfg.strand_mode = StrandMode::Unstranded;
    se_cfg.adapter_rescue = false;
    se_cfg.min_score_frac = se_cfg.min_score_frac.min(0.45);
    let out = align_single_read(idx, raw_seq, &se_cfg, scratch);
    let VariantFilterOutcome::Pass { primary, .. } = filter_single_for_variants(
        idx,
        decoy_mask,
        out,
        raw_seq,
        &se_cfg,
        paralog_margin,
        decoy_margin,
        scratch,
    ) else {
        return None;
    };
    if let Some(exp) = expected_sense {
        if primary.read_is_sense != exp {
            return None;
        }
    }
    if (primary.soft_left as usize) < MIN_SPLIT_ANCHOR
        && (primary.soft_right as usize) < MIN_SPLIT_ANCHOR
    {
        return None;
    }
    detect_clipped_mapped_read_fusion(
        idx,
        decoy_mask,
        &primary,
        raw_seq,
        cfg,
        paralog_margin,
        decoy_margin,
        scratch,
        orient_buf,
    )
}

/// Screen an unmapped PE fragment `(s1, s2)` for BOTH split-junction reads and discordant
/// inter-genic spanning mate pairs. Uses `scratch.seed` / `scratch.seed_r2` already populated by
/// `align_paired_reads` before any extra single-mate alignment is attempted!
#[allow(clippy::too_many_arguments)]
pub fn screen_unmapped_pair_for_fusions(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    scratch: &mut AlignScratch,
    s1: &[u8],
    s2: &[u8],
    cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    orient_buf: &mut Vec<u8>,
    acc: &mut FusionAccum,
) {
    // 1. Check split-junction fusion on R1 and R2 using already-computed seed workspaces (zero extra seeding!)
    let r1_multi_cands = scratch.seed.gene_candidates.len() >= 2;
    let r2_multi_cands = scratch.seed_r2.gene_candidates.len() >= 2;
    let pend_r1 = if r1_multi_cands {
        detect_split_fusion_on_read(
            idx,
            decoy_mask,
            &scratch.seed.gene_candidates,
            &scratch.seed,
            s1,
            orient_buf,
        )
    } else {
        None
    };
    let pend_r2 = if r2_multi_cands {
        detect_split_fusion_on_read(
            idx,
            decoy_mask,
            &scratch.seed_r2.gene_candidates,
            &scratch.seed_r2,
            s2,
            orient_buf,
        )
    } else {
        None
    };

    // Snapshot spanning-pair pre-filter state BEFORE decoy verification or clipped fallback mutates `scratch`!
    let span_prefilter = match (
        scratch.seed.gene_candidates.first(),
        scratch.seed_r2.gene_candidates.first(),
    ) {
        (Some(c1), Some(c2)) => Some((
            c1.hit_count(),
            c2.hit_count(),
            c1.gene_id(),
            c2.gene_id(),
            c1.read_is_sense(),
            c2.read_is_sense(),
        )),
        _ => None,
    };

    // Verify any rare decoy-flagged split candidate with full decoy-margin verification:
    // rejects Alu/LINE/retrotransposon chimeras while keeping real pseudogene-adjacent fusion exons (e.g. EWSR1 ex7)!
    let mut verify_opt = |pend_opt: Option<PendingSplitCandidate>, raw_seq: &[u8]| -> Option<PendingSplitCandidate> {
        let cand = pend_opt?;
        if !cand.need_decoy_a && !cand.need_decoy_b {
            return Some(cand);
        }
        orient_buf.clear();
        if cand.is_sense {
            append_normalized(raw_seq, orient_buf);
        } else {
            append_revcomp_normalized(raw_seq, orient_buf);
        }
        if orient_buf.len() != raw_seq.len() {
            return None;
        }
        let ok_a = !cand.need_decoy_a
            || verify_split_half_clears_decoys(
                idx,
                decoy_mask,
                &orient_buf[..cand.cut],
                cand.key.gene_a,
                cfg,
                paralog_margin,
                decoy_margin,
                scratch,
            );
        let ok_b = ok_a
            && (!cand.need_decoy_b
                || verify_split_half_clears_decoys(
                    idx,
                    decoy_mask,
                    &orient_buf[cand.cut..],
                    cand.key.gene_b,
                    cfg,
                    paralog_margin,
                    decoy_margin,
                    scratch,
                ));
        if ok_b { Some(cand) } else { None }
    };
    let (exp_s1, exp_s2) = match cfg.strand_mode {
        StrandMode::ForwardFR => (Some(true), Some(false)),
        StrandMode::ReverseRF => (Some(false), Some(true)),
        StrandMode::Unstranded | StrandMode::Auto => (None, None),
    };
    let mut ok_r1 = verify_opt(pend_r1, s1);
    let mut ok_r2 = verify_opt(pend_r2, s2);
    // Clipped-mapped fallback for multi-exon spliced-skipping split reads that crossed an
    // alternative-splicing junction inside one partner (so single-diagonal seeding missed them).
    if ok_r1.is_none() && r1_multi_cands {
        ok_r1 = try_clipped_split_fallback(
            idx,
            decoy_mask,
            s1,
            exp_s1,
            cfg,
            paralog_margin,
            decoy_margin,
            scratch,
            orient_buf,
        );
    }
    if ok_r2.is_none() && r2_multi_cands {
        ok_r2 = try_clipped_split_fallback(
            idx,
            decoy_mask,
            s2,
            exp_s2,
            cfg,
            paralog_margin,
            decoy_margin,
            scratch,
            orient_buf,
        );
    }
    // Deduplicate overlapping R1+R2 split hits on the same PE fragment!
    record_pair_split_candidates(ok_r1, ok_r2, acc);

    // 2. Fast pre-filter for discordant inter-genic spanning mate pairs
    let Some((c1_hits, c2_hits, g1, g2, s1_sense, s2_sense)) = span_prefilter else {
        return;
    };
    // Keep split and spanning fragment counts strictly disjoint per PE fragment (prevents a
    // single fragment from counting as both 1 split read and 1 spanning pair for the same fusion).
    let split_matched_pair = [ok_r1, ok_r2].into_iter().flatten().any(|c| {
        (c.key.gene_a == g1 && c.key.gene_b == g2) || (c.key.gene_a == g2 && c.key.gene_b == g1)
    });
    if split_matched_pair {
        return;
    }
    if c1_hits < 3 || c2_hits < 3 {
        return;
    }
    if genes_overlap_or_same(idx, g1, g2)
        || is_excluded_chrom_or_gene(idx, g1)
        || is_excluded_chrom_or_gene(idx, g2)
    {
        return;
    }
    // Enforce expected strand opposition for inward-facing PE fusion transcripts before aligning!
    if s1_sense == s2_sense {
        return;
    }
    match cfg.strand_mode {
        StrandMode::ForwardFR => {
            if !s1_sense {
                return;
            }
        }
        StrandMode::ReverseRF => {
            if s1_sense {
                return;
            }
        }
        StrandMode::Unstranded | StrandMode::Auto => {}
    }

    // Run strict single-mate alignment + paralog/decoy margin gating independently on R1 and R2!
    // (Use Unstranded for single-mate check so both sense and antisense mates align cleanly, then
    // verify their exact `read_is_sense` orientation matches the library strand!)
    // Exact score-bound pruning: any alignment scoring below `min_sc - paralog_margin` can neither
    // pass `score >= min_sc` nor act as a blocking paralog for a valid primary, and `adapter_rescue`
    // only runs when normal alignment finds nothing >= `min_valid_score` (so it can never reach `min_sc`).
    let min_sc1 = ((s1.len() as f32) * (cfg.match_score as f32) * 0.80).floor() as i32;
    let min_sc2 = ((s2.len() as f32) * (cfg.match_score as f32) * 0.80).floor() as i32;

    let align_and_check_mate = |seq: &[u8],
                                min_sc: i32,
                                expected_sense: Option<bool>,
                                scratch: &mut AlignScratch|
     -> Option<langur_core::align::ReadAlignment> {
        let mut se_cfg = cfg.clone();
        se_cfg.strand_mode = StrandMode::Unstranded;
        se_cfg.adapter_rescue = false;
        let max_sc = (seq.len() as i32).saturating_mul(cfg.match_score);
        if max_sc > 0 && cfg.min_score_abs == 0 {
            let safe_floor = min_sc
                .saturating_sub(paralog_margin)
                .saturating_sub(2)
                .max(0);
            let raised = (safe_floor as f32) / (max_sc as f32);
            if raised > se_cfg.min_score_frac {
                se_cfg.min_score_frac = raised;
            }
        }
        let out = align_single_read(idx, seq, &se_cfg, scratch);
        // Reject below `min_sc` BEFORE running paralog canonical footprints & decoy screening!
        if let langur_core::align::SingleAlignOutcome::Mapped(ref alns) = out {
            let mut top_sc = i32::MIN;
            for a in alns {
                if a.score > top_sc {
                    top_sc = a.score;
                }
            }
            if top_sc < min_sc {
                return None;
            }
        } else {
            return None;
        }
        let VariantFilterOutcome::Pass { primary: a, .. } = filter_single_for_variants(
            idx,
            decoy_mask,
            out,
            seq,
            &se_cfg,
            paralog_margin,
            decoy_margin,
            scratch,
        ) else {
            return None;
        };
        if a.score < min_sc || is_excluded_chrom_or_gene(idx, a.gene_id) {
            return None;
        }
        if let Some(exp) = expected_sense {
            if a.read_is_sense != exp {
                return None;
            }
        }
        Some(a)
    };

    let (exp_s1, exp_s2) = match cfg.strand_mode {
        StrandMode::ForwardFR => (Some(true), Some(false)),
        StrandMode::ReverseRF => (Some(false), Some(true)),
        StrandMode::Unstranded | StrandMode::Auto => (None, None),
    };

    // Align the lower-hit-count mate first to maximize early-exit before touching the other mate
    // (100% symmetric/commutative: both mates must pass before recording into `acc.spanning`).
    let (a1, a2) = if c1_hits <= c2_hits {
        let Some(a1) = align_and_check_mate(s1, min_sc1, exp_s1, scratch) else {
            return;
        };
        let Some(a2) = align_and_check_mate(s2, min_sc2, exp_s2, scratch) else {
            return;
        };
        (a1, a2)
    } else {
        let Some(a2) = align_and_check_mate(s2, min_sc2, exp_s2, scratch) else {
            return;
        };
        let Some(a1) = align_and_check_mate(s1, min_sc1, exp_s1, scratch) else {
            return;
        };
        (a1, a2)
    };

    if genes_overlap_or_same(idx, a1.gene_id, a2.gene_id) || a1.read_is_sense == a2.read_is_sense {
        return;
    }

    // Determine ordered (5' partner = sense mate, 3' partner = antisense mate)
    let (m5, m3) = if a1.read_is_sense {
        (&a1, &a2)
    } else {
        (&a2, &a1)
    };

    let n5 = idx.gene_nodes(m5.gene_id);
    let n3 = idx.gene_nodes(m3.gene_id);
    let a_end = n5
        .get(m5.last_node() as usize)
        .map(|nd| nd.gene_seq_offset + m5.end_offset_in_last_node())
        .unwrap_or(0)
        .saturating_sub(1);
    let b_beg = n3
        .get(m3.first_node() as usize)
        .map(|nd| nd.gene_seq_offset + m3.start_offset_in_first_node())
        .unwrap_or(0);

    let start_hash = a_end.wrapping_mul(0x9E37_79B1) ^ b_beg.rotate_left(16);
    let entry = acc.spanning.entry((m5.gene_id, m3.gene_id)).or_default();
    if entry.spanning_pairs == 0 {
        entry.a_max_csg_off = a_end;
        entry.b_min_csg_off = b_beg;
    } else {
        entry.a_max_csg_off = entry.a_max_csg_off.max(a_end);
        entry.b_min_csg_off = entry.b_min_csg_off.min(b_beg);
    }
    entry.spanning_pairs = entry.spanning_pairs.saturating_add(1);
    entry.unique_starts.record(start_hash);
}

/// Screen a single-end unmapped read for a split-junction gene fusion.
#[allow(clippy::too_many_arguments)]
pub fn screen_unmapped_single_for_fusions(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    scratch: &mut AlignScratch,
    s: &[u8],
    cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    orient_buf: &mut Vec<u8>,
    acc: &mut FusionAccum,
) {
    if scratch.seed.gene_candidates.len() >= 2 {
        if let Some(cand) = detect_split_fusion_on_read(
            idx,
            decoy_mask,
            &scratch.seed.gene_candidates,
            &scratch.seed,
            s,
            orient_buf,
        ) {
            if !cand.need_decoy_a && !cand.need_decoy_b {
                record_pending_split(&cand, acc);
                return;
            }
            orient_buf.clear();
            if cand.is_sense {
                append_normalized(s, orient_buf);
            } else {
                append_revcomp_normalized(s, orient_buf);
            }
            if orient_buf.len() == s.len() {
                let ok_a = !cand.need_decoy_a
                    || verify_split_half_clears_decoys(
                        idx,
                        decoy_mask,
                        &orient_buf[..cand.cut],
                        cand.key.gene_a,
                        cfg,
                        paralog_margin,
                        decoy_margin,
                        scratch,
                    );
                let ok_b = ok_a
                    && (!cand.need_decoy_b
                        || verify_split_half_clears_decoys(
                            idx,
                            decoy_mask,
                            &orient_buf[cand.cut..],
                            cand.key.gene_b,
                            cfg,
                            paralog_margin,
                            decoy_margin,
                            scratch,
                        ));
                if ok_b {
                    record_pending_split(&cand, acc);
                    return;
                }
            }
        }
        let exp_s = match cfg.strand_mode {
            StrandMode::ForwardFR => Some(true),
            StrandMode::ReverseRF => Some(false),
            StrandMode::Unstranded | StrandMode::Auto => None,
        };
        if let Some(cand) = try_clipped_split_fallback(
            idx,
            decoy_mask,
            s,
            exp_s,
            cfg,
            paralog_margin,
            decoy_margin,
            scratch,
            orient_buf,
        ) {
            record_pending_split(&cand, acc);
        }
    }
}

/// Half-window size (bp) around each fusion breakpoint for spanning-only Layer 1 local homology.
const HOMOLOGY_HALF_WIN: usize = 250;
/// Causal flank window size (bp) on each side (`A_left vs B_left`, `A_right vs B_right`) for split-read Layer 1.
const HOMOLOGY_SPLIT_FLANK: usize = 150;
/// Minimum local alignment column count (bp) for Layer 1 paralog homology flagging.
const HOMOLOGY_MIN_ALN_LEN: usize = 45;
/// Minimum percent identity (`matches / aligned_len * 100`) for Layer 1 paralog homology flagging.
const HOMOLOGY_MIN_ID_PCT: usize = 84;
/// Minimum distinct 3-mers required across an aligned segment (rejects homopolymers & 1–6 bp STRs).
const HOMOLOGY_MIN_DISTINCT_3MERS: u32 = 10;
/// Minimum distinct 3-mers required inside a 17-mer to count toward `max_shared_17mers`.
const KMER17_MIN_DISTINCT_3MERS: u32 = 7;
/// Half-width of the banded local Smith-Waterman DP around a seed diagonal (`BW = 25`).
const SW_HALF_BAND: usize = 12;
const SW_BAND_WIDTH: usize = 2 * SW_HALF_BAND + 1;
const SEED_BUCKETS: usize = 2048;
const SEED_BUCKET_MASK: usize = SEED_BUCKETS - 1;
const DIAG_BINS: usize = 264;

/// Reusable scratch buffers for the two-layer fusion homology & spliced-probe filter so
/// post-support candidate screening incurs minimal heap allocations (`< 2 ms` for 100 pairs).
/// 256-entry branchless ASCII -> 2-bit DNA lookup (`0=A, 1=C, 2=G, 3=T, 4=other`).
const BASE_2BIT_LUT: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

/// Reusable scratch buffers for the two-layer fusion homology & spliced-probe filter so
/// post-support candidate screening incurs minimal heap allocations (`< 2 ms` for 100 pairs).
struct FusionHomologyScratch {
    win_b_rc: Vec<u8>,
    /// Flat L1-resident linear-probing table: `0` = empty, else `((key + 1) << 16) | ((pos_a << 1) | is_rc_a)`.
    seed_table: [u64; SEED_BUCKETS],
    used_slots: Vec<u16>,
    fwd_bin_cnt: [u16; DIAG_BINS],
    fwd_bin_rep: [u16; DIAG_BINS],
    fwd_touched: Vec<u16>,
    rc_bin_cnt: [u16; DIAG_BINS],
    rc_bin_rep: [u16; DIAG_BINS],
    rc_touched: Vec<u16>,
    trace: Vec<u8>,
    kmers_a: Vec<u64>,
    kmers_b: Vec<u64>,
    probe_buf: Vec<u8>,
    probe_cfg: AlignConfig,
    align_scratch: AlignScratch,
}

impl FusionHomologyScratch {
    fn new() -> Self {
        let probe_cfg = AlignConfig {
            strand_mode: StrandMode::ForwardFR,
            adapter_rescue: false,
            min_score_frac: 0.55,
            ..AlignConfig::default()
        };
        let align_scratch = AlignScratch::new(&probe_cfg);
        Self {
            win_b_rc: Vec::with_capacity(2 * HOMOLOGY_HALF_WIN),
            seed_table: [0u64; SEED_BUCKETS],
            used_slots: Vec::with_capacity(512),
            fwd_bin_cnt: [0u16; DIAG_BINS],
            fwd_bin_rep: [0u16; DIAG_BINS],
            fwd_touched: Vec::with_capacity(32),
            rc_bin_cnt: [0u16; DIAG_BINS],
            rc_bin_rep: [0u16; DIAG_BINS],
            rc_touched: Vec::with_capacity(32),
            trace: Vec::with_capacity((2 * HOMOLOGY_HALF_WIN + 1) * SW_BAND_WIDTH),
            kmers_a: Vec::with_capacity(2 * HOMOLOGY_HALF_WIN),
            kmers_b: Vec::with_capacity(2 * HOMOLOGY_HALF_WIN),
            probe_buf: Vec::with_capacity(128),
            probe_cfg,
            align_scratch,
        }
    }

    #[inline]
    fn clear_seed_table(&mut self) {
        for &slot in &self.used_slots {
            self.seed_table[slot as usize] = 0;
        }
        self.used_slots.clear();
    }

    #[inline(always)]
    fn insert_seed(&mut self, key: u32, pos_packed: u16) {
        let key1 = (key as u64) + 1;
        let mut slot = (key.wrapping_mul(0x9E37_79B1) >> 21) as usize & SEED_BUCKET_MASK;
        let mut same_key = 0u8;
        loop {
            let e = self.seed_table[slot];
            if e == 0 {
                self.seed_table[slot] = (key1 << 16) | (pos_packed as u64);
                self.used_slots.push(slot as u16);
                return;
            }
            if (e >> 16) == key1 {
                same_key += 1;
                if same_key >= 4 {
                    return;
                }
            }
            slot = (slot + 1) & SEED_BUCKET_MASK;
        }
    }

    #[inline]
    fn clear_diag_bins(&mut self) {
        for &bin in &self.fwd_touched {
            self.fwd_bin_cnt[bin as usize] = 0;
        }
        self.fwd_touched.clear();
        for &bin in &self.rc_touched {
            self.rc_bin_cnt[bin as usize] = 0;
        }
        self.rc_touched.clear();
    }
}

/// Returns `true` if a 2-bit encoded 17-mer has enough 3-mer complexity (`>= 7` distinct 3-mers)
/// to exclude homopolymers and 2–6 bp microsatellites (`(CA)_n`, `(CAG)_n`, `(GGC)_n`, `(TTAG)_n`).
#[inline]
fn kmer17_is_complex(kmer: u64) -> bool {
    let mut mask = 0u64;
    let mut x = kmer;
    for _ in 0..15 {
        mask |= 1u64 << (x & 0x3F);
        x >>= 2;
    }
    mask.count_ones() >= KMER17_MIN_DISTINCT_3MERS
}

/// Fast zero-hashset canonical 17-mer intersection between two explicit slices `win_a` and `win_b`,
/// skipping low-complexity microsatellite 17-mers.
fn count_shared_17mers_in_slices(
    win_a: &[u8],
    win_b: &[u8],
    scratch: &mut FusionHomologyScratch,
) -> usize {
    const K: usize = 17;
    const MASK: u64 = (1u64 << (2 * K)) - 1;
    const RC_SHIFT: u32 = (2 * (K - 1)) as u32;

    let collect = |seq: &[u8], out: &mut Vec<u64>| {
        out.clear();
        if seq.len() < K {
            return;
        }
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        for &b in seq {
            let c = BASE_2BIT_LUT[b as usize];
            if c >= 4 {
                fwd = 0;
                rc = 0;
                valid = 0;
                continue;
            }
            let cu = c as u64;
            fwd = ((fwd << 2) | cu) & MASK;
            rc = (rc >> 2) | ((3 - cu) << RC_SHIFT);
            valid += 1;
            if valid >= K {
                let canon = fwd.min(rc);
                if kmer17_is_complex(canon) {
                    out.push(canon);
                }
            }
        }
        out.sort_unstable();
        out.dedup();
    };

    collect(win_a, &mut scratch.kmers_a);
    if scratch.kmers_a.is_empty() {
        return 0;
    }
    collect(win_b, &mut scratch.kmers_b);
    let mut i = 0usize;
    let mut j = 0usize;
    let mut shared = 0usize;
    while i < scratch.kmers_a.len() && j < scratch.kmers_b.len() {
        match scratch.kmers_a[i].cmp(&scratch.kmers_b[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                shared += 1;
                i += 1;
                j += 1;
            }
        }
    }
    shared
}

/// Fast zero-hashset canonical 17-mer intersection inside `±half_win` around clamped `(center_a, center_b)`.
#[cfg(test)]
fn count_shared_17mers_fast(
    seq_a: &[u8],
    center_a: usize,
    seq_b: &[u8],
    center_b: usize,
    half_win: usize,
    scratch: &mut FusionHomologyScratch,
) -> usize {
    let ca = center_a.min(seq_a.len());
    let cb = center_b.min(seq_b.len());
    let sa = ca.saturating_sub(half_win);
    let ea = ca.saturating_add(half_win).min(seq_a.len());
    let sb = cb.saturating_sub(half_win);
    let eb = cb.saturating_add(half_win).min(seq_b.len());
    count_shared_17mers_in_slices(&seq_a[sa..ea], &seq_b[sb..eb], scratch)
}

/// Banded affine-gap local Smith-Waterman (`match=+2, mismatch=-4, gap_open=-6, gap_ext=-1`)
/// centered on `diag_diff = pos_a - pos_b` with half-band `SW_HALF_BAND = 12` (`BW = 25`).
/// Returns `(aligned_len, matches)` of the highest-scoring local alignment.
fn banded_local_sw(
    seq_a: &[u8],
    seq_b: &[u8],
    diag_diff: i32,
    trace: &mut Vec<u8>,
) -> (usize, usize) {
    let len_a = seq_a.len();
    let len_b = seq_b.len();
    if len_a == 0 || len_b == 0 {
        return (0, 0);
    }
    let hb = SW_HALF_BAND as i32;
    let i_lo = (1 + diag_diff - hb).max(1) as usize;
    let i_hi = ((len_b as i32) + diag_diff + hb).min(len_a as i32);
    if i_hi < (i_lo as i32) {
        return (0, 0);
    }
    let i_hi = i_hi as usize;
    let n_rows = i_hi - i_lo + 1;
    let need_trace = n_rows * SW_BAND_WIDTH;
    if trace.len() < need_trace {
        trace.resize(need_trace, 0);
    }

    const NEG_INF: i32 = -1_000_000;
    let mut prev_m = [0i32; SW_BAND_WIDTH];
    let mut prev_d = [NEG_INF; SW_BAND_WIDTH];
    let mut prev_i = [NEG_INF; SW_BAND_WIDTH];
    let mut cur_m = [0i32; SW_BAND_WIDTH];
    let mut cur_d = [NEG_INF; SW_BAND_WIDTH];
    let mut cur_i = [NEG_INF; SW_BAND_WIDTH];

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in i_lo..=i_hi {
        cur_m.fill(0);
        cur_d.fill(NEG_INF);
        cur_i.fill(NEG_INF);
        let row_off = (i - i_lo) * SW_BAND_WIDTH;
        let qa = seq_a[i - 1];
        let j_center = (i as i32) - diag_diff;
        let j_lo = (j_center - hb).max(1) as usize;
        let j_hi = (j_center + hb).min(len_b as i32) as usize;
        for j in j_lo..=j_hi {
            let off = ((j as i32) - j_center + hb) as usize;
            let mut tb = 0u8;

            // I(i, j): gap in seq_b (consume seq_a[i-1]), comes from (i-1, j) => prev off = off + 1
            if off + 1 < SW_BAND_WIDTH {
                let open_i = prev_m[off + 1] - 6;
                let ext_i = prev_i[off + 1] - 1;
                if ext_i >= open_i {
                    cur_i[off] = ext_i;
                    tb |= 1 << 3;
                } else {
                    cur_i[off] = open_i;
                }
            }

            // D(i, j): gap in seq_a (consume seq_b[j-1]), comes from (i, j-1) => cur off = off - 1
            if j > j_lo && off > 0 {
                let open_d = cur_m[off - 1] - 6;
                let ext_d = cur_d[off - 1] - 1;
                if ext_d >= open_d {
                    cur_d[off] = ext_d;
                    tb |= 1 << 2;
                } else {
                    cur_d[off] = open_d;
                }
            }

            // M(i, j): local Smith-Waterman clamps at 0 (src = 3 => start new local alignment).
            // Check non-ACGT / N bases FIRST so `N == N` scores 0 (never +2 match).
            let rb = seq_b[j - 1];
            let ca = BASE_2BIT_LUT[qa as usize];
            let cb = BASE_2BIT_LUT[rb as usize];
            let sub = if ca >= 4 || cb >= 4 {
                0
            } else if ca == cb {
                2
            } else {
                -4
            };
            let mut best_prev = 0i32;
            let mut src = 3u8;
            if prev_m[off] > best_prev {
                best_prev = prev_m[off];
                src = 0;
            }
            if prev_d[off] > best_prev {
                best_prev = prev_d[off];
                src = 1;
            }
            if prev_i[off] > best_prev {
                best_prev = prev_i[off];
                src = 2;
            }
            let m_val = (best_prev + sub).max(0);
            if m_val == 0 {
                src = 3;
            }
            cur_m[off] = m_val;
            tb |= src;
            trace[row_off + off] = tb;

            if m_val > best_score {
                best_score = m_val;
                best_i = i;
                best_j = j;
            }
        }
        std::mem::swap(&mut prev_m, &mut cur_m);
        std::mem::swap(&mut prev_d, &mut cur_d);
        std::mem::swap(&mut prev_i, &mut cur_i);
    }

    // Necessary score bound for >=45 bp at >=84% identity (38*2 - 7*4 = 48)
    if best_score < 40 {
        return (0, 0);
    }

    // Trace back the optimal local alignment while simultaneously computing:
    // - N-free `aligned_len` & `matches` (`N` pairs never inflate length or identity), and
    // - zero-extra-pass low-complexity / microsatellite metrics (`base_cnt` & 64-bit `trimer_mask`).
    let mut aligned_len = 0usize;
    let mut matches = 0usize;
    let mut base_cnt = [0usize; 4];
    let mut total_acgt = 0usize;
    let mut trimer_mask = 0u64;
    let mut trimer_acc = 0u32;
    let mut trimer_run = 0usize;
    let mut ci = best_i;
    let mut cj = best_j;
    let mut state = 0u8;
    while ci >= i_lo && cj >= 1 {
        let j_center = (ci as i32) - diag_diff;
        let off_i = (cj as i32) - j_center + hb;
        if off_i < 0 || (off_i as usize) >= SW_BAND_WIDTH {
            break;
        }
        let tb = trace[(ci - i_lo) * SW_BAND_WIDTH + (off_i as usize)];
        match state {
            0 => {
                let ca = BASE_2BIT_LUT[seq_a[ci - 1] as usize];
                let cb = BASE_2BIT_LUT[seq_b[cj - 1] as usize];
                if ca < 4 && cb < 4 {
                    aligned_len += 1;
                    if ca == cb {
                        matches += 1;
                    }
                    base_cnt[ca as usize] += 1;
                    total_acgt += 1;
                    trimer_acc = ((trimer_acc << 2) | (ca as u32)) & 0x3F;
                    trimer_run += 1;
                    if trimer_run >= 3 {
                        trimer_mask |= 1u64 << trimer_acc;
                    }
                } else {
                    trimer_run = 0;
                }
                let src = tb & 3;
                ci -= 1;
                cj -= 1;
                if src == 3 {
                    break;
                }
                state = src;
            }
            1 => {
                aligned_len += 1;
                trimer_run = 0;
                state = if (tb & (1 << 2)) != 0 { 1 } else { 0 };
                cj -= 1;
            }
            _ => {
                aligned_len += 1;
                trimer_run = 0;
                state = if (tb & (1 << 3)) != 0 { 2 } else { 0 };
                ci -= 1;
            }
        }
    }

    // Reject low-complexity / microsatellite alignments (homopolymers, dinucleotide `(CA)_n`,
    // poly-Q `(CAG)_n`, `(GGC)_n`, `(TTAG)_n`, telomeric repeats) so unrelated fusions sharing
    // simple repeats inside breakpoint flanks are never falsely killed.
    let max_base = base_cnt.into_iter().max().unwrap_or(0);
    if total_acgt == 0
        || max_base * 100 >= total_acgt * 70
        || trimer_mask.count_ones() < HOMOLOGY_MIN_DISTINCT_3MERS
    {
        return (0, 0);
    }

    (aligned_len, matches)
}

/// Extract the 20-bit palindromic codon-wobble spaced seed (`11011011011011`, span 14, weight 10)
/// from a 28-bit 14-mer.
#[inline(always)]
fn extract_wobble14_key(x: u32) -> u32 {
    ((x >> 24) & 0xF) << 16
        | ((x >> 18) & 0xF) << 12
        | ((x >> 12) & 0xF) << 8
        | ((x >> 6) & 0xF) << 4
        | (x & 0xF)
}

/// Select up to 3 non-overlapping top diagonal clusters from `bin_cnt`/`bin_rep` over `touched`.
fn select_top_diagonals(
    bin_cnt: &[u16; DIAG_BINS],
    bin_rep: &[u16; DIAG_BINS],
    touched: &[u16],
    min_bin_hits: u16,
) -> ([(u16, u16); 3], usize) {
    let mut top_bins: [(u16, u16); 3] = [(0, 0); 3];
    let mut n_top = 0usize;
    for &bin_u16 in touched {
        let bin = bin_u16 as usize;
        let mut cnt = bin_cnt[bin];
        if bin > 0 {
            cnt = cnt.saturating_add(bin_cnt[bin - 1]);
        }
        if bin + 1 < DIAG_BINS {
            cnt = cnt.saturating_add(bin_cnt[bin + 1]);
        }
        if cnt < min_bin_hits {
            continue;
        }
        let rep = bin_rep[bin];
        let mut merged = false;
        for slot in top_bins.iter_mut().take(n_top) {
            if rep.abs_diff(slot.1) <= 12 {
                if cnt > slot.0 {
                    *slot = (cnt, rep);
                }
                merged = true;
                break;
            }
        }
        if merged {
            continue;
        }
        if n_top < top_bins.len() {
            top_bins[n_top] = (cnt, rep);
            n_top += 1;
        } else {
            let mut min_idx = 0usize;
            for k in 1..top_bins.len() {
                if top_bins[k].0 < top_bins[min_idx].0 {
                    min_idx = k;
                }
            }
            if cnt > top_bins[min_idx].0 {
                top_bins[min_idx] = (cnt, rep);
            }
        }
    }
    (top_bins, n_top)
}

/// Single-pass canonical palindromic spaced-seed (`11011011011011`, span 14, weight 10)
/// seed-and-extend check handling BOTH forward and reverse-complement orientations in one scan
/// of `seq_a` + one scan of `seq_b`.
///
/// Strictly subsumes exact 11-mer seeding on paralogs (`>= 45 bp` at `>= 84%` identity), catches
/// synonymous 3rd-codon-position coding paralogs (`ACTB::ACTG1`, `HBB::HBD`) with zero contiguous
/// 11-mers, and guarantees `>= 4` diagonal hits for any shared 17-mer.
/// Returns `(homologous, had_diagonal_cluster)`.
fn check_canonical_wobble_homology(
    seq_a: &[u8],
    seq_b: &[u8],
    min_bin_hits: u16,
    scratch: &mut FusionHomologyScratch,
) -> (bool, bool) {
    const SPAN: usize = 14;
    const MASK14: u32 = (1u32 << 28) - 1;
    if seq_a.len() < SPAN || seq_b.len() < SPAN {
        return (false, false);
    }
    scratch.clear_seed_table();
    scratch.clear_diag_bins();

    // 1. Populate L1-resident flat linear-probing seed table from `seq_a` in one branchless pass.
    let mut fwd = 0u32;
    let mut rc = 0u32;
    let mut valid = 0usize;
    for (p, &base) in seq_a.iter().enumerate() {
        let c = BASE_2BIT_LUT[base as usize];
        if c >= 4 {
            fwd = 0;
            rc = 0;
            valid = 0;
            continue;
        }
        let cu = c as u32;
        fwd = ((fwd << 2) | cu) & MASK14;
        rc = (rc >> 2) | ((3 - cu) << 26);
        valid += 1;
        if valid >= SPAN {
            let pos_a = (p + 1 - SPAN) as u16;
            let kf = extract_wobble14_key(fwd);
            let kr = extract_wobble14_key(rc);
            if kf <= kr {
                scratch.insert_seed(kf, pos_a << 1);
            } else {
                scratch.insert_seed(kr, (pos_a << 1) | 1);
            }
        }
    }

    // 2. Query `seq_b` in one pass; >99.5% of probes hit an empty `0` slot on the first L1 load.
    let len_b = seq_b.len();
    fwd = 0;
    rc = 0;
    valid = 0;
    for (p, &base) in seq_b.iter().enumerate() {
        let c = BASE_2BIT_LUT[base as usize];
        if c >= 4 {
            fwd = 0;
            rc = 0;
            valid = 0;
            continue;
        }
        let cu = c as u32;
        fwd = ((fwd << 2) | cu) & MASK14;
        rc = (rc >> 2) | ((3 - cu) << 26);
        valid += 1;
        if valid < SPAN {
            continue;
        }
        let kf = extract_wobble14_key(fwd);
        let kr = extract_wobble14_key(rc);
        let is_pal = kf == kr;
        let (key, is_rc_b) = if kf <= kr { (kf, 0u16) } else { (kr, 1u16) };
        let key1 = (key as u64) + 1;
        let mut slot = (key.wrapping_mul(0x9E37_79B1) >> 21) as usize & SEED_BUCKET_MASK;
        let mut e = scratch.seed_table[slot];
        if e == 0 {
            continue;
        }
        let pos_b = p + 1 - SPAN;
        loop {
            if (e >> 16) == key1 {
                let packed = (e & 0xFFFF) as u16;
                let pos_a = (packed >> 1) as usize;
                let is_rc_a = packed & 1;
                if is_pal || is_rc_a == is_rc_b {
                    let diag = pos_a + len_b - pos_b;
                    let bin = (diag >> 2).min(DIAG_BINS - 1);
                    if scratch.fwd_bin_cnt[bin] == 0 {
                        scratch.fwd_touched.push(bin as u16);
                        scratch.fwd_bin_rep[bin] = diag as u16;
                    }
                    scratch.fwd_bin_cnt[bin] = scratch.fwd_bin_cnt[bin].saturating_add(1);
                }
                if is_pal || is_rc_a != is_rc_b {
                    let diag_rc = pos_a + pos_b + SPAN;
                    let bin = (diag_rc >> 2).min(DIAG_BINS - 1);
                    if scratch.rc_bin_cnt[bin] == 0 {
                        scratch.rc_touched.push(bin as u16);
                        scratch.rc_bin_rep[bin] = diag_rc as u16;
                    }
                    scratch.rc_bin_cnt[bin] = scratch.rc_bin_cnt[bin].saturating_add(1);
                }
            }
            slot = (slot + 1) & SEED_BUCKET_MASK;
            e = scratch.seed_table[slot];
            if e == 0 {
                break;
            }
        }
    }

    if scratch.fwd_touched.is_empty() && scratch.rc_touched.is_empty() {
        return (false, false);
    }

    let mut had_cluster = false;
    if !scratch.fwd_touched.is_empty() {
        let (top_fwd, n_fwd) = select_top_diagonals(
            &scratch.fwd_bin_cnt,
            &scratch.fwd_bin_rep,
            &scratch.fwd_touched,
            min_bin_hits,
        );
        if n_fwd > 0 {
            had_cluster = true;
        }
        for &(cnt, rep_diag) in top_fwd.iter().take(n_fwd) {
            if cnt < min_bin_hits {
                continue;
            }
            let diag_diff = (rep_diag as i32) - (len_b as i32);
            let (aln_len, matches) = banded_local_sw(seq_a, seq_b, diag_diff, &mut scratch.trace);
            if aln_len >= HOMOLOGY_MIN_ALN_LEN && matches * 100 >= aln_len * HOMOLOGY_MIN_ID_PCT {
                return (true, true);
            }
        }
    }

    if !scratch.rc_touched.is_empty() {
        let (top_rc, n_rc) = select_top_diagonals(
            &scratch.rc_bin_cnt,
            &scratch.rc_bin_rep,
            &scratch.rc_touched,
            min_bin_hits,
        );
        if n_rc > 0 {
            had_cluster = true;
            scratch.win_b_rc.clear();
            append_revcomp_normalized(seq_b, &mut scratch.win_b_rc);
            let rc_len = scratch.win_b_rc.len();
            for &(cnt, rep_diag) in top_rc.iter().take(n_rc) {
                if cnt < min_bin_hits {
                    continue;
                }
                let diag_diff = (rep_diag as i32) - (rc_len as i32);
                let (aln_len, matches) =
                    banded_local_sw(seq_a, &scratch.win_b_rc, diag_diff, &mut scratch.trace);
                if aln_len >= HOMOLOGY_MIN_ALN_LEN && matches * 100 >= aln_len * HOMOLOGY_MIN_ID_PCT
                {
                    return (true, true);
                }
            }
        }
    }

    (false, had_cluster)
}

/// Check a pair of already-sliced breakpoint windows `(win_a, win_b)` with Layer 1 seed-and-extend
/// local SW (fwd + revcomp) plus complexity-filtered exact 17-mer intersection on seed clusters.
fn check_window_pair_homology(
    win_a: &[u8],
    win_b: &[u8],
    max_shared_17mers: usize,
    scratch: &mut FusionHomologyScratch,
) -> bool {
    if win_a.len() < 17 || win_b.len() < 17 {
        return false;
    }
    let (hom, had_cluster) = check_canonical_wobble_homology(win_a, win_b, 2, scratch);
    if hom {
        return true;
    }
    had_cluster && count_shared_17mers_in_slices(win_a, win_b, scratch) > max_shared_17mers
}

/// Layer 1: Breakpoint-window seed-and-extend banded local Smith-Waterman homology filter in BOTH
/// forward and reverse-complement orientations, plus complexity-filtered `max_shared_17mers` check.
///
/// - For **split-read** candidates (`is_split == true`, exact breakpoint `(center_a, center_b)`
///   known): compares ONLY the causally artifact-producing `±150 bp` breakpoint flanks
///   (`A_left [a_end - 150 .. a_end]` vs `B_left [b_beg - 150 .. b_beg]` AND
///   `A_right [a_end .. a_end + 150]` vs `B_right [b_beg .. b_beg + 150]`), so distant homologous
///   domains `180–240 bp` away or excluded-vs-excluded / included-vs-included regions never cause
///   false rejections of legitimate fusions.
/// - For **spanning-only** candidates (`is_split == false`, approximate breakpoint coordinates):
///   compares the full symmetric `±250 bp` windows around `(center_a, center_b)`.
fn has_breakpoint_window_homology(
    seq_a: &[u8],
    center_a: usize,
    seq_b: &[u8],
    center_b: usize,
    is_split: bool,
    max_shared_17mers: usize,
    scratch: &mut FusionHomologyScratch,
) -> bool {
    let ca = center_a.min(seq_a.len());
    let cb = center_b.min(seq_b.len());
    if is_split {
        let a_end = ca.saturating_add(1).min(seq_a.len());
        let b_beg = cb;
        let a_left = &seq_a[a_end.saturating_sub(HOMOLOGY_SPLIT_FLANK)..a_end];
        let b_left = &seq_b[b_beg.saturating_sub(HOMOLOGY_SPLIT_FLANK)..b_beg];
        if check_window_pair_homology(a_left, b_left, max_shared_17mers, scratch) {
            return true;
        }
        let a_right = &seq_a[a_end..a_end.saturating_add(HOMOLOGY_SPLIT_FLANK).min(seq_a.len())];
        let b_right = &seq_b[b_beg..b_beg.saturating_add(HOMOLOGY_SPLIT_FLANK).min(seq_b.len())];
        check_window_pair_homology(a_right, b_right, max_shared_17mers, scratch)
    } else {
        let a_lo = ca.saturating_sub(HOMOLOGY_HALF_WIN);
        let a_hi = ca.saturating_add(HOMOLOGY_HALF_WIN).min(seq_a.len());
        let b_lo = cb.saturating_sub(HOMOLOGY_HALF_WIN);
        let b_hi = cb.saturating_add(HOMOLOGY_HALF_WIN).min(seq_b.len());
        check_window_pair_homology(
            &seq_a[a_lo..a_hi],
            &seq_b[b_lo..b_hi],
            max_shared_17mers,
            scratch,
        )
    }
}

/// Layer 2: Synthesize the `~100 bp` chimeric junction probe (`up to 50 bp` upstream of `csg_a` in
/// `gene_a` + `up to 50 bp` downstream of `csg_b` in `gene_b`, in 5'→3' fusion transcript sense)
/// and score it against `langur_core`'s spliced CSG aligner.
///
/// Returns `true` if ANY single annotated gene in `.lidx` (`gene_a`, `gene_b`, or a 3rd annotated
/// readthrough / paralog / processed-pseudogene `gene_c`) explains the full chimeric probe across
/// exons (including across skipped cassette exons that defeat flat linear DP), with `<= 6 bp`
/// clips on both ends, `>= 88%` probe coverage, and `>= 85%` sequence identity.
fn chimeric_probe_maps_to_single_gene(
    idx: &MmapIndex,
    ga: u32,
    csg_a: usize,
    gb: u32,
    csg_b: usize,
    scratch: &mut FusionHomologyScratch,
) -> bool {
    const PROBE_HALF: usize = 50;
    const MIN_PROBE_HALF: usize = 25;

    let seq_a = idx.gene_seq(ga);
    let seq_b = idx.gene_seq(gb);
    if seq_a.len() < MIN_PROBE_HALF || seq_b.len() < MIN_PROBE_HALF {
        return false;
    }

    let a_hi = csg_a.min(seq_a.len()).saturating_add(1).min(seq_a.len());
    let mut a_lo = a_hi.saturating_sub(PROBE_HALF);
    for nd in idx.gene_nodes(ga) {
        let ns = nd.gene_seq_offset as usize;
        let ne = ns + nd.len as usize;
        if csg_a >= ns && csg_a < ne {
            if a_hi.saturating_sub(ns) >= MIN_PROBE_HALF {
                a_lo = a_lo.max(ns);
            }
            break;
        }
    }

    let b_lo = csg_b.min(seq_b.len());
    let mut b_hi = b_lo.saturating_add(PROBE_HALF).min(seq_b.len());
    for nd in idx.gene_nodes(gb) {
        let ns = nd.gene_seq_offset as usize;
        let ne = ns + nd.len as usize;
        if csg_b >= ns && csg_b < ne {
            if ne.saturating_sub(b_lo) >= MIN_PROBE_HALF {
                b_hi = b_hi.min(ne);
            }
            break;
        }
    }

    let left_len = a_hi.saturating_sub(a_lo);
    let right_len = b_hi.saturating_sub(b_lo);
    if left_len < MIN_PROBE_HALF || right_len < MIN_PROBE_HALF {
        return false;
    }

    scratch.probe_buf.clear();
    scratch.probe_buf.extend_from_slice(&seq_a[a_lo..a_hi]);
    scratch.probe_buf.extend_from_slice(&seq_b[b_lo..b_hi]);
    let probe_len = scratch.probe_buf.len();

    let out = align_single_read(
        idx,
        &scratch.probe_buf,
        &scratch.probe_cfg,
        &mut scratch.align_scratch,
    );
    let SingleAlignOutcome::Mapped(alns) = out else {
        return false;
    };
    for aln in &alns {
        let sl = aln.soft_left as usize;
        let sr = aln.soft_right as usize;
        if sl > 6 || sr > 6 {
            continue;
        }
        let aligned_len = probe_len.saturating_sub(sl).saturating_sub(sr);
        if aligned_len * 100 < probe_len * 88 {
            continue;
        }
        let edits: usize = aln
            .segs
            .iter()
            .map(|s| (s.mismatches as usize) + (s.indels as usize))
            .sum();
        if edits * 100 <= aligned_len * 15 {
            return true;
        }
    }
    false
}

/// Intermediate gene-fusion candidates extracted from `FusionAccum` before ORF reading-frame
/// annotation, allowing callers to drop `ProfileResult` before loading `OrfAnnotator`.
#[derive(Clone, Debug)]
pub struct StagedFusionCandidates {
    entries: Vec<(FusionCall, u32, u32)>,
}

impl StagedFusionCandidates {
    /// Invoke `f(chrom_id, gene_name, breakpoint)` for both partners of every split-read fusion.
    pub(crate) fn for_each_orf_partner(&self, mut f: impl FnMut(u32, &str, u32)) {
        for (call, cid_a, cid_b) in &self.entries {
            if call.split_reads > 0 {
                f(*cid_a, &call.gene_5p, call.breakpoint_5p);
                f(*cid_b, &call.gene_3p, call.breakpoint_3p);
            }
        }
    }
}

/// Extract and filter gene fusion candidates from `FusionAccum` without requiring `OrfAnnotator`.
/// Pair with [`finalize_fusion_candidates`].
pub fn extract_fusion_candidates(
    idx: &MmapIndex,
    accum: &FusionAccum,
    cfg: &FusionConfig,
) -> StagedFusionCandidates {
    let genes = idx.genes();
    let chroms = idx.chroms();

    // Group split clusters by ordered `(gene_a, gene_b)`, break ties deterministically by
    // `(bp_a, bp_b)` (thread-count invariant), and pool nearby breakpoints within ±5 bp (e.g.
    // microhomology jitter between clipped-mapped and unmapped-split paths).
    let mut splits_by_pair: FxHashMap<(u32, u32), Vec<(FusionSplitKey, &FusionSplitObs)>> =
        FxHashMap::default();
    for (&k, obs) in &accum.splits {
        splits_by_pair.entry((k.gene_a, k.gene_b)).or_default().push((k, obs));
    }
    let mut best_split_by_pair: FxHashMap<(u32, u32), (FusionSplitKey, FusionSplitObs)> =
        FxHashMap::with_capacity_and_hasher(splits_by_pair.len(), Default::default());
    for (pair, mut entries) in splits_by_pair {
        entries.sort_unstable_by(|(ka, oa), (kb, ob)| {
            (
                std::cmp::Reverse(oa.split_reads),
                std::cmp::Reverse(oa.is_exon_boundary),
                std::cmp::Reverse(oa.max_min_anchor),
                ka.bp_a,
                ka.bp_b,
            )
                .cmp(&(
                    std::cmp::Reverse(ob.split_reads),
                    std::cmp::Reverse(ob.is_exon_boundary),
                    std::cmp::Reverse(ob.max_min_anchor),
                    kb.bp_a,
                    kb.bp_b,
                ))
        });
        let (mut win_k, win_obs) = entries[0];
        let mut merged = win_obs.clone();
        for &(other_k, other_obs) in &entries[1..] {
            if other_k.bp_a.abs_diff(win_k.bp_a) <= 5 && other_k.bp_b.abs_diff(win_k.bp_b) <= 5 {
                let upgrade_bp = other_obs.is_exon_boundary && !merged.is_exon_boundary;
                merged.merge_from(other_obs);
                if upgrade_bp {
                    win_k = other_k;
                    merged.a_csg_off = other_obs.a_csg_off;
                    merged.b_csg_off = other_obs.b_csg_off;
                }
            }
        }
        best_split_by_pair.insert(pair, (win_k, merged));
    }

    let min_span_only_starts = cfg.min_span_only_pairs.clamp(2, 4);
    let mut all_pairs: FxHashSet<(u32, u32)> = FxHashSet::default();
    all_pairs.extend(best_split_by_pair.keys().copied());
    for (&pair, sp) in &accum.spanning {
        if sp.spanning_pairs >= cfg.min_span_only_pairs
            && sp.unique_starts.count() >= min_span_only_starts
        {
            all_pairs.insert(pair);
        }
    }

    struct RawCandidate {
        gene_a: u32,
        gene_b: u32,
        bp_a: u32,
        bp_b: u32,
        csg_a: usize,
        csg_b: usize,
        split_reads: u32,
        split_starts: u32,
        span_pairs: u32,
        span_starts: u32,
        max_min_anchor: u16,
        exon_boundary: bool,
        filters: Vec<&'static str>,
    }

    let mut raw_cands: Vec<RawCandidate> = Vec::new();
    let mut homology_scratch = FusionHomologyScratch::new();
    let mut sorted_pairs: Vec<(u32, u32)> = all_pairs.into_iter().collect();
    sorted_pairs.sort_unstable();

    for (ga, gb) in sorted_pairs {
        let split_opt = best_split_by_pair.get(&(ga, gb));
        let span_opt = accum.spanning.get(&(ga, gb));

        let (split_reads, split_starts, max_min_anchor, exon_boundary, bp_a, bp_b, csg_a, csg_b) =
            if let Some((sk, so)) = split_opt {
                (
                    so.split_reads,
                    so.unique_starts.count(),
                    so.max_min_anchor,
                    so.is_exon_boundary,
                    sk.bp_a,
                    sk.bp_b,
                    so.a_csg_off as usize,
                    so.b_csg_off as usize,
                )
            } else if let Some(sp) = span_opt {
                let gpos_a = csg_off_to_genomic(idx, ga, sp.a_max_csg_off)
                    .map(|x| x.0)
                    .unwrap_or_else(|| {
                        if genes[ga as usize].is_pos_strand() {
                            genes[ga as usize].genomic_end
                        } else {
                            genes[ga as usize].genomic_start
                        }
                    });
                let gpos_b = csg_off_to_genomic(idx, gb, sp.b_min_csg_off)
                    .map(|x| x.0)
                    .unwrap_or_else(|| {
                        if genes[gb as usize].is_pos_strand() {
                            genes[gb as usize].genomic_start
                        } else {
                            genes[gb as usize].genomic_end
                        }
                    });
                (
                    0,
                    0,
                    0,
                    false,
                    gpos_a,
                    gpos_b,
                    sp.a_max_csg_off as usize,
                    sp.b_min_csg_off as usize,
                )
            } else {
                continue;
            };

        let span_pairs = span_opt.map(|s| s.spanning_pairs).unwrap_or(0);
        let span_starts = span_opt.map(|s| s.unique_starts.count()).unwrap_or(0);

        // Require minimum support before considering a candidate at all.
        // Exon-boundary split-only candidates keep `min_split_only_reads` (2) / `min_split_only_starts` (2)
        // to preserve short-read SE sensitivity (e.g. 75 bp SE EWSR1::FLI1), while non-boundary
        // split-only candidates without spanning pairs require stronger independent fragment diversity
        // (`>= 4` reads, `>= 3` starts) to filter mid-exon RT template-switching/ligation chimeras.
        let meets_split_only = if exon_boundary {
            split_reads >= cfg.min_split_only_reads && split_starts >= cfg.min_split_only_starts
        } else {
            split_reads >= cfg.min_split_only_reads.max(4)
                && split_starts >= cfg.min_split_only_starts.max(3)
        };
        let meets_basic = meets_split_only
            || (split_reads >= 1
                && span_pairs >= cfg.min_span_with_split
                && span_starts >= 2
                && (split_starts >= 2 || exon_boundary || span_starts >= min_span_only_starts))
            || (span_pairs >= cfg.min_span_only_pairs && span_starts >= min_span_only_starts);
        if !meets_basic {
            continue;
        }

        let mut filters: Vec<&'static str> = Vec::new();
        let g_a = &genes[ga as usize];
        let g_b = &genes[gb as usize];
        let name_a = idx.get_str(g_a.gene_name);
        let name_b = idx.get_str(g_b.gene_name);

        if is_immune_or_ribo_name(name_a) || is_immune_or_ribo_name(name_b) {
            filters.push("IMMUNE_OR_RIBO");
        }

        // Same-strand cis-neighbor readthrough guard (<= 250 kb)
        if g_a.chrom_id == g_b.chrom_id && g_a.is_pos_strand() == g_b.is_pos_strand() {
            let is_upstream_neighbor = if g_a.is_pos_strand() {
                g_b.genomic_start >= g_a.genomic_start
                    && g_b.genomic_start.saturating_sub(g_a.genomic_end) <= READTHROUGH_MAX_DIST_BP
            } else {
                g_a.genomic_start >= g_b.genomic_start
                    && g_a.genomic_start.saturating_sub(g_b.genomic_end) <= READTHROUGH_MAX_DIST_BP
            };
            if is_upstream_neighbor {
                filters.push("READTHROUGH");
            }
        }

        // Two-layer sequence homology paralog filter + compact explicit pseudogene guard:
        // 0. Compact explicit pseudogene suffix guard (`PTEN::PTENP1`, `FTL::FTLP3`, `UBB::UBBP4`)
        //    + `FusionConfig::max_shared_17mers` exact-17mer check.
        // 1. Layer 1: `±250 bp` breakpoint-window seed-and-extend banded local Smith-Waterman
        //    (forward + reverse-complement, exact 11-mer + codon-wobble 10-of-14 spaced seeds)
        //    covering BOTH split and spanning-only (`split_reads == 0`) candidates.
        // 2. Layer 2: Synthesized `±50 bp` chimeric junction probe scored via `langur_core`'s
        //    spliced CSG aligner (catches single-gene alternative cassette-exon / spliced paralog
        //    artifacts where flat linear DP fails across skipped exons).
        let seq_a = idx.gene_seq(ga);
        let seq_b = idx.gene_seq(gb);
        let is_homologous = is_pseudogene_pair(idx, name_a, name_b)
            || has_breakpoint_window_homology(
                seq_a,
                csg_a,
                seq_b,
                csg_b,
                split_reads > 0,
                cfg.max_shared_17mers,
                &mut homology_scratch,
            )
            || (split_reads > 0
                && chimeric_probe_maps_to_single_gene(
                    idx,
                    ga,
                    csg_a,
                    gb,
                    csg_b,
                    &mut homology_scratch,
                ));
        if is_homologous {
            filters.push("HOMOLOGOUS_PARTNERS");
        }

        if split_reads > 0 && max_min_anchor < 22 && span_pairs == 0 {
            filters.push("SHORT_ANCHOR");
        }

        raw_cands.push(RawCandidate {
            gene_a: ga,
            gene_b: gb,
            bp_a,
            bp_b,
            csg_a,
            csg_b,
            split_reads,
            split_starts,
            span_pairs,
            span_starts,
            max_min_anchor,
            exon_boundary,
            filters,
        });
    }

    // Promiscuous partner guard (counts distinct non-homologous/non-readthrough partners per gene)
    let mut partner_counts: FxHashMap<u32, usize> = FxHashMap::default();
    for c in &raw_cands {
        if c.filters.is_empty() {
            *partner_counts.entry(c.gene_a).or_insert(0) += 1;
            *partner_counts.entry(c.gene_b).or_insert(0) += 1;
        }
    }

    let mut entries: Vec<(FusionCall, u32, u32)> = Vec::with_capacity(raw_cands.len());
    for mut c in raw_cands {
        let pa = partner_counts.get(&c.gene_a).copied().unwrap_or(0);
        let pb = partner_counts.get(&c.gene_b).copied().unwrap_or(0);
        if c.filters.is_empty() && (pa > cfg.max_partners_per_gene || pb > cfg.max_partners_per_gene) {
            c.filters.push("PROMISCUOUS_PARTNER");
        }

        let g_a = &genes[c.gene_a as usize];
        let g_b = &genes[c.gene_b as usize];
        let name_a = idx.get_str(g_a.gene_name);
        let name_b = idx.get_str(g_b.gene_name);
        let chrom_a = idx.get_str(chroms[g_a.chrom_id as usize].name).to_owned();
        let chrom_b = idx.get_str(chroms[g_b.chrom_id as usize].name).to_owned();

        let confidence = if !c.filters.is_empty() {
            "Filtered"
        } else if c.split_reads >= 2 && c.span_pairs >= 2 && c.exon_boundary {
            "High"
        } else if (c.split_reads >= 2 && c.span_pairs >= 1)
            || (c.split_reads >= 3 && c.exon_boundary)
        {
            "Medium"
        } else {
            "Low"
        };

        let _ = (c.csg_a, c.csg_b);
        entries.push((
            FusionCall {
                gene_5p: name_a.to_owned(),
                gene_3p: name_b.to_owned(),
                chrom_5p: chrom_a,
                breakpoint_5p: c.bp_a,
                strand_5p: if g_a.is_pos_strand() { '+' } else { '-' },
                chrom_3p: chrom_b,
                breakpoint_3p: c.bp_b,
                strand_3p: if g_b.is_pos_strand() { '+' } else { '-' },
                split_reads: c.split_reads,
                split_unique_starts: c.split_starts,
                spanning_pairs: c.span_pairs,
                span_unique_starts: c.span_starts,
                max_min_anchor: c.max_min_anchor,
                exon_boundary: c.exon_boundary,
                reading_frame: "Unknown",
                confidence,
                filters: c.filters,
            },
            g_a.chrom_id,
            g_b.chrom_id,
        ));
    }

    StagedFusionCandidates { entries }
}

/// Annotate staged fusion candidates' reading frames with `OrfAnnotator` and sort deterministically.
pub fn finalize_fusion_candidates(
    staged: StagedFusionCandidates,
    orf: Option<&OrfAnnotator>,
) -> Vec<FusionCall> {
    let mut out: Vec<FusionCall> = staged
        .entries
        .into_iter()
        .map(|(mut call, cid_a, cid_b)| {
            if call.split_reads > 0 {
                if let Some(o) = orf {
                    call.reading_frame = o.annotate_fusion_frame(
                        cid_a,
                        &call.gene_5p,
                        call.breakpoint_5p,
                        cid_b,
                        &call.gene_3p,
                        call.breakpoint_3p,
                    );
                }
            }
            call
        })
        .collect();

    let conf_rank = |c: &str| -> u8 {
        match c {
            "High" => 3,
            "Medium" => 2,
            "Low" => 1,
            _ => 0,
        }
    };
    out.sort_unstable_by(|a, b| {
        b.is_pass()
            .cmp(&a.is_pass())
            .then_with(|| conf_rank(b.confidence).cmp(&conf_rank(a.confidence)))
            .then_with(|| (b.split_reads + b.spanning_pairs).cmp(&(a.split_reads + a.spanning_pairs)))
            .then_with(|| a.gene_5p.cmp(&b.gene_5p))
            .then_with(|| a.gene_3p.cmp(&b.gene_3p))
    });
    out
}

/// Call, filter, and ORF-annotate gene fusions from accumulated single-pass evidence.
pub fn call_fusions(
    idx: &MmapIndex,
    accum: &FusionAccum,
    orf: Option<&OrfAnnotator>,
    cfg: &FusionConfig,
) -> Vec<FusionCall> {
    let staged = extract_fusion_candidates(idx, accum, cfg);
    finalize_fusion_candidates(staged, orf)
}

/// Write called gene fusions (`<prefix>.fusions.tsv`).
pub fn write_fusions_tsv(path: &Path, calls: &[FusionCall]) -> Result<()> {
    let f = File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Gene_5p\tGene_3p\tChrom_5p\tBreakpoint_5p\tStrand_5p\tChrom_3p\tBreakpoint_3p\tStrand_3p\tSplit_Reads\tSplit_Unique_Starts\tSpanning_Pairs\tSpan_Unique_Starts\tMax_Min_Anchor\tExon_Boundary\tReading_Frame\tConfidence\tFilter"
    )?;
    for c in calls {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.gene_5p,
            c.gene_3p,
            c.chrom_5p,
            c.breakpoint_5p,
            c.strand_5p,
            c.chrom_3p,
            c.breakpoint_3p,
            c.strand_3p,
            c.split_reads,
            c.split_unique_starts,
            c.spanning_pairs,
            c.span_unique_starts,
            c.max_min_anchor,
            c.exon_boundary,
            c.reading_frame,
            c.confidence,
            c.filter_string(),
        )?;
    }
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use langur_core::annotation::{load_gtf_reader, GtfOptions};
    use langur_core::index::{build_index_from_memory, DecoyMode, IndexBuildConfig};
    use std::io::{BufReader, Cursor};
    use std::time::Instant;
    use tempfile::tempdir;

    fn syn_dna(seed: u64, len: usize) -> Vec<u8> {
        let mut s = seed;
        let bases = *b"ACGT";
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            let mut c;
            loop {
                s ^= s >> 12;
                s ^= s << 25;
                s ^= s >> 27;
                c = bases[((s.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 62) & 3) as usize];
                let n = out.len();
                if !(n >= 2 && out[n - 1] == c && out[n - 2] == c) {
                    break;
                }
            }
            out.push(c);
        }
        out
    }

    fn alt_base(b: u8) -> u8 {
        match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        }
    }

    fn rc_dna(seq: &[u8]) -> Vec<u8> {
        let mut out = Vec::with_capacity(seq.len());
        append_revcomp_normalized(seq, &mut out);
        out
    }

    fn mk_split_obs(a_csg: u32, b_csg: u32) -> FusionSplitObs {
        let mut st = UniqueStartTracker::default();
        for i in 0..10u32 {
            st.record(100 + i * 7);
        }
        FusionSplitObs {
            split_reads: 10,
            unique_starts: st,
            max_min_anchor: 45,
            is_exon_boundary: true,
            a_csg_off: a_csg,
            b_csg_off: b_csg,
        }
    }

    fn mk_span_obs(a_csg: u32, b_csg: u32) -> FusionSpanObs {
        let mut st = UniqueStartTracker::default();
        for i in 0..10u32 {
            st.record(200 + i * 11);
        }
        FusionSpanObs {
            spanning_pairs: 10,
            unique_starts: st,
            a_max_csg_off: a_csg,
            b_min_csg_off: b_csg,
        }
    }

    #[test]
    fn two_layer_homology_tp_vs_tn_split_and_spanning_only() {
        let dir = tempdir().unwrap();
        let mut contigs: Vec<(String, Vec<u8>)> = Vec::new();
        let mut gtf = String::new();
        let mut add_gene = |name: &str, seq: Vec<u8>| -> u32 {
            let id = contigs.len() as u32;
            let cname = format!("c{id}");
            gtf.push_str(&format!(
                "{cname}\tsim\texon\t201\t800\t.\t+\t.\tgene_id \"G{id}\"; transcript_id \"T{id}\"; gene_name \"{name}\";\n\
                 {cname}\tsim\texon\t1001\t1600\t.\t+\t.\tgene_id \"G{id}\"; transcript_id \"T{id}\"; gene_name \"{name}\";\n"
            ));
            contigs.push((cname, seq));
            id
        };

        // --- TRUE POSITIVES (MUST PASS) ---
        // 1. RUNX1::RUNX1T1 (with 1 accidental shared 17-mer)
        let seq_runx1 = syn_dna(0x1001, 2000);
        let mut seq_runx1t1 = syn_dna(0x1002, 2000);
        seq_runx1t1[1050..1067].copy_from_slice(&seq_runx1[700..717]);
        let g_runx1 = add_gene("RUNX1", seq_runx1);
        let g_runx1t1 = add_gene("RUNX1T1", seq_runx1t1);

        // 2. FGFR1OP::FGFR1
        let g_fgfr1op = add_gene("FGFR1OP", syn_dna(0x1003, 2000));
        let g_fgfr1 = add_gene("FGFR1", syn_dna(0x1004, 2000));

        // 3. NUP98::NUP214 (with 28 shared FG-repeat 11-mers, 0 13-mers/17-mers)
        let mut seq_nup98 = syn_dna(0x1005, 400);
        let mut seq_nup214 = syn_dna(0x1006, 1005);
        for m in 0..28u64 {
            let motif = syn_dna(0xF6F6_0000 + m * 1337, 11);
            seq_nup98.push(b'A');
            seq_nup98.extend_from_slice(&motif);
            seq_nup98.push(b'A');
            seq_nup98.push(b'C');

            seq_nup214.push(b'T');
            seq_nup214.extend_from_slice(&motif);
            seq_nup214.push(b'T');
            seq_nup214.push(b'G');
        }
        seq_nup98.extend(syn_dna(0x1007, 2000 - seq_nup98.len()));
        seq_nup214.extend(syn_dna(0x1008, 2000 - seq_nup214.len()));
        let g_nup98 = add_gene("NUP98", seq_nup98);
        let g_nup214 = add_gene("NUP214", seq_nup214);

        // 4. BCR::ABL1 & EML4::ALK
        let g_bcr = add_gene("BCR", syn_dna(0x1009, 2000));
        let g_abl1 = add_gene("ABL1", syn_dna(0x100A, 2000));
        let g_eml4 = add_gene("EML4", syn_dna(0x100B, 2000));
        let g_alk = add_gene("ALK", syn_dna(0x100C, 2000));

        // 5. TMPRSS2::ERG with 8 bp exact junction microhomology right at the breakpoint!
        let seq_tmprss2 = syn_dna(0x100D, 2000);
        let mut seq_erg = syn_dna(0x100E, 2000);
        seq_erg[1000..1008].copy_from_slice(&seq_tmprss2[792..800]);
        let g_tmprss2 = add_gene("TMPRSS2", seq_tmprss2);
        let g_erg = add_gene("ERG", seq_erg);

        // --- TRUE NEGATIVES (MUST BE FILTERED in BOTH split AND spanning-only modes!) ---
        // 1. PTEN::PTENP1 (diverged 0% id -> explicit pseudogene guard)
        let g_pten = add_gene("PTEN", syn_dna(0x2001, 2000));
        let g_ptenp1 = add_gene("PTENP1", syn_dna(0x2002, 2000));

        // 2. FTL::FTLP3 (3-char pseudogene, 0% id -> explicit pseudogene guard)
        let g_ftl = add_gene("FTL", syn_dna(0x2003, 2000));
        let g_ftlp3 = add_gene("FTLP3", syn_dna(0x2004, 2000));

        // 3. KRT6A::KRT6B (93.3% periodic id -> 0 shared 17-mers, caught by Layer 1!)
        let seq_krt6a = syn_dna(0x2005, 2000);
        let mut seq_krt6b = seq_krt6a.clone();
        for i in (0..seq_krt6b.len()).step_by(15) {
            seq_krt6b[i] = alt_base(seq_krt6b[i]);
        }
        let g_krt6a = add_gene("KRT6A", seq_krt6a);
        let g_krt6b = add_gene("KRT6B", seq_krt6b);

        // 4. ACTB::ACTG1 (codon-wobble coding paralog: mismatch every 9 bp => 88.9% id,
        //    ZERO contiguous 11-mers and ZERO 17-mers! Caught by Layer 1 codon-wobble spaced seed!)
        let seq_actb = syn_dna(0x2006, 2000);
        let mut seq_actg1 = seq_actb.clone();
        for i in (2..seq_actg1.len()).step_by(9) {
            seq_actg1[i] = alt_base(seq_actg1[i]);
        }
        let g_actb = add_gene("ACTB", seq_actb);
        let g_actg1 = add_gene("ACTG1", seq_actg1);

        // 5. HBB::HBD (90% id + a 3-bp coding indel right inside the breakpoint window!)
        let seq_hbb = syn_dna(0x2007, 2000);
        let mut seq_hbd = seq_hbb.clone();
        for i in (5..seq_hbd.len()).step_by(12) {
            seq_hbd[i] = alt_base(seq_hbd[i]);
        }
        // Introduce a 3-bp deletion at offset 1060 and pad tail back to 2000
        seq_hbd.drain(1060..1063);
        seq_hbd.extend_from_slice(b"ACG");
        let g_hbb = add_gene("HBB", seq_hbb);
        let g_hbd = add_gene("HBD", seq_hbd);

        // 6. SMN1::SMN2 (85% random id)
        let seq_smn1 = syn_dna(0x2008, 2000);
        let mut seq_smn2 = seq_smn1.clone();
        let mut rs = 0x5A02_1234u64;
        for b in &mut seq_smn2 {
            rs = rs.wrapping_mul(6364136223846793005).wrapping_add(1);
            if (rs >> 56) < 38 {
                *b = alt_base(*b);
            }
        }
        let g_smn1 = add_gene("SMN1", seq_smn1);
        let g_smn2 = add_gene("SMN2", seq_smn2);

        // 7. CYP2D6::CYP2D7 (INVERTED / reverse-complement 92%-id paralog exon on causal left flank!)
        let seq_cyp6 = syn_dna(0x2009, 2000);
        let mut seq_cyp7 = syn_dna(0x200A, 2000);
        let mut inv_dom = rc_dna(&seq_cyp6[660..790]);
        for i in (3..inv_dom.len()).step_by(13) {
            inv_dom[i] = alt_base(inv_dom[i]);
        }
        seq_cyp7[660..790].copy_from_slice(&inv_dom);
        let g_cyp6 = add_gene("CYP2D6", seq_cyp6);
        let g_cyp7 = add_gene("CYP2D7", seq_cyp7);

        let ann = load_gtf_reader(BufReader::new(Cursor::new(gtf.as_bytes())), &GtfOptions::default())
            .unwrap();
        let idx_path = dir.path().join("hom_tp_tn.lidx");
        let refs: Vec<(&str, &[u8])> = contigs.iter().map(|(n, s)| (n.as_str(), s.as_slice())).collect();
        build_index_from_memory(
            &refs,
            &ann,
            &idx_path,
            &IndexBuildConfig {
                minimizer_k: 13,
                minimizer_w: 5,
                decoy_mode: DecoyMode::None,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&idx_path).unwrap();

        let tp_pairs = [
            ("RUNX1", "RUNX1T1", g_runx1, g_runx1t1),
            ("FGFR1OP", "FGFR1", g_fgfr1op, g_fgfr1),
            ("NUP98", "NUP214", g_nup98, g_nup214),
            ("BCR", "ABL1", g_bcr, g_abl1),
            ("EML4", "ALK", g_eml4, g_alk),
            ("TMPRSS2", "ERG", g_tmprss2, g_erg),
        ];
        let tn_pairs = [
            ("PTEN", "PTENP1", g_pten, g_ptenp1),
            ("FTL", "FTLP3", g_ftl, g_ftlp3),
            ("KRT6A", "KRT6B", g_krt6a, g_krt6b),
            ("ACTB", "ACTG1", g_actb, g_actg1),
            ("HBB", "HBD", g_hbb, g_hbd),
            ("SMN1", "SMN2", g_smn1, g_smn2),
            ("CYP2D6", "CYP2D7", g_cyp6, g_cyp7),
        ];

        // Mode A: split-read candidates
        let mut acc_split = FusionAccum::default();
        for &(_, _, ga, gb) in tp_pairs.iter().chain(tn_pairs.iter()) {
            acc_split.splits.insert(
                FusionSplitKey {
                    gene_a: ga,
                    gene_b: gb,
                    bp_a: 800,
                    bp_b: 1001,
                },
                mk_split_obs(599, 600),
            );
        }
        let calls_split = call_fusions(&idx, &acc_split, None, &FusionConfig::default());
        for &(na, nb, _, _) in &tp_pairs {
            let c = calls_split
                .iter()
                .find(|c| c.gene_5p == na && c.gene_3p == nb)
                .unwrap_or_else(|| panic!("missing split TP {na}::{nb}"));
            assert!(c.is_pass(), "TP split {na}::{nb} MUST PASS, got: {c:?}");
        }
        for &(na, nb, _, _) in &tn_pairs {
            let c = calls_split
                .iter()
                .find(|c| c.gene_5p == na && c.gene_3p == nb)
                .unwrap_or_else(|| panic!("missing split TN {na}::{nb}"));
            assert!(
                !c.is_pass() && c.filters.contains(&"HOMOLOGOUS_PARTNERS"),
                "TN split {na}::{nb} MUST be HOMOLOGOUS_PARTNERS, got: {c:?}"
            );
        }

        // Mode B: spanning-only (`split_reads == 0`) candidates!
        let mut acc_span = FusionAccum::default();
        for &(_, _, ga, gb) in tp_pairs.iter().chain(tn_pairs.iter()) {
            acc_span.spanning.insert((ga, gb), mk_span_obs(590, 610));
        }
        let calls_span = call_fusions(&idx, &acc_span, None, &FusionConfig::default());
        for &(na, nb, _, _) in &tp_pairs {
            let c = calls_span
                .iter()
                .find(|c| c.gene_5p == na && c.gene_3p == nb)
                .unwrap_or_else(|| panic!("missing span-only TP {na}::{nb}"));
            assert_eq!(c.split_reads, 0);
            assert!(c.is_pass(), "TP span-only {na}::{nb} MUST PASS, got: {c:?}");
        }
        for &(na, nb, _, _) in &tn_pairs {
            let c = calls_span
                .iter()
                .find(|c| c.gene_5p == na && c.gene_3p == nb)
                .unwrap_or_else(|| panic!("missing span-only TN {na}::{nb}"));
            assert_eq!(c.split_reads, 0);
            assert!(
                !c.is_pass() && c.filters.contains(&"HOMOLOGOUS_PARTNERS"),
                "TN span-only {na}::{nb} MUST be HOMOLOGOUS_PARTNERS, got: {c:?}"
            );
        }
    }

    #[test]
    fn layer2_spliced_csg_catches_skipped_cassette_exon_trap() {
        let dir = tempdir().unwrap();
        // GENE_SPLICE (+ strand) has 3 exons with a 300-bp alternative cassette exon (Exon 2):
        //   Exon 1: 101..300  (200 bp, csg 0..200)
        //   Exon 2: 501..800  (300 bp cassette exon, csg 200..500)
        //   Exon 3: 1001..1200 (200 bp, csg 500..700)
        // Isoform T1 includes Exon1+Exon2+Exon3; Isoform T2 skips Exon2 (Exon1->Exon3 splice edge!).
        // PARTNER_EX3 on chr2 has a single exon matching Exon 3 of GENE_SPLICE at 92% identity
        // (0 shared 17-mers).
        // Candidate breakpoint: end of Exon 1 (csg_a = 199) :: start of PARTNER_EX3 (csg_b = 0).
        // Because Exon 2 is 300 bp wide, Exon 3 starts at csg=500 (> 199 + 250 = 449!), so Layer 1's
        // ±250 bp linear window around csg_a=199 has ZERO overlap with Exon 3 — ONLY Layer 2's
        // spliced CSG aligner skipping the 300 bp cassette exon can catch this single-gene artifact!
        let mut chr1 = syn_dna(0x3001, 1600);
        chr1[300..302].copy_from_slice(b"GT");
        chr1[498..500].copy_from_slice(b"AG");
        chr1[800..802].copy_from_slice(b"GT");
        chr1[998..1000].copy_from_slice(b"AG");

        let mut chr2 = syn_dna(0x3002, 1600);
        let mut ex3_copy = chr1[1000..1200].to_vec();
        for i in (7..ex3_copy.len()).step_by(14) {
            ex3_copy[i] = alt_base(ex3_copy[i]); // ~93% id, 0 shared 17-mers!
        }
        chr2[200..400].copy_from_slice(&ex3_copy);

        let gtf = "\
chr1\tsim\texon\t101\t300\t.\t+\t.\tgene_id \"GS\"; transcript_id \"TS.1\"; gene_name \"GENE_SPLICE\";
chr1\tsim\texon\t501\t800\t.\t+\t.\tgene_id \"GS\"; transcript_id \"TS.1\"; gene_name \"GENE_SPLICE\";
chr1\tsim\texon\t1001\t1200\t.\t+\t.\tgene_id \"GS\"; transcript_id \"TS.1\"; gene_name \"GENE_SPLICE\";
chr1\tsim\texon\t101\t300\t.\t+\t.\tgene_id \"GS\"; transcript_id \"TS.2\"; gene_name \"GENE_SPLICE\";
chr1\tsim\texon\t1001\t1200\t.\t+\t.\tgene_id \"GS\"; transcript_id \"TS.2\"; gene_name \"GENE_SPLICE\";
chr2\tsim\texon\t201\t400\t.\t+\t.\tgene_id \"GP\"; transcript_id \"TP.1\"; gene_name \"PARTNER_EX3\";
";
        let ann = load_gtf_reader(BufReader::new(Cursor::new(gtf.as_bytes())), &GtfOptions::default())
            .unwrap();
        let idx_path = dir.path().join("cassette_trap.lidx");
        build_index_from_memory(
            &[("chr1", &chr1), ("chr2", &chr2)],
            &ann,
            &idx_path,
            &IndexBuildConfig {
                minimizer_k: 13,
                minimizer_w: 5,
                decoy_mode: DecoyMode::None,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&idx_path).unwrap();

        let seq_a = idx.gene_seq(0);
        let seq_b = idx.gene_seq(1);
        let mut scratch = FusionHomologyScratch::new();
        assert_eq!(
            count_shared_17mers_fast(seq_a, 199, seq_b, 0, HOMOLOGY_HALF_WIN, &mut scratch),
            0,
            "Exon 3 lies beyond ±250 bp of Exon 1 across the 300 bp cassette exon"
        );
        assert!(
            !has_breakpoint_window_homology(
                seq_a,
                199,
                seq_b,
                0,
                true,
                FusionConfig::default().max_shared_17mers,
                &mut scratch
            ),
            "Layer 1 flat window must NOT overlap Exon 3 across the 300 bp cassette exon"
        );
        assert!(
            chimeric_probe_maps_to_single_gene(&idx, 0, 199, 1, 0, &mut scratch),
            "Layer 2 langur_core spliced CSG aligner MUST catch the skipped-cassette-exon artifact!"
        );

        let mut acc = FusionAccum::default();
        acc.splits.insert(
            FusionSplitKey {
                gene_a: 0,
                gene_b: 1,
                bp_a: 300,
                bp_b: 201,
            },
            mk_split_obs(199, 0),
        );
        let calls = call_fusions(&idx, &acc, None, &FusionConfig::default());
        assert_eq!(calls.len(), 1);
        assert!(
            !calls[0].is_pass() && calls[0].filters.contains(&"HOMOLOGOUS_PARTNERS"),
            "spliced cassette-exon trap MUST be filtered as HOMOLOGOUS_PARTNERS, got: {:?}",
            calls[0]
        );
    }

    #[test]
    fn benchmark_100_fusion_candidates_under_2ms() {
        let dir = tempdir().unwrap();
        let mut contigs: Vec<(String, Vec<u8>)> = Vec::new();
        let mut gtf = String::new();
        // Build 30 distinct genes (20 unrelated + 10 homologous paralog copies) to form 100 pairs
        for i in 0..20u32 {
            let cname = format!("u{i}");
            gtf.push_str(&format!(
                "{cname}\tsim\texon\t101\t1100\t.\t+\t.\tgene_id \"GU{i}\"; transcript_id \"TU{i}\"; gene_name \"UNREL{i}\";\n"
            ));
            contigs.push((cname, syn_dna(0x8000 + i as u64, 1300)));
        }
        for i in 0..10u32 {
            let cname = format!("p{i}");
            let mut s = contigs[i as usize].1.clone();
            for pos in (4..s.len()).step_by(12) {
                s[pos] = alt_base(s[pos]);
            }
            gtf.push_str(&format!(
                "{cname}\tsim\texon\t101\t1100\t.\t+\t.\tgene_id \"GP{i}\"; transcript_id \"TP{i}\"; gene_name \"PARACOPY{i}\";\n"
            ));
            contigs.push((cname, s));
        }

        let ann = load_gtf_reader(BufReader::new(Cursor::new(gtf.as_bytes())), &GtfOptions::default())
            .unwrap();
        let idx_path = dir.path().join("bench100.lidx");
        let refs: Vec<(&str, &[u8])> = contigs.iter().map(|(n, s)| (n.as_str(), s.as_slice())).collect();
        build_index_from_memory(
            &refs,
            &ann,
            &idx_path,
            &IndexBuildConfig {
                minimizer_k: 13,
                minimizer_w: 5,
                decoy_mode: DecoyMode::None,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&idx_path).unwrap();

        let mut acc = FusionAccum::default();
        // 10 homologous paralog pairs + 90 unrelated pairs = 100 candidate pairs
        for i in 0..10u32 {
            acc.splits.insert(
                FusionSplitKey {
                    gene_a: i,
                    gene_b: 20 + i,
                    bp_a: 600,
                    bp_b: 601,
                },
                mk_split_obs(499, 500),
            );
        }
        let mut added = 0usize;
        for a in 0..20u32 {
            for b in (a + 1)..20u32 {
                if added >= 90 {
                    break;
                }
                acc.splits.insert(
                    FusionSplitKey {
                        gene_a: a,
                        gene_b: b,
                        bp_a: 600,
                        bp_b: 601,
                    },
                    mk_split_obs(499, 500),
                );
                added += 1;
            }
        }
        assert_eq!(acc.splits.len(), 100);

        let cfg = FusionConfig::default();
        // Warm up once, then measure median of 5 runs
        let warm = extract_fusion_candidates(&idx, &acc, &cfg);
        assert_eq!(warm.entries.len(), 100);
        let n_hom = warm
            .entries
            .iter()
            .filter(|(c, _, _)| c.filters.contains(&"HOMOLOGOUS_PARTNERS"))
            .count();
        assert_eq!(n_hom, 10, "expected exactly 10 paralog pairs flagged out of 100");

        let mut times_us = [0u128; 5];
        for slot in &mut times_us {
            let t0 = Instant::now();
            let staged = extract_fusion_candidates(&idx, &acc, &cfg);
            std::hint::black_box(staged.entries.len());
            *slot = t0.elapsed().as_micros();
        }
        times_us.sort_unstable();
        let median_us = times_us[2];
        eprintln!(
            "extract_fusion_candidates(100 pairs: 90 unrelated + 10 paralogs) median = {:.3} ms ({} us)",
            (median_us as f64) / 1000.0,
            median_us
        );
        #[cfg(not(debug_assertions))]
        assert!(
            median_us < 2_000,
            "100 candidate fusion pairs must filter in < 2.0 ms in release mode, got {} us",
            median_us
        );
    }

    #[test]
    fn audit_lo_p2_1_n_bases_never_score_as_match() {
        let mut a = syn_dna(0xA101, 400);
        let mut b = syn_dna(0xA102, 400);
        // 15 bp shared motif + 40 bp N run in both windows (must NEVER inflate to 55 bp @ 100%!)
        let motif = syn_dna(0xA103, 15);
        a[100..115].copy_from_slice(&motif);
        b[100..115].copy_from_slice(&motif);
        a[115..155].fill(b'N');
        b[115..155].fill(b'N');

        let mut trace = Vec::new();
        let (aln_len, matches) = banded_local_sw(&a, &b, 0, &mut trace);
        assert!(
            aln_len < HOMOLOGY_MIN_ALN_LEN,
            "LO-P2-1: N==N run must not inflate alignment length: aln_len={aln_len} matches={matches}"
        );
        let mut scratch = FusionHomologyScratch::new();
        assert!(!has_breakpoint_window_homology(
            &a,
            199,
            &b,
            200,
            true,
            FusionConfig::default().max_shared_17mers,
            &mut scratch
        ));
        assert!(!has_breakpoint_window_homology(
            &a,
            199,
            &b,
            200,
            false,
            FusionConfig::default().max_shared_17mers,
            &mut scratch
        ));
    }

    #[test]
    fn audit_lo_p2_2_low_complexity_microsatellites_pass() {
        let repeats: &[(&str, &[u8])] = &[
            ("polyA", b"A"),
            ("CA_dinuc", b"CA"),
            ("CAG_polyQ", b"CAG"),
            ("GGC_trinuc", b"GGC"),
            ("TTAG_tetranuc", b"TTAG"),
        ];
        let mut scratch = FusionHomologyScratch::new();
        for (idx_r, &(label, unit)) in repeats.iter().enumerate() {
            let mut a = syn_dna(0xB201 + (idx_r as u64) * 2, 600);
            let mut b = syn_dna(0xB202 + (idx_r as u64) * 2, 600);
            let rep: Vec<u8> = unit.iter().copied().cycle().take(54).collect();
            // Plant 54 bp repeat directly inside the causal A_left / B_left flanks (within 80 bp of junction)
            a[220..274].copy_from_slice(&rep);
            b[220..274].copy_from_slice(&rep);
            assert!(
                !has_breakpoint_window_homology(
                    &a,
                    299,
                    &b,
                    300,
                    true,
                    FusionConfig::default().max_shared_17mers,
                    &mut scratch
                ),
                "LO-P2-2: 54 bp {label} repeat must NOT trigger Layer 1 homology (split)"
            );
            assert!(
                !has_breakpoint_window_homology(
                    &a,
                    299,
                    &b,
                    300,
                    false,
                    FusionConfig::default().max_shared_17mers,
                    &mut scratch
                ),
                "LO-P2-2: 54 bp {label} repeat must NOT trigger Layer 1 homology (spanning-only)"
            );
        }
    }

    #[test]
    fn audit_lo_p2_3_hgnc_coding_families_pass_while_pseudogenes_filtered() {
        let dir = tempdir().unwrap();
        let hgnc_real_pairs: &[(&str, &str)] = &[
            ("DAP", "DAPP1"),
            ("ARHGAP1", "ARHGAP26"),
            ("AKAP1", "AKAP9"),
            ("RANBP1", "RANBP2"),
            ("TRIP4", "TRIP11"),
            ("EIF4EBP1", "EIF4EBP2"),
            ("TP53BP1", "TP53BP2"),
            ("PARP1", "PARP14"),
            ("DUSP1", "DUSP6"),
            ("CASP1", "CASP3"),
            ("LAMP1", "LAMP2"),
            ("TIMP1", "TIMP2"),
            ("VAMP1", "VAMP2"),
            ("SNAP25", "SNAP29"),
            ("FKBP1", "FKBP4"),
            ("IGFBP1", "IGFBP3"),
            ("CNTNAP1", "CNTNAP2"),
            ("SH3BP1", "SH3BP2"),
            ("CHMP1", "CHMP2"),
        ];
        let pseudo_pairs: &[(&str, &str)] = &[
            ("PTEN", "PTENP1"),
            ("PTENP1", "PTENP2"),
            ("FTL", "FTLP3"),
            ("UBB", "UBBP4"),
            ("B2M", "B2MP1"),
        ];

        let mut contigs: Vec<(String, Vec<u8>)> = Vec::new();
        let mut gtf = String::new();
        let mut name_to_gid: FxHashMap<&str, u32> = FxHashMap::default();
        let mut add_gene = |name: &'static str, seed: u64| -> u32 {
            if let Some(&gid) = name_to_gid.get(name) {
                return gid;
            }
            let id = contigs.len() as u32;
            let cname = format!("c{id}");
            gtf.push_str(&format!(
                "{cname}\tsim\texon\t101\t900\t.\t+\t.\tgene_id \"G{id}\"; transcript_id \"T{id}\"; gene_name \"{name}\";\n"
            ));
            contigs.push((cname, syn_dna(seed, 1100)));
            name_to_gid.insert(name, id);
            id
        };

        let mut acc = FusionAccum::default();
        let mut seed = 0xC300u64;
        for &(na, nb) in hgnc_real_pairs.iter().chain(pseudo_pairs.iter()) {
            let ga = add_gene(na, seed);
            seed += 1;
            let gb = add_gene(nb, seed);
            seed += 1;
            acc.splits.insert(
                FusionSplitKey {
                    gene_a: ga,
                    gene_b: gb,
                    bp_a: 500,
                    bp_b: 501,
                },
                mk_split_obs(399, 400),
            );
        }

        let ann = load_gtf_reader(BufReader::new(Cursor::new(gtf.as_bytes())), &GtfOptions::default())
            .unwrap();
        let idx_path = dir.path().join("hgnc_pseudo.lidx");
        let refs: Vec<(&str, &[u8])> = contigs.iter().map(|(n, s)| (n.as_str(), s.as_slice())).collect();
        build_index_from_memory(
            &refs,
            &ann,
            &idx_path,
            &IndexBuildConfig {
                minimizer_k: 13,
                minimizer_w: 5,
                decoy_mode: DecoyMode::None,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&idx_path).unwrap();
        let calls = call_fusions(&idx, &acc, None, &FusionConfig::default());

        for &(na, nb) in hgnc_real_pairs {
            let c = calls
                .iter()
                .find(|c| c.gene_5p == na && c.gene_3p == nb)
                .unwrap_or_else(|| panic!("missing HGNC pair {na}::{nb}"));
            assert!(
                c.is_pass(),
                "LO-P2-3: real HGNC coding pair {na}::{nb} MUST PASS at 0% identity, got: {c:?}"
            );
        }
        for &(na, nb) in pseudo_pairs {
            let c = calls
                .iter()
                .find(|c| c.gene_5p == na && c.gene_3p == nb)
                .unwrap_or_else(|| panic!("missing pseudogene pair {na}::{nb}"));
            assert!(
                !c.is_pass() && c.filters.contains(&"HOMOLOGOUS_PARTNERS"),
                "LO-P2-3: pseudogene pair {na}::{nb} MUST be HOMOLOGOUS_PARTNERS, got: {c:?}"
            );
        }
    }

    #[test]
    fn audit_lo_p2_4_split_causal_flanks_and_all_4_strand_orientations() {
        let mut scratch = FusionHomologyScratch::new();
        let max_17 = FusionConfig::default().max_shared_17mers;

        // Helper: create a 60 bp domain at ~88% identity (1 mismatch every 8–9 bp)
        let make_dom88 = |src: &[u8]| -> Vec<u8> {
            let mut d = src.to_vec();
            for i in (3..d.len()).step_by(9) {
                d[i] = alt_base(d[i]);
            }
            d
        };

        // 1. distant_domain_60bp_88pct_EXCLUDED_vs_EXCLUDED_180bp_away (A_right +180 vs B_left -180) -> MUST PASS
        {
            let a = syn_dna(0xD401, 1000);
            let mut b = syn_dna(0xD402, 1000);
            let dom = make_dom88(&a[680..740]); // 180 bp after csg_a=499 (A_right)
            b[260..320].copy_from_slice(&dom); // 180 bp before csg_b=500 (B_left)
            assert!(
                !has_breakpoint_window_homology(&a, 499, &b, 500, true, max_17, &mut scratch),
                "LO-P2-4: excluded-vs-excluded 180 bp away must PASS for split fusion"
            );
        }
        // 2. distant_domain_60bp_88pct_INCLUDED_vs_INCLUDED_180bp_away (A_left -180 vs B_right +180) -> MUST PASS
        {
            let a = syn_dna(0xD403, 1000);
            let mut b = syn_dna(0xD404, 1000);
            let dom = make_dom88(&a[260..320]); // 180 bp before csg_a=499 (A_left)
            b[680..740].copy_from_slice(&dom); // 180 bp after csg_b=500 (B_right)
            assert!(
                !has_breakpoint_window_homology(&a, 499, &b, 500, true, max_17, &mut scratch),
                "LO-P2-4: included-vs-included 180 bp away must PASS for split fusion"
            );
        }
        // 3. distant_exact_30bp_motif_200bp_away -> MUST PASS
        {
            let a = syn_dna(0xD405, 1000);
            let mut b = syn_dna(0xD406, 1000);
            b[270..300].copy_from_slice(&a[270..300]); // 200 bp upstream of csg=499/500
            assert!(
                !has_breakpoint_window_homology(&a, 499, &b, 500, true, max_17, &mut scratch),
                "LO-P2-4: exact 30 bp motif 200 bp away must PASS for split fusion"
            );
        }
        // 4. Non-causal A_left vs B_right (or A_right vs B_left) even right next to junction -> MUST PASS
        {
            let a = syn_dna(0xD407, 1000);
            let mut b = syn_dna(0xD408, 1000);
            let dom = make_dom88(&a[420..495]); // A_left
            b[505..580].copy_from_slice(&dom); // B_right (included vs included!)
            assert!(
                !has_breakpoint_window_homology(&a, 499, &b, 500, true, max_17, &mut scratch),
                "LO-P2-4: non-causal A_left vs B_right must PASS for split fusion"
            );
        }
        // 5. All 4 strand orientations (+/+, +/-, -/+, -/-) of genuine paralogs MUST be filtered!
        // Use symmetric 100-bp flanking margins (1200 bp contig, exon 101..1100) so `rc(base_rc[100..1100]) == base[100..1100]`.
        let dir = tempdir().unwrap();
        let base = syn_dna(0xD409, 1200);
        let mut para = base.clone();
        for i in (4..para.len()).step_by(12) {
            para[i] = alt_base(para[i]);
        }
        let base_rc = rc_dna(&base);
        let para_rc = rc_dna(&para);
        let gtf = "\
cp1\tsim\texon\t101\t1100\t.\t+\t.\tgene_id \"GP1\"; transcript_id \"TP1\"; gene_name \"PARA_P1\";
cp2\tsim\texon\t101\t1100\t.\t+\t.\tgene_id \"GP2\"; transcript_id \"TP2\"; gene_name \"PARA_P2\";
cm1\tsim\texon\t101\t1100\t.\t-\t.\tgene_id \"GM1\"; transcript_id \"TM1\"; gene_name \"PARA_M1\";
cm2\tsim\texon\t101\t1100\t.\t-\t.\tgene_id \"GM2\"; transcript_id \"TM2\"; gene_name \"PARA_M2\";
";
        let ann = load_gtf_reader(BufReader::new(Cursor::new(gtf.as_bytes())), &GtfOptions::default())
            .unwrap();
        let idx_path = dir.path().join("strand4.lidx");
        build_index_from_memory(
            &[
                ("cp1", &base),
                ("cp2", &para),
                ("cm1", &base_rc),
                ("cm2", &para_rc),
            ],
            &ann,
            &idx_path,
            &IndexBuildConfig {
                minimizer_k: 13,
                minimizer_w: 5,
                decoy_mode: DecoyMode::None,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&idx_path).unwrap();
        let mut acc = FusionAccum::default();
        for &(ga, gb) in &[(0u32, 1u32), (0, 3), (2, 1), (2, 3)] {
            acc.splits.insert(
                FusionSplitKey {
                    gene_a: ga,
                    gene_b: gb,
                    bp_a: 600,
                    bp_b: 601,
                },
                mk_split_obs(499, 500),
            );
        }
        let calls = call_fusions(&idx, &acc, None, &FusionConfig::default());
        assert_eq!(calls.len(), 4);
        for c in &calls {
            assert!(
                !c.is_pass() && c.filters.contains(&"HOMOLOGOUS_PARTNERS"),
                "LO-P2-4: paralog orientation {}::{} ({}/{}) MUST be filtered, got: {c:?}",
                c.gene_5p,
                c.gene_3p,
                c.strand_5p,
                c.strand_3p
            );
        }
    }

    #[test]
    fn audit_lo_p2_5_oob_centers_never_panic() {
        let a = syn_dna(0xE501, 200);
        let b = syn_dna(0xE502, 200);
        let mut scratch = FusionHomologyScratch::new();
        for &oob in &[200usize, 500, 10_000, usize::MAX] {
            let _ = count_shared_17mers_fast(&a, oob, &b, oob, HOMOLOGY_HALF_WIN, &mut scratch);
            let _ = has_breakpoint_window_homology(&a, oob, &b, oob, true, 2, &mut scratch);
            let _ = has_breakpoint_window_homology(&a, oob, &b, oob, false, 2, &mut scratch);
        }
    }

    #[test]
    fn layer2_suppresses_third_gene_readthrough_or_paralog_while_true_fusions_pass() {
        let dir = tempdir().unwrap();
        let mut contigs: Vec<(String, Vec<u8>)> = Vec::new();
        let mut gtf = String::new();
        let mut add_gene = |name: &str, seq: Vec<u8>| -> u32 {
            let id = contigs.len() as u32;
            let cname = format!("c{id}");
            gtf.push_str(&format!(
                "{cname}\tsim\texon\t201\t800\t.\t+\t.\tgene_id \"G{id}\"; transcript_id \"T{id}\"; gene_name \"{name}\";\n\
                 {cname}\tsim\texon\t1001\t1600\t.\t+\t.\tgene_id \"G{id}\"; transcript_id \"T{id}\"; gene_name \"{name}\";\n"
            ));
            contigs.push((cname, seq));
            id
        };

        // Two unrelated genes GENE_A and GENE_B on separate chromosomes (0% mutual homology),
        // plus a 3rd annotated readthrough / processed-paralog gene GENE_C that spans the exact
        // 5' Exon 1 of GENE_A concatenated to 3' Exon 2 of GENE_B (with 94% identity across the
        // junction so Layer 2 catches it via GENE_C while Layer 1 sees 0% A-vs-B homology!).
        let seq_a = syn_dna(0xF101, 2000);
        let seq_b = syn_dna(0xF102, 2000);
        let mut seq_c = syn_dna(0xF103, 2000);
        let mut rt_ex1 = seq_a[200..800].to_vec();
        let mut rt_ex2 = seq_b[1000..1600].to_vec();
        for i in (10..rt_ex1.len()).step_by(20) {
            rt_ex1[i] = alt_base(rt_ex1[i]); // 95% id to A
        }
        for i in (10..rt_ex2.len()).step_by(20) {
            rt_ex2[i] = alt_base(rt_ex2[i]); // 95% id to B
        }
        seq_c[200..800].copy_from_slice(&rt_ex1);
        seq_c[1000..1600].copy_from_slice(&rt_ex2);

        let ga = add_gene("GENE_A", seq_a);
        let gb = add_gene("GENE_B", seq_b);
        let _gc = add_gene("READTHROUGH_C", seq_c);

        // Also include all 6 canonical true fusions (must still PASS!)
        let g_runx1 = add_gene("RUNX1", syn_dna(0xF201, 2000));
        let g_runx1t1 = add_gene("RUNX1T1", syn_dna(0xF202, 2000));
        let g_bcr = add_gene("BCR", syn_dna(0xF203, 2000));
        let g_abl1 = add_gene("ABL1", syn_dna(0xF204, 2000));
        let g_eml4 = add_gene("EML4", syn_dna(0xF205, 2000));
        let g_alk = add_gene("ALK", syn_dna(0xF206, 2000));
        let g_fgfr1op = add_gene("FGFR1OP", syn_dna(0xF207, 2000));
        let g_fgfr1 = add_gene("FGFR1", syn_dna(0xF208, 2000));
        let g_nup98 = add_gene("NUP98", syn_dna(0xF209, 2000));
        let g_nup214 = add_gene("NUP214", syn_dna(0xF20A, 2000));
        let seq_tmprss2 = syn_dna(0xF20B, 2000);
        let mut seq_erg = syn_dna(0xF20C, 2000);
        seq_erg[1000..1008].copy_from_slice(&seq_tmprss2[792..800]); // 8 bp microhomology
        let g_tmprss2 = add_gene("TMPRSS2", seq_tmprss2);
        let g_erg = add_gene("ERG", seq_erg);

        let ann = load_gtf_reader(BufReader::new(Cursor::new(gtf.as_bytes())), &GtfOptions::default())
            .unwrap();
        let idx_path = dir.path().join("layer2_third_gene.lidx");
        let refs: Vec<(&str, &[u8])> = contigs.iter().map(|(n, s)| (n.as_str(), s.as_slice())).collect();
        build_index_from_memory(
            &refs,
            &ann,
            &idx_path,
            &IndexBuildConfig {
                minimizer_k: 13,
                minimizer_w: 5,
                decoy_mode: DecoyMode::None,
                ..IndexBuildConfig::default()
            },
        )
        .unwrap();
        let idx = MmapIndex::open(&idx_path).unwrap();

        let mut scratch = FusionHomologyScratch::new();
        assert!(
            !has_breakpoint_window_homology(
                idx.gene_seq(ga),
                599,
                idx.gene_seq(gb),
                600,
                true,
                FusionConfig::default().max_shared_17mers,
                &mut scratch
            ),
            "GENE_A and GENE_B share 0% direct homology so Layer 1 must return false"
        );
        assert!(
            chimeric_probe_maps_to_single_gene(&idx, ga, 599, gb, 600, &mut scratch),
            "Layer 2 must suppress GENE_A::GENE_B because 3rd gene READTHROUGH_C explains the full chimeric probe"
        );

        let tps = [
            ("RUNX1", "RUNX1T1", g_runx1, g_runx1t1),
            ("BCR", "ABL1", g_bcr, g_abl1),
            ("EML4", "ALK", g_eml4, g_alk),
            ("FGFR1OP", "FGFR1", g_fgfr1op, g_fgfr1),
            ("NUP98", "NUP214", g_nup98, g_nup214),
            ("TMPRSS2", "ERG", g_tmprss2, g_erg),
        ];
        let mut acc = FusionAccum::default();
        acc.splits.insert(
            FusionSplitKey {
                gene_a: ga,
                gene_b: gb,
                bp_a: 800,
                bp_b: 1001,
            },
            mk_split_obs(599, 600),
        );
        for &(_, _, a, b) in &tps {
            acc.splits.insert(
                FusionSplitKey {
                    gene_a: a,
                    gene_b: b,
                    bp_a: 800,
                    bp_b: 1001,
                },
                mk_split_obs(599, 600),
            );
        }

        let calls = call_fusions(&idx, &acc, None, &FusionConfig::default());
        let ab = calls
            .iter()
            .find(|c| c.gene_5p == "GENE_A" && c.gene_3p == "GENE_B")
            .expect("GENE_A::GENE_B present");
        assert!(
            !ab.is_pass() && ab.filters.contains(&"HOMOLOGOUS_PARTNERS"),
            "3rd-gene readthrough/paralog explanation MUST filter GENE_A::GENE_B as HOMOLOGOUS_PARTNERS, got: {ab:?}"
        );
        for &(na, nb, _, _) in &tps {
            let c = calls
                .iter()
                .find(|c| c.gene_5p == na && c.gene_3p == nb)
                .unwrap_or_else(|| panic!("missing TP {na}::{nb}"));
            assert!(c.is_pass(), "canonical TP {na}::{nb} MUST PASS, got: {c:?}");
        }
    }
}
