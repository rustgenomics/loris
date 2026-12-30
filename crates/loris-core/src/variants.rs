//! Beta-Binomial SNV/indel variant caller, artifact filtering, guarded `LOW_VAF_NMD_RESCUE`,
//! `--normal`/`--pon` subtraction, honest tumor-only status tiering, and VCF v4.2 / TSV output.

use crate::ase::find_cluster_and_editing_context;
use crate::error::{LorisError, Result};
use crate::lann::format::{
    canonical_chrom, decode_base_2bit, LannBinding, MmapAnn, HOTSPOT_FLAG_CANCER_HOTSPOT,
    HOTSPOT_FLAG_CIVIC, HOTSPOT_FLAG_CLINVAR_PATH, HOTSPOT_FLAG_TSG_NMD_RESCUE,
};
use crate::orf::{CodingConsequence, OrfAnnotator, VariantOrfAnnotation};
use crate::pileup::{pack_genomic_key, unpack_genomic_key, AlleleObsStore, ProfileResult};
use crate::rescue::{
    bind_lann_splice_flanks, call_splice_flank_mutations, detect_long_itds_from_clips,
};
use flate2::read::MultiGzDecoder;
use flate2::Compression;
use genomics_core::io::bgzf::BgzfWriter;
use genomics_core::stats::{betabinom_variant_qual_with_params, chi2_sf};
use langur_core::align::StrandMode;
use langur_core::graph::EdgeType;
use langur_core::index::MmapIndex;
use rayon::prelude::*;
use rustc_hash::FxHashSet;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

/// Built-in core tumor suppressor genes eligible for guarded `LOW_VAF_NMD_RESCUE`.
const CURATED_TSG_NMD_GENES: &[&str] = &[
    "TP53", "RB1", "PTEN", "APC", "BRCA1", "BRCA2", "STK11", "KEAP1", "NF1", "RBM10", "ARID1A",
    "CDKN2A", "SMAD4", "VHL", "BAP1", "ATM", "MSH2", "MLH1", "MSH6", "PMS2", "SETD2", "KMT2D",
    "CREBBP", "EP300", "FBXW7", "NOTCH1", "SMARCA4", "TSC1", "TSC2", "PALB2", "CHEK2",
];

/// Configuration for Beta-Binomial SNV/indel calling and artifact filtering.
#[derive(Clone, Debug)]
pub struct VariantCallConfig {
    pub min_dp: u32,
    pub min_alt: u32,
    pub min_vaf: f64,
    /// Minimum ALT count required for low-VAF (`< 0.15`) non-hotspot indels (default `4`).
    pub min_low_vaf_indel_alt: u32,
    pub min_qual: f64,
    pub min_mean_bq: f64,
    pub min_mean_end_dist: f64,
    pub min_unique_starts: u32,
    pub snv_err_rate: f64,
    pub indel_err_rate: f64,
    pub err_rho: f64,
    pub germline_gnomad_af: f32,
    /// Sample contamination estimate (`alpha`); disables `LOW_VAF_NMD_RESCUE` if `>= 0.02`.
    pub sample_contam_alpha: f64,
    /// Minimum VAF for guarded `LOW_VAF_NMD_RESCUE` on curated TSG NMD-sensitive PTCs (default `0.03`).
    pub nmd_rescue_min_vaf: f64,
}

impl Default for VariantCallConfig {
    fn default() -> Self {
        Self {
            min_dp: 10,
            min_alt: 3,
            min_vaf: 0.05,
            min_low_vaf_indel_alt: 4,
            min_qual: 20.0,
            min_mean_bq: 25.0,
            min_mean_end_dist: 8.0,
            min_unique_starts: 2,
            snv_err_rate: 0.002,
            indel_err_rate: 0.004,
            err_rho: 0.005,
            germline_gnomad_af: 0.001,
            sample_contam_alpha: 0.0,
            nmd_rescue_min_vaf: 0.03,
        }
    }
}

/// Honest biological classification tier (never mislabels private germline SNPs as somatic).
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum VariantStatus {
    SomaticHotspot,
    SomaticMatched,
    LowVafNmdRescue,
    PutativeSomaticTruncating,
    LikelyGermline,
    RnaEdit,
    UnclassifiedRare,
    FilteredArtifact,
}

impl VariantStatus {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::SomaticHotspot => "Somatic_Hotspot",
            Self::SomaticMatched => "Somatic_Matched",
            Self::LowVafNmdRescue => "Low_VAF_NMD_Rescue",
            Self::PutativeSomaticTruncating => "Putative_Somatic_Truncating",
            Self::LikelyGermline => "Likely_Germline",
            Self::RnaEdit => "RNA_Edit",
            Self::UnclassifiedRare => "Unclassified_Rare",
            Self::FilteredArtifact => "Filtered_Artifact",
        }
    }
}

/// Canonical variant key `(canonical_chrom, pos_1based, ref_seq, alt_seq)` for `--normal` / `--pon` sets.
pub type VariantSiteKey = (String, u32, String, String);

/// Set of variants loaded from a `--normal` or `--pon` VCF or TSV file.
#[derive(Clone, Debug, Default)]
pub struct VariantSiteSet {
    sites: FxHashSet<VariantSiteKey>,
}

impl VariantSiteSet {
    /// Load canonical `(canonical_chrom, pos, ref, alt)` keys from a plain or `.gz` VCF/TSV file.
    pub fn load(path: &Path) -> Result<Self> {
        let mut f = File::open(path).map_err(|source| LorisError::IoPath {
            path: path.to_path_buf(),
            source,
        })?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic)?;
        let is_gz = n == 2 && magic == [0x1F, 0x8B];
        drop(f);
        let f2 = File::open(path).map_err(|source| LorisError::IoPath {
            path: path.to_path_buf(),
            source,
        })?;
        let mut rdr: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::new(MultiGzDecoder::new(BufReader::new(f2))))
        } else {
            Box::new(BufReader::new(f2))
        };

        let mut sites = FxHashSet::default();
        let mut line = String::new();
        let mut first = true;
        let mut saw_vcf_header = false;
        while rdr.read_line(&mut line)? > 0 {
            let s = if first {
                first = false;
                line.strip_prefix('\u{feff}')
                    .unwrap_or(&line)
                    .trim_end_matches(&['\r', '\n'][..])
            } else {
                line.trim_end_matches(&['\r', '\n'][..])
            };
            if s.is_empty() || s.starts_with('#') {
                if s.starts_with("##fileformat=VCF") || s.starts_with("#CHROM\t") {
                    saw_vcf_header = true;
                }
                line.clear();
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() < 4 || cols[1].eq_ignore_ascii_case("pos") {
                line.clear();
                continue;
            }
            let Ok(pos) = cols[1].parse::<u32>() else {
                line.clear();
                continue;
            };
            let canon = canonical_chrom(cols[0]);
            // Detect VCF (cols[2] = ID, cols[3] = REF, cols[4] = ALT) vs TSV (cols[2] = REF, cols[3] = ALT)
            let is_vcf_like = (saw_vcf_header && cols.len() >= 5)
                || (cols.len() >= 8
                    && (cols[2] == "."
                        || cols[2].starts_with("rs")
                        || cols[2].starts_with("COS")));
            let (ref_s, alt_s) = if is_vcf_like {
                (cols[3], cols[4])
            } else {
                (cols[2], cols[3])
            };
            for alt in alt_s.split(',') {
                sites.insert((
                    canon.clone(),
                    pos,
                    ref_s.to_ascii_uppercase(),
                    alt.to_ascii_uppercase(),
                ));
            }
            line.clear();
        }
        Ok(Self { sites })
    }

    #[inline]
    pub fn contains(&self, chrom_canon: &str, pos: u32, ref_seq: &str, alt_seq: &str) -> bool {
        self.sites.contains(&(
            chrom_canon.to_owned(),
            pos,
            ref_seq.to_owned(),
            alt_seq.to_owned(),
        ))
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.sites.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.sites.is_empty()
    }
}

/// One called & annotated SNV or indel record ready for VCF / TSV emission.
#[derive(Clone, Debug)]
pub struct VariantCall {
    pub chrom: String,
    pub chrom_id: u32,
    pub pos: u32,
    pub ref_seq: String,
    pub alt_seq: String,
    pub is_indel: bool,
    pub dp: u32,
    /// True reference-allele depth (`dp - total_alt_alleles` for SNVs, preventing multiallelic
    /// `ALT2` reads from being miscounted as `REF` in VCF `AD`).
    pub ref_count: u32,
    pub alt_count: u32,
    pub vaf: f64,
    pub qual: f64,
    pub alt_fwd: u32,
    pub alt_rev: u32,
    pub mean_bq: f64,
    pub mean_end_dist: f64,
    pub unique_starts: u32,
    pub homopolymer_len: u8,
    pub overlapping_gene_tie: bool,
    pub gnomad_af: Option<f32>,
    pub is_redi_edit: bool,
    pub hotspot_label: Option<String>,
    pub orf: VariantOrfAnnotation,
    pub filters: Vec<&'static str>,
    pub status: VariantStatus,
}

impl VariantCall {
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

/// Beta-Binomial Phred-scaled variant quality score `10 * (ll_alt - ll_null) / ln(10)`
/// (backed by `genomics_core::stats::betabinom_variant_qual_with_params`).
#[inline]
pub fn betabinom_variant_qual(alt: u32, dp: u32, err_rate: f64, rho: f64) -> f64 {
    betabinom_variant_qual_with_params(dp, alt, err_rate, rho)
}

/// Two-sided exact binomial p-value for strand bias `(alt_fwd vs alt_rev)` on unstranded PE libraries.
fn unstranded_strand_bias_p(fwd: u32, rev: u32) -> f64 {
    let n = fwd + rev;
    if n < 10 {
        return 1.0;
    }
    let k = fwd.min(rev);
    // For k == 0, exact two-sided P(Binom(n, 0.5) == 0 or n) = 2^(1 - n)
    if k == 0 {
        return 2.0_f64.powi(1 - (n as i32));
    }
    // Normal approximation with continuity correction for k > 0:
    // erfc(z / sqrt(2)) == P(Chi2(1) >= z^2) for z >= 0.
    let z = ((n as f64 * 0.5 - (k as f64) - 0.5).max(0.0)) / ((n as f64 * 0.25).sqrt());
    chi2_sf(z * z, 1.0)
}

/// Smooth homopolymer-length-calibrated Beta-Binomial stutter error model `(p_stutter, rho_stutter)`.
#[inline]
pub(crate) fn homopolymer_stutter_params(hp: u8, indel_len: usize, base_err: f64, base_rho: f64) -> (f64, f64) {
    if hp < 4 {
        return (base_err, base_rho);
    }
    let p_1bp: f64 = match hp {
        4 => 0.012,
        5 => 0.022,
        6 => 0.040,
        7 => 0.055,
        8 => 0.075,
        9 => 0.095,
        _ => 0.120,
    };
    let (p_stutter, rho_stutter) = if indel_len <= 1 {
        let rho = (0.018 + 0.006 * (hp.saturating_sub(3).min(7) as f64)).min(0.060);
        (p_1bp, rho)
    } else {
        let rho = (base_rho + 0.004 * (hp.saturating_sub(3).min(6) as f64)).min(0.040);
        (p_1bp * 0.25, rho)
    };
    (p_stutter.max(base_err), rho_stutter.max(base_rho))
}

/// Detect canonical `GT..AG` / `GC..AG` (`+` strand) or `CT..AC` / `CT..GC` (`-` strand)
/// cryptic intron deletion motifs on `>= 10 bp` RNA-seq deletions (allowing ±1 bp left-norm shift).
#[inline]
pub(crate) fn is_cryptic_splice_deletion(ref_seq: &str, alt_seq: &str) -> bool {
    let rb = ref_seq.as_bytes();
    let ab = alt_seq.as_bytes();
    if rb.len() <= ab.len() || ab.len() != 1 {
        return false;
    }
    let del_len = rb.len() - 1;
    if del_len < 10 {
        return false;
    }
    let check_motif = |s: &[u8]| -> bool {
        if s.len() < 4 {
            return false;
        }
        let f2 = &s[..2];
        let l2 = &s[s.len() - 2..];
        ((f2 == b"GT" || f2 == b"GC") && l2 == b"AG")
            || (f2 == b"CT" && (l2 == b"AC" || l2 == b"GC"))
    };
    let del = &rb[1..];
    if check_motif(del) {
        return true;
    }
    // Check 1-bp right-shifted equivalent (left-normalization shifts `GT..AG` by 1 bp when anchor == last deleted base)
    if rb[0] == rb[rb.len() - 1] && check_motif(&rb[..rb.len() - 1]) {
        return true;
    }
    false
}

/// One raw SNV, indel, ITD, or splice-flank candidate extracted from `ProfileResult`
/// prior to ORF/NMD annotation and final filtering.
#[derive(Clone, Debug)]
struct RawVariantCandidate {
    chrom_id: u32,
    pos: u32,
    ref_seq: String,
    alt_seq: String,
    is_indel: bool,
    dp: u32,
    ref_count: u32,
    alt_count: u32,
    vaf: f64,
    qual: f64,
    alt_fwd: u32,
    alt_rev: u32,
    mean_bq: f64,
    mean_end_dist: f64,
    unique_starts: u32,
    homopolymer_len: u8,
    overlapping_gene_tie: bool,
    is_clustered_snv: bool,
    is_dense_clustered_snv: bool,
    is_adar_cluster: bool,
    is_dense_adar_cluster: bool,
    gnomad_af: Option<f32>,
    is_redi: bool,
    hotspot_label: Option<String>,
    hotspot_flags: u32,
    in_normal: bool,
    in_pon: bool,
    splice_flank_gene_id: Option<u32>,
    is_canonical_splice_flank: bool,
}

/// Intermediate variant candidates extracted from `ProfileResult` before ORF annotation,
/// allowing callers to release `ProfileResult` and pre-pass indices before loading `OrfAnnotator`.
#[derive(Clone, Debug)]
pub struct StagedVariantCandidates {
    is_unstranded: bool,
    has_normal_set: bool,
    candidates: Vec<RawVariantCandidate>,
}

impl StagedVariantCandidates {
    /// Invoke `f(chrom_id, pos_1based, ref_len)` for every staged candidate with non-empty REF/ALT.
    pub(crate) fn for_each_orf_locus(&self, mut f: impl FnMut(u32, u32, u32)) {
        for cand in &self.candidates {
            if !cand.ref_seq.is_empty() && !cand.alt_seq.is_empty() {
                f(cand.chrom_id, cand.pos, cand.ref_seq.len() as u32);
            }
        }
    }
}

/// Extract raw SNV, indel, long-ITD, and splice-flank candidates from `ProfileResult` without
/// requiring `OrfAnnotator` to be loaded yet. Pair with [`finalize_variant_candidates`].
#[allow(clippy::too_many_arguments)]
pub fn extract_variant_candidates<A: AlleleObsStore>(
    idx: &MmapIndex,
    profile: &ProfileResult<A>,
    ann: Option<&MmapAnn>,
    binding: Option<&LannBinding>,
    normal_set: Option<&VariantSiteSet>,
    pon_set: Option<&VariantSiteSet>,
    cfg: &VariantCallConfig,
) -> StagedVariantCandidates {
    let chroms = idx.chroms();
    let is_unstranded = profile.resolved_strand_mode == StrandMode::Unstranded;

    // Helper closure to build a raw candidate with .lann & normal/PoN lookups (shared across Rayon tasks)
    let stage_candidate = |chrom_id: u32,
                           pos: u32,
                           ref_seq: String,
                           alt_seq: String,
                           is_indel: bool,
                           dp: u32,
                           ref_count: u32,
                           alt_count: u32,
                           alt_fwd: u32,
                           alt_rev: u32,
                           mean_bq: f64,
                           mean_end_dist: f64,
                           unique_starts: u32,
                           homopolymer_len: u8,
                           overlapping_gene_tie: bool,
                           is_clustered_snv: bool,
                           is_dense_clustered_snv: bool,
                           is_adar_cluster: bool,
                           is_dense_adar_cluster: bool,
                           splice_flank_gene_id: Option<u32>,
                           is_canonical_splice_flank: bool|
     -> RawVariantCandidate {
        let vaf = if dp > 0 {
            ((alt_count as f64) / (dp as f64)).min(1.0)
        } else {
            0.0
        };
        let base_err = if is_indel {
            cfg.indel_err_rate
        } else {
            cfg.snv_err_rate
        };
        // Floor the empirical error rate by mean base-quality error probability so noisier
        // HiSeq/MiSeq sites (e.g. mean_bq ~20-25) do not get overstated QUAL, while modern
        // Q37 NovaSeq data (10^-3.7 = 2e-4 < base_err) remains unaffected.
        let bq_err = if mean_bq.is_finite() && mean_bq > 0.0 {
            10.0_f64.powf(-mean_bq / 10.0).min(0.25)
        } else {
            base_err
        };
        let err = base_err.max(bq_err);
        let qual = betabinom_variant_qual(alt_count, dp, err, cfg.err_rho);

        // .lann lookups (gnomAD, REDIportal, Hotspots)
        let mut gnomad_af: Option<f32> = None;
        let mut is_redi = false;
        let mut hotspot_label: Option<String> = None;
        let mut hotspot_flags: u32 = 0;

        if let (Some(a), Some(b)) = (ann, binding) {
            if let Some(aid) = b.lidx_to_ann_chrom[chrom_id as usize] {
                gnomad_af =
                    a.find_gnomad_variant_af(aid, pos, ref_seq.as_bytes(), alt_seq.as_bytes());
                if !is_indel && alt_seq.len() == 1 {
                    let ab = alt_seq.as_bytes()[0];
                    if a.lookup_redi(aid, pos, ab).is_some() {
                        is_redi = true;
                    }
                }
                // Check hotspots slice for exact match (handles both SNVs and indels!)
                let hs = a.chrom_hotspots(aid);
                let start = hs.partition_point(|h| h.pos < pos);
                for h in &hs[start..] {
                    if h.pos != pos {
                        break;
                    }
                    if a.get_str(h.ref_seq) == ref_seq && a.get_str(h.alt_seq) == alt_seq {
                        hotspot_label = Some(a.get_str(h.label).to_owned());
                        hotspot_flags = h.flags;
                        break;
                    }
                }
            }
        }

        let (in_normal, in_pon) = if normal_set.is_some() || pon_set.is_some() {
            let cname = idx.get_str(chroms[chrom_id as usize].name);
            let ccanon = canonical_chrom(cname);
            (
                normal_set.is_some_and(|ns| ns.contains(&ccanon, pos, &ref_seq, &alt_seq)),
                pon_set.is_some_and(|ps| ps.contains(&ccanon, pos, &ref_seq, &alt_seq)),
            )
        } else {
            (false, false)
        };

        RawVariantCandidate {
            chrom_id,
            pos,
            ref_seq,
            alt_seq,
            is_indel,
            dp,
            ref_count,
            alt_count,
            vaf,
            qual,
            alt_fwd,
            alt_rev,
            mean_bq,
            mean_end_dist,
            unique_starts,
            homopolymer_len,
            overlapping_gene_tie,
            is_clustered_snv,
            is_dense_clustered_snv,
            is_adar_cluster,
            is_dense_adar_cluster,
            gnomad_af,
            is_redi,
            hotspot_label,
            hotspot_flags,
            in_normal,
            in_pon,
            splice_flank_gene_id,
            is_canonical_splice_flank,
        }
    };

    let depths = &profile.depths;
    let indel_obs = &profile.indel_obs;
    let clip_clusters = &profile.clip_clusters;
    let stage_ref = &stage_candidate;

    let mut snv_cands: Vec<RawVariantCandidate> = Vec::new();
    let mut indel_cands: Vec<RawVariantCandidate> = Vec::new();
    let mut itd_cands: Vec<RawVariantCandidate> = Vec::new();
    let mut sf_muts: Vec<crate::rescue::SpliceFlankMutCall> = Vec::new();

    // Run independent candidate-extraction phases concurrently: SNV clustering+extraction stays on
    // the calling thread (so `A: AlleleObsStore` needs no `Sync` bound), while indels, long ITDs,
    // and intronic splice-flank calling run on Rayon workers using unconditionally `Sync` fields.
    rayon::in_place_scope(|s| {
        // 2. Call Indels from canonical left-normalized indel_obs
        s.spawn(|_| {
            let mut local = Vec::new();
            for (ikey, obs) in indel_obs {
                if obs.alt_cnt < cfg.min_alt {
                    continue;
                }
                // Estimate spanning depth from ±8 bp flanking bases (so large deletions don't artificially deflate DP)
                let left_dp = depths.genomic_depth(idx, ikey.chrom_id, ikey.pos.saturating_sub(8).max(1));
                let right_dp = depths.genomic_depth(
                    idx,
                    ikey.chrom_id,
                    ikey.pos.saturating_add(ikey.ref_seq.len() as u32 + 8),
                );
                let anchor_dp = depths.genomic_depth(idx, ikey.chrom_id, ikey.pos);
                let flank_dp = left_dp.max(right_dp).max(anchor_dp);
                // Include rescued indel reads in denominator when flank_dp < obs.alt_cnt (e.g., homozygous large deletion!)
                let dp = flank_dp.max(obs.alt_cnt);
                if dp < cfg.min_dp {
                    continue;
                }
                let mean_bq = (obs.alt_bq_sum as f64) / (obs.alt_cnt as f64);
                let mean_ed = (obs.alt_end_dist_sum as f64) / (obs.alt_cnt as f64);
                let uniq_starts = obs.alt_starts.count();

                local.push(stage_ref(
                    ikey.chrom_id,
                    ikey.pos,
                    ikey.ref_seq.as_str().to_owned(),
                    ikey.alt_seq.as_str().to_owned(),
                    true,
                    dp,
                    dp.saturating_sub(obs.alt_cnt),
                    obs.alt_cnt,
                    obs.alt_fwd,
                    obs.alt_rev,
                    mean_bq,
                    mean_ed,
                    uniq_starts,
                    obs.homopolymer_len,
                    obs.overlapping_gene_obs > 0,
                    false,
                    false,
                    false,
                    false,
                    None,
                    false,
                ));
            }
            indel_cands = local;
        });

        // 2b. Long ITD / tandem duplication rescue (`24–180 bp`, e.g., `FLT3-ITD`) from soft-clip clusters
        s.spawn(|_| {
            let long_itds = detect_long_itds_from_clips(idx, clip_clusters, 4, 3);
            let mut local = Vec::new();
            for itd in long_itds {
                if indel_obs.contains_key(&itd.key) {
                    continue;
                }
                let anchor_dp = depths.genomic_depth(idx, itd.key.chrom_id, itd.key.pos);
                let dp = anchor_dp.max(itd.alt_count);
                if dp < cfg.min_dp {
                    continue;
                }
                local.push(stage_ref(
                    itd.key.chrom_id,
                    itd.key.pos,
                    itd.key.ref_seq.as_str().to_owned(),
                    itd.key.alt_seq.as_str().to_owned(),
                    true,
                    dp,
                    dp.saturating_sub(itd.alt_count),
                    itd.alt_count,
                    itd.alt_fwd,
                    itd.alt_rev,
                    itd.mean_bq,
                    itd.consensus_len as f64,
                    itd.unique_starts,
                    1,
                    false,
                    false,
                    false,
                    false,
                    false,
                    None,
                    false,
                ));
            }
            itd_cands = local;
        });

        // 2c. Canonical `±20 bp` intronic splice-flank (`GT/AG`) mutations from `.lann` `SpliceFlanks`
        s.spawn(|_| {
            if let (Some(a), Some(b)) = (ann, binding) {
                if !a.splice_flanks().is_empty() && !clip_clusters.is_empty() {
                    let flank_sites = bind_lann_splice_flanks(idx, a, b);
                    sf_muts = call_splice_flank_mutations(
                        clip_clusters,
                        &flank_sites,
                        cfg.min_alt,
                        cfg.min_unique_starts,
                    );
                }
            }
        });

        // 1. Call SNVs from sparse canonical genomic allele_obs (runs on calling thread)
        let cluster_ctx = find_cluster_and_editing_context(idx, profile);
        profile.allele_obs.for_each_summary(cfg.min_alt, |key, obs| {
            let (cid, pos) = unpack_genomic_key(key);
            let best_cnt = obs.best_cnt;
            let dp = depths.genomic_depth(idx, cid, pos).max(obs.tot_alt);
            if dp < cfg.min_dp {
                return;
            }
            let ref_cnt = dp.saturating_sub(obs.tot_alt);
            let alt_char = decode_base_2bit(obs.best_b) as char;
            let ref_char = obs.ref_base as char;
            let mean_bq = (obs.best_bq_sum as f64) / (best_cnt as f64);
            let mean_ed = (obs.best_end_dist_sum as f64) / (best_cnt as f64);

            snv_cands.push(stage_ref(
                cid,
                pos,
                ref_char.to_string(),
                alt_char.to_string(),
                false,
                dp,
                ref_cnt,
                best_cnt,
                obs.best_fwd,
                obs.best_rev,
                mean_bq,
                mean_ed,
                obs.best_uniq_starts,
                1,
                obs.overlapping_gene_obs > 0,
                cluster_ctx.clustered_35bp.contains(&key),
                cluster_ctx.dense_clustered_35bp.contains(&key),
                cluster_ctx.adar_150bp.contains(&key),
                cluster_ctx.dense_adar_150bp.contains(&key),
                None,
                false,
            ));
        });
    });

    let mut candidates = Vec::with_capacity(
        snv_cands.len() + indel_cands.len() + itd_cands.len() + sf_muts.len(),
    );
    candidates.append(&mut snv_cands);
    candidates.append(&mut indel_cands);
    candidates.append(&mut itd_cands);

    if !sf_muts.is_empty() {
        let mut seen_sf: FxHashSet<(u32, u32, u8)> = FxHashSet::default();
        for sf in sf_muts {
            let gkey = pack_genomic_key(sf.chrom_id, sf.pos);
            if profile.allele_obs.contains_genomic_key(gkey)
                || !seen_sf.insert((sf.chrom_id, sf.pos, sf.alt_base))
            {
                continue;
            }
            // Denominator: true intronic coverage at this splice-flank position (`total_flank_clips`),
            // NOT mature spliced exon depth (spliced reads skip over the intron and do not cover `sf.pos`).
            // Relax `min_dp` down to 5 ONLY at canonical `±1–2 bp` GT/AG sites (keeping full `cfg.min_dp`
            // across `±3–20 bp` intronic polypyrimidine tracts to prevent low-depth noise).
            let dp = sf.total_flank_clips;
            let min_flank_dp = if sf.is_canonical_gt_ag {
                cfg.min_dp.min(5).max(cfg.min_alt)
            } else {
                cfg.min_dp
            };
            if dp < min_flank_dp {
                continue;
            }
            candidates.push(stage_candidate(
                sf.chrom_id,
                sf.pos,
                (sf.ref_base as char).to_string(),
                (sf.alt_base as char).to_string(),
                false,
                dp,
                dp.saturating_sub(sf.alt_count),
                sf.alt_count,
                sf.alt_fwd,
                sf.alt_rev,
                sf.mean_bq,
                15.0,
                sf.unique_starts,
                1,
                false,
                false,
                false,
                false,
                false,
                Some(sf.gene_id),
                sf.is_canonical_gt_ag,
            ));
        }
    }

    StagedVariantCandidates {
        is_unstranded,
        has_normal_set: normal_set.is_some(),
        candidates,
    }
}

/// Build per-chromosome sorted 1-based genomic coordinates of all internal annotated splice
/// boundaries (`left_edge != SL` or `right_edge != RS`) from `.lidx v2`.
fn build_lidx_splice_boundaries(idx: &MmapIndex) -> Vec<Vec<u32>> {
    let chroms = idx.chroms();
    let genes = idx.genes();
    let mut by_chrom: Vec<Vec<u32>> = vec![Vec::new(); chroms.len()];
    for (cid, c) in chroms.iter().enumerate() {
        let g_start = c.first_gene as usize;
        let g_end = g_start + c.num_genes as usize;
        let out = &mut by_chrom[cid];
        for (gid, g) in genes[g_start..g_end].iter().enumerate() {
            let gid = (g_start + gid) as u32;
            let is_pos = g.is_pos_strand();
            for nd in idx.gene_nodes(gid) {
                if nd.len == 0 {
                    continue;
                }
                let nd_start = nd.genomic_coord;
                let nd_end = nd.genomic_coord + nd.len - 1;
                let left_is_splice = nd.left_edge() != EdgeType::SL;
                let right_is_splice = nd.right_edge() != EdgeType::RS;
                if is_pos {
                    if left_is_splice {
                        out.push(nd_start);
                    }
                    if right_is_splice {
                        out.push(nd_end);
                    }
                } else {
                    if left_is_splice {
                        out.push(nd_end);
                    }
                    if right_is_splice {
                        out.push(nd_start);
                    }
                }
            }
        }
        out.sort_unstable();
        out.dedup();
    }
    by_chrom
}

/// Minimum genomic distance from `[pos, end_pos]` (1-based inclusive) to any sorted splice boundary.
#[inline]
fn min_dist_to_splice_boundary(bounds: &[u32], pos: u32, end_pos: u32) -> u32 {
    if bounds.is_empty() {
        return u32::MAX;
    }
    let i = bounds.partition_point(|&b| b < pos);
    if i < bounds.len() && bounds[i] <= end_pos {
        return 0;
    }
    let mut best = u32::MAX;
    if i < bounds.len() {
        best = best.min(bounds[i].saturating_sub(end_pos));
    }
    if i > 0 {
        best = best.min(pos.saturating_sub(bounds[i - 1]));
    }
    best
}

/// Build merged per-chromosome 1-based intervals of `.lidx v2` 3'-terminal / single-exon nodes
/// (`gene.num_nodes == 1 || right_edge in {RS, SR}`) used as a zero-GTF proxy for 3'-UTR / non-coding
/// exons when `--gtf` is omitted.
fn build_lidx_terminal_exon_intervals(idx: &MmapIndex) -> Vec<Vec<(u32, u32)>> {
    let chroms = idx.chroms();
    let genes = idx.genes();
    let mut by_chrom: Vec<Vec<(u32, u32)>> = vec![Vec::new(); chroms.len()];
    for (cid, c) in chroms.iter().enumerate() {
        let g_start = c.first_gene as usize;
        let g_end = g_start + c.num_genes as usize;
        let mut ivs: Vec<(u32, u32)> = Vec::new();
        for (gid, g) in genes[g_start..g_end].iter().enumerate() {
            let gid = (g_start + gid) as u32;
            let single_exon = g.num_nodes <= 1;
            for nd in idx.gene_nodes(gid) {
                if nd.len == 0 {
                    continue;
                }
                if single_exon || matches!(nd.right_edge(), EdgeType::RS | EdgeType::SR) {
                    ivs.push((nd.genomic_coord, nd.genomic_coord + nd.len - 1));
                }
            }
        }
        ivs.sort_unstable();
        let mut merged: Vec<(u32, u32)> = Vec::with_capacity(ivs.len());
        for (s, e) in ivs {
            if let Some(last) = merged.last_mut() {
                if s <= last.1.saturating_add(1) {
                    if e > last.1 {
                        last.1 = e;
                    }
                    continue;
                }
            }
            merged.push((s, e));
        }
        by_chrom[cid] = merged;
    }
    by_chrom
}

#[inline]
fn pos_in_intervals(ivs: &[(u32, u32)], pos: u32) -> bool {
    let i = ivs.partition_point(|&(s, _)| s <= pos);
    i > 0 && pos <= ivs[i - 1].1
}

/// Annotate staged variant candidates with `OrfAnnotator`, evaluate filters and status tiers,
/// sort deterministically, and apply the clustered-indel filter.
pub fn finalize_variant_candidates(
    idx: &MmapIndex,
    staged: StagedVariantCandidates,
    orf: Option<&OrfAnnotator>,
    cfg: &VariantCallConfig,
) -> Vec<VariantCall> {
    let chroms = idx.chroms();
    let is_unstranded = staged.is_unstranded;
    let has_normal_set = staged.has_normal_set;
    let splice_bounds = build_lidx_splice_boundaries(idx);
    let terminal_exon_ivs = if orf.is_none() {
        Some(build_lidx_terminal_exon_intervals(idx))
    } else {
        None
    };

    let finalize_one = |cand: RawVariantCandidate| -> VariantCall {
        let cname = idx.get_str(chroms[cand.chrom_id as usize].name).to_owned();

        // Standalone ORF / 50-nt EJC NMD / Lindeboom NMD_Escape annotation
        let orf_ann = orf
            .map(|o| {
                o.annotate(
                    cand.chrom_id,
                    cand.pos,
                    cand.ref_seq.as_bytes(),
                    cand.alt_seq.as_bytes(),
                )
            })
            .unwrap_or_default();

        // Guarded LOW_VAF_NMD_RESCUE eligibility (strict anti-FFPE / anti-RT-slippage checks)
        let is_curated_tsg = (cand.hotspot_flags
            & (HOTSPOT_FLAG_TSG_NMD_RESCUE | HOTSPOT_FLAG_CLINVAR_PATH))
            != 0
            || CURATED_TSG_NMD_GENES
                .iter()
                .any(|g| g.eq_ignore_ascii_case(&orf_ann.gene_name));
        let qualifies_nmd_rescue = cand.vaf >= cfg.nmd_rescue_min_vaf
            && cand.vaf < cfg.min_vaf
            && orf_ann.is_nmd_rescue_candidate()
            && is_curated_tsg
            && cand.alt_count >= 4
            && cand.unique_starts >= 3
            && cand.mean_bq >= 30.0
            && cand.dp >= 40
            && (!cand.is_indel || cand.homopolymer_len < 4)
            && cfg.sample_contam_alpha < 0.02
            && !cand.is_redi
            && !cand.in_pon
            && !cand.in_normal
            && cand.gnomad_af.is_none_or(|af| af < cfg.germline_gnomad_af);

        // Separate curated somatic cancer hotspots (CancerHotspots / CIViC) from Mendelian ClinVar
        // pathogenic entries so poly-A/T RT stutter at ClinVar homopolymer frameshift loci never
        // bypasses HOMOPOLYMER_INDEL / SPLICE_EDGE_INDEL / low-VAF artifact gates.
        let is_cancer_hotspot =
            (cand.hotspot_flags & (HOTSPOT_FLAG_CANCER_HOTSPOT | HOTSPOT_FLAG_CIVIC)) != 0;
        let is_clinvar_path = (cand.hotspot_flags & HOTSPOT_FLAG_CLINVAR_PATH) != 0;
        let is_hotspot = is_cancer_hotspot || is_clinvar_path;
        let is_common_gnomad = cand
            .gnomad_af
            .is_some_and(|af| af >= cfg.germline_gnomad_af);

        let mut filters: Vec<&'static str> = Vec::new();
        let push_filter = |filters: &mut Vec<&'static str>, tag: &'static str| {
            if !filters.contains(&tag) {
                filters.push(tag);
            }
        };
        let min_dp_req = if cand.is_canonical_splice_flank {
            cfg.min_dp.min(5).max(cfg.min_alt)
        } else {
            cfg.min_dp
        };
        if cand.dp < min_dp_req {
            push_filter(&mut filters, "LOW_DP");
        }
        if cand.alt_count < cfg.min_alt
            || (cand.is_indel
                && !is_cancer_hotspot
                && cand.vaf < 0.15
                && (cand.alt_count < cfg.min_low_vaf_indel_alt || cand.unique_starts < 3))
        {
            push_filter(&mut filters, "LOW_ALT");
        }
        if cand.vaf < cfg.min_vaf && !qualifies_nmd_rescue {
            push_filter(&mut filters, "LOW_VAF");
        }
        if cand.qual < cfg.min_qual {
            push_filter(&mut filters, "LOW_QUAL");
        }
        if cand.mean_bq < cfg.min_mean_bq {
            push_filter(&mut filters, "LOW_BQ");
        }
        if cand.mean_end_dist < cfg.min_mean_end_dist {
            push_filter(&mut filters, "END_BIAS");
        }
        if cand.unique_starts < cfg.min_unique_starts {
            push_filter(&mut filters, "PCR_STACK");
        }

        // Determine whether the site is in 3'-UTR / non-coding (exact when --gtf is provided;
        // .lidx v2 3'-terminal / single-exon fallback when --gtf is omitted).
        let is_noncoding_or_3utr = if orf.is_some() {
            matches!(
                orf_ann.consequence,
                CodingConsequence::Utr3
                    | CodingConsequence::NonCoding
                    | CodingConsequence::Intronic
                    | CodingConsequence::Intergenic
            )
        } else {
            terminal_exon_ivs
                .as_ref()
                .and_then(|v| v.get(cand.chrom_id as usize))
                .is_some_and(|ivs| pos_in_intervals(ivs, cand.pos))
        };

        // VAF-tiered escalation for low-VAF non-cancer-hotspot SNVs to suppress 5-20% VAF
        // RT/deamination/cross-contamination noise while preserving high-VAF & hotspot recall.
        // Note: VAF < 0.18 low-support gates apply even at common gnomAD loci because a VAF < 0.10
        // alt=3-5 call at a polymorphic site is overwhelmingly cross-sample bleed-through.
        if !cand.is_indel
            && !is_cancer_hotspot
            && !qualifies_nmd_rescue
            && !cand.is_canonical_splice_flank
        {
            if cand.vaf < 0.10 {
                if cand.alt_count < 6 {
                    push_filter(&mut filters, "LOW_ALT");
                }
                if cand.unique_starts < 5 {
                    push_filter(&mut filters, "PCR_STACK");
                }
                if cand.qual < 30.0 {
                    push_filter(&mut filters, "LOW_QUAL");
                }
                if cand.mean_end_dist < 12.0 {
                    push_filter(&mut filters, "END_BIAS");
                }
                if cand.mean_bq < 28.0 {
                    push_filter(&mut filters, "LOW_BQ");
                }
                if is_unstranded && cand.alt_count >= 5 && (cand.alt_fwd == 0 || cand.alt_rev == 0)
                {
                    push_filter(&mut filters, "STRAND_BIAS");
                }
            } else if cand.vaf < 0.18 {
                if cand.alt_count < 4 {
                    push_filter(&mut filters, "LOW_ALT");
                }
                if cand.unique_starts < 3 {
                    push_filter(&mut filters, "PCR_STACK");
                }
                if cand.mean_end_dist < 10.0 {
                    push_filter(&mut filters, "END_BIAS");
                }
            }
            // Non-coding / 3'UTR (or .lidx 3'-terminal/single-exon) low-VAF (< 20%) sites carry
            // the majority of unannotated editing & RT FPs.
            if !is_common_gnomad && is_noncoding_or_3utr && cand.vaf < 0.20 {
                if cand.alt_count < 5 {
                    push_filter(&mut filters, "LOW_ALT");
                }
                if cand.unique_starts < 4 {
                    push_filter(&mut filters, "PCR_STACK");
                }
                if cand.mean_end_dist < 12.0 {
                    push_filter(&mut filters, "END_BIAS");
                }
            }
        }

        let indel_len = cand.ref_seq.len().abs_diff(cand.alt_seq.len());
        // Calibrated Beta-Binomial homopolymer stutter error model scaling smoothly with HP run length:
        // recovers clean HP=4..5 het indels while rejecting HP>=6..16 poly-A/T slippage artifacts.
        let fails_homopolymer = if cand.is_indel
            && cand.homopolymer_len >= 4
            && !is_cancer_hotspot
            && !is_common_gnomad
        {
            let (p_stutter, rho_stutter) = homopolymer_stutter_params(
                cand.homopolymer_len,
                indel_len,
                cfg.indel_err_rate,
                cfg.err_rho,
            );
            let hp_qual = betabinom_variant_qual(cand.alt_count, cand.dp, p_stutter, rho_stutter);
            hp_qual < cfg.min_qual
                || cand.vaf < (p_stutter * 2.2).max(0.16)
                || (cand.homopolymer_len >= 6 && indel_len == 1 && cand.vaf < 0.38)
                || (cand.homopolymer_len >= 9
                    && indel_len == 1
                    && (cand.vaf < 0.42 || cand.unique_starts < 4))
        } else {
            false
        };
        if fails_homopolymer {
            push_filter(&mut filters, "HOMOPOLYMER_INDEL");
        }

        // Splice-edge indel artifact filter: alternative 3'/5' splice sites (NAGNAG / A3SS / A5SS)
        // frequently realign as 1-15 bp indels within <= 5 bp of an annotated exon boundary.
        if cand.is_indel
            && !is_cancer_hotspot
            && !is_common_gnomad
            && !cand.is_canonical_splice_flank
        {
            let end_pos = cand
                .pos
                .saturating_add(cand.ref_seq.len().saturating_sub(1) as u32);
            let splice_dist = splice_bounds
                .get(cand.chrom_id as usize)
                .map_or(u32::MAX, |b| min_dist_to_splice_boundary(b, cand.pos, end_pos));
            if (splice_dist <= 5 && cand.vaf < 0.25) || (splice_dist <= 2 && cand.vaf < 0.45) {
                push_filter(&mut filters, "SPLICE_EDGE_INDEL");
            }
        }

        // VAF-tiered low-VAF (< 20%) RNA indel quality escalation (cuts alignment-slippage and
        // low-support artifacts while preserving clean deep somatic indels and hotspots).
        if cand.is_indel
            && !is_cancer_hotspot
            && !is_common_gnomad
            && !qualifies_nmd_rescue
            && !cand.is_canonical_splice_flank
            && cand.vaf < 0.20
        {
            if cand.vaf < 0.10 {
                if cand.alt_count < 8 {
                    push_filter(&mut filters, "LOW_ALT");
                }
                if cand.unique_starts < 6 {
                    push_filter(&mut filters, "PCR_STACK");
                }
                if cand.qual < 40.0 {
                    push_filter(&mut filters, "LOW_QUAL");
                }
            } else {
                if cand.alt_count < 5 {
                    push_filter(&mut filters, "LOW_ALT");
                }
                if cand.unique_starts < 4 {
                    push_filter(&mut filters, "PCR_STACK");
                }
            }
            if cand.mean_end_dist < 12.0 {
                push_filter(&mut filters, "END_BIAS");
            }
            if is_unstranded && (cand.alt_fwd == 0 || cand.alt_rev == 0) {
                push_filter(&mut filters, "STRAND_BIAS");
            }
        }

        // >5 bp indel verification: reject cryptic canonical GT..AG / CT..AC intron deletions and
        // weakly supported / edge-biased >5 bp alignment-slippage artifacts.
        if cand.is_indel && indel_len > 5 && !is_cancer_hotspot && !is_common_gnomad {
            if is_cryptic_splice_deletion(&cand.ref_seq, &cand.alt_seq) && cand.vaf < 0.35 {
                push_filter(&mut filters, "SPLICE_ARTIFACT");
            }
            if cand.mean_end_dist < 12.0 {
                push_filter(&mut filters, "END_BIAS");
            }
            if cand.vaf < 0.20 {
                if cand.alt_count < 6 {
                    push_filter(&mut filters, "LOW_ALT");
                }
                if cand.unique_starts < 4 {
                    push_filter(&mut filters, "PCR_STACK");
                }
                if cand.mean_end_dist < 15.0 {
                    push_filter(&mut filters, "END_BIAS");
                }
                if is_unstranded && (cand.alt_fwd == 0 || cand.alt_rev == 0) {
                    push_filter(&mut filters, "STRAND_BIAS");
                }
            }
        }

        // Exempt high-confidence clonal SNVs (true germline/somatic haplotypes) from blind
        // geometric clustering unless they sit inside a dense repeat/Alu hyper-editing island
        // or high-VAF (>= 65%) non-coding/3'-terminal paralog/Alu cross-mapping artifact.
        // Note: without `--gtf`, multi-exon lncRNAs/pseudogenes cannot be distinguished from CDS,
        // so high-VAF (> 0.65) and ADAR-cluster coding exemptions require confirmed coding ORF.
        let is_confirmed_coding = orf.is_some() && !is_noncoding_or_3utr;
        let is_clonal_clean_snv = !cand.is_indel
            && cand.vaf >= 0.35
            && cand.qual >= 80.0
            && cand.unique_starts >= 4
            && cand.mean_end_dist >= 15.0
            && cand.mean_bq >= 28.0
            && (!is_unstranded || (cand.alt_fwd >= 1 && cand.alt_rev >= 1));
        let exempt_clustered_snv = is_clonal_clean_snv
            && !cand.is_dense_clustered_snv
            && !cand.is_adar_cluster
            && ((0.35..=0.65).contains(&cand.vaf)
                || (is_confirmed_coding && cand.unique_starts >= 6));
        let exempt_adar_cluster = is_clonal_clean_snv
            && is_confirmed_coding
            && cand.vaf >= 0.40
            && cand.qual >= 100.0
            && !cand.is_dense_adar_cluster;

        let fails_adar_cluster = !cand.is_redi
            && cand.is_adar_cluster
            && !is_hotspot
            && !is_common_gnomad
            && !exempt_adar_cluster;
        if cand.is_redi {
            push_filter(&mut filters, "RNA_EDIT");
        } else if fails_adar_cluster {
            push_filter(&mut filters, "RNA_EDIT_CLUSTER");
        }
        if cand.is_clustered_snv
            && !is_hotspot
            && !is_common_gnomad
            && !exempt_clustered_snv
        {
            push_filter(&mut filters, "CLUSTERED_SNV");
        }
        if is_unstranded
            && !is_hotspot
            && !is_common_gnomad
            && unstranded_strand_bias_p(cand.alt_fwd, cand.alt_rev) < 1e-4
            && {
                let n = cand.alt_fwd + cand.alt_rev;
                let k = cand.alt_fwd.min(cand.alt_rev);
                k == 0 || (n >= 20 && (k as f64) / (n as f64) < 0.05)
            }
        {
            push_filter(&mut filters, "STRAND_BIAS");
        }
        if cand.in_pon {
            push_filter(&mut filters, "IN_PON");
        }
        if cand.in_normal {
            push_filter(&mut filters, "GERMLINE_NORMAL");
        }

        let status = if cand.is_redi || fails_adar_cluster {
            VariantStatus::RnaEdit
        } else if cand.in_normal || (is_common_gnomad && !is_hotspot) {
            VariantStatus::LikelyGermline
        } else if !filters.is_empty() {
            VariantStatus::FilteredArtifact
        } else if qualifies_nmd_rescue {
            VariantStatus::LowVafNmdRescue
        } else if is_hotspot {
            VariantStatus::SomaticHotspot
        } else if has_normal_set {
            VariantStatus::SomaticMatched
        } else if orf_ann.consequence.is_ptc() {
            VariantStatus::PutativeSomaticTruncating
        } else {
            VariantStatus::UnclassifiedRare
        };

        let mut call = VariantCall {
            chrom: cname,
            chrom_id: cand.chrom_id,
            pos: cand.pos,
            ref_seq: cand.ref_seq,
            alt_seq: cand.alt_seq,
            is_indel: cand.is_indel,
            dp: cand.dp,
            ref_count: cand.ref_count,
            alt_count: cand.alt_count,
            vaf: cand.vaf,
            qual: cand.qual,
            alt_fwd: cand.alt_fwd,
            alt_rev: cand.alt_rev,
            mean_bq: cand.mean_bq,
            mean_end_dist: cand.mean_end_dist,
            unique_starts: cand.unique_starts,
            homopolymer_len: cand.homopolymer_len,
            overlapping_gene_tie: cand.overlapping_gene_tie,
            gnomad_af: cand.gnomad_af,
            is_redi_edit: cand.is_redi,
            hotspot_label: cand.hotspot_label,
            orf: orf_ann,
            filters,
            status,
        };
        if let Some(sf_gid) = cand.splice_flank_gene_id {
            if matches!(
                call.orf.consequence,
                CodingConsequence::Intergenic
                    | CodingConsequence::NonCoding
                    | CodingConsequence::Intronic
            ) {
                call.orf.consequence = CodingConsequence::SpliceRegion;
                let g = &idx.genes()[sf_gid as usize];
                if call.orf.gene_name == "." {
                    call.orf.gene_name = idx.get_str(g.gene_name).to_owned();
                }
            }
        }
        call
    };

    let mut calls: Vec<VariantCall> = if staged.candidates.len() >= 256 && orf.is_some() {
        staged
            .candidates
            .into_par_iter()
            .map(finalize_one)
            .collect()
    } else {
        staged.candidates.into_iter().map(finalize_one).collect()
    };

    // Deterministic coordinate sort
    calls.sort_by(|a, b| {
        (a.chrom_id, a.pos, &a.ref_seq, &a.alt_seq).cmp(&(b.chrom_id, b.pos, &b.ref_seq, &b.alt_seq))
    });

    // 3. Clustered-indel FP filter: flag non-hotspot PASS indels that have another PASS indel
    // within ±20 bp (classic unannotated-splice / tandem-repeat misalignment signature), unless
    // this indel clearly dominates its neighbors by >= 3x ALT support.
    let indel_indices: Vec<usize> = calls
        .iter()
        .enumerate()
        .filter(|(_, c)| c.is_indel && c.filters.is_empty())
        .map(|(i, _)| i)
        .collect();
    let mut mark_clustered_indel: Vec<usize> = Vec::new();
    for (ii, &ci) in indel_indices.iter().enumerate() {
        let c = &calls[ci];
        let is_common_gnomad = c
            .gnomad_af
            .is_some_and(|af| af >= cfg.germline_gnomad_af);
        if c.hotspot_label.is_some() || is_common_gnomad {
            continue;
        }
        let mut max_nb_alt = 0u32;
        let mut has_nb = false;
        let mut j = ii;
        while j > 0 {
            j -= 1;
            let nb = &calls[indel_indices[j]];
            if nb.chrom_id != c.chrom_id || c.pos.saturating_sub(nb.pos) > 20 {
                break;
            }
            has_nb = true;
            max_nb_alt = max_nb_alt.max(nb.alt_count);
        }
        let mut k = ii + 1;
        while k < indel_indices.len() {
            let nb = &calls[indel_indices[k]];
            if nb.chrom_id != c.chrom_id || nb.pos.saturating_sub(c.pos) > 20 {
                break;
            }
            has_nb = true;
            max_nb_alt = max_nb_alt.max(nb.alt_count);
            k += 1;
        }
        let high_conf_dominant = c.vaf >= 0.28
            && c.qual >= 60.0
            && c.unique_starts >= 3
            && c.mean_end_dist >= 12.0
            && c.alt_count >= max_nb_alt;
        let clonal_hom = c.vaf >= 0.80 && c.qual >= 80.0 && c.unique_starts >= 4;
        if has_nb
            && !high_conf_dominant
            && !clonal_hom
            && c.alt_count < max_nb_alt.saturating_mul(3)
        {
            mark_clustered_indel.push(ci);
        }
    }
    for ci in mark_clustered_indel {
        let c = &mut calls[ci];
        c.filters.push("CLUSTERED_INDEL");
        if matches!(
            c.status,
            VariantStatus::PutativeSomaticTruncating
                | VariantStatus::UnclassifiedRare
                | VariantStatus::SomaticMatched
                | VariantStatus::LowVafNmdRescue
        ) {
            c.status = VariantStatus::FilteredArtifact;
        }
    }

    calls
}

/// Call, filter, and annotate all expressed SNVs and indels from a `ProfileResult`.
#[allow(clippy::too_many_arguments)]
pub fn call_variants<A: AlleleObsStore>(
    idx: &MmapIndex,
    profile: &ProfileResult<A>,
    ann: Option<&MmapAnn>,
    binding: Option<&LannBinding>,
    orf: Option<&OrfAnnotator>,
    normal_set: Option<&VariantSiteSet>,
    pon_set: Option<&VariantSiteSet>,
    cfg: &VariantCallConfig,
) -> Vec<VariantCall> {
    let staged = extract_variant_candidates(idx, profile, ann, binding, normal_set, pon_set, cfg);
    finalize_variant_candidates(idx, staged, orf, cfg)
}

/// Row-level emission filter for `.variants.tsv.gz` and `.variants.vcf.gz` (`--variants-filter`).
///
/// Always applied strictly at serialization time so `.qc.tsv` summary counts (`PASS_SNVs`,
/// `PASS_Indels`, `Emitted_Variants`) remain invariant across filter modes.
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq)]
pub enum VariantsFilter {
    /// Emit all candidate rows (default, 100% backward-compatible).
    #[default]
    All,
    /// Emit only rows passing all filters (`call.is_pass()`).
    Pass,
    /// Exclude germline (`VariantStatus::LikelyGermline`) and RNA editing (`VariantStatus::RnaEdit`)
    /// rows while retaining `PASS` somatic/rare calls and non-editing filtered candidates.
    NonGermline,
    /// Emit only `PASS` non-germline, non-editing variants (`call.is_pass()` and not
    /// `LikelyGermline` or `RnaEdit`), preserving `Somatic_Hotspot`, `Low_VAF_NMD_Rescue`,
    /// `Putative_Somatic_Truncating`, `Somatic_Matched`, and `Unclassified_Rare` calls.
    SomaticPass,
}

impl VariantsFilter {
    /// Returns `true` if `call` should be serialized under this filter mode.
    #[inline]
    pub fn matches(self, call: &VariantCall) -> bool {
        match self {
            Self::All => true,
            Self::Pass => call.is_pass(),
            Self::NonGermline => {
                !matches!(
                    call.status,
                    VariantStatus::LikelyGermline | VariantStatus::RnaEdit
                )
            }
            Self::SomaticPass => {
                call.is_pass()
                    && !matches!(
                        call.status,
                        VariantStatus::LikelyGermline | VariantStatus::RnaEdit
                    )
            }
        }
    }
}

/// Write tabix-indexable BGZF annotated TSV (`<prefix>.variants.tsv.gz`).
pub fn write_variants_tsv_gz(path: &Path, calls: &[VariantCall]) -> Result<()> {
    write_variants_tsv_gz_with_options(path, calls, VariantsFilter::All, Compression::fast())
}

/// Write tabix-indexable BGZF annotated TSV (`<prefix>.variants.tsv.gz`) with configurable
/// row filter and BGZF compression level.
pub fn write_variants_tsv_gz_with_options(
    path: &Path,
    calls: &[VariantCall],
    filter: VariantsFilter,
    compression: Compression,
) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BgzfWriter::new(BufWriter::new(f), compression);
    writeln!(
        w,
        "Chrom\tPos\tRef\tAlt\tType\tDP\tAlt_Count\tVAF\tQUAL\tFilter\tStatus\tGene\tTranscript\tConsequence\tProtein_Change\tNMD_Sensitive\tNMD_Escape\tAlt_Fwd\tAlt_Rev\tMean_BQ\tMean_End_Dist\tUnique_Starts\tHomopolymer_Len\tOverlap_Gene_Tie\tgnomAD_AF\tREDIportal\tHotspot"
    )?;
    for c in calls.iter().filter(|c| filter.matches(c)) {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.chrom,
            c.pos,
            c.ref_seq,
            c.alt_seq,
            if c.is_indel { "INDEL" } else { "SNV" },
            c.dp,
            c.alt_count,
            c.vaf,
            c.qual,
            c.filter_string(),
            c.status.as_str(),
            c.orf.gene_name,
            c.orf.transcript_id,
            c.orf.consequence.as_str(),
            c.orf.hgvsp,
            c.orf.is_nmd_sensitive,
            c.orf.nmd_escape.as_str(),
            c.alt_fwd,
            c.alt_rev,
            c.mean_bq,
            c.mean_end_dist,
            c.unique_starts,
            c.homopolymer_len,
            c.overlapping_gene_tie,
            c.gnomad_af
                .map(|af| format!("{af:.5}"))
                .unwrap_or_else(|| ".".to_owned()),
            if c.is_redi_edit { "YES" } else { "NO" },
            c.hotspot_label.as_deref().unwrap_or("."),
        )?;
    }
    w.finish()?;
    Ok(())
}

/// Write tabix-indexable BGZF VCF v4.2 (`<prefix>.variants.vcf.gz`).
pub fn write_variants_vcf_gz(
    path: &Path,
    sample_name: &str,
    idx: &MmapIndex,
    calls: &[VariantCall],
) -> Result<()> {
    write_variants_vcf_gz_with_options(
        path,
        sample_name,
        idx,
        calls,
        VariantsFilter::All,
        Compression::fast(),
    )
}

/// Write tabix-indexable BGZF VCF v4.2 (`<prefix>.variants.vcf.gz`) with configurable
/// row filter and BGZF compression level.
pub fn write_variants_vcf_gz_with_options(
    path: &Path,
    sample_name: &str,
    idx: &MmapIndex,
    calls: &[VariantCall],
    filter: VariantsFilter,
    compression: Compression,
) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BgzfWriter::new(BufWriter::new(f), compression);
    writeln!(w, "##fileformat=VCFv4.2")?;
    writeln!(w, "##source=Loris")?;
    for c in idx.chroms() {
        writeln!(
            w,
            "##contig=<ID={},length={}>",
            idx.get_str(c.name),
            c.length
        )?;
    }
    writeln!(w, "##FILTER=<ID=LOW_DP,Description=\"Total depth below threshold\">")?;
    writeln!(w, "##FILTER=<ID=LOW_ALT,Description=\"ALT read count below threshold\">")?;
    writeln!(w, "##FILTER=<ID=LOW_VAF,Description=\"VAF below threshold\">")?;
    writeln!(w, "##FILTER=<ID=LOW_QUAL,Description=\"Beta-Binomial Phred QUAL below threshold\">")?;
    writeln!(w, "##FILTER=<ID=LOW_BQ,Description=\"Mean base quality below threshold\">")?;
    writeln!(w, "##FILTER=<ID=END_BIAS,Description=\"Mean distance from read end < 8 bp\">")?;
    writeln!(w, "##FILTER=<ID=PCR_STACK,Description=\"Distinct fragment starts < 2\">")?;
    writeln!(w, "##FILTER=<ID=HOMOPOLYMER_INDEL,Description=\"Indel failing homopolymer-length-calibrated Beta-Binomial stutter model\">")?;
    writeln!(w, "##FILTER=<ID=SPLICE_EDGE_INDEL,Description=\"Indel immediately adjacent to an annotated splice boundary (alternative 3'/5' splice-site alignment artifact)\">")?;
    writeln!(w, "##FILTER=<ID=SPLICE_ARTIFACT,Description=\"Low-VAF >= 10 bp deletion with canonical GT..AG/CT..AC cryptic splice motif\">")?;
    writeln!(w, "##FILTER=<ID=RNA_EDIT,Description=\"Known REDIportal RNA editing site\">")?;
    writeln!(w, "##FILTER=<ID=RNA_EDIT_CLUSTER,Description=\"Clustered A>G or T>C ADAR1 dsRNA editing site\">")?;
    writeln!(w, "##FILTER=<ID=CLUSTERED_SNV,Description=\">= 3 clustered SNVs within 35 bp (repeat/paralog artifact)\">")?;
    writeln!(w, "##FILTER=<ID=CLUSTERED_INDEL,Description=\">= 2 clustered indels within 20 bp (splice-edge/repeat artifact)\">")?;
    writeln!(w, "##FILTER=<ID=STRAND_BIAS,Description=\"Significant strand bias on unstranded PE library\">")?;
    writeln!(w, "##FILTER=<ID=IN_PON,Description=\"Present in Panel of Normals\">")?;
    writeln!(w, "##FILTER=<ID=GERMLINE_NORMAL,Description=\"Present in matched normal\">")?;
    writeln!(w, "##INFO=<ID=STATUS,Number=1,Type=String,Description=\"Loris biological classification tier\">")?;
    writeln!(w, "##INFO=<ID=GENE,Number=1,Type=String,Description=\"Canonical gene name\">")?;
    writeln!(w, "##INFO=<ID=CSQ,Number=1,Type=String,Description=\"Coding consequence\">")?;
    writeln!(w, "##INFO=<ID=PROT,Number=1,Type=String,Description=\"Protein HGVS change\">")?;
    writeln!(w, "##INFO=<ID=NMD_ESCAPE,Number=1,Type=String,Description=\"Lindeboom NMD escape feature\">")?;
    writeln!(w, "##INFO=<ID=NMD_RESCUE,Number=0,Type=Flag,Description=\"Rescued low-VAF NMD-sensitive PTC in curated TSG\">")?;
    writeln!(w, "##INFO=<ID=GNOMAD_AF,Number=1,Type=Float,Description=\"gnomAD popmax AF\">")?;
    writeln!(w, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")?;
    writeln!(w, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">")?;
    writeln!(w, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths (ref,alt)\">")?;
    writeln!(w, "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Variant allele fraction\">")?;
    writeln!(
        w,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}"
    )?;

    for c in calls.iter().filter(|c| filter.matches(c)) {
        let nmd_esc_vcf = c.orf.nmd_escape.as_str().replace(';', ",");
        let mut info = format!(
            "STATUS={};GENE={};CSQ={};PROT={};NMD_ESCAPE={}",
            c.status.as_str(),
            c.orf.gene_name,
            c.orf.consequence.as_str(),
            c.orf.hgvsp,
            nmd_esc_vcf,
        );
        if c.status == VariantStatus::LowVafNmdRescue {
            info.push_str(";NMD_RESCUE");
        }
        if let Some(af) = c.gnomad_af {
            info.push_str(&format!(";GNOMAD_AF={af:.5}"));
        }
        let gt = if c.vaf >= 0.85 { "1/1" } else { "0/1" };
        let ref_dp = c.ref_count;
        writeln!(
            w,
            "{}\t{}\t.\t{}\t{}\t{:.1}\t{}\t{}\tGT:DP:AD:AF\t{}:{}:{},{}:{:.4}",
            c.chrom,
            c.pos,
            c.ref_seq,
            c.alt_seq,
            c.qual,
            c.filter_string(),
            info,
            gt,
            c.dp,
            ref_dp,
            c.alt_count,
            c.vaf,
        )?;
    }
    w.finish()?;
    Ok(())
}

#[cfg(test)]
mod variants_filter_tests {
    use super::*;
    use crate::orf::{CodingConsequence, NmdEscape, VariantOrfAnnotation};

    fn dummy_call(
        is_indel: bool,
        filters: Vec<&'static str>,
        status: VariantStatus,
        hotspot_label: Option<&str>,
    ) -> VariantCall {
        VariantCall {
            chrom: "chr1".to_owned(),
            chrom_id: 0,
            pos: 100,
            ref_seq: "A".to_owned(),
            alt_seq: if is_indel { "AT".to_owned() } else { "G".to_owned() },
            is_indel,
            dp: 50,
            ref_count: 25,
            alt_count: 25,
            vaf: 0.5,
            qual: 120.0,
            alt_fwd: 12,
            alt_rev: 13,
            mean_bq: 35.0,
            mean_end_dist: 40.0,
            unique_starts: 20,
            homopolymer_len: 1,
            overlapping_gene_tie: false,
            gnomad_af: None,
            is_redi_edit: status == VariantStatus::RnaEdit,
            hotspot_label: hotspot_label.map(str::to_owned),
            orf: VariantOrfAnnotation {
                gene_name: "TP53".to_owned(),
                transcript_id: "T1".to_owned(),
                consequence: CodingConsequence::Missense,
                hgvsc: "c.524G>A".to_owned(),
                hgvsp: "p.R175H".to_owned(),
                is_nmd_sensitive: false,
                nmd_escape: NmdEscape::None,
            },
            filters,
            status,
        }
    }

    #[test]
    fn variants_filter_tiers_preserve_hotspots_nmd_rescue_and_crispr_indels() {
        let hotspot = dummy_call(false, vec![], VariantStatus::SomaticHotspot, Some("Known_Hotspot"));
        let nmd_rescue = dummy_call(false, vec![], VariantStatus::LowVafNmdRescue, None);
        let crispr_indel = dummy_call(true, vec![], VariantStatus::PutativeSomaticTruncating, None);
        let somatic_matched = dummy_call(false, vec![], VariantStatus::SomaticMatched, None);
        let rare_pass = dummy_call(false, vec![], VariantStatus::UnclassifiedRare, None);
        let gnomad_pass = dummy_call(false, vec![], VariantStatus::LikelyGermline, None);
        let normal_germ = dummy_call(false, vec!["GERMLINE_NORMAL"], VariantStatus::LikelyGermline, None);
        let rna_edit = dummy_call(false, vec!["RNA_EDIT"], VariantStatus::RnaEdit, None);
        let adar_edit = dummy_call(false, vec!["RNA_EDIT_CLUSTER"], VariantStatus::RnaEdit, None);
        let artifact = dummy_call(false, vec!["LOW_ALT"], VariantStatus::FilteredArtifact, None);

        // `all`: retains every row
        for c in [&hotspot, &nmd_rescue, &crispr_indel, &somatic_matched, &rare_pass, &gnomad_pass, &normal_germ, &rna_edit, &adar_edit, &artifact] {
            assert!(VariantsFilter::All.matches(c));
        }

        // `pass`: retains PASS rows (including gnomAD PASS germline), drops all filtered rows
        for c in [&hotspot, &nmd_rescue, &crispr_indel, &somatic_matched, &rare_pass, &gnomad_pass] {
            assert!(VariantsFilter::Pass.matches(c));
        }
        for c in [&normal_germ, &rna_edit, &adar_edit, &artifact] {
            assert!(!VariantsFilter::Pass.matches(c));
        }

        // `non-germline`: drops LikelyGermline and RnaEdit, keeps PASS somatic/rare + non-editing artifacts
        for c in [&hotspot, &nmd_rescue, &crispr_indel, &somatic_matched, &rare_pass, &artifact] {
            assert!(VariantsFilter::NonGermline.matches(c));
        }
        for c in [&gnomad_pass, &normal_germ, &rna_edit, &adar_edit] {
            assert!(!VariantsFilter::NonGermline.matches(c));
        }

        // `somatic-pass`: retains PASS non-germline/non-editing (hotspot, NMD rescue, CRISPR indels, matched, rare)
        for c in [&hotspot, &nmd_rescue, &crispr_indel, &somatic_matched, &rare_pass] {
            assert!(VariantsFilter::SomaticPass.matches(c));
        }
        for c in [&gnomad_pass, &normal_germ, &rna_edit, &adar_edit, &artifact] {
            assert!(!VariantsFilter::SomaticPass.matches(c));
        }
    }
}
