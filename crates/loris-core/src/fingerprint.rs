//! RNA-aware cell-line SNP fingerprinting, 2-line mixture / cross-contamination detection,
//! native pure-Rust reference-free contamination MLE (analogous to the sequence-only likelihood
//! model of VerifyBamID, with no BAM or external dependency), cohort pairwise kinship/sample-swap
//! matrix, and genetic sex QC backed by [`genomics_qc::fingerprint`] and [`genomics_qc::sex`].

use crate::ase::find_clustered_and_editing_keys;
use crate::error::{LorisError, Result};
use crate::lann::format::{canonical_chrom, CellLineGenotype, MmapAnn};
use crate::pileup::{
    unpack_genomic_key, AlleleObsStore, CompactCoverageMask, ProfileResult, TrackedSiteCounts,
};
use flate2::Compression;
use genomics_core::io::bgzf::BgzfWriter;
pub use genomics_core::stats::log_beta_binomial_pmf as ln_betabinom_pmf;
pub use genomics_qc::cohort::{
    discover_cohort_samples, parse_qc_tsv, run_cohort_qc, CohortKinshipRow, CohortQcConfig,
    CohortQcStats, CohortSampleInput, CANONICAL_QC_COLUMNS,
};
pub use genomics_qc::fastq_qc::{
    scan_fastq_qc, write_fastq_qc_outputs, FastqQcConfig, FastqQcExternalPanels, FastqQcInput,
    FastqQcOutputPaths, FastqQcReport, QcAssayMode,
};
pub use genomics_qc::fingerprint::{
    authenticate_sample, builtin_depmap_panel, classify_cohort_relationship,
    compute_cohort_pairwise_kinship, write_fingerprint_tsv, write_kinship_tsv, AssayProfile,
    CellLineInfo, CellLineMatch, FingerprintConfig, FingerprintPanel, FingerprintStatus,
    MixtureCall, OwnedFpPanel, PairwiseKinshipRow, RefFreeContamReport, SampleFingerprintReport,
    SampleGenotypeVector, SiteCounts,
};
pub use genomics_qc::sex::{
    classify_dna_sex, classify_rna_sex, grch38_centromere, is_grch38_chrx_non_par_pos1,
    DnaSexInput, DnaSexQcReport, GRCH38_CHRX_NON_PAR, GRCH38_CHRY_RNA_MARKERS,
};
use langur_core::index::MmapIndex;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

impl FingerprintPanel for MmapAnn {
    #[inline]
    fn num_snps(&self) -> usize {
        self.fp_snps().len()
    }

    #[inline]
    fn snp_maf(&self, snp_idx: usize) -> f32 {
        self.fp_snps()[snp_idx].maf
    }

    #[inline]
    fn snp_is_chrx(&self, snp_idx: usize) -> bool {
        self.fp_snps()[snp_idx].is_chrx()
    }

    #[inline]
    fn snp_chrom_pos(&self, snp_idx: usize) -> (&str, u32) {
        let fp = &self.fp_snps()[snp_idx];
        let cname = self
            .chrom_canonical_names()
            .get(fp.chrom_id as usize)
            .map(String::as_str)
            .unwrap_or(".");
        (cname, fp.pos)
    }

    #[inline]
    fn snp_ref_alt_bases(&self, snp_idx: usize) -> Option<(u8, u8)> {
        let fp = &self.fp_snps()[snp_idx];
        Some((fp.ref_base(), fp.alt_base()))
    }

    #[inline]
    fn num_cell_lines(&self) -> usize {
        self.cell_lines().len()
    }

    #[inline]
    fn cell_line_info(&self, cl_idx: usize) -> CellLineInfo<'_> {
        let cl = &self.cell_lines()[cl_idx];
        CellLineInfo {
            model_id: self.get_str(cl.model_id),
            name: self.get_str(cl.name),
            patient_id: self.get_str(cl.patient_id),
            lineage: self.get_str(cl.lineage),
            synonyms: self.get_str(cl.synonyms),
        }
    }

    #[inline]
    fn cell_line_genotype(&self, cl_idx: usize, snp_idx: usize) -> CellLineGenotype {
        MmapAnn::cell_line_genotype(self, cl_idx, snp_idx)
    }
}

/// Default RNA-seq [`FingerprintConfig`] preset (`AssayProfile::RnaSeq`).
#[inline]
pub fn rna_seq_fingerprint_config() -> FingerprintConfig {
    FingerprintConfig::for_profile(AssayProfile::RnaSeq)
}

#[inline]
fn to_site_counts(counts: &[TrackedSiteCounts]) -> Vec<SiteCounts> {
    counts
        .iter()
        .map(|c| SiteCounts {
            ref_fwd: c.ref_fwd,
            ref_rev: c.ref_rev,
            alt_fwd: c.alt_fwd,
            alt_rev: c.alt_rev,
        })
        .collect()
}

/// RNA-seq genetic sex inference report (derived from [`genomics_qc::sex::classify_dna_sex`]
/// via its `xist_tpm` / `chry_tpm_sum` hooks).
#[derive(Clone, Debug)]
pub struct SexQcReport {
    pub inferred_sex: &'static str,
    pub chry_tpm_sum: f64,
    pub xist_tpm: f64,
    pub chrx_het_snps: usize,
    pub chrx_covered_snps: usize,
    pub chrx_het_rate: f64,
}

impl From<&DnaSexQcReport> for SexQcReport {
    #[inline]
    fn from(r: &DnaSexQcReport) -> Self {
        Self {
            inferred_sex: r.inferred_sex,
            chry_tpm_sum: r.chry_tpm_sum.unwrap_or(0.0),
            xist_tpm: r.xist_tpm.unwrap_or(0.0),
            chrx_het_snps: r.chrx_het_snps,
            chrx_covered_snps: r.chrx_covered_snps,
            chrx_het_rate: r.chrx_het_rate,
        }
    }
}

fn build_rna_sex_input<A: AlleleObsStore>(
    idx: &MmapIndex,
    profile: &ProfileResult<A>,
    panel: Option<&dyn FingerprintPanel>,
) -> DnaSexInput {
    let mut chry_tpm_sum = 0.0f64;
    let mut xist_tpm = 0.0f64;

    for (gid, g) in idx.genes().iter().enumerate() {
        let gname = idx.get_str(g.gene_name);
        if gname.eq_ignore_ascii_case("XIST") {
            xist_tpm += profile.vbem.gene_tpm[gid];
        } else if GRCH38_CHRY_RNA_MARKERS
            .iter()
            .any(|m| gname.eq_ignore_ascii_case(m))
        {
            chry_tpm_sum += profile.vbem.gene_tpm[gid];
        }
    }

    let (mut chrx_het, mut chrx_cov) = (0usize, 0usize);
    if let Some(p) = panel {
        let n = profile.fp_counts.len().min(p.num_snps());
        for (fi, c) in profile.fp_counts[..n].iter().enumerate() {
            let (_, pos) = p.snp_chrom_pos(fi);
            if !p.snp_is_chrx(fi) || c.depth() < 15 || !is_grch38_chrx_non_par_pos1(pos) {
                continue;
            }
            chrx_cov += 1;
            let vaf = (c.alt_total() as f64) / (c.depth() as f64);
            if (0.20..=0.80).contains(&vaf) {
                chrx_het += 1;
            }
        }
    }

    // Fall back to panel-free non-PAR chrX het/(het+hom_alt) whenever `--db` is omitted OR the
    // fingerprint panel covers fewer than 20 non-PAR chrX SNPs (e.g., autosome-only `.lann` panels).
    if chrx_cov < 20 {
        chrx_het = 0;
        chrx_cov = 0;
        let chrx_ids: Vec<u32> = idx
            .chroms()
            .iter()
            .enumerate()
            .filter(|(_, c)| canonical_chrom(idx.get_str(c.name)) == "X")
            .map(|(i, _)| i as u32)
            .collect();
        if !chrx_ids.is_empty() {
            let (clustered_35bp, adar_150bp) = find_clustered_and_editing_keys(idx, profile);
            profile.allele_obs.for_each_summary(4, |key, obs| {
                if clustered_35bp.contains(&key) || adar_150bp.contains(&key) {
                    return;
                }
                let (cid, pos) = unpack_genomic_key(key);
                if !chrx_ids.contains(&cid) || !is_grch38_chrx_non_par_pos1(pos) {
                    return;
                }
                let max_alt = obs.best_cnt;
                if obs.best_uniq_starts < 2 {
                    return;
                }
                let mean_bq = (obs.best_bq_sum as f64) / (max_alt as f64);
                let mean_ed = (obs.best_end_dist_sum as f64) / (max_alt as f64);
                if mean_bq < 25.0 || mean_ed < 8.0 {
                    return;
                }
                let dp = profile.depths.genomic_depth(idx, cid, pos);
                if dp < 20 {
                    return;
                }
                let vaf = (max_alt as f64) / (dp as f64);
                if vaf >= 0.20 {
                    chrx_cov += 1;
                    if vaf <= 0.80 {
                        chrx_het += 1;
                    }
                }
            });
        }
    }

    DnaSexInput {
        auto_frags: 0,
        chrx_non_par_frags: 0,
        chry_msy_xdeg_frags: 0,
        auto_eff_mb: 0.0,
        chrx_eff_mb: 0.0,
        chry_eff_mb: 0.0,
        chrx_het_snps: chrx_het,
        chrx_covered_snps: chrx_cov,
        xist_tpm: Some(xist_tpm),
        chry_tpm_sum: Some(chry_tpm_sum),
    }
}

/// Infer genetic sex from `chrY` male-specific gene TPMs, `XIST` TPM, and non-PAR `chrX` het-SNP
/// rate via [`genomics_qc::sex::classify_dna_sex`].
pub fn infer_genetic_sex<A: AlleleObsStore>(
    idx: &MmapIndex,
    profile: &ProfileResult<A>,
    ann: Option<&MmapAnn>,
) -> SexQcReport {
    let panel: Option<&dyn FingerprintPanel> = ann.map(|a| a as &dyn FingerprintPanel);
    let input = build_rna_sex_input(idx, profile, panel);
    let rep = classify_dna_sex(&input);
    SexQcReport::from(&rep)
}

/// Authenticate a sample against any [`FingerprintPanel`] (`.gann`/`.lann`/`.sann` or the
/// built-in GRCh38 DepMap/CCLE [`OwnedFpPanel`]) via
/// [`genomics_qc::fingerprint::authenticate_sample`].
pub fn fingerprint_sample_with_panel<A: AlleleObsStore, P: FingerprintPanel>(
    idx: &MmapIndex,
    panel: &P,
    profile: &ProfileResult<A>,
    cfg: &FingerprintConfig,
) -> SampleFingerprintReport {
    let sex_input = build_rna_sex_input(idx, profile, Some(panel));
    let site_counts = to_site_counts(&profile.fp_counts);
    authenticate_sample(
        panel,
        &site_counts,
        cfg,
        Some(classify_dna_sex(&sex_input)),
    )
}

/// Authenticate a sample against a `.gann`/`.lann`/`.sann` cell-line database via
/// [`genomics_qc::fingerprint::authenticate_sample`] (`AssayProfile::RnaSeq`, Beta-Binomial LOD +
/// 2-line BIC mixture deconvolution + truncation-conditioned reference-free `Contam_Alpha` MLE + RNA sex QC).
pub fn fingerprint_sample<A: AlleleObsStore>(
    idx: &MmapIndex,
    ann: &MmapAnn,
    profile: &ProfileResult<A>,
    cfg: &FingerprintConfig,
) -> SampleFingerprintReport {
    fingerprint_sample_with_panel(idx, ann, profile, cfg)
}

/// Authenticate a sample against the lazy-loaded built-in GRCh38 DepMap/CCLE panel
/// (`8,000` SNPs × `1,069` cell lines: 1,042 DepMap + 15 workhorse + 10 Ewing sarcoma + 2 iPSC lines).
pub fn fingerprint_sample_builtin<A: AlleleObsStore>(
    idx: &MmapIndex,
    profile: &ProfileResult<A>,
    cfg: &FingerprintConfig,
) -> SampleFingerprintReport {
    fingerprint_sample_with_panel(idx, builtin_depmap_panel(), profile, cfg)
}

/// Shared monotonic paired-sample donor-identity classifier for `loris compare`.
pub fn classify_compare_identity(
    shared_sites: usize,
    hom_both_count: usize,
    concordance: f64,
    opp_hom_count: usize,
    opp_hom_rate: f64,
) -> &'static str {
    if shared_sites < 20 || hom_both_count == 0 {
        return "Insufficient_Shared_Sites";
    }
    let swap_supported = opp_hom_rate >= 0.05 && (hom_both_count >= 25 || opp_hom_count >= 2);
    if swap_supported || concordance < 0.50 {
        "SAMPLE_SWAP_MISMATCH"
    } else if opp_hom_rate <= 0.015 && concordance >= 0.95 {
        "Same_Donor_Confirmed"
    } else if opp_hom_rate <= 0.025 && concordance >= 0.85 {
        "Same_Donor_Subline"
    } else if opp_hom_rate <= 0.025 && concordance >= 0.50 {
        "Same_Donor_High_LOH"
    } else {
        "Related_or_Contaminated"
    }
}

/// Loris-specific panel-free genotype extraction and `HomRef` backfill extensions on
/// [`genomics_qc::fingerprint::SampleGenotypeVector`].
pub trait SampleGenotypeVectorExt {
    fn from_profile_panel_free<A: AlleleObsStore>(
        sample_name: impl Into<String>,
        idx: &MmapIndex,
        profile: &ProfileResult<A>,
        min_dp: u32,
    ) -> Self;

    fn backfill_homref_at_sites<A: AlleleObsStore>(
        &mut self,
        idx: &MmapIndex,
        profile: &ProfileResult<A>,
        union_keys: &[u64],
        min_dp: u32,
    );

    fn backfill_homref_from_mask(
        &mut self,
        idx: &MmapIndex,
        mask: &CompactCoverageMask,
        union_keys: &[u64],
    );
}

impl SampleGenotypeVectorExt for SampleGenotypeVector {
    fn from_profile_panel_free<A: AlleleObsStore>(
        sample_name: impl Into<String>,
        idx: &MmapIndex,
        profile: &ProfileResult<A>,
        min_dp: u32,
    ) -> Self {
        let mut calls = FxHashMap::default();
        profile.allele_obs.for_each_summary(3, |key, obs| {
            let (cid, pos) = unpack_genomic_key(key);
            let best_alt = obs.best_cnt;
            if obs.best_uniq_starts < 2 {
                return;
            }
            let dp = profile.depths.genomic_depth(idx, cid, pos);
            if dp < min_dp {
                return;
            }
            let vaf = (best_alt as f32) / (dp as f32);
            let gt = if vaf >= 0.85 {
                CellLineGenotype::HomAlt
            } else if vaf >= 0.20 {
                CellLineGenotype::Het
            } else {
                return;
            };
            calls.insert(key, (gt, vaf, dp));
        });
        Self {
            sample_name: sample_name.into(),
            assay_hint: "RNA-seq".to_owned(),
            calls,
        }
    }

    fn backfill_homref_at_sites<A: AlleleObsStore>(
        &mut self,
        idx: &MmapIndex,
        profile: &ProfileResult<A>,
        union_keys: &[u64],
        min_dp: u32,
    ) {
        for &key in union_keys {
            if self.calls.contains_key(&key) {
                continue;
            }
            let (cid, pos) = unpack_genomic_key(key);
            let dp = profile.depths.genomic_depth(idx, cid, pos);
            if dp >= min_dp {
                let alt_max = profile
                    .allele_obs
                    .get_ref_and_counts(key)
                    .map(|(_, c)| c.iter().copied().max().unwrap_or(0))
                    .unwrap_or(0);
                let vaf = (alt_max as f32) / (dp as f32);
                if vaf <= 0.10 {
                    self.calls.insert(key, (CellLineGenotype::HomRef, vaf, dp));
                }
            }
        }
    }

    fn backfill_homref_from_mask(
        &mut self,
        idx: &MmapIndex,
        mask: &CompactCoverageMask,
        union_keys: &[u64],
    ) {
        for &key in union_keys {
            if self.calls.contains_key(&key) {
                continue;
            }
            let (cid, pos) = unpack_genomic_key(key);
            if mask.is_covered(idx, cid, pos) {
                self.calls.insert(key, (CellLineGenotype::HomRef, 0.0, 20));
            }
        }
    }
}

/// Emit a compact SAMv1 BGZF per-sample genotype table (`<prefix>.fp_sites.tsv.gz`) for
/// post-hoc scatter/gather cross-assay cohort kinship merging (`loris cohort-qc`).
///
/// Delegates to [`genomics_qc::fingerprint::write_fp_sites_tsv_gz`] when a [`FingerprintPanel`]
/// with SNPs is supplied (external `.gann`/`.lann`/`.sann` OR built-in DepMap panel), and falls
/// back to BGZF-compressed panel-free expressed SNPs otherwise.
pub fn write_fp_sites_tsv_gz_with_panel<A: AlleleObsStore, P: FingerprintPanel>(
    path: &Path,
    idx: &MmapIndex,
    panel: Option<&P>,
    profile: &ProfileResult<A>,
    min_dp: u32,
) -> Result<usize> {
    write_fp_sites_tsv_gz_with_panel_compression(
        path,
        idx,
        panel,
        profile,
        min_dp,
        Compression::fast(),
    )
}

/// Emit `<prefix>.fp_sites.tsv.gz` with configurable BGZF compression on the panel-free fallback path
/// (panel-backed emission delegates directly to `genomics_qc::fingerprint::write_fp_sites_tsv_gz`).
pub fn write_fp_sites_tsv_gz_with_panel_compression<A: AlleleObsStore, P: FingerprintPanel>(
    path: &Path,
    idx: &MmapIndex,
    panel: Option<&P>,
    profile: &ProfileResult<A>,
    min_dp: u32,
    compression: Compression,
) -> Result<usize> {
    if let Some(p) = panel.filter(|p| p.num_snps() > 0) {
        let site_counts = to_site_counts(&profile.fp_counts);
        return Ok(genomics_qc::fingerprint::write_fp_sites_tsv_gz(
            path,
            p,
            &site_counts,
            min_dp,
        )?);
    }

    let f = File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BgzfWriter::new(BufWriter::new(f), compression);
    writeln!(w, "Chrom\tPos\tGT\tVAF\tDP")?;
    let mut written = 0usize;

    let gv = SampleGenotypeVector::from_profile_panel_free("", idx, profile, min_dp.max(20));
    let chroms = idx.chroms();
    let mut items: Vec<(u32, u32, CellLineGenotype, f32, u32)> = gv
        .calls
        .into_iter()
        .map(|(k, (gt, vaf, dp))| {
            let (cid, pos) = unpack_genomic_key(k);
            (cid, pos, gt, vaf, dp)
        })
        .collect();
    items.sort_unstable_by_key(|&(cid, pos, _, _, _)| (cid, pos));
    for (cid, pos, gt, vaf, dp) in items {
        let gt_code: u8 = match gt {
            CellLineGenotype::HomRef => 0,
            CellLineGenotype::Het => 1,
            CellLineGenotype::HomAlt => 2,
            CellLineGenotype::Missing => continue,
        };
        let cname = canonical_chrom(idx.get_str(chroms[cid as usize].name));
        writeln!(w, "{cname}\t{pos}\t{gt_code}\t{vaf:.4}\t{dp}")?;
        written += 1;
    }

    w.finish()?;
    Ok(written)
}

/// Emit `<prefix>.fp_sites.tsv.gz` using an optional [`MmapAnn`] companion DB (or panel-free fallback).
pub fn write_fp_sites_tsv_gz<A: AlleleObsStore>(
    path: &Path,
    idx: &MmapIndex,
    ann: Option<&MmapAnn>,
    profile: &ProfileResult<A>,
    min_dp: u32,
) -> Result<usize> {
    write_fp_sites_tsv_gz_with_panel(path, idx, ann, profile, min_dp)
}
