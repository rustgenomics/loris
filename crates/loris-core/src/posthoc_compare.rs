//! Post-hoc multi-replicate Case-vs-Control genomic comparison (`loris compare --case-prefixes ... --control-prefixes ...`).
//!
//! Operates directly on existing `loris profile` outputs (compatible with `--no-vcf`,
//! `--emit-langur-quant`, `--variants-filter`, and `--no-qc`) with zero FASTQ re-alignment:
//! 1. **All-pairs same-donor kinship & swap check** across all `N + M` replicates from `.fp_sites.tsv.gz`.
//! 2. **Replicate-concordant variant diff** (`Case_Reps_Pass/N` vs `Control_Reps_Any/M`, mean VAF,
//!    pooled Fisher + BH FDR, and Control/Case gene TPM check distinguishing `Putative_Acquired`
//!    from `Control_Gene_Unexpressed` and `SingleRep_Case` RNA-seq noise).
//! 3. **Replicate-concordant fusion diff** across `.fusions.tsv`.
//! 4. **Control-anchored arm CNV & `Delta_BAF` LOH** combining replicate-averaged `.cnv.arms.tsv`
//!    with Control-het-anchored `.ase.snps.tsv.gz`.
//! 5. **Replicate-aware `Delta_ASE`** combining pooled 2×2 Fisher with a two-sided Welch t-test
//!    across biological replicates (`N >= 2, M >= 2`) before BH FDR adjustment.

use crate::cis_splice::fisher_exact_2x2;
use crate::cnv::grch38_centromere;
use crate::error::{LorisError, Result};
use crate::io::BgzfWriter;
use crate::lann::format::canonical_chrom;
use flate2::read::MultiGzDecoder;
use flate2::Compression;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

/// Configuration for post-hoc multi-replicate Case-vs-Control comparison.
#[derive(Clone, Debug)]
pub struct PosthocCompareConfig {
    /// Minimum PASS Case replicates required for `Putative_Acquired` / `Clonal_Expansion` /
    /// `Acquired_Fusion` (`None` = strict majority `(N / 2 + 1).min(N)`).
    pub min_case_reps: Option<usize>,
    /// Minimum PASS Control replicates required for `Lost_or_Depleted` / `Lost_Fusion`
    /// (`None` = strict majority `(M / 2 + 1).min(M)`).
    pub min_ctrl_reps: Option<usize>,
    /// Minimum mean Control gene TPM required to call `Putative_Acquired` rather than
    /// `Control_Gene_Unexpressed` (default `1.0`).
    pub min_ctrl_gene_tpm: f64,
    /// Minimum `|Case_Mean_VAF - Control_Mean_VAF|` for `Clonal_Expansion` / `Lost_or_Depleted` (default `0.15`).
    pub min_delta_vaf: f64,
    /// Maximum pooled Fisher p-value for `Clonal_Expansion` / `Lost_or_Depleted` (default `0.05`).
    pub max_fisher_p: f64,
    /// Minimum pooled group depth in BOTH Case and Control for `Delta_BAF` LOH & `Delta_ASE` (default `15`).
    pub min_paired_snp_dp: u32,
    /// Minimum per-replicate depth for replicate-level Welch t-test in `Delta_ASE` (default `10`).
    pub min_rep_ase_dp: u32,
    /// Minimum site depth for pairwise kinship from `.fp_sites.tsv.gz` (default `10`).
    pub kinship_min_dp: u32,
    /// Maximum BH FDR for significant `Delta_ASE` (default `0.05`).
    pub max_ase_fdr: f64,
    /// Minimum `|Case_AltFrac - Control_AltFrac|` for significant `Delta_ASE` (default `0.15`).
    pub min_ase_delta: f64,
}

impl Default for PosthocCompareConfig {
    fn default() -> Self {
        Self {
            min_case_reps: None,
            min_ctrl_reps: None,
            min_ctrl_gene_tpm: 1.0,
            min_delta_vaf: 0.15,
            max_fisher_p: 0.05,
            min_paired_snp_dp: 15,
            min_rep_ase_dp: 10,
            kinship_min_dp: 10,
            max_ase_fdr: 0.05,
            min_ase_delta: 0.15,
        }
    }
}

/// Classification of one variant in post-hoc multi-replicate Case-vs-Control comparison.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum PosthocVariantClass {
    /// PASS in `>= min_case_reps` Case replicates, absent in all Control replicates, and Control
    /// gene expression meets `min_ctrl_gene_tpm` (or gene TPM table was unavailable).
    PutativeAcquired,
    /// PASS in `>= min_case_reps` Case replicates, present in Control at significantly lower VAF.
    ClonalExpansion,
    /// PASS in `>= min_ctrl_reps` Control replicates and lost/depleted in expressed Case.
    LostOrDepleted,
    /// PASS in `>= min_case_reps` Case replicates, absent in Control, but Control mean gene TPM
    /// is below `min_ctrl_gene_tpm` (cannot rule out baseline presence in an unexpressed gene).
    ControlGeneUnexpressed,
    /// PASS in `>= min_ctrl_reps` Control replicates, absent in Case, but Case mean gene TPM is
    /// below `min_ctrl_gene_tpm`.
    CaseGeneUnexpressed,
    /// PASS in `1..(min_case_reps)` Case replicates and absent in Control (subclonal or single-rep noise).
    SingleRepCase,
    /// Present in Case and/or Control without meeting acquired/expansion/loss thresholds.
    Shared,
    /// Never PASS in any Case or Control replicate.
    Filtered,
}

impl PosthocVariantClass {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::PutativeAcquired => "Putative_Acquired",
            Self::ClonalExpansion => "Clonal_Expansion",
            Self::LostOrDepleted => "Lost_or_Depleted",
            Self::ControlGeneUnexpressed => "Control_Gene_Unexpressed",
            Self::CaseGeneUnexpressed => "Case_Gene_Unexpressed",
            Self::SingleRepCase => "SingleRep_Case",
            Self::Shared => "Shared",
            Self::Filtered => "Filtered",
        }
    }

    pub const fn sort_rank(self) -> u8 {
        match self {
            Self::PutativeAcquired => 0,
            Self::ClonalExpansion => 1,
            Self::LostOrDepleted => 2,
            Self::ControlGeneUnexpressed => 3,
            Self::CaseGeneUnexpressed => 4,
            Self::SingleRepCase => 5,
            Self::Shared => 6,
            Self::Filtered => 7,
        }
    }
}

/// Per-sample QC metadata parsed from `<prefix>.qc.tsv`.
#[derive(Clone, Debug)]
pub struct ReplicateQcMeta {
    pub sample_name: String,
    pub group: &'static str,
    pub prefix: PathBuf,
    pub inferred_sex: String,
    pub fp_status: String,
    pub fp_top_match: String,
    pub myco_status: String,
}

/// One pairwise same-donor kinship check across all `N + M` replicates.
#[derive(Clone, Debug)]
pub struct PosthocKinshipRow {
    pub sample_a: String,
    pub group_a: &'static str,
    pub sample_b: String,
    pub group_b: &'static str,
    pub shared_sites: usize,
    pub concordant_sites: usize,
    pub concordance: f64,
    pub hom_both: usize,
    pub opp_hom: usize,
    pub opp_hom_rate: f64,
    pub relationship: &'static str,
}

/// One replicate-concordant Case-vs-Control variant row.
#[derive(Clone, Debug)]
pub struct PosthocVariantRow {
    pub chrom: String,
    pub pos: u32,
    pub ref_seq: String,
    pub alt_seq: String,
    pub var_type: String,
    pub class: PosthocVariantClass,
    pub best_filter: String,
    pub best_status: String,
    pub case_reps_pass: usize,
    pub case_reps_any: usize,
    pub case_n: usize,
    pub ctrl_reps_pass: usize,
    pub ctrl_reps_any: usize,
    pub ctrl_n: usize,
    pub case_mean_vaf: f64,
    pub case_present_mean_vaf: f64,
    pub ctrl_mean_vaf: f64,
    pub ctrl_present_mean_vaf: f64,
    pub delta_vaf: f64,
    pub case_total_dp: u32,
    pub case_total_alt: u32,
    pub ctrl_total_dp: u32,
    pub ctrl_total_alt: u32,
    /// Two-sided 2×2 Fisher exact p-value on pooled counts (`None` / `NA` when either group has
    /// `0` observed depth in `.variants.tsv.gz`).
    pub fisher_p: Option<f64>,
    /// BH-adjusted FDR computed strictly across variants with `fisher_p.is_some()` (`None` / `NA` otherwise).
    pub q_value: Option<f64>,
    pub best_qual: f64,
    pub gene: String,
    pub transcript: String,
    pub consequence: String,
    pub protein_change: String,
    pub nmd_status: String,
    pub hotspot: String,
    pub gnomad_af: String,
    pub case_gene_mean_tpm: Option<f64>,
    pub ctrl_gene_mean_tpm: Option<f64>,
}

/// One replicate-concordant fusion comparison row.
#[derive(Clone, Debug)]
pub struct PosthocFusionRow {
    pub gene_5p: String,
    pub gene_3p: String,
    pub chrom_5p: String,
    pub bp_5p: u32,
    pub chrom_3p: String,
    pub bp_3p: u32,
    pub compare_class: &'static str,
    pub case_reps_pass: usize,
    pub case_reps_any: usize,
    pub case_n: usize,
    pub ctrl_reps_pass: usize,
    pub ctrl_reps_any: usize,
    pub ctrl_n: usize,
    pub case_mean_split: f64,
    pub case_mean_span: f64,
    pub ctrl_mean_split: f64,
    pub ctrl_mean_span: f64,
    pub reading_frame: String,
    pub best_confidence: String,
    pub best_filter: String,
}

/// Control-het-anchored per-arm `Delta_BAF` LOH & replicate-averaged arm CNV summary.
#[derive(Clone, Debug)]
pub struct PosthocArmLohRow {
    pub arm: String,
    pub ctrl_het_snps_tested: usize,
    pub median_ctrl_baf: f64,
    pub median_case_baf: f64,
    pub median_delta_baf: f64,
    pub frac_loh_shift: f64,
    pub ctrl_mean_log2r: Option<f64>,
    pub case_mean_log2r: Option<f64>,
    pub delta_log2r: Option<f64>,
    pub ctrl_dominant_state: String,
    pub case_dominant_state: String,
    pub status: &'static str,
}

/// Replicate-aware differential ASE SNP row.
#[derive(Clone, Debug)]
pub struct PosthocAseRow {
    pub chrom: String,
    pub pos: u32,
    pub ref_base: String,
    pub alt_base: String,
    pub gene_id: String,
    pub gene_name: String,
    pub ctrl_reps_tested: usize,
    pub case_reps_tested: usize,
    pub ctrl_total_ref: u32,
    pub ctrl_total_alt: u32,
    pub ctrl_mean_alt_frac: f64,
    pub ctrl_sd_alt_frac: f64,
    pub case_total_ref: u32,
    pub case_total_alt: u32,
    pub case_mean_alt_frac: f64,
    pub case_sd_alt_frac: f64,
    pub delta_alt_frac: f64,
    pub fisher_p: f64,
    pub rep_welch_p: Option<f64>,
    pub combined_p: f64,
    pub q_value: f64,
    pub significant: bool,
    pub masked_region: String,
}

/// Complete post-hoc multi-replicate Case-vs-Control comparison bundle.
#[derive(Clone, Debug)]
pub struct PosthocCompareResult {
    pub case_label: String,
    pub control_label: String,
    pub case_n: usize,
    pub ctrl_n: usize,
    pub min_case_reps: usize,
    pub min_ctrl_reps: usize,
    pub identity_status: &'static str,
    pub min_pair_concordance: Option<f64>,
    pub max_pair_opp_hom_rate: Option<f64>,
    pub swapped_pairs: usize,
    pub replicates: Vec<ReplicateQcMeta>,
    pub kinship: Vec<PosthocKinshipRow>,
    pub variants: Vec<PosthocVariantRow>,
    pub fusions: Vec<PosthocFusionRow>,
    pub arm_loh: Vec<PosthocArmLohRow>,
    pub diff_ase: Vec<PosthocAseRow>,
}

// ---------------------------------------------------------------------------
// Internal per-replicate parsed structures
// ---------------------------------------------------------------------------

struct ParsedVariant {
    chrom: String,
    canon_chrom: String,
    pos: u32,
    ref_seq: String,
    alt_seq: String,
    var_type: String,
    dp: u32,
    alt_count: u32,
    vaf: f64,
    qual: f64,
    filter: String,
    status: String,
    gene: String,
    transcript: String,
    consequence: String,
    protein_change: String,
    nmd_sensitive: bool,
    nmd_escape: String,
    gnomad_af: String,
    hotspot: String,
}

struct ParsedFusion {
    gene_5p: String,
    gene_3p: String,
    chrom_5p: String,
    bp_5p: u32,
    chrom_3p: String,
    bp_3p: u32,
    split_reads: u32,
    spanning_pairs: u32,
    reading_frame: String,
    confidence: String,
    filter: String,
}

struct ParsedAseSnp {
    chrom: String,
    canon_chrom: String,
    pos: u32,
    ref_base: String,
    alt_base: String,
    gene_id: String,
    gene_name: String,
    ref_count: u32,
    alt_count: u32,
    dp: u32,
    masked_region: String,
}

struct ParsedCnvArm {
    arm_key: String,
    dominant_state: String,
    median_log2r: f64,
}

struct LoadedReplicate {
    meta: ReplicateQcMeta,
    fp_sites: FxHashMap<(String, u32), u8>,
    variants: Vec<ParsedVariant>,
    fusions: Vec<ParsedFusion>,
    ase_snps: Vec<ParsedAseSnp>,
    cnv_arms: Vec<ParsedCnvArm>,
    gene_tpms: FxHashMap<String, f64>,
    has_gene_tpms: bool,
}

fn open_text_or_gz(path: &Path) -> Result<Box<dyn BufRead>> {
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
    if is_gz {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(BufReader::new(
            f2,
        )))))
    } else {
        Ok(Box::new(BufReader::new(f2)))
    }
}

fn prefix_basename(prefix: &Path) -> String {
    prefix
        .file_name()
        .and_then(|s| s.to_str())
        .filter(|s| !s.is_empty())
        .unwrap_or("SAMPLE")
        .to_owned()
}

fn read_qc_meta(prefix: &Path, group: &'static str) -> ReplicateQcMeta {
    let fallback_name = prefix_basename(prefix);
    let qc_path = PathBuf::from(format!("{}.qc.tsv", prefix.display()));
    let default_meta = ReplicateQcMeta {
        sample_name: fallback_name,
        group,
        prefix: prefix.to_path_buf(),
        inferred_sex: "NA".to_owned(),
        fp_status: "NA".to_owned(),
        fp_top_match: "NA".to_owned(),
        myco_status: "NA".to_owned(),
    };
    let Ok(mut rdr) = open_text_or_gz(&qc_path) else {
        return default_meta;
    };
    let mut hdr = String::new();
    let mut row = String::new();
    if rdr.read_line(&mut hdr).unwrap_or(0) == 0 || rdr.read_line(&mut row).unwrap_or(0) == 0 {
        return default_meta;
    }
    let hcols: Vec<&str> = hdr.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
    let vcols: Vec<&str> = row.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
    let get = |key: &str| -> Option<String> {
        hcols
            .iter()
            .position(|&h| h == key)
            .and_then(|i| vcols.get(i))
            .map(|s| s.trim().to_owned())
            .filter(|s| !s.is_empty())
    };
    ReplicateQcMeta {
        sample_name: get("Sample").unwrap_or(default_meta.sample_name),
        group,
        prefix: prefix.to_path_buf(),
        inferred_sex: get("Inferred_Sex").unwrap_or(default_meta.inferred_sex),
        fp_status: get("FP_Status").unwrap_or(default_meta.fp_status),
        fp_top_match: get("FP_TopMatch").unwrap_or(default_meta.fp_top_match),
        myco_status: get("Mycoplasma_Status").unwrap_or(default_meta.myco_status),
    }
}

fn read_fp_sites(prefix: &Path, min_dp: u32) -> Result<FxHashMap<(String, u32), u8>> {
    let p = PathBuf::from(format!("{}.fp_sites.tsv.gz", prefix.display()));
    if !p.exists() {
        return Ok(FxHashMap::default());
    }
    let mut rdr = open_text_or_gz(&p)?;
    let mut out: FxHashMap<(String, u32), u8> = FxHashMap::default();
    let mut line = String::new();
    while rdr.read_line(&mut line)? > 0 {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("Chrom\t") {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() >= 5 {
            if let (Ok(pos), Ok(gt), Ok(dp)) = (
                cols[1].parse::<u32>(),
                cols[2].parse::<u8>(),
                cols[4].parse::<u32>(),
            ) {
                if dp >= min_dp && gt <= 2 {
                    out.insert((canonical_chrom(cols[0]).to_owned(), pos), gt);
                }
            }
        }
        line.clear();
    }
    Ok(out)
}

fn read_variants_file(prefix: &Path) -> Result<Vec<ParsedVariant>> {
    let p = PathBuf::from(format!("{}.variants.tsv.gz", prefix.display()));
    let mut rdr = open_text_or_gz(&p)?;
    let mut out = Vec::new();
    let mut line = String::new();
    let mut first = true;
    while rdr.read_line(&mut line)? > 0 {
        let s = line.trim_end_matches(&['\r', '\n'][..]);
        if first {
            first = false;
            line.clear();
            continue;
        }
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() >= 17 {
            let Ok(pos) = cols[1].parse::<u32>() else {
                line.clear();
                continue;
            };
            let dp = cols[5].parse::<u32>().unwrap_or(0);
            let alt_count = cols[6].parse::<u32>().unwrap_or(0);
            let vaf = cols[7].parse::<f64>().unwrap_or(0.0);
            let qual = cols[8].parse::<f64>().unwrap_or(0.0);
            out.push(ParsedVariant {
                chrom: cols[0].to_owned(),
                canon_chrom: canonical_chrom(cols[0]).to_owned(),
                pos,
                ref_seq: cols[2].to_owned(),
                alt_seq: cols[3].to_owned(),
                var_type: cols[4].to_owned(),
                dp,
                alt_count,
                vaf,
                qual,
                filter: cols[9].to_owned(),
                status: cols[10].to_owned(),
                gene: cols[11].to_owned(),
                transcript: cols[12].to_owned(),
                consequence: cols[13].to_owned(),
                protein_change: cols[14].to_owned(),
                nmd_sensitive: cols[15].eq_ignore_ascii_case("true"),
                nmd_escape: cols[16].to_owned(),
                gnomad_af: cols.get(24).copied().unwrap_or(".").to_owned(),
                hotspot: cols.get(26).copied().unwrap_or(".").to_owned(),
            });
        }
        line.clear();
    }
    Ok(out)
}

fn read_fusions_file(prefix: &Path) -> Result<Vec<ParsedFusion>> {
    let p = PathBuf::from(format!("{}.fusions.tsv", prefix.display()));
    if !p.exists() {
        return Ok(Vec::new());
    }
    let mut rdr = open_text_or_gz(&p)?;
    let mut out = Vec::new();
    let mut line = String::new();
    let mut first = true;
    while rdr.read_line(&mut line)? > 0 {
        let s = line.trim_end_matches(&['\r', '\n'][..]);
        if first {
            first = false;
            line.clear();
            continue;
        }
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() >= 17 {
            out.push(ParsedFusion {
                gene_5p: cols[0].to_owned(),
                gene_3p: cols[1].to_owned(),
                chrom_5p: cols[2].to_owned(),
                bp_5p: cols[3].parse::<u32>().unwrap_or(0),
                chrom_3p: cols[5].to_owned(),
                bp_3p: cols[6].parse::<u32>().unwrap_or(0),
                split_reads: cols[8].parse::<u32>().unwrap_or(0),
                spanning_pairs: cols[10].parse::<u32>().unwrap_or(0),
                reading_frame: cols[14].to_owned(),
                confidence: cols[15].to_owned(),
                filter: cols[16].to_owned(),
            });
        }
        line.clear();
    }
    Ok(out)
}

fn read_ase_snps_file(prefix: &Path) -> Result<Vec<ParsedAseSnp>> {
    let p = PathBuf::from(format!("{}.ase.snps.tsv.gz", prefix.display()));
    if !p.exists() {
        return Ok(Vec::new());
    }
    let mut rdr = open_text_or_gz(&p)?;
    let mut out = Vec::new();
    let mut line = String::new();
    let mut first = true;
    while rdr.read_line(&mut line)? > 0 {
        let s = line.trim_end_matches(&['\r', '\n'][..]);
        if first {
            first = false;
            line.clear();
            continue;
        }
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() >= 15 {
            if let (Ok(pos), Ok(ref_c), Ok(alt_c), Ok(dp)) = (
                cols[1].parse::<u32>(),
                cols[6].parse::<u32>(),
                cols[7].parse::<u32>(),
                cols[8].parse::<u32>(),
            ) {
                out.push(ParsedAseSnp {
                    chrom: cols[0].to_owned(),
                    canon_chrom: canonical_chrom(cols[0]).to_owned(),
                    pos,
                    ref_base: cols[2].to_owned(),
                    alt_base: cols[3].to_owned(),
                    gene_id: cols[4].to_owned(),
                    gene_name: cols[5].to_owned(),
                    ref_count: ref_c,
                    alt_count: alt_c,
                    dp,
                    masked_region: cols[14].to_owned(),
                });
            }
        }
        line.clear();
    }
    Ok(out)
}

fn read_cnv_arms_file(prefix: &Path) -> Result<Vec<ParsedCnvArm>> {
    let p = PathBuf::from(format!("{}.cnv.arms.tsv", prefix.display()));
    if !p.exists() {
        return Ok(Vec::new());
    }
    let mut rdr = open_text_or_gz(&p)?;
    let mut out = Vec::new();
    let mut line = String::new();
    let mut first = true;
    while rdr.read_line(&mut line)? > 0 {
        let s = line.trim_end_matches(&['\r', '\n'][..]);
        if first {
            first = false;
            line.clear();
            continue;
        }
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() >= 6 {
            let chrom = canonical_chrom(cols[0]);
            let arm_col = cols[1];
            let arm_key = if arm_col.starts_with(chrom.as_str()) {
                arm_col.to_owned()
            } else {
                format!("{chrom}{arm_col}")
            };
            if let Ok(lr) = cols[5].parse::<f64>() {
                if lr.is_finite() {
                    out.push(ParsedCnvArm {
                        arm_key,
                        dominant_state: cols[2].to_owned(),
                        median_log2r: lr,
                    });
                }
            }
        }
        line.clear();
    }
    Ok(out)
}

fn read_gene_tpms_with_aliases(
    prefix: &Path,
    ase_snps: &[ParsedAseSnp],
) -> Result<(FxHashMap<String, f64>, bool)> {
    let loris_p = PathBuf::from(format!("{}.gene.tpm.tsv.gz", prefix.display()));
    let langur_p = PathBuf::from(format!("{}.gene.tpm.gz", prefix.display()));
    let path = if loris_p.exists() {
        loris_p
    } else if langur_p.exists() {
        langur_p
    } else {
        return Ok((FxHashMap::default(), false));
    };

    let mut rdr = open_text_or_gz(&path)?;
    let mut tpms: FxHashMap<String, f64> = FxHashMap::default();
    let mut line = String::new();
    let mut first = true;
    let mut is_langur = false;
    while rdr.read_line(&mut line)? > 0 {
        let s = line.trim_end_matches(&['\r', '\n'][..]);
        if first {
            first = false;
            let hdr: Vec<&str> = s.split('\t').collect();
            if hdr.len() >= 2 && hdr[0] == "Gene" && hdr[1].eq_ignore_ascii_case("TpM") {
                is_langur = true;
                line.clear();
                continue;
            }
            if hdr.first().is_some_and(|h| *h == "Gene_ID") {
                is_langur = false;
                line.clear();
                continue;
            }
        }
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if is_langur {
            if cols.len() >= 2 {
                if let Ok(tpm) = cols[1].parse::<f64>() {
                    if tpm.is_finite() {
                        tpms.insert(cols[0].to_owned(), tpm);
                        if let Some(base) = cols[0].split('.').next() {
                            tpms.entry(base.to_owned()).or_insert(tpm);
                        }
                    }
                }
            }
        } else if cols.len() >= 6 {
            if let Ok(tpm) = cols[5].parse::<f64>() {
                if tpm.is_finite() {
                    tpms.insert(cols[0].to_owned(), tpm);
                    if let Some(base) = cols[0].split('.').next() {
                        tpms.entry(base.to_owned()).or_insert(tpm);
                    }
                    if !cols[1].is_empty() && cols[1] != "." {
                        let e = tpms.entry(cols[1].to_owned()).or_insert(0.0);
                        if tpm > *e {
                            *e = tpm;
                        }
                    }
                }
            }
        }
        line.clear();
    }

    // When Langur `.gene.tpm.gz` was read (keyed only by Gene_ID), enrich with Gene_Name aliases
    // from `.ase.genes.tsv.gz` and `.ase.snps.tsv.gz` so HGNC variant `Gene` lookups succeed.
    if is_langur {
        let mut id_to_name: Vec<(String, String)> = Vec::new();
        let ase_genes_p = PathBuf::from(format!("{}.ase.genes.tsv.gz", prefix.display()));
        if ase_genes_p.exists() {
            if let Ok(mut gr) = open_text_or_gz(&ase_genes_p) {
                let mut l = String::new();
                let mut f1 = true;
                while gr.read_line(&mut l).unwrap_or(0) > 0 {
                    if f1 {
                        f1 = false;
                        l.clear();
                        continue;
                    }
                    let cols: Vec<&str> = l.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
                    if cols.len() >= 3 && !cols[1].is_empty() && !cols[2].is_empty() && cols[2] != "." {
                        id_to_name.push((cols[1].to_owned(), cols[2].to_owned()));
                    }
                    l.clear();
                }
            }
        }
        for s in ase_snps {
            if !s.gene_id.is_empty() && !s.gene_name.is_empty() && s.gene_name != "." {
                id_to_name.push((s.gene_id.clone(), s.gene_name.clone()));
            }
        }
        for (gid, gname) in id_to_name {
            let tpm_opt = tpms
                .get(&gid)
                .copied()
                .or_else(|| gid.split('.').next().and_then(|b| tpms.get(b).copied()));
            if let Some(tpm) = tpm_opt {
                let e = tpms.entry(gname).or_insert(0.0);
                if tpm > *e {
                    *e = tpm;
                }
            }
        }
    }

    let has_any = !tpms.is_empty();
    Ok((tpms, has_any))
}

fn load_replicate(
    prefix: &Path,
    group: &'static str,
    cfg: &PosthocCompareConfig,
) -> Result<LoadedReplicate> {
    let meta = read_qc_meta(prefix, group);
    let fp_sites = read_fp_sites(prefix, cfg.kinship_min_dp)?;
    let variants = read_variants_file(prefix)?;
    let fusions = read_fusions_file(prefix)?;
    let ase_snps = read_ase_snps_file(prefix)?;
    let cnv_arms = read_cnv_arms_file(prefix)?;
    let (gene_tpms, has_gene_tpms) = read_gene_tpms_with_aliases(prefix, &ase_snps)?;
    Ok(LoadedReplicate {
        meta,
        fp_sites,
        variants,
        fusions,
        ase_snps,
        cnv_arms,
        gene_tpms,
        has_gene_tpms,
    })
}

// ---------------------------------------------------------------------------
// Pure-Rust statistical helpers (BH FDR, median, two-sided Welch t-test via betai)
// ---------------------------------------------------------------------------

fn bh_adjust(pvals: &[f64]) -> Vec<f64> {
    let n = pvals.len();
    if n == 0 {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_unstable_by(|&a, &b| pvals[a].total_cmp(&pvals[b]).then_with(|| a.cmp(&b)));
    let mut qvals = vec![1.0f64; n];
    let mut running_min = 1.0f64;
    for rank_rev in (0..n).rev() {
        let idx = order[rank_rev];
        let rank = (rank_rev + 1) as f64;
        let q = (pvals[idx] * (n as f64) / rank).min(1.0);
        if q < running_min {
            running_min = q;
        }
        qvals[idx] = running_min;
    }
    qvals
}

fn median_f64(vals: &mut [f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_unstable_by(|a, b| a.total_cmp(b));
    let m = vals.len();
    if m % 2 == 1 {
        vals[m / 2]
    } else {
        0.5 * (vals[m / 2 - 1] + vals[m / 2])
    }
}

fn mean_and_sd(vals: &[f64]) -> (f64, f64) {
    if vals.is_empty() {
        return (0.0, 0.0);
    }
    let n = vals.len() as f64;
    let mean = vals.iter().sum::<f64>() / n;
    if vals.len() < 2 {
        return (mean, 0.0);
    }
    let ss: f64 = vals.iter().map(|&x| (x - mean) * (x - mean)).sum();
    (mean, (ss / (n - 1.0)).max(0.0).sqrt())
}

fn lgamma_approx(x: f64) -> f64 {
    // Lanczos approximation (g = 7, n = 9), accurate to ~1e-13 for x > 0
    const C: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        return std::f64::consts::PI.ln()
            - (std::f64::consts::PI * x).sin().abs().ln()
            - lgamma_approx(1.0 - x);
    }
    let xm1 = x - 1.0;
    let mut a = C[0];
    for (i, &c) in C.iter().enumerate().skip(1) {
        a += c / (xm1 + i as f64);
    }
    let t = xm1 + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (xm1 + 0.5) * t.ln() - t + a.ln()
}

fn betacf(a: f64, b: f64, x: f64) -> f64 {
    const MAX_IT: usize = 200;
    const EPS: f64 = 3e-12;
    const FPMIN: f64 = 1e-300;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=MAX_IT {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < EPS {
            break;
        }
    }
    h
}

fn betai(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (lgamma_approx(a + b) - lgamma_approx(a) - lgamma_approx(b)
        + a * x.ln()
        + b * (1.0 - x).ln())
    .exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        (bt * betacf(a, b, x) / a).clamp(0.0, 1.0)
    } else {
        (1.0 - bt * betacf(b, a, 1.0 - x) / b).clamp(0.0, 1.0)
    }
}

/// Two-sided Welch's t-test p-value for two groups of replicate fractions (`n >= 2`, `m >= 2`).
fn welch_t_test_two_sided(a: &[f64], b: &[f64]) -> Option<f64> {
    if a.len() < 2 || b.len() < 2 {
        return None;
    }
    let (ma, sa) = mean_and_sd(a);
    let (mb, sb) = mean_and_sd(b);
    let va = sa * sa / (a.len() as f64);
    let vb = sb * sb / (b.len() as f64);
    let denom = va + vb;
    if !denom.is_finite() || denom <= 1e-18 {
        return Some(if (ma - mb).abs() < 1e-9 { 1.0 } else { 0.0 });
    }
    let t = (ma - mb).abs() / denom.sqrt();
    let df_num = denom * denom;
    let df_den =
        (va * va) / ((a.len() - 1) as f64) + (vb * vb) / ((b.len() - 1) as f64);
    let df = (df_num / df_den.max(1e-18)).max(1.0);
    let x = df / (df + t * t);
    Some(betai(0.5 * df, 0.5, x).clamp(0.0, 1.0))
}

fn classify_kinship(shared: usize, concordance: f64, hom_both: usize, opp_hom_rate: f64) -> &'static str {
    if shared < 10 {
        "Insufficient_Coverage"
    } else if hom_both >= 10 && opp_hom_rate <= 0.015 && concordance >= 0.90 {
        "Same_Donor_Confirmed"
    } else if hom_both >= 10 && opp_hom_rate <= 0.03 && concordance >= 0.78 {
        "Same_Donor_Subline"
    } else if hom_both >= 10 && opp_hom_rate <= 0.035 && concordance >= 0.65 {
        "Same_Donor_High_LOH"
    } else if opp_hom_rate <= 0.12 {
        "Related_or_Contaminated"
    } else {
        "SAMPLE_SWAP_MISMATCH"
    }
}

fn confidence_rank(c: &str) -> u8 {
    match c {
        "High" => 3,
        "Medium" => 2,
        "Low" => 1,
        _ => 0,
    }
}

fn dominant_state_across_reps(states: &[String]) -> String {
    if states.is_empty() {
        return "NA".to_owned();
    }
    let mut counts: FxHashMap<&str, usize> = FxHashMap::default();
    for s in states {
        *counts.entry(s.as_str()).or_insert(0) += 1;
    }
    counts
        .into_iter()
        .max_by(|a, b| a.1.cmp(&b.1).then_with(|| b.0.cmp(a.0)))
        .map(|(s, _)| s.to_owned())
        .unwrap_or_else(|| "NA".to_owned())
}

// ---------------------------------------------------------------------------
// Main post-hoc multi-replicate comparison engine
// ---------------------------------------------------------------------------

/// Run post-hoc multi-replicate Case-vs-Control comparison across existing `loris profile` prefixes.
pub fn compare_posthoc_replicates(
    case_label: &str,
    case_prefixes: &[PathBuf],
    control_label: &str,
    control_prefixes: &[PathBuf],
    cfg: &PosthocCompareConfig,
) -> Result<PosthocCompareResult> {
    if case_prefixes.is_empty() {
        return Err(LorisError::InvalidParam(
            "--case-prefixes requires at least one `loris profile` prefix".into(),
        ));
    }
    if control_prefixes.is_empty() {
        return Err(LorisError::InvalidParam(
            "--control-prefixes requires at least one `loris profile` prefix".into(),
        ));
    }
    let case_n = case_prefixes.len();
    let ctrl_n = control_prefixes.len();
    let min_case_reps = cfg
        .min_case_reps
        .unwrap_or_else(|| (case_n / 2 + 1).min(case_n))
        .clamp(1, case_n);
    let min_ctrl_reps = cfg
        .min_ctrl_reps
        .unwrap_or_else(|| (ctrl_n / 2 + 1).min(ctrl_n))
        .clamp(1, ctrl_n);

    let mut case_reps = Vec::with_capacity(case_n);
    for p in case_prefixes {
        case_reps.push(load_replicate(p, "Case", cfg)?);
    }
    let mut ctrl_reps = Vec::with_capacity(ctrl_n);
    for p in control_prefixes {
        ctrl_reps.push(load_replicate(p, "Control", cfg)?);
    }

    // 1. All-pairs same-donor identity & swap verification across all N + M replicates
    let all_reps: Vec<&LoadedReplicate> = case_reps.iter().chain(ctrl_reps.iter()).collect();
    let mut kinship: Vec<PosthocKinshipRow> = Vec::new();
    let mut min_conc: Option<f64> = None;
    let mut max_opp: Option<f64> = None;
    let mut swapped_pairs = 0usize;
    let mut has_high_loh = false;
    let mut has_confirmed = false;

    for i in 0..all_reps.len() {
        for j in (i + 1)..all_reps.len() {
            let a = all_reps[i];
            let b = all_reps[j];
            let mut shared = 0usize;
            let mut concordant = 0usize;
            let mut hom_both = 0usize;
            let mut opp_hom = 0usize;
            for (k, &gt_a) in &a.fp_sites {
                if let Some(&gt_b) = b.fp_sites.get(k) {
                    shared += 1;
                    if gt_a == gt_b {
                        concordant += 1;
                    }
                    if (gt_a == 0 || gt_a == 2) && (gt_b == 0 || gt_b == 2) {
                        hom_both += 1;
                        if gt_a != gt_b {
                            opp_hom += 1;
                        }
                    }
                }
            }
            let conc = if shared > 0 {
                (concordant as f64) / (shared as f64)
            } else {
                0.0
            };
            let opp_rate = if hom_both > 0 {
                (opp_hom as f64) / (hom_both as f64)
            } else {
                0.0
            };
            let rel = classify_kinship(shared, conc, hom_both, opp_rate);
            if shared >= 10 {
                min_conc = Some(min_conc.map_or(conc, |m| m.min(conc)));
                max_opp = Some(max_opp.map_or(opp_rate, |m| m.max(opp_rate)));
            }
            match rel {
                "SAMPLE_SWAP_MISMATCH" | "Related_or_Contaminated" => swapped_pairs += 1,
                "Same_Donor_High_LOH" | "Same_Donor_Subline" => {
                    has_high_loh = true;
                    has_confirmed = true;
                }
                "Same_Donor_Confirmed" => has_confirmed = true,
                _ => {}
            }
            kinship.push(PosthocKinshipRow {
                sample_a: a.meta.sample_name.clone(),
                group_a: a.meta.group,
                sample_b: b.meta.sample_name.clone(),
                group_b: b.meta.group,
                shared_sites: shared,
                concordant_sites: concordant,
                concordance: conc,
                hom_both,
                opp_hom,
                opp_hom_rate: opp_rate,
                relationship: rel,
            });
        }
    }

    let identity_status = if swapped_pairs > 0 {
        "SAMPLE_SWAP_MISMATCH"
    } else if has_high_loh {
        "Same_Donor_High_LOH"
    } else if has_confirmed {
        "All_Same_Donor_Confirmed"
    } else {
        "Insufficient_Coverage"
    };

    // Helper: average gene TPM across a replicate slice when gene TPM tables are available
    let any_case_tpm = case_reps.iter().any(|r| r.has_gene_tpms);
    let any_ctrl_tpm = ctrl_reps.iter().any(|r| r.has_gene_tpms);
    let lookup_group_gene_tpm = |reps: &[LoadedReplicate], has_any: bool, gene: &str| -> Option<f64> {
        if !has_any || gene.is_empty() || gene == "." {
            return None;
        }
        let mut sum = 0.0f64;
        let mut n_with_table = 0usize;
        let mut found_anywhere = false;
        for r in reps {
            if !r.has_gene_tpms {
                continue;
            }
            n_with_table += 1;
            if let Some(&t) = r.gene_tpms.get(gene) {
                sum += t;
                found_anywhere = true;
            }
        }
        if n_with_table > 0 && found_anywhere {
            Some(sum / (n_with_table as f64))
        } else {
            None
        }
    };

    // 2. Replicate-concordant Variant Comparison
    type VarKey = (String, u32, String, String);
    struct VarAgg {
        chrom: String,
        var_type: String,
        best_filter: String,
        best_status: String,
        best_qual: f64,
        best_is_pass: bool,
        gene: String,
        transcript: String,
        consequence: String,
        protein_change: String,
        nmd_status: String,
        hotspot: String,
        gnomad_af: String,
        case_pass_reps: FxHashSet<usize>,
        case_any_reps: FxHashSet<usize>,
        ctrl_pass_reps: FxHashSet<usize>,
        ctrl_any_reps: FxHashSet<usize>,
        case_vafs: Vec<f64>,
        ctrl_vafs: Vec<f64>,
        case_total_dp: u32,
        case_total_alt: u32,
        ctrl_total_dp: u32,
        ctrl_total_alt: u32,
    }
    let mut var_map: FxHashMap<VarKey, VarAgg> = FxHashMap::default();
    let mut ingest_var = |rep_idx: usize, is_case: bool, v: &ParsedVariant| {
        let key = (
            v.canon_chrom.clone(),
            v.pos,
            v.ref_seq.clone(),
            v.alt_seq.clone(),
        );
        let is_pass = v.filter == "PASS";
        let nmd_label = if v.nmd_escape != "None"
            && v.nmd_escape != "NA"
            && !v.nmd_escape.is_empty()
            && v.nmd_escape != "."
        {
            v.nmd_escape.clone()
        } else if v.nmd_sensitive {
            "NMD_Sensitive".to_owned()
        } else {
            "None".to_owned()
        };
        let entry = var_map.entry(key).or_insert_with(|| VarAgg {
            chrom: v.chrom.clone(),
            var_type: v.var_type.clone(),
            best_filter: v.filter.clone(),
            best_status: v.status.clone(),
            best_qual: v.qual,
            best_is_pass: is_pass,
            gene: v.gene.clone(),
            transcript: v.transcript.clone(),
            consequence: v.consequence.clone(),
            protein_change: v.protein_change.clone(),
            nmd_status: nmd_label.clone(),
            hotspot: v.hotspot.clone(),
            gnomad_af: v.gnomad_af.clone(),
            case_pass_reps: FxHashSet::default(),
            case_any_reps: FxHashSet::default(),
            ctrl_pass_reps: FxHashSet::default(),
            ctrl_any_reps: FxHashSet::default(),
            case_vafs: Vec::new(),
            ctrl_vafs: Vec::new(),
            case_total_dp: 0,
            case_total_alt: 0,
            ctrl_total_dp: 0,
            ctrl_total_alt: 0,
        });
        if (is_pass && !entry.best_is_pass) || (is_pass == entry.best_is_pass && v.qual > entry.best_qual) {
            entry.best_is_pass = is_pass;
            entry.best_filter = v.filter.clone();
            entry.best_status = v.status.clone();
            entry.best_qual = v.qual;
            if !v.gene.is_empty() && v.gene != "." {
                entry.gene = v.gene.clone();
                entry.transcript = v.transcript.clone();
                entry.consequence = v.consequence.clone();
                entry.protein_change = v.protein_change.clone();
                entry.nmd_status = nmd_label;
            }
            if v.hotspot != "." && !v.hotspot.is_empty() {
                entry.hotspot = v.hotspot.clone();
            }
            if v.gnomad_af != "." && !v.gnomad_af.is_empty() {
                entry.gnomad_af = v.gnomad_af.clone();
            }
        }
        if is_case {
            if entry.case_any_reps.insert(rep_idx) {
                entry.case_vafs.push(v.vaf);
                entry.case_total_dp = entry.case_total_dp.saturating_add(v.dp);
                entry.case_total_alt = entry.case_total_alt.saturating_add(v.alt_count);
            }
            if is_pass {
                entry.case_pass_reps.insert(rep_idx);
            }
        } else {
            if entry.ctrl_any_reps.insert(rep_idx) {
                entry.ctrl_vafs.push(v.vaf);
                entry.ctrl_total_dp = entry.ctrl_total_dp.saturating_add(v.dp);
                entry.ctrl_total_alt = entry.ctrl_total_alt.saturating_add(v.alt_count);
            }
            if is_pass {
                entry.ctrl_pass_reps.insert(rep_idx);
            }
        }
    };
    for (ri, r) in case_reps.iter().enumerate() {
        for v in &r.variants {
            ingest_var(ri, true, v);
        }
    }
    for (ri, r) in ctrl_reps.iter().enumerate() {
        for v in &r.variants {
            ingest_var(ri, false, v);
        }
    }

    let mut variants: Vec<PosthocVariantRow> = Vec::with_capacity(var_map.len());
    for ((_canon, pos, ref_seq, alt_seq), agg) in var_map {
        let case_reps_pass = agg.case_pass_reps.len();
        let case_reps_any = agg.case_any_reps.len();
        let ctrl_reps_pass = agg.ctrl_pass_reps.len();
        let ctrl_reps_any = agg.ctrl_any_reps.len();

        let case_vaf_sum = agg.case_vafs.iter().fold(0.0f64, |a, &x| a + x);
        let case_mean_vaf = case_vaf_sum / (case_n as f64);
        let case_present_mean_vaf = if !agg.case_vafs.is_empty() {
            case_vaf_sum / (agg.case_vafs.len() as f64)
        } else {
            0.0
        };
        let ctrl_vaf_sum = agg.ctrl_vafs.iter().fold(0.0f64, |a, &x| a + x);
        let ctrl_mean_vaf = ctrl_vaf_sum / (ctrl_n as f64);
        let ctrl_present_mean_vaf = if !agg.ctrl_vafs.is_empty() {
            ctrl_vaf_sum / (agg.ctrl_vafs.len() as f64)
        } else {
            0.0
        };
        let delta_vaf = case_mean_vaf - ctrl_mean_vaf;
        let fisher_p = if agg.case_total_dp > 0 && agg.ctrl_total_dp > 0 {
            let case_ref = agg.case_total_dp.saturating_sub(agg.case_total_alt);
            let ctrl_ref = agg.ctrl_total_dp.saturating_sub(agg.ctrl_total_alt);
            Some(fisher_exact_2x2(
                agg.case_total_alt,
                case_ref,
                agg.ctrl_total_alt,
                ctrl_ref,
            ))
        } else {
            None
        };
        let case_gene_mean_tpm = lookup_group_gene_tpm(&case_reps, any_case_tpm, &agg.gene);
        let ctrl_gene_mean_tpm = lookup_group_gene_tpm(&ctrl_reps, any_ctrl_tpm, &agg.gene);

        let class = if case_reps_pass == 0 && ctrl_reps_pass == 0 {
            PosthocVariantClass::Filtered
        } else if case_reps_pass >= min_case_reps && ctrl_reps_any == 0 {
            if ctrl_gene_mean_tpm.is_some_and(|t| t < cfg.min_ctrl_gene_tpm) {
                PosthocVariantClass::ControlGeneUnexpressed
            } else {
                PosthocVariantClass::PutativeAcquired
            }
        } else if case_reps_pass >= 1 && case_reps_pass < min_case_reps && ctrl_reps_any == 0 {
            PosthocVariantClass::SingleRepCase
        } else if case_reps_pass >= min_case_reps
            && ctrl_reps_any >= 1
            && delta_vaf >= cfg.min_delta_vaf
            && fisher_p.is_some_and(|p| p <= cfg.max_fisher_p)
        {
            PosthocVariantClass::ClonalExpansion
        } else if ctrl_reps_pass >= min_ctrl_reps && case_reps_any == 0 {
            if case_gene_mean_tpm.is_some_and(|t| t < cfg.min_ctrl_gene_tpm) {
                PosthocVariantClass::CaseGeneUnexpressed
            } else {
                PosthocVariantClass::LostOrDepleted
            }
        } else if ctrl_reps_pass >= min_ctrl_reps
            && delta_vaf <= -cfg.min_delta_vaf
            && fisher_p.is_some_and(|p| p <= cfg.max_fisher_p)
        {
            PosthocVariantClass::LostOrDepleted
        } else {
            PosthocVariantClass::Shared
        };

        variants.push(PosthocVariantRow {
            chrom: agg.chrom,
            pos,
            ref_seq,
            alt_seq,
            var_type: agg.var_type,
            class,
            best_filter: agg.best_filter,
            best_status: agg.best_status,
            case_reps_pass,
            case_reps_any,
            case_n,
            ctrl_reps_pass,
            ctrl_reps_any,
            ctrl_n,
            case_mean_vaf,
            case_present_mean_vaf,
            ctrl_mean_vaf,
            ctrl_present_mean_vaf,
            delta_vaf,
            case_total_dp: agg.case_total_dp,
            case_total_alt: agg.case_total_alt,
            ctrl_total_dp: agg.ctrl_total_dp,
            ctrl_total_alt: agg.ctrl_total_alt,
            fisher_p,
            q_value: None,
            best_qual: agg.best_qual,
            gene: agg.gene,
            transcript: agg.transcript,
            consequence: agg.consequence,
            protein_change: agg.protein_change,
            nmd_status: agg.nmd_status,
            hotspot: agg.hotspot,
            gnomad_af: agg.gnomad_af,
            case_gene_mean_tpm,
            ctrl_gene_mean_tpm,
        });
    }
    let tested_indices: Vec<usize> = variants
        .iter()
        .enumerate()
        .filter_map(|(i, v)| v.fisher_p.map(|_| i))
        .collect();
    let tested_pvals: Vec<f64> = tested_indices
        .iter()
        .map(|&i| variants[i].fisher_p.unwrap())
        .collect();
    let tested_qvals = bh_adjust(&tested_pvals);
    for (idx_v, q) in tested_indices.into_iter().zip(tested_qvals) {
        variants[idx_v].q_value = Some(q);
    }
    variants.sort_unstable_by(|a, b| {
        a.class
            .sort_rank()
            .cmp(&b.class.sort_rank())
            .then_with(|| b.case_reps_pass.cmp(&a.case_reps_pass))
            .then_with(|| b.delta_vaf.abs().total_cmp(&a.delta_vaf.abs()))
            .then_with(|| {
                a.fisher_p
                    .unwrap_or(f64::INFINITY)
                    .total_cmp(&b.fisher_p.unwrap_or(f64::INFINITY))
            })
            .then_with(|| a.chrom.cmp(&b.chrom))
            .then_with(|| a.pos.cmp(&b.pos))
            .then_with(|| a.ref_seq.cmp(&b.ref_seq))
            .then_with(|| a.alt_seq.cmp(&b.alt_seq))
    });

    // 3. Replicate-concordant Fusion Comparison
    struct FusionAgg {
        chrom_5p: String,
        bp_5p: u32,
        chrom_3p: String,
        bp_3p: u32,
        reading_frame: String,
        best_confidence: String,
        best_filter: String,
        best_is_pass: bool,
        best_support: u32,
        case_pass_reps: FxHashSet<usize>,
        case_any_reps: FxHashSet<usize>,
        ctrl_pass_reps: FxHashSet<usize>,
        ctrl_any_reps: FxHashSet<usize>,
        case_split_sum: u64,
        case_span_sum: u64,
        ctrl_split_sum: u64,
        ctrl_span_sum: u64,
    }
    let mut fus_map: FxHashMap<(String, String), FusionAgg> = FxHashMap::default();
    let mut ingest_fus = |rep_idx: usize, is_case: bool, f: &ParsedFusion| {
        let key = (f.gene_5p.clone(), f.gene_3p.clone());
        let is_pass = f.filter == "PASS";
        let supp = f.split_reads.saturating_add(f.spanning_pairs);
        let entry = fus_map.entry(key).or_insert_with(|| FusionAgg {
            chrom_5p: f.chrom_5p.clone(),
            bp_5p: f.bp_5p,
            chrom_3p: f.chrom_3p.clone(),
            bp_3p: f.bp_3p,
            reading_frame: f.reading_frame.clone(),
            best_confidence: f.confidence.clone(),
            best_filter: f.filter.clone(),
            best_is_pass: is_pass,
            best_support: supp,
            case_pass_reps: FxHashSet::default(),
            case_any_reps: FxHashSet::default(),
            ctrl_pass_reps: FxHashSet::default(),
            ctrl_any_reps: FxHashSet::default(),
            case_split_sum: 0,
            case_span_sum: 0,
            ctrl_split_sum: 0,
            ctrl_span_sum: 0,
        });
        if (is_pass && !entry.best_is_pass)
            || (is_pass == entry.best_is_pass
                && (confidence_rank(&f.confidence) > confidence_rank(&entry.best_confidence)
                    || (confidence_rank(&f.confidence) == confidence_rank(&entry.best_confidence)
                        && supp > entry.best_support)))
        {
            entry.best_is_pass = is_pass;
            entry.best_confidence = f.confidence.clone();
            entry.best_filter = f.filter.clone();
            entry.best_support = supp;
            entry.chrom_5p = f.chrom_5p.clone();
            entry.bp_5p = f.bp_5p;
            entry.chrom_3p = f.chrom_3p.clone();
            entry.bp_3p = f.bp_3p;
            entry.reading_frame = f.reading_frame.clone();
        }
        if is_case {
            if entry.case_any_reps.insert(rep_idx) {
                entry.case_split_sum += f.split_reads as u64;
                entry.case_span_sum += f.spanning_pairs as u64;
            }
            if is_pass {
                entry.case_pass_reps.insert(rep_idx);
            }
        } else {
            if entry.ctrl_any_reps.insert(rep_idx) {
                entry.ctrl_split_sum += f.split_reads as u64;
                entry.ctrl_span_sum += f.spanning_pairs as u64;
            }
            if is_pass {
                entry.ctrl_pass_reps.insert(rep_idx);
            }
        }
    };
    for (ri, r) in case_reps.iter().enumerate() {
        for f in &r.fusions {
            ingest_fus(ri, true, f);
        }
    }
    for (ri, r) in ctrl_reps.iter().enumerate() {
        for f in &r.fusions {
            ingest_fus(ri, false, f);
        }
    }

    let mut fusions: Vec<PosthocFusionRow> = Vec::with_capacity(fus_map.len());
    for ((gene_5p, gene_3p), agg) in fus_map {
        let cp = agg.case_pass_reps.len();
        let ca = agg.case_any_reps.len();
        let tp = agg.ctrl_pass_reps.len();
        let ta = agg.ctrl_any_reps.len();
        let compare_class = if cp == 0 && tp == 0 {
            "Filtered_Fusion"
        } else if cp >= min_case_reps && ta == 0 {
            "Acquired_Fusion"
        } else if cp >= 1 && cp < min_case_reps && ta == 0 {
            "SingleRep_Case_Fusion"
        } else if tp >= min_ctrl_reps && ca == 0 {
            "Lost_Fusion"
        } else {
            "Shared_Fusion"
        };
        fusions.push(PosthocFusionRow {
            gene_5p,
            gene_3p,
            chrom_5p: agg.chrom_5p,
            bp_5p: agg.bp_5p,
            chrom_3p: agg.chrom_3p,
            bp_3p: agg.bp_3p,
            compare_class,
            case_reps_pass: cp,
            case_reps_any: ca,
            case_n,
            ctrl_reps_pass: tp,
            ctrl_reps_any: ta,
            ctrl_n,
            case_mean_split: (agg.case_split_sum as f64) / (case_n as f64),
            case_mean_span: (agg.case_span_sum as f64) / (case_n as f64),
            ctrl_mean_split: (agg.ctrl_split_sum as f64) / (ctrl_n as f64),
            ctrl_mean_span: (agg.ctrl_span_sum as f64) / (ctrl_n as f64),
            reading_frame: agg.reading_frame,
            best_confidence: agg.best_confidence,
            best_filter: agg.best_filter,
        });
    }
    let fus_rank = |c: &str| -> u8 {
        match c {
            "Acquired_Fusion" => 0,
            "Lost_Fusion" => 1,
            "SingleRep_Case_Fusion" => 2,
            "Shared_Fusion" => 3,
            _ => 4,
        }
    };
    fusions.sort_unstable_by(|a, b| {
        fus_rank(a.compare_class)
            .cmp(&fus_rank(b.compare_class))
            .then_with(|| b.case_reps_pass.cmp(&a.case_reps_pass))
            .then_with(|| a.gene_5p.cmp(&b.gene_5p))
            .then_with(|| a.gene_3p.cmp(&b.gene_3p))
    });

    // 4 & 5. Control-Het-Anchored Arm Delta_BAF LOH + Replicate-Aware Delta_ASE
    type AseKey = (String, u32, String, String);
    struct AseAgg {
        chrom: String,
        gene_id: String,
        gene_name: String,
        masked_region: String,
        ctrl_ref: u32,
        ctrl_alt: u32,
        case_ref: u32,
        case_alt: u32,
        ctrl_rep_af: Vec<f64>,
        case_rep_af: Vec<f64>,
    }
    let mut ase_map: FxHashMap<AseKey, AseAgg> = FxHashMap::default();
    let mut ingest_ase = |is_case: bool, s: &ParsedAseSnp| {
        let key = (
            s.canon_chrom.clone(),
            s.pos,
            s.ref_base.clone(),
            s.alt_base.clone(),
        );
        let entry = ase_map.entry(key).or_insert_with(|| AseAgg {
            chrom: s.chrom.clone(),
            gene_id: s.gene_id.clone(),
            gene_name: s.gene_name.clone(),
            masked_region: s.masked_region.clone(),
            ctrl_ref: 0,
            ctrl_alt: 0,
            case_ref: 0,
            case_alt: 0,
            ctrl_rep_af: Vec::new(),
            case_rep_af: Vec::new(),
        });
        if entry.masked_region == "." && s.masked_region != "." {
            entry.masked_region = s.masked_region.clone();
        }
        let bi_dp = s.ref_count.saturating_add(s.alt_count).max(s.dp);
        let af = if bi_dp > 0 {
            (s.alt_count as f64) / (bi_dp as f64)
        } else {
            0.0
        };
        if is_case {
            entry.case_ref = entry.case_ref.saturating_add(s.ref_count);
            entry.case_alt = entry.case_alt.saturating_add(s.alt_count);
            if bi_dp >= cfg.min_rep_ase_dp {
                entry.case_rep_af.push(af);
            }
        } else {
            entry.ctrl_ref = entry.ctrl_ref.saturating_add(s.ref_count);
            entry.ctrl_alt = entry.ctrl_alt.saturating_add(s.alt_count);
            if bi_dp >= cfg.min_rep_ase_dp {
                entry.ctrl_rep_af.push(af);
            }
        }
    };
    for r in &case_reps {
        for s in &r.ase_snps {
            ingest_ase(true, s);
        }
    }
    for r in &ctrl_reps {
        for s in &r.ase_snps {
            ingest_ase(false, s);
        }
    }

    let mut arm_het_obs: FxHashMap<String, Vec<(f64, f64, f64, bool)>> = FxHashMap::default();
    let mut diff_ase: Vec<PosthocAseRow> = Vec::new();
    for ((canon, pos, ref_base, alt_base), agg) in ase_map {
        let ctrl_dp = agg.ctrl_ref.saturating_add(agg.ctrl_alt);
        let case_dp = agg.case_ref.saturating_add(agg.case_alt);
        if ctrl_dp < cfg.min_paired_snp_dp || case_dp < cfg.min_paired_snp_dp {
            continue;
        }
        let ctrl_af = (agg.ctrl_alt as f64) / (ctrl_dp as f64);
        let case_af = (agg.case_alt as f64) / (case_dp as f64);

        if (0.30..=0.70).contains(&ctrl_af) {
            if let Ok(auto_num) = canon.parse::<u32>() {
                if let Some(cent) = grch38_centromere(auto_num) {
                    let arm = if pos < cent {
                        format!("{auto_num}p")
                    } else {
                        format!("{auto_num}q")
                    };
                    let delta_dev = (case_af - 0.5).abs() - (ctrl_af - 0.5).abs();
                    let loh_shift = !(0.15..=0.85).contains(&case_af);
                    arm_het_obs
                        .entry(arm)
                        .or_default()
                        .push((ctrl_af, case_af, delta_dev, loh_shift));
                }
            }
        }

        if (0.20..=0.80).contains(&ctrl_af) || (0.20..=0.80).contains(&case_af) {
            let fisher_p =
                fisher_exact_2x2(agg.case_alt, agg.case_ref, agg.ctrl_alt, agg.ctrl_ref);
            let rep_welch_p = welch_t_test_two_sided(&agg.case_rep_af, &agg.ctrl_rep_af);
            let combined_p = rep_welch_p.map_or(fisher_p, |wp| fisher_p.max(wp));
            let (ctrl_m, ctrl_sd) = if !agg.ctrl_rep_af.is_empty() {
                mean_and_sd(&agg.ctrl_rep_af)
            } else {
                (ctrl_af, 0.0)
            };
            let (case_m, case_sd) = if !agg.case_rep_af.is_empty() {
                mean_and_sd(&agg.case_rep_af)
            } else {
                (case_af, 0.0)
            };
            let delta = case_m - ctrl_m;
            diff_ase.push(PosthocAseRow {
                chrom: agg.chrom,
                pos,
                ref_base,
                alt_base,
                gene_id: agg.gene_id,
                gene_name: agg.gene_name,
                ctrl_reps_tested: agg.ctrl_rep_af.len(),
                case_reps_tested: agg.case_rep_af.len(),
                ctrl_total_ref: agg.ctrl_ref,
                ctrl_total_alt: agg.ctrl_alt,
                ctrl_mean_alt_frac: ctrl_m,
                ctrl_sd_alt_frac: ctrl_sd,
                case_total_ref: agg.case_ref,
                case_total_alt: agg.case_alt,
                case_mean_alt_frac: case_m,
                case_sd_alt_frac: case_sd,
                delta_alt_frac: delta,
                fisher_p,
                rep_welch_p,
                combined_p,
                q_value: 1.0,
                significant: false,
                masked_region: agg.masked_region,
            });
        }
    }
    let ase_pvals: Vec<f64> = diff_ase.iter().map(|s| s.combined_p).collect();
    let ase_qvals = bh_adjust(&ase_pvals);
    for (s, q) in diff_ase.iter_mut().zip(ase_qvals) {
        s.q_value = q;
        s.significant = q <= cfg.max_ase_fdr && s.delta_alt_frac.abs() >= cfg.min_ase_delta;
    }
    diff_ase.sort_unstable_by(|a, b| {
        b.significant
            .cmp(&a.significant)
            .then_with(|| a.combined_p.total_cmp(&b.combined_p))
            .then_with(|| a.chrom.cmp(&b.chrom))
            .then_with(|| a.pos.cmp(&b.pos))
            .then_with(|| a.alt_base.cmp(&b.alt_base))
    });

    // Aggregate replicate-averaged per-arm CNV Log2R and dominant states from `.cnv.arms.tsv`
    let mut ctrl_arm_lr: FxHashMap<String, Vec<f64>> = FxHashMap::default();
    let mut ctrl_arm_st: FxHashMap<String, Vec<String>> = FxHashMap::default();
    let mut case_arm_lr: FxHashMap<String, Vec<f64>> = FxHashMap::default();
    let mut case_arm_st: FxHashMap<String, Vec<String>> = FxHashMap::default();
    for r in &ctrl_reps {
        for a in &r.cnv_arms {
            ctrl_arm_lr.entry(a.arm_key.clone()).or_default().push(a.median_log2r);
            ctrl_arm_st.entry(a.arm_key.clone()).or_default().push(a.dominant_state.clone());
        }
    }
    for r in &case_reps {
        for a in &r.cnv_arms {
            case_arm_lr.entry(a.arm_key.clone()).or_default().push(a.median_log2r);
            case_arm_st.entry(a.arm_key.clone()).or_default().push(a.dominant_state.clone());
        }
    }

    let mut arm_loh: Vec<PosthocArmLohRow> = Vec::new();
    for auto_num in 1..=22u32 {
        for suffix in ['p', 'q'] {
            let arm = format!("{auto_num}{suffix}");
            let hets = arm_het_obs.get(&arm);
            let n_hets = hets.map_or(0, Vec::len);
            let c_lr = ctrl_arm_lr.get(&arm).filter(|v| !v.is_empty()).map(|v| {
                v.iter().sum::<f64>() / (v.len() as f64)
            });
            let t_lr = case_arm_lr.get(&arm).filter(|v| !v.is_empty()).map(|v| {
                v.iter().sum::<f64>() / (v.len() as f64)
            });
            if n_hets == 0 && c_lr.is_none() && t_lr.is_none() {
                continue;
            }
            let (med_ctrl, med_case, med_delta, frac_loh) = if let Some(v) = hets {
                let mut cb: Vec<f64> = v.iter().map(|x| x.0).collect();
                let mut tb: Vec<f64> = v.iter().map(|x| x.1).collect();
                let mut db: Vec<f64> = v.iter().map(|x| x.2).collect();
                let n_loh = v.iter().filter(|x| x.3).count();
                (
                    median_f64(&mut cb),
                    median_f64(&mut tb),
                    median_f64(&mut db),
                    (n_loh as f64) / (v.len() as f64),
                )
            } else {
                (0.5, 0.5, 0.0, 0.0)
            };
            let delta_lr = match (t_lr, c_lr) {
                (Some(t), Some(c)) => Some(t - c),
                _ => None,
            };
            let lr_val = delta_lr.unwrap_or(0.0);
            let status = if n_hets >= 5 && frac_loh >= 0.50 {
                if lr_val <= -0.25 {
                    "Acquired_Del_LOH"
                } else if lr_val >= 0.30 {
                    "Acquired_Gain_LOH"
                } else {
                    "Acquired_cnLOH"
                }
            } else if n_hets >= 5 && med_delta >= 0.12 && lr_val >= 0.25 {
                "Acquired_Gain_Imbalance"
            } else if delta_lr.is_some() && lr_val >= 0.35 && med_delta < 0.10 {
                "Acquired_Balanced_Gain"
            } else if delta_lr.is_some() && lr_val <= -0.35 {
                "Acquired_Loss"
            } else {
                "Unchanged"
            };
            let ctrl_dom = ctrl_arm_st
                .get(&arm)
                .map(|v| dominant_state_across_reps(v))
                .unwrap_or_else(|| "NA".to_owned());
            let case_dom = case_arm_st
                .get(&arm)
                .map(|v| dominant_state_across_reps(v))
                .unwrap_or_else(|| "NA".to_owned());
            arm_loh.push(PosthocArmLohRow {
                arm,
                ctrl_het_snps_tested: n_hets,
                median_ctrl_baf: med_ctrl,
                median_case_baf: med_case,
                median_delta_baf: med_delta,
                frac_loh_shift: frac_loh,
                ctrl_mean_log2r: c_lr,
                case_mean_log2r: t_lr,
                delta_log2r: delta_lr,
                ctrl_dominant_state: ctrl_dom,
                case_dominant_state: case_dom,
                status,
            });
        }
    }

    let replicates: Vec<ReplicateQcMeta> = case_reps
        .into_iter()
        .chain(ctrl_reps)
        .map(|r| r.meta)
        .collect();

    Ok(PosthocCompareResult {
        case_label: case_label.to_owned(),
        control_label: control_label.to_owned(),
        case_n,
        ctrl_n,
        min_case_reps,
        min_ctrl_reps,
        identity_status,
        min_pair_concordance: min_conc,
        max_pair_opp_hom_rate: max_opp,
        swapped_pairs,
        replicates,
        kinship,
        variants,
        fusions,
        arm_loh,
        diff_ase,
    })
}

// ---------------------------------------------------------------------------
// Deterministic Output Writers
// ---------------------------------------------------------------------------

/// Write post-hoc multi-replicate comparison QC summary (`<out>.compare.qc.tsv`).
pub fn write_posthoc_compare_qc_tsv(path: &Path, res: &PosthocCompareResult) -> Result<()> {
    let mut w = BufWriter::new(File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?);
    let count_cls = |cls: PosthocVariantClass| {
        res.variants.iter().filter(|v| v.class == cls).count()
    };
    let acq_fusions = res
        .fusions
        .iter()
        .filter(|f| f.compare_class == "Acquired_Fusion")
        .count();
    let lost_fusions = res
        .fusions
        .iter()
        .filter(|f| f.compare_class == "Lost_Fusion")
        .count();
    let altered_arms = res
        .arm_loh
        .iter()
        .filter(|a| a.status != "Unchanged")
        .count();
    let sig_ase = res.diff_ase.iter().filter(|s| s.significant).count();
    let case_samples: Vec<&str> = res
        .replicates
        .iter()
        .filter(|r| r.group == "Case")
        .map(|r| r.sample_name.as_str())
        .collect();
    let ctrl_samples: Vec<&str> = res
        .replicates
        .iter()
        .filter(|r| r.group == "Control")
        .map(|r| r.sample_name.as_str())
        .collect();
    let min_c = res
        .min_pair_concordance
        .map(|v| format!("{v:.4}"))
        .unwrap_or_else(|| "NA".to_owned());
    let max_o = res
        .max_pair_opp_hom_rate
        .map(|v| format!("{v:.4}"))
        .unwrap_or_else(|| "NA".to_owned());

    writeln!(w, "Metric\tValue")?;
    writeln!(w, "Mode\tPosthoc_Replicate_Compare")?;
    writeln!(w, "Case_Label\t{}", res.case_label)?;
    writeln!(w, "Control_Label\t{}", res.control_label)?;
    writeln!(w, "Case_Replicates\t{} ({})", res.case_n, case_samples.join(","))?;
    writeln!(w, "Control_Replicates\t{} ({})", res.ctrl_n, ctrl_samples.join(","))?;
    writeln!(w, "Min_Case_Reps_Threshold\t{}/{}", res.min_case_reps, res.case_n)?;
    writeln!(w, "Min_Control_Reps_Threshold\t{}/{}", res.min_ctrl_reps, res.ctrl_n)?;
    writeln!(w, "Identity_Status\t{}", res.identity_status)?;
    writeln!(w, "Kinship_Pairs_Tested\t{}", res.kinship.len())?;
    writeln!(w, "Flagged_Swap_Pairs\t{}", res.swapped_pairs)?;
    writeln!(w, "Min_Pair_Concordance\t{min_c}")?;
    writeln!(w, "Max_Pair_OppHom_Rate\t{max_o}")?;
    writeln!(w, "Putative_Acquired_Variants\t{}", count_cls(PosthocVariantClass::PutativeAcquired))?;
    writeln!(w, "Clonal_Expansion_Variants\t{}", count_cls(PosthocVariantClass::ClonalExpansion))?;
    writeln!(w, "Lost_or_Depleted_Variants\t{}", count_cls(PosthocVariantClass::LostOrDepleted))?;
    writeln!(w, "Control_Gene_Unexpressed_Variants\t{}", count_cls(PosthocVariantClass::ControlGeneUnexpressed))?;
    writeln!(w, "SingleRep_Case_Variants\t{}", count_cls(PosthocVariantClass::SingleRepCase))?;
    writeln!(w, "Shared_Variants\t{}", count_cls(PosthocVariantClass::Shared))?;
    writeln!(w, "Acquired_Fusions\t{acq_fusions}")?;
    writeln!(w, "Lost_Fusions\t{lost_fusions}")?;
    writeln!(w, "Altered_LOH_CNV_Arms\t{altered_arms}")?;
    writeln!(w, "Differential_ASE_SNPs\t{sig_ase}/{}", res.diff_ase.len())?;
    w.flush()?;
    Ok(())
}

/// Write all-pairs replicate kinship table (`<out>.compare.kinship.tsv`).
pub fn write_posthoc_compare_kinship_tsv(path: &Path, rows: &[PosthocKinshipRow]) -> Result<()> {
    let mut w = BufWriter::new(File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?);
    writeln!(
        w,
        "Sample_A\tGroup_A\tSample_B\tGroup_B\tShared_Sites\tConcordant_Sites\tConcordance\tHom_Both\tOpp_Hom\tOpp_Hom_Rate\tRelationship"
    )?;
    for r in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{:.4}\t{}",
            r.sample_a,
            r.group_a,
            r.sample_b,
            r.group_b,
            r.shared_sites,
            r.concordant_sites,
            r.concordance,
            r.hom_both,
            r.opp_hom,
            r.opp_hom_rate,
            r.relationship,
        )?;
    }
    w.flush()?;
    Ok(())
}

/// Write replicate-concordant Case-vs-Control variants (`<out>.compare.variants.tsv.gz`).
pub fn write_posthoc_compare_variants_tsv_gz(
    path: &Path,
    rows: &[PosthocVariantRow],
    compression: Compression,
) -> Result<()> {
    let f = File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BgzfWriter::new(BufWriter::new(f), compression);
    writeln!(
        w,
        "Chrom\tPos\tRef\tAlt\tType\tCompare_Class\tBest_Filter\tBest_Status\tCase_Reps_Pass\tCase_Reps_Any\tControl_Reps_Pass\tControl_Reps_Any\tCase_Mean_VAF\tCase_Present_Mean_VAF\tControl_Mean_VAF\tControl_Present_Mean_VAF\tDelta_VAF\tCase_Total_DP\tCase_Total_ALT\tControl_Total_DP\tControl_Total_ALT\tFisher_P\tQ_Value\tBest_QUAL\tGene\tTranscript\tConsequence\tProtein_Change\tNMD_Status\tHotspot\tgnomAD_AF\tCase_Gene_Mean_TPM\tControl_Gene_Mean_TPM"
    )?;
    for v in rows {
        let fp = v
            .fisher_p
            .map(|p| format!("{p:.3e}"))
            .unwrap_or_else(|| "NA".to_owned());
        let qv = v
            .q_value
            .map(|q| format!("{q:.3e}"))
            .unwrap_or_else(|| "NA".to_owned());
        let c_tpm = v
            .case_gene_mean_tpm
            .map(|t| format!("{t:.2}"))
            .unwrap_or_else(|| "NA".to_owned());
        let t_tpm = v
            .ctrl_gene_mean_tpm
            .map(|t| format!("{t:.2}"))
            .unwrap_or_else(|| "NA".to_owned());
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}/{}\t{}/{}\t{}/{}\t{}/{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:+.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            v.chrom,
            v.pos,
            v.ref_seq,
            v.alt_seq,
            v.var_type,
            v.class.as_str(),
            v.best_filter,
            v.best_status,
            v.case_reps_pass,
            v.case_n,
            v.case_reps_any,
            v.case_n,
            v.ctrl_reps_pass,
            v.ctrl_n,
            v.ctrl_reps_any,
            v.ctrl_n,
            v.case_mean_vaf,
            v.case_present_mean_vaf,
            v.ctrl_mean_vaf,
            v.ctrl_present_mean_vaf,
            v.delta_vaf,
            v.case_total_dp,
            v.case_total_alt,
            v.ctrl_total_dp,
            v.ctrl_total_alt,
            fp,
            qv,
            v.best_qual,
            if v.gene.is_empty() { "." } else { &v.gene },
            if v.transcript.is_empty() { "." } else { &v.transcript },
            if v.consequence.is_empty() { "." } else { &v.consequence },
            if v.protein_change.is_empty() { "." } else { &v.protein_change },
            v.nmd_status,
            v.hotspot,
            v.gnomad_af,
            c_tpm,
            t_tpm,
        )?;
    }
    w.finish()?;
    Ok(())
}

/// Write replicate-concordant Case-vs-Control fusions (`<out>.compare.fusions.tsv`).
pub fn write_posthoc_compare_fusions_tsv(path: &Path, rows: &[PosthocFusionRow]) -> Result<()> {
    let mut w = BufWriter::new(File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?);
    writeln!(
        w,
        "Gene_5p\tGene_3p\tChrom_5p\tBreakpoint_5p\tChrom_3p\tBreakpoint_3p\tCompare_Class\tCase_Reps_Pass\tCase_Reps_Any\tControl_Reps_Pass\tControl_Reps_Any\tCase_Mean_Split\tCase_Mean_Span\tControl_Mean_Split\tControl_Mean_Span\tReading_Frame\tBest_Confidence\tBest_Filter"
    )?;
    for f in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}/{}\t{}/{}\t{}/{}\t{}/{}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{}\t{}\t{}",
            f.gene_5p,
            f.gene_3p,
            f.chrom_5p,
            f.bp_5p,
            f.chrom_3p,
            f.bp_3p,
            f.compare_class,
            f.case_reps_pass,
            f.case_n,
            f.case_reps_any,
            f.case_n,
            f.ctrl_reps_pass,
            f.ctrl_n,
            f.ctrl_reps_any,
            f.ctrl_n,
            f.case_mean_split,
            f.case_mean_span,
            f.ctrl_mean_split,
            f.ctrl_mean_span,
            f.reading_frame,
            f.best_confidence,
            f.best_filter,
        )?;
    }
    w.flush()?;
    Ok(())
}

/// Write Control-anchored per-arm `Delta_BAF` & replicate-averaged CNV summary (`<out>.compare.loh.arms.tsv`).
pub fn write_posthoc_compare_loh_arms_tsv(path: &Path, rows: &[PosthocArmLohRow]) -> Result<()> {
    let mut w = BufWriter::new(File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?);
    writeln!(
        w,
        "Arm\tControl_Het_SNPs\tMedian_Control_BAF\tMedian_Case_BAF\tMedian_Delta_BAF\tFrac_LOH_Shift\tControl_Mean_Log2R\tCase_Mean_Log2R\tDelta_Log2R\tControl_Dominant_State\tCase_Dominant_State\tStatus"
    )?;
    for a in rows {
        let fmt_opt = |o: Option<f64>| {
            o.map(|v| format!("{v:+.4}"))
                .unwrap_or_else(|| "NA".to_owned())
        };
        writeln!(
            w,
            "{}\t{}\t{:.4}\t{:.4}\t{:+.4}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}",
            a.arm,
            a.ctrl_het_snps_tested,
            a.median_ctrl_baf,
            a.median_case_baf,
            a.median_delta_baf,
            a.frac_loh_shift,
            fmt_opt(a.ctrl_mean_log2r),
            fmt_opt(a.case_mean_log2r),
            fmt_opt(a.delta_log2r),
            a.ctrl_dominant_state,
            a.case_dominant_state,
            a.status,
        )?;
    }
    w.flush()?;
    Ok(())
}

/// Write replicate-aware differential ASE SNP table (`<out>.compare.ase.tsv.gz`).
pub fn write_posthoc_compare_ase_tsv_gz(
    path: &Path,
    rows: &[PosthocAseRow],
    compression: Compression,
) -> Result<()> {
    let f = File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BgzfWriter::new(BufWriter::new(f), compression);
    writeln!(
        w,
        "Chrom\tPos\tRef\tAlt\tGene_ID\tGene_Name\tControl_Reps\tCase_Reps\tControl_REF\tControl_ALT\tControl_Mean_AltFrac\tControl_SD_AltFrac\tCase_REF\tCase_ALT\tCase_Mean_AltFrac\tCase_SD_AltFrac\tDelta_AltFrac\tFisher_P\tRep_Welch_P\tCombined_P\tQ_Value\tSignificant\tMasked_Region"
    )?;
    for s in rows {
        let wp = s
            .rep_welch_p
            .map(|p| format!("{p:.3e}"))
            .unwrap_or_else(|| "NA".to_owned());
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{}\t{}\t{:.4}\t{:.4}\t{:+.4}\t{:.3e}\t{}\t{:.3e}\t{:.3e}\t{}\t{}",
            s.chrom,
            s.pos,
            s.ref_base,
            s.alt_base,
            s.gene_id,
            s.gene_name,
            s.ctrl_reps_tested,
            s.case_reps_tested,
            s.ctrl_total_ref,
            s.ctrl_total_alt,
            s.ctrl_mean_alt_frac,
            s.ctrl_sd_alt_frac,
            s.case_total_ref,
            s.case_total_alt,
            s.case_mean_alt_frac,
            s.case_sd_alt_frac,
            s.delta_alt_frac,
            s.fisher_p,
            wp,
            s.combined_p,
            s.q_value,
            s.significant,
            s.masked_region,
        )?;
    }
    w.finish()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::tempdir;

    fn write_bgzf(path: &Path, text: &str) {
        let f = File::create(path).unwrap();
        let mut w = BgzfWriter::new(BufWriter::new(f), Compression::fast());
        w.write_all(text.as_bytes()).unwrap();
        w.finish().unwrap();
    }

    #[test]
    fn posthoc_3v3_concordance_unexpressed_swap_loh_and_replicate_ase() {
        let dir = tempdir().unwrap();

        let make_rep = |name: &str,
                        is_case: bool,
                        rep_idx: usize,
                        swap_donor: bool,
                        use_langur_tpm: bool|
         -> PathBuf {
            let p = dir.path().join(name);
            // .qc.tsv
            std::fs::write(
                format!("{}.qc.tsv", p.display()),
                format!(
                    "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\n\
                     {name}\t1000000\t95.00\tNA\tXY_Male\t0.0000\tClean\tConfirmed_Match\tA-4573\tClean\n"
                ),
            )
            .unwrap();

            // .fp_sites.tsv.gz (20 shared sites; swap_donor flips all homozygotes)
            let mut fp = String::from("Chrom\tPos\tGT\tVAF\tDP\n");
            for i in 0..20u32 {
                let gt = if swap_donor {
                    if i % 2 == 0 { 2 } else { 0 }
                } else if i % 2 == 0 {
                    0
                } else {
                    2
                };
                let vaf = if gt == 0 { 0.0 } else { 1.0 };
                fp.push_str(&format!("1\t{}\t{gt}\t{vaf:.4}\t40\n", 10_000 + i * 1000));
            }
            write_bgzf(&PathBuf::from(format!("{}.fp_sites.tsv.gz", p.display())), &fp);

            // .variants.tsv.gz
            let mut vars = String::from(
                "Chrom\tPos\tRef\tAlt\tType\tDP\tAlt_Count\tVAF\tQUAL\tFilter\tStatus\tGene\tTranscript\tConsequence\tProtein_Change\tNMD_Sensitive\tNMD_Escape\tAlt_Fwd\tAlt_Rev\tMean_BQ\tMean_End_Dist\tUnique_Starts\tHomopolymer_Len\tOverlap_Gene_Tie\tgnomAD_AF\tREDIportal\tHotspot\n",
            );
            if is_case {
                // 1. Clonal acquired mutation in 3/3 Case reps in well-expressed GENE_EXPR (ctrl TPM = 25)
                vars.push_str("chr1\t5000\tC\tT\tSNV\t60\t30\t0.5000\t150.0\tPASS\tSomatic_Hotspot\tGENE_EXPR\tT1\tMissense\tp.R175H\tfalse\tNone\t15\t15\t35.0\t40.0\t20\t1\tfalse\t.\tNO\tKnown_Hotspot\n");
                // 2. Variant in 3/3 Case reps in Control-unexpressed gene GENE_OFF (ctrl TPM = 0.1)
                vars.push_str("chr1\t6000\tG\tA\tSNV\t40\t20\t0.5000\t120.0\tPASS\tUnclassified_Rare\tGENE_OFF\tT2\tMissense\tp.A10V\tfalse\tNone\t10\t10\t35.0\t40.0\t15\t1\tfalse\t.\tNO\t.\n");
                // 3. Single-replicate noise in rep 0 only
                if rep_idx == 0 {
                    vars.push_str("chr1\t7000\tA\tG\tSNV\t50\t10\t0.2000\t60.0\tPASS\tUnclassified_Rare\tGENE_EXPR\tT1\tSynonymous\tp.L1L\tfalse\tNone\t5\t5\t32.0\t30.0\t8\t1\tfalse\t.\tNO\t.\n");
                }
                // 4. Clonal expansion (55% VAF in Case vs 10% in Control)
                vars.push_str("chr1\t8000\tT\tC\tSNV\t100\t55\t0.5500\t200.0\tPASS\tUnclassified_Rare\tGENE_EXPR\tT1\tMissense\tp.D20G\tfalse\tNone\t27\t28\t35.0\t40.0\t30\t1\tfalse\t.\tNO\t.\n");
            } else {
                vars.push_str("chr1\t8000\tT\tC\tSNV\t100\t10\t0.1000\t50.0\tPASS\tUnclassified_Rare\tGENE_EXPR\tT1\tMissense\tp.D20G\tfalse\tNone\t5\t5\t35.0\t40.0\t8\t1\tfalse\t.\tNO\t.\n");
            }
            write_bgzf(&PathBuf::from(format!("{}.variants.tsv.gz", p.display())), &vars);

            // .fusions.tsv: acquired fusion in 3/3 Case reps
            let mut fus = String::from(
                "Gene_5p\tGene_3p\tChrom_5p\tBreakpoint_5p\tStrand_5p\tChrom_3p\tBreakpoint_3p\tStrand_3p\tSplit_Reads\tSplit_Unique_Starts\tSpanning_Pairs\tSpan_Unique_Starts\tMax_Min_Anchor\tExon_Boundary\tReading_Frame\tConfidence\tFilter\n",
            );
            if is_case {
                fus.push_str("EWSR1\tFLI1\tchr22\t29287000\t+\tchr11\t128805000\t+\t20\t15\t10\t8\t45\ttrue\tIn_Frame\tHigh\tPASS\n");
            }
            std::fs::write(format!("{}.fusions.tsv", p.display()), fus).unwrap();

            // .ase.snps.tsv.gz:
            //  - 6 SNPs on chr1p (< 123.4 Mb): Control ~0.50, Case ~0.95 -> Acquired_cnLOH on 1p + significant Delta_ASE
            //  - 1 noisy SNP on chr2q: Case reps [0.95, 0.50, 0.50] vs Control [0.50, 0.50, 0.50] -> Welch protects against single-rep outlier!
            let mut ase = String::from(
                "Chrom\tPos\tRef\tAlt\tGene_ID\tGene_Name\tRef_Count\tAlt_Count\tDP\tAlt_Frac\tLog2_Alt_Ref\tLRT\tPvalue\tFDR\tMasked_Region\n",
            );
            for k in 0..6u32 {
                let (rc, ac) = if is_case { (2, 38) } else { (20, 20) };
                ase.push_str(&format!(
                    "chr1\t{}\tA\tG\tENSG0001\tGENE_EXPR\t{rc}\t{ac}\t40\t{:.4}\t0.0\t10.0\t1e-3\t1e-2\t.\n",
                    1_000_000 + k * 100_000,
                    (ac as f64) / 40.0
                ));
            }
            let (nrc, nac) = if is_case && rep_idx == 0 {
                (2, 38)
            } else {
                (20, 20)
            };
            ase.push_str(&format!(
                "chr2\t150000000\tC\tT\tENSG0002\tGENE_OFF\t{nrc}\t{nac}\t40\t{:.4}\t0.0\t1.0\t0.5\t0.5\t.\n",
                (nac as f64) / 40.0
            ));
            write_bgzf(&PathBuf::from(format!("{}.ase.snps.tsv.gz", p.display())), &ase);

            // .cnv.arms.tsv
            let cnv = "Chrom\tArm\tDominant_State\tDominant_Frac\tNum_Genes\tMedian_Log2R\tNum_Het_SNPs\tNum_HomAlt_SNPs\tHet_Ratio\tMedian_Abs_BAF_Dev\tPost_Prob\n\
                       chr1\tp\tNeutral\t0.900\t50\t0.020\t6\t2\t0.7500\t0.0500\t0.9500\n";
            std::fs::write(format!("{}.cnv.arms.tsv", p.display()), cnv).unwrap();

            // Gene TPMs: test BOTH Langur `.gene.tpm.gz` (Gene_ID only, resolved via ase.snps alias) and Loris `.gene.tpm.tsv.gz`
            let ctrl_off_tpm = if is_case { 20.0 } else { 0.1 };
            if use_langur_tpm {
                write_bgzf(
                    &PathBuf::from(format!("{}.gene.tpm.gz", p.display())),
                    &format!("Gene\tTpM\tRead_Counts\nENSG0001\t25.0000\t500.0\nENSG0002\t{ctrl_off_tpm:.4}\t2.0\n"),
                );
            } else {
                write_bgzf(
                    &PathBuf::from(format!("{}.gene.tpm.tsv.gz", p.display())),
                    &format!("Gene_ID\tGene_Name\tChrom\tStrand\tCounts\tTPM\nENSG0001\tGENE_EXPR\tchr1\t+\t500.0\t25.0000\nENSG0002\tGENE_OFF\tchr2\t+\t2.0\t{ctrl_off_tpm:.4}\n"),
                );
            }
            p
        };

        let case_ps = vec![
            make_rep("R1", true, 0, false, true),
            make_rep("R2", true, 1, false, true),
            make_rep("R3", true, 2, false, true),
        ];
        let ctrl_ps = vec![
            make_rep("P1", false, 0, false, true),
            make_rep("P2", false, 1, false, true),
            make_rep("P3", false, 2, false, true),
        ];

        let res = compare_posthoc_replicates(
            "Resistant",
            &case_ps,
            "Parental",
            &ctrl_ps,
            &PosthocCompareConfig::default(),
        )
        .unwrap();

        assert_eq!(res.identity_status, "All_Same_Donor_Confirmed");
        assert_eq!(res.swapped_pairs, 0);
        assert_eq!(res.min_case_reps, 2);

        let find_v = |pos: u32| res.variants.iter().find(|v| v.pos == pos).unwrap();
        assert_eq!(find_v(5000).class, PosthocVariantClass::PutativeAcquired);
        assert_eq!(find_v(5000).case_reps_pass, 3);
        assert_eq!(find_v(5000).fisher_p, None);
        assert_eq!(find_v(5000).q_value, None);
        assert_eq!(find_v(6000).class, PosthocVariantClass::ControlGeneUnexpressed);
        assert_eq!(find_v(6000).q_value, None);
        assert_eq!(find_v(7000).class, PosthocVariantClass::SingleRepCase);
        assert_eq!(find_v(8000).class, PosthocVariantClass::ClonalExpansion);
        assert!(find_v(8000).fisher_p.is_some_and(|p| p < 1e-6));
        assert!(find_v(8000).q_value.is_some_and(|q| q < 1e-6));

        assert_eq!(res.fusions.len(), 1);
        assert_eq!(res.fusions[0].compare_class, "Acquired_Fusion");
        assert_eq!(res.fusions[0].case_reps_pass, 3);

        let arm1p = res.arm_loh.iter().find(|a| a.arm == "1p").unwrap();
        assert_eq!(arm1p.status, "Acquired_cnLOH");
        assert_eq!(arm1p.ctrl_het_snps_tested, 6);

        // All 6 consistent 1p SNPs must be significant; the single-rep outlier on chr2 must be damped by Welch
        let sig_chr1 = res
            .diff_ase
            .iter()
            .filter(|s| s.chrom == "chr1" && s.significant)
            .count();
        assert_eq!(sig_chr1, 6);
        let chr2_snp = res.diff_ase.iter().find(|s| s.chrom == "chr2").unwrap();
        assert!(!chr2_snp.significant, "Welch t-test must damp single-replicate ASE outlier: {chr2_snp:?}");

        // Verify swapped replicate triggers SAMPLE_SWAP_MISMATCH
        let swapped = make_rep("R3_SWAP", true, 2, true, false);
        let res_swap = compare_posthoc_replicates(
            "Resistant",
            &[case_ps[0].clone(), case_ps[1].clone(), swapped],
            "Parental",
            &ctrl_ps,
            &PosthocCompareConfig::default(),
        )
        .unwrap();
        assert_eq!(res_swap.identity_status, "SAMPLE_SWAP_MISMATCH");
        assert!(res_swap.swapped_pairs >= 5);
    }
}
