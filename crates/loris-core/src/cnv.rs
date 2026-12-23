//! Joint Log2-TPM + Exact 2-Component Beta-Binomial BAF HMM for arm-level/sub-arm CNVs
//! and copy-neutral LOH (cnLOH), plus a dedicated multi-gene focal amplicon detector.
//!
//! Key statistical safeguards for bulk RNA-seq:
//! 1. **3-tier diploid expression baseline:**
//!    - Tier 1 (`External`): matched normal or external diploid panel TPM table (`--cnv-baseline`).
//!    - Tier 2 (`CohortMedian`): cross-sample median TPM across a cohort (`>= 3` samples), filtering
//!      high-CV and housekeeping/immune clusters.
//!    - Tier 3 (`SingleSampleTumorOnly`): robust autosomal baseline with wide Student-t emission
//!      scale so BAF + LOH-depletion drives arm/sub-arm calls without false expression-only CNVs.
//! 2. **BAF-anchored diploid centering:** re-centers `log2R` on chromosome arms whose unmasked
//!    autosomal het-SNP BAF stays unimodal around `p0`, preventing aneuploidy-induced baseline drift.
//! 3. **Exact symmetric 2-component Beta-Binomial BAF likelihood on raw `(k, N)`:**
//!    `0.5 * BB(k | N, mu_s, rho) + 0.5 * BB(k | N, 1 - mu_s, rho)` (never folds empirical ratios),
//!    with per-gene SNP weight capping (`max_snps_per_gene`) and biological monoallelic masking
//!    (`Imprinted`, `HLA`, `Ig_TCR`, `ChrX_Clonal`).
//! 4. **Pure-tumor / cell-line clonal LOH support:** incorporates a calibrated `HomAlt` het-depletion
//!    term so 100%-pure clonal LOH arms (where germline het SNPs lose the minor allele completely)
//!    are cleanly identified as `cnLOH` or `HemDel` even without a matched normal or `.lann` panel.
//! 5. **Dedicated multi-gene focal amplicon detector:** catches `0.3–3 Mb` oncogene amplicons
//!    (e.g., `7p11.2 EGFR/SEC61G/LANCL2`, `2p24.3 MYCN/DDX1/NBAS`, `17q12 ERBB2/GRB7`) that are
//!    smaller than the `5 Mb / 10-gene` arm/sub-arm concordance filter.

use crate::ase::{find_clustered_and_editing_keys, AseResult};
use crate::error::{LorisError, Result};
use crate::fingerprint::ln_betabinom_pmf;
use crate::lann::format::{
    canonical_chrom, decode_base_2bit, LannBinding, MmapAnn, GNOMAD_FLAG_COMMON_BAF,
};
use crate::pileup::{unpack_genomic_key, AlleleObsStore, ProfileResult};
use flate2::read::MultiGzDecoder;
use langur_core::index::MmapIndex;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

/// 7-state joint Log2R + BAF CNV/cnLOH HMM states.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum CnvState {
    HomDel = 0,
    HemDel = 1,
    Neutral = 2,
    CnLoh = 3,
    Gain21 = 4,
    BalGain22 = 5,
    AmpHigh = 6,
}

impl CnvState {
    pub const COUNT: usize = 7;

    pub const ALL: [CnvState; Self::COUNT] = [
        CnvState::HomDel,
        CnvState::HemDel,
        CnvState::Neutral,
        CnvState::CnLoh,
        CnvState::Gain21,
        CnvState::BalGain22,
        CnvState::AmpHigh,
    ];

    pub fn as_str(self) -> &'static str {
        match self {
            Self::HomDel => "HomDel",
            Self::HemDel => "HemDel",
            Self::Neutral => "Neutral",
            Self::CnLoh => "cnLOH",
            Self::Gain21 => "Gain_2_1",
            Self::BalGain22 => "BalGain_2_2",
            Self::AmpHigh => "Amp_High",
        }
    }

    /// Expected log2 expression fold-change vs diploid `Neutral`.
    #[inline]
    pub fn expected_log2r(self) -> f64 {
        match self {
            Self::HomDel => -2.00,
            Self::HemDel => -0.65,
            Self::Neutral => 0.00,
            Self::CnLoh => 0.00,
            Self::Gain21 => 0.42,
            Self::BalGain22 => 0.75,
            Self::AmpHigh => 1.60,
        }
    }

    /// Expected major-allele BAF fraction `mu_s` in `[0.50, 0.95]`.
    #[inline]
    pub fn expected_baf_mu(self) -> f64 {
        match self {
            Self::HomDel => 0.90,
            Self::HemDel => 0.88,
            Self::Neutral => 0.50,
            Self::CnLoh => 0.88,
            Self::Gain21 => 0.67,
            Self::BalGain22 => 0.50,
            Self::AmpHigh => 0.84,
        }
    }

    /// Whether this state exhibits complete allelic loss (LOH) capable of depleting het SNPs
    /// into `HomAlt` calls in high-purity tumors / cell lines.
    #[inline]
    pub fn is_loh_state(self) -> bool {
        matches!(self, Self::HomDel | Self::HemDel | Self::CnLoh)
    }
}

/// How the diploid expression baseline was constructed.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum BaselineMode {
    External,
    CohortMedian,
    SingleSampleTumorOnly,
}

impl BaselineMode {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::External => "External",
            Self::CohortMedian => "CohortMedian",
            Self::SingleSampleTumorOnly => "SingleSampleTumorOnly",
        }
    }
}

/// Diploid gene expression baseline (`gene_id` -> baseline TPM).
#[derive(Clone, Debug)]
pub struct CnvBaseline {
    pub mode: BaselineMode,
    pub gene_tpm: FxHashMap<String, f64>,
}

impl CnvBaseline {
    /// Load a baseline TPM table from plain or `.gz` TSV.
    /// Accepts either 2-column (`Gene_ID \t TPM`) or Loris `.gene.tpm.tsv.gz` (6-column with `TPM` last).
    pub fn from_tsv(path: &Path) -> Result<Self> {
        let f = File::open(path)?;
        let mut head = [0u8; 2];
        let mut r_check = BufReader::new(f);
        let n = r_check.read(&mut head)?;
        drop(r_check);
        let is_gz = n >= 2 && head == [0x1f, 0x8b];
        let f2 = File::open(path)?;
        let reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::new(MultiGzDecoder::new(f2)))
        } else {
            Box::new(BufReader::new(f2))
        };

        let mut map: FxHashMap<String, f64> = FxHashMap::default();
        let mut tpm_col_idx: Option<usize> = None;

        for line_res in reader.lines() {
            let line = line_res?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() < 2 {
                continue;
            }
            if tpm_col_idx.is_none()
                && (cols[0].eq_ignore_ascii_case("gene_id") || cols[0].eq_ignore_ascii_case("gene"))
            {
                tpm_col_idx = cols
                    .iter()
                    .position(|c| c.eq_ignore_ascii_case("tpm") || c.eq_ignore_ascii_case("median_tpm"))
                    .or(Some(cols.len() - 1));
                continue;
            }
            let ci = tpm_col_idx.unwrap_or(cols.len() - 1);
            if let Some(tok) = cols.get(ci) {
                if let Ok(v) = tok.parse::<f64>() {
                    if v.is_finite() && v >= 0.0 {
                        map.insert(cols[0].to_owned(), v);
                    }
                }
            }
        }
        if map.is_empty() {
            return Err(LorisError::Parse(format!(
                "no valid Gene_ID/TPM rows found in baseline file {}",
                path.display()
            )));
        }
        Ok(Self {
            mode: BaselineMode::External,
            gene_tpm: map,
        })
    }

    /// Build a matched-control gene TPM baseline directly from one control sample's VBEM TPMs
    /// (e.g., matched diploid normal or parental cancer cell line for `loris compare`).
    pub fn from_control_tpms(idx: &MmapIndex, control_tpms: &[f64]) -> Self {
        let mut map: FxHashMap<String, f64> = FxHashMap::default();
        for (gid, g) in idx.genes().iter().enumerate() {
            if let Some(&tpm) = control_tpms.get(gid) {
                if tpm.is_finite() && tpm >= 0.0 {
                    map.insert(idx.get_str(g.gene_id).to_owned(), tpm);
                }
            }
        }
        Self {
            mode: BaselineMode::External,
            gene_tpm: map,
        }
    }

    /// Build a cohort-median diploid baseline from `>= 3` sample TPM vectors aligned to `.lidx` genes.
    /// Automatically filters genes with extreme cross-sample variability (`CV > 2.0`) or low expression.
    pub fn from_cohort_tpms(idx: &MmapIndex, sample_tpms: &[Vec<f64>]) -> Option<Self> {
        if sample_tpms.len() < 3 {
            return None;
        }
        let mut map: FxHashMap<String, f64> = FxHashMap::default();
        let mut vals = Vec::with_capacity(sample_tpms.len());

        for (gid, g) in idx.genes().iter().enumerate() {
            let gname = idx.get_str(g.gene_name);
            if is_housekeeping_or_immune_gene(gname) {
                continue;
            }
            vals.clear();
            for s in sample_tpms {
                if gid < s.len() && s[gid].is_finite() {
                    vals.push(s[gid]);
                }
            }
            if vals.len() < 3 {
                continue;
            }
            let med = median_f64(&mut vals);
            if med < 0.5 {
                continue;
            }
            let mean = vals.iter().sum::<f64>() / (vals.len() as f64);
            let var = vals
                .iter()
                .map(|v| (v - mean) * (v - mean))
                .sum::<f64>()
                / (vals.len() as f64);
            let cv = var.sqrt() / mean.max(1e-6);
            if cv <= 2.0 {
                map.insert(idx.get_str(g.gene_id).to_owned(), med);
            }
        }
        if map.is_empty() {
            None
        } else {
            Some(Self {
                mode: BaselineMode::CohortMedian,
                gene_tpm: map,
            })
        }
    }

    /// Build a cohort-median diploid TPM baseline directly from `(gene_id, gene_name, tpms)`
    /// entries loaded from `.gene.tpm.tsv.gz` files (no `.lidx` required; identical housekeeping,
    /// `median >= 0.5`, and `CV <= 2.0` filtering as `from_cohort_tpms`).
    pub fn from_named_cohort_tpms(entries: &[(String, String, Vec<f64>)]) -> Option<Self> {
        let mut map: FxHashMap<String, f64> = FxHashMap::default();
        let mut vals = Vec::new();
        for (gene_id, gene_name, tpms) in entries {
            if is_housekeeping_or_immune_gene(gene_name) {
                continue;
            }
            vals.clear();
            vals.extend(tpms.iter().copied().filter(|v| v.is_finite()));
            if vals.len() < 3 {
                continue;
            }
            let med = median_f64(&mut vals);
            if med < 0.5 {
                continue;
            }
            let mean = vals.iter().sum::<f64>() / (vals.len() as f64);
            let var = vals
                .iter()
                .map(|v| (v - mean) * (v - mean))
                .sum::<f64>()
                / (vals.len() as f64);
            let cv = var.sqrt() / mean.max(1e-6);
            if cv <= 2.0 {
                map.insert(gene_id.clone(), med);
            }
        }
        if map.is_empty() {
            None
        } else {
            Some(Self {
                mode: BaselineMode::CohortMedian,
                gene_tpm: map,
            })
        }
    }
}

/// Configuration for the Joint Log2-TPM + BAF CNV/cnLOH HMM and focal amplicon detector.
#[derive(Clone, Debug)]
pub struct CnvConfig {
    /// Minimum baseline (or sample in tumor-only mode) TPM to include a gene in expression modeling (default `1.0`).
    pub min_tpm: f64,
    /// Pseudocount added before log2 ratio calculation (default `1.0`).
    pub pseudocount: f64,
    /// Minimum read depth for a SNP to contribute BAF / LOH-depletion evidence (default `15`).
    pub min_baf_dp: u32,
    /// Maximum effective SNP weight per gene so one SNP-dense gene cannot dominate neighbors (default `4.0`).
    pub max_snps_per_gene: f64,
    /// Per-gene HMM state transition probability (default `1e-4`).
    pub transition_prob: f64,
    /// Minimum contiguous genes for reporting an arm/sub-arm CNV segment (default `10`).
    pub min_seg_genes: usize,
    /// Minimum genomic span (bp) for reporting an arm/sub-arm CNV segment (default `5_000_000`).
    pub min_seg_span_bp: u32,
    /// Student-t degrees of freedom for heavy-tailed expression emission (default `5.0`).
    pub expr_student_df: f64,
    /// Minimum number of het SNPs on an arm to anchor diploid `log2R` centering (default `8`).
    pub min_arm_anchor_snps: usize,
    /// Maximum distance (bp) to merge adjacent elevated genes into one focal amplicon cluster (default `2_500_000`).
    pub amplicon_merge_dist_bp: u32,
    /// Minimum genes in a focal amplicon cluster (default `2` when peak is extreme, `3` otherwise).
    pub amplicon_min_genes: usize,
    /// Minimum robust peak `z_expr` to report a focal amplicon (default `3.8`).
    pub amplicon_min_peak_z: f64,
    /// Minimum per-gene `z_expr` to join a focal amplicon cluster (default `2.0`).
    pub amplicon_gene_z: f64,
    /// Optional inferred genetic sex (`Some(true)` = XY male hemizygous `chrX`,
    /// `Some(false)` = XX female, `None` = infer conservatively from `chrX` het density).
    pub inferred_sex_male: Option<bool>,
}

impl Default for CnvConfig {
    fn default() -> Self {
        Self {
            min_tpm: 1.0,
            pseudocount: 1.0,
            min_baf_dp: 15,
            max_snps_per_gene: 4.0,
            transition_prob: 1e-4,
            min_seg_genes: 10,
            min_seg_span_bp: 5_000_000,
            expr_student_df: 5.0,
            min_arm_anchor_snps: 8,
            amplicon_merge_dist_bp: 2_500_000,
            amplicon_min_genes: 2,
            amplicon_min_peak_z: 3.8,
            amplicon_gene_z: 2.0,
            inferred_sex_male: None,
        }
    }
}

/// One decoded CNV/cnLOH segment.
#[derive(Clone, Debug)]
pub struct CnvSegment {
    pub chrom: String,
    pub arm: String,
    pub start: u32,
    pub end: u32,
    pub span_bp: u32,
    pub state: CnvState,
    pub num_genes: usize,
    pub median_log2r: f64,
    pub num_het_snps: usize,
    pub num_hom_alt_snps: usize,
    pub median_abs_baf_dev: f64,
    pub post_prob: f64,
}

/// Chromosome-arm summary row.
#[derive(Clone, Debug)]
pub struct CnvArmSummary {
    pub chrom: String,
    pub arm: String,
    pub dominant_state: CnvState,
    pub dominant_frac: f64,
    pub num_genes: usize,
    pub median_log2r: f64,
    pub num_het_snps: usize,
    pub num_hom_alt_snps: usize,
    pub het_ratio: f64,
    pub median_abs_baf_dev: f64,
    pub post_prob: f64,
}

/// Detected multi-gene focal amplicon cluster.
#[derive(Clone, Debug)]
pub struct FocalAmplicon {
    pub chrom: String,
    pub arm: String,
    pub start: u32,
    pub end: u32,
    pub span_bp: u32,
    pub num_genes: usize,
    pub lead_gene: String,
    pub lead_tpm: f64,
    pub peak_z: f64,
    pub mean_z: f64,
    pub median_log2r: f64,
    pub num_het_snps: usize,
    pub median_abs_baf_dev: f64,
    pub genes: Vec<String>,
    pub tier: String,
}

/// Complete CNV / cnLOH + focal amplicon profiling result.
#[derive(Clone, Debug)]
pub struct CnvResult {
    pub baseline_mode: BaselineMode,
    pub diploid_anchor_shift: f64,
    pub expr_sigma: f64,
    pub baf_null_p0: f64,
    pub baf_rho: f64,
    pub sample_het_ratio: f64,
    pub segments: Vec<CnvSegment>,
    pub arms: Vec<CnvArmSummary>,
    pub amplicons: Vec<FocalAmplicon>,
}

/// Standard GRCh38 `chrX` centromere midpoint (1-based).
const GRCH38_CHRX_CENTROMERE: u32 = 60_600_000;

/// Standard GRCh38 autosomal centromere midpoints (1-based), backed by `genomics_qc::sex::grch38_centromere`.
pub(crate) fn grch38_centromere(autosome_num: u32) -> Option<u32> {
    if !(1..=22).contains(&autosome_num) {
        return None;
    }
    let pos = genomics_qc::sex::grch38_centromere(&autosome_num.to_string());
    (pos > 0).then_some(pos)
}

/// Built-in GRCh38 biological monoallelic / polymorphic mask label (used even when no `.lann` is provided).
pub(crate) fn builtin_masked_loci_label(canon_chrom: &str, pos: u32) -> Option<&'static str> {
    const REGIONS: &[(&str, u32, u32, &str)] = &[
        ("2", 88_857_361, 90_235_368, "IGK"),
        ("6", 28_510_120, 33_480_577, "HLA_6p21"),
        ("6", 143_900_000, 144_200_000, "PLAGL1_6q24"),
        ("7", 38_240_024, 38_368_055, "TRG"),
        ("7", 130_400_000, 130_700_000, "MEST_7q32"),
        ("7", 142_299_011, 142_813_287, "TRB"),
        ("11", 1_900_000, 3_000_000, "H19_IGF2_KCNQ1_11p15"),
        ("14", 21_621_904, 22_552_132, "TRA_TRD"),
        ("14", 100_600_000, 101_200_000, "DLK1_MEG3_14q32"),
        ("14", 105_586_437, 106_879_844, "IGH"),
        ("15", 23_500_000, 25_800_000, "SNRPN_UBE3A_15q11_13"),
        ("20", 58_800_000, 59_000_000, "GNAS_20q13"),
        ("22", 22_026_076, 22_922_913, "IGL"),
    ];
    REGIONS
        .iter()
        .find(|&&(ch, s, e, _)| ch == canon_chrom && pos >= s && pos <= e)
        .map(|&(_, _, _, lbl)| lbl)
}

#[inline]
fn is_builtin_masked_loci(canon_chrom: &str, pos: u32) -> bool {
    builtin_masked_loci_label(canon_chrom, pos).is_some()
}

/// Filter tandem housekeeping / immune / histone / rRNA / translation clusters that create false focal amplicons.
fn is_housekeeping_or_immune_gene(gene_name: &str) -> bool {
    let g = gene_name.to_ascii_uppercase();
    g.starts_with("RPL")
        || g.starts_with("RPS")
        || g.starts_with("MRPL")
        || g.starts_with("MRPS")
        || g.starts_with("MT-")
        || g.starts_with("HLA-")
        || g.starts_with("IGH")
        || g.starts_with("IGK")
        || g.starts_with("IGL")
        || g.starts_with("TRAV")
        || g.starts_with("TRBV")
        || g.starts_with("TRGV")
        || g.starts_with("TRDV")
        || g.starts_with("HIST")
        || g.starts_with("H1-")
        || g.starts_with("H2A")
        || g.starts_with("H2B")
        || g.starts_with("H3C")
        || g.starts_with("H4C")
        || g.starts_with("SNOR")
        || g.starts_with("RNU")
        || g.starts_with("RN7")
        || g.starts_with("RNA5-8S")
        || g.starts_with("5_8S_RRNA")
        || g.starts_with("MT1")
        || g.starts_with("MT2A")
        || g.starts_with("KRT")
        || g.starts_with("EEF1")
        || g.starts_with("TMSB")
        || matches!(
            g.as_str(),
            "ACTB"
                | "ACTG1"
                | "GAPDH"
                | "GAPDH-AS1"
                | "B2M"
                | "TPT1"
                | "FTH1"
                | "FTL"
                | "UBA52"
                | "PPIA"
                | "RACK1"
                | "MALAT1"
                | "NEAT1"
                | "OAZ1"
                | "EEF2"
                | "PFN1"
                | "CD74"
        )
}

#[derive(Clone, Debug)]
struct GeneObs {
    chrom_id: u32,
    chrom_name: String,
    arm: String,
    is_chrx: bool,
    start: u32,
    end: u32,
    mid: u32,
    gene_name: String,
    tpm: f64,
    has_expr: bool,
    log2r: f64,
    /// Expression log2R for focal amplicon detection (also captures de-novo oncogene
    /// amplification where `ref_tpm < min_tpm` in normal tissue but `tpm >= 15.0` in tumor, e.g. `MYCN`).
    amp_log2r: Option<f64>,
    /// Unmasked biallelic het SNPs `(alt_count, total_dp, in_hom_domain)` inside this gene.
    /// `in_hom_domain` is `true` iff this SNP satisfies the same population-DB gate as `hom_alt_snps`
    /// (`!has_gnomad_db || is_confirmed_common_snp`), keeping `Het / (Het + HomAlt)` LOH ratios
    /// mathematically symmetric even when `.gann` carries exome-only gnomAD SNPs (excluding 3'-UTRs).
    het_snps: Vec<(u32, u32, bool)>,
    /// Count of high-confidence `HomAlt` SNPs (`VAF > 0.96`, `DP >= 20`, `unique_starts >= 3`) inside this gene.
    hom_alt_snps: usize,
    is_masked_cluster: bool,
}

#[inline]
fn median_f64(vals: &mut [f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_by(|a, b| a.total_cmp(b));
    let n = vals.len();
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    }
}

#[inline]
fn mad_sigma(vals: &[f64], med: f64) -> f64 {
    if vals.len() < 4 {
        return 1.0;
    }
    let mut devs: Vec<f64> = vals.iter().map(|v| (v - med).abs()).collect();
    let mad = median_f64(&mut devs);
    (1.4826 * mad).max(1e-3)
}

#[inline]
fn logsumexp2(a: f64, b: f64) -> f64 {
    let m = a.max(b);
    if !m.is_finite() {
        return m;
    }
    m + ((a - m).exp() + (b - m).exp()).ln()
}

#[inline]
fn logsumexp_slice(xs: &[f64]) -> f64 {
    let m = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !m.is_finite() {
        return m;
    }
    let s: f64 = xs.iter().map(|&x| (x - m).exp()).sum();
    m + s.ln()
}

/// Exact symmetric 2-component Beta-Binomial BAF log-likelihood for one SNP `(k, n)` under state `st`,
/// mixed with a small uniform biological-ASE outlier floor (`eps = 0.06`) so the 5–15% of genes on a
/// diploid arm exhibiting real cis-ASE / random monoallelic expression cannot pull `Neutral` into
/// `Gain_2_1` via tail likelihoods (same robust mixture principle as ASCAT/FACETS).
#[inline]
fn baf_snp_loglik(k: u32, n: u32, st: CnvState, p0: f64, rho: f64) -> f64 {
    const ASE_OUTLIER_EPS: f64 = 0.06;
    let bias = p0 - 0.5;
    let mu = st.expected_baf_mu();
    let bb_ll = if (mu - 0.5).abs() < 1e-6 {
        ln_betabinom_pmf(k, n, (0.5 + bias).clamp(0.02, 0.98), rho)
    } else {
        let p_hi = (mu + bias).clamp(0.02, 0.98);
        let p_lo = ((1.0 - mu) + bias).clamp(0.02, 0.98);
        let ll_hi = ln_betabinom_pmf(k, n, p_hi, rho);
        let ll_lo = ln_betabinom_pmf(k, n, p_lo, rho);
        logsumexp2(ll_hi, ll_lo) - std::f64::consts::LN_2
    };
    let unif_ll = -((n as f64) + 1.0).ln();
    logsumexp2((1.0 - ASE_OUTLIER_EPS).ln() + bb_ll, ASE_OUTLIER_EPS.ln() + unif_ll)
}

/// Heavy-tailed Student-t log-density (up to constant independent of state `mu`).
#[inline]
fn student_t_loglik(x: f64, mu: f64, sigma: f64, df: f64) -> f64 {
    let z = (x - mu) / sigma.max(1e-3);
    -0.5 * (df + 1.0) * (1.0 + (z * z) / df).ln()
}

/// Run Joint Log2-TPM + Exact 2-Component Beta-Binomial BAF HMM and Multi-Gene Focal Amplicon detection.
pub fn call_cnv_and_amplicons<A: AlleleObsStore>(
    idx: &MmapIndex,
    profile: &ProfileResult<A>,
    ase: Option<&AseResult>,
    ann: Option<&MmapAnn>,
    binding: Option<&LannBinding>,
    baseline: Option<&CnvBaseline>,
    cfg: &CnvConfig,
) -> CnvResult {
    let chroms = idx.chroms();
    let genes = idx.genes();

    // Determine whether this index uses standard human autosomes (`chr1..chr22`) or synthetic contigs
    let has_human_autosomes = chroms.iter().any(|c| {
        canonical_chrom(idx.get_str(c.name))
            .parse::<u32>()
            .is_ok_and(|n| (1..=22).contains(&n))
    });

    let baseline_mode = baseline
        .map(|b| b.mode)
        .unwrap_or(BaselineMode::SingleSampleTumorOnly);

    // 1. Collect per-gene observations on included autosomal chromosomes + sex-aware chrX (for AR/Xq12 amps)
    let mut gene_obs: Vec<GeneObs> = Vec::new();
    let mut gene_by_chrom: FxHashMap<u32, Vec<(u32, u32, usize)>> = FxHashMap::default();

    for (gid, g) in genes.iter().enumerate() {
        let cname = idx.get_str(chroms[g.chrom_id as usize].name);
        let canon = canonical_chrom(cname);
        let auto_num = canon.parse::<u32>().ok().filter(|&n| (1..=22).contains(&n));
        let is_chrx = canon == "X";

        if has_human_autosomes {
            if auto_num.is_none() && !is_chrx {
                continue;
            }
        } else if canon == "Y" || canon == "M" || canon == "MT" {
            continue;
        }

        let start = g.genomic_start;
        let end = g.genomic_end.max(start);
        let mid = start.saturating_add(end.saturating_sub(start) / 2);
        let arm = if let Some(n) = auto_num {
            if let Some(cen) = grch38_centromere(n) {
                if mid < cen {
                    format!("{n}p")
                } else {
                    format!("{n}q")
                }
            } else {
                format!("{n}q")
            }
        } else if is_chrx {
            let cen = {
                let c = genomics_qc::sex::grch38_centromere("X");
                if c > 0 { c } else { GRCH38_CHRX_CENTROMERE }
            };
            if mid < cen {
                "Xp".to_owned()
            } else {
                "Xq".to_owned()
            }
        } else {
            format!("{canon}_arm")
        };

        let gene_id_str = idx.get_str(g.gene_id);
        let gene_name = idx.get_str(g.gene_name).to_owned();
        let tpm = profile.vbem.gene_tpm.get(gid).copied().unwrap_or(0.0);
        let is_masked_cluster = is_housekeeping_or_immune_gene(&gene_name);

        let (has_expr, raw_log2r, amp_log2r) = match baseline {
            Some(base) => {
                let ref_tpm = base.gene_tpm.get(gene_id_str).copied().unwrap_or(0.0);
                if ref_tpm >= cfg.min_tpm && !is_masked_cluster {
                    let lr = ((tpm + cfg.pseudocount) / (ref_tpm + cfg.pseudocount))
                        .log2()
                        .clamp(-4.0, 6.0);
                    (true, lr, Some(lr))
                } else if tpm >= 15.0 && !is_masked_cluster {
                    let lr = ((tpm + cfg.pseudocount) / (ref_tpm + cfg.pseudocount))
                        .log2()
                        .clamp(-4.0, 6.0);
                    (false, 0.0, Some(lr))
                } else {
                    (false, 0.0, None)
                }
            }
            None => {
                if tpm >= cfg.min_tpm && !is_masked_cluster {
                    let lr = (tpm + cfg.pseudocount).log2();
                    (true, lr, Some(lr))
                } else {
                    (false, 0.0, None)
                }
            }
        };

        let idx_out = gene_obs.len();
        gene_obs.push(GeneObs {
            chrom_id: g.chrom_id,
            chrom_name: cname.to_owned(),
            arm,
            is_chrx,
            start,
            end,
            mid,
            gene_name,
            tpm,
            has_expr,
            log2r: raw_log2r,
            amp_log2r,
            het_snps: Vec::new(),
            hom_alt_snps: 0,
            is_masked_cluster,
        });
        gene_by_chrom
            .entry(g.chrom_id)
            .or_default()
            .push((start, end, idx_out));
    }

    let mut gene_pmax_by_chrom: FxHashMap<u32, Vec<u32>> = FxHashMap::default();
    for (&cid, list) in &mut gene_by_chrom {
        list.sort_by_key(|&(s, e, _)| (s, e));
        let mut pmax = Vec::with_capacity(list.len());
        let mut cur = 0u32;
        for &(_, e, _) in list.iter() {
            cur = cur.max(e);
            pmax.push(cur);
        }
        gene_pmax_by_chrom.insert(cid, pmax);
    }

    // 2. Attach unmasked autosomal het SNPs and high-confidence HomAlt SNPs to covering genes
    // Filter out clustered repeat/hyper-editing artifacts and ADAR1 A>G/T>C editing clusters.
    let (clustered_35bp, adar_150bp) = find_clustered_and_editing_keys(idx, profile);
    let has_gnomad_db = ann.is_some_and(|a| !a.gnomad_snps().is_empty());
    let mut total_common_het_snps = 0usize;
    let mut total_hom_alt_snps = 0usize;
    let mut baf_site_dps: Vec<u32> = Vec::new();

    profile.allele_obs.for_each_summary(2, |gkey, obs| {
        if clustered_35bp.contains(&gkey) {
            return;
        }
        let (cid, pos) = unpack_genomic_key(gkey);
        let Some(cgenes) = gene_by_chrom.get(&cid) else {
            return;
        };
        let cname = idx.get_str(chroms[cid as usize].name);
        let canon = canonical_chrom(cname);

        // Mask biological monoallelic regions (both `.lann` and built-in GRCh38)
        if is_builtin_masked_loci(&canon, pos) {
            return;
        }

        let best_cnt = obs.best_cnt;
        let tot_alt = obs.tot_alt;
        if obs.overlapping_gene_obs > 0 && obs.overlapping_gene_obs * 2 >= tot_alt {
            return;
        }
        let alt_b = decode_base_2bit(obs.best_b);
        let mut is_confirmed_common_snp = false;
        if let (Some(a), Some(b)) = (ann, binding) {
            if let Some(aid) = b.lidx_to_ann_chrom.get(cid as usize).copied().flatten() {
                if a.lookup_masked_region(aid, pos).is_some() {
                    return;
                }
                if a.lookup_redi(aid, pos, alt_b).is_some() {
                    return;
                }
                if let Some(gs) = a.lookup_gnomad(aid, pos, alt_b) {
                    if (gs.alleles_flags & GNOMAD_FLAG_COMMON_BAF) != 0 {
                        is_confirmed_common_snp = true;
                    }
                }
            }
        }
        if !is_confirmed_common_snp && adar_150bp.contains(&gkey) {
            return;
        }

        let dp = profile.depths.genomic_depth(idx, cid, pos).max(tot_alt);
        if dp < cfg.min_baf_dp || best_cnt > dp {
            return;
        }
        let mean_bq = (obs.best_bq_sum as f64) / (best_cnt as f64);
        let mean_end = (obs.best_end_dist_sum as f64) / (best_cnt as f64);
        if mean_bq < 25.0 || mean_end < 8.0 || obs.best_uniq_starts < 2 {
            return;
        }

        // Find covering gene on this chromosome via O(log N) prefix-max-end interval search
        // (handles mega-genes containing >16 nested lncRNAs/pseudogenes without dropping SNPs).
        let mut target_gene: Option<usize> = None;
        let hi_idx = cgenes.partition_point(|&(s, _, _)| s <= pos);
        let lo_idx = gene_pmax_by_chrom
            .get(&cid)
            .map(|pm| pm.partition_point(|&me| me < pos))
            .unwrap_or(0);
        if lo_idx < hi_idx {
            for &(s, e, gi) in cgenes[lo_idx..hi_idx].iter().rev() {
                if pos >= s && pos <= e {
                    target_gene = Some(gi);
                    break;
                }
            }
        }
        let Some(gi) = target_gene else {
            return;
        };
        if gene_obs[gi].is_masked_cluster {
            return;
        }

        let ref_cnt = dp.saturating_sub(tot_alt);
        let biallelic_dp = ref_cnt.saturating_add(best_cnt);
        if biallelic_dp < cfg.min_baf_dp {
            return;
        }
        let vaf = (best_cnt as f64) / (biallelic_dp as f64);
        let total_vaf = (best_cnt as f64) / (dp as f64);

        let in_hom_domain = !has_gnomad_db || is_confirmed_common_snp;
        let is_het = if is_confirmed_common_snp {
            ref_cnt >= 2 && (0.03..=0.97).contains(&vaf)
        } else {
            ref_cnt >= 4 && best_cnt >= 4 && (0.09..=0.91).contains(&vaf)
        };
        if is_het {
            gene_obs[gi].het_snps.push((best_cnt, biallelic_dp, in_hom_domain));
            if !gene_obs[gi].is_chrx {
                if in_hom_domain {
                    total_common_het_snps += 1;
                }
                baf_site_dps.push(biallelic_dp);
            }
        } else if total_vaf >= 0.96
            && ref_cnt <= 1
            && tot_alt.saturating_sub(best_cnt) <= 1
            && dp >= 20
            && obs.best_uniq_starts >= 3
            && in_hom_domain
        {
            gene_obs[gi].hom_alt_snps += 1;
            if !gene_obs[gi].is_chrx {
                total_hom_alt_snps += 1;
                baf_site_dps.push(dp);
            }
        }
    });

    let med_baf_dp: u32 = if baf_site_dps.is_empty() {
        30
    } else {
        baf_site_dps.sort_unstable();
        baf_site_dps[baf_site_dps.len() / 2]
    };

    // Extract calibrated `(p0, rho)` from ASE (or sane defaults)
    let baf_null_p0 = ase.map(|a| a.null_alt_frac).unwrap_or(0.495).clamp(0.45, 0.55);
    let mut baf_rho = ase.map(|a| a.estimated_rho).unwrap_or(0.025).clamp(0.010, 0.15);
    let sample_het_ratio = if total_common_het_snps + total_hom_alt_snps > 0 {
        (total_common_het_snps as f64) / ((total_common_het_snps + total_hom_alt_snps) as f64)
    } else {
        0.5
    };

    // 3. Initial median centering of `log2R` strictly across expressed AUTOSOMAL genes
    let mut all_expr_vals: Vec<f64> = gene_obs
        .iter()
        .filter(|g| g.has_expr && !g.is_chrx)
        .map(|g| g.log2r)
        .collect();
    if all_expr_vals.is_empty() {
        all_expr_vals = gene_obs
            .iter()
            .filter(|g| g.has_expr)
            .map(|g| g.log2r)
            .collect();
    }
    let global_med = median_f64(&mut all_expr_vals);
    for g in &mut gene_obs {
        if g.has_expr {
            g.log2r -= global_med;
        }
        if let Some(ref mut alr) = g.amp_log2r {
            *alr -= global_med;
        }
    }

    // 4. BAF-anchored diploid re-centering & empirical CNV BAF dispersion calibration:
    // Group genes by chromosome arm first so we can identify balanced diploid autosomal arms without
    // letting a single gene-dense outlier arm (e.g. chr19p) or sex-biased chrX anchor the genome.
    let mut arm_groups: FxHashMap<(u32, String), Vec<usize>> = FxHashMap::default();
    for (gi, g) in gene_obs.iter().enumerate() {
        arm_groups
            .entry((g.chrom_id, g.arm.clone()))
            .or_default()
            .push(gi);
    }
    for list in arm_groups.values_mut() {
        list.sort_by_key(|&gi| (gene_obs[gi].mid, gene_obs[gi].start));
    }

    struct ArmBafSummary {
        key: (u32, String),
        med_dev: f64,
        non_loh: bool,
        n_het: usize,
        n_hom: usize,
    }
    let mut arm_baf_summaries: Vec<ArmBafSummary> = Vec::with_capacity(arm_groups.len());
    for (key, idxs) in &arm_groups {
        if idxs.first().is_some_and(|&gi| gene_obs[gi].is_chrx) {
            continue;
        }
        let mut devs: Vec<f64> = Vec::new();
        let mut arm_common_het = 0usize;
        let mut arm_hom_alt = 0usize;
        for &gi in idxs {
            for &(k, n, in_hom_dom) in &gene_obs[gi].het_snps {
                devs.push(((k as f64) / (n as f64) - baf_null_p0).abs());
                if in_hom_dom {
                    arm_common_het += 1;
                }
            }
            arm_hom_alt += gene_obs[gi].hom_alt_snps;
        }
        let arm_het_ratio = if arm_common_het + arm_hom_alt > 0 {
            (arm_common_het as f64) / ((arm_common_het + arm_hom_alt) as f64)
        } else {
            0.0
        };
        if devs.len() >= cfg.min_arm_anchor_snps {
            let med_dev = median_f64(&mut devs);
            let non_loh = arm_hom_alt < 10 || arm_het_ratio >= 0.30;
            arm_baf_summaries.push(ArmBafSummary {
                key: key.clone(),
                med_dev,
                non_loh,
                n_het: arm_common_het,
                n_hom: arm_hom_alt,
            });
        }
    }
    arm_baf_summaries.sort_by(|a, b| a.med_dev.total_cmp(&b.med_dev));

    // Identify all balanced diploid-like autosomal arms (`med_dev <= 0.125`, strictly below a true 2:1 gain
    // arm at ~0.167) so gene-dense outlier arms like chr19p never dominate diploid centering or
    // bias empirical BAF dispersion calibration.
    let diploid_anchor_keys: Vec<(u32, String)> = arm_baf_summaries
        .iter()
        .filter(|a| a.non_loh && a.med_dev <= 0.125)
        .map(|a| a.key.clone())
        .collect();

    // Empirical Method-of-Moments Beta-Binomial overdispersion (`cnv_rho_est`) measured STRICTLY on
    // balanced diploid-like arms (`diploid_anchor_keys`, `>= 1` arm, `>= 50` SNPs).
    // Using diploid-arm `cnv_rho_est` directly (rather than `ase.estimated_rho.max(cnv_rho_est)`)
    // prevents widespread tumor aneuploidy (`2:1`/`3:1` arms inflating genome-wide `ase.estimated_rho`
    // to 0.08–0.12) from widening CNV Beta-Binomial emissions or falsely triggering the FFPE dropout
    // damper on clean high-depth cancer libraries, while still measuring true technical overdispersion
    // on diploid normals and degraded FFPE libraries.
    let min_diploid_arms_for_cal = if arm_groups.len() >= 6 { 3 } else { 1 };
    let mut calibrated_diploid_rho = false;
    if !diploid_anchor_keys.is_empty() {
        let p0_var = baf_null_p0 * (1.0 - baf_null_p0);
        let mut mom_num = 0.0f64;
        let mut mom_den = 0.0f64;
        let mut n_cal_snps = 0usize;
        for key in &diploid_anchor_keys {
            if let Some(idxs) = arm_groups.get(key) {
                for &gi in idxs {
                    for &(k, n, _) in &gene_obs[gi].het_snps {
                        if n < 10 {
                            continue;
                        }
                        let vaf = (k as f64) / (n as f64);
                        let dev = vaf - baf_null_p0;
                        // Trim extreme monoallelic/ASE outliers so biological ASE does not blow up rho
                        if dev.abs() > 0.35 {
                            continue;
                        }
                        let nf = n as f64;
                        mom_num += dev * dev - p0_var / nf;
                        mom_den += p0_var * (1.0 - 1.0 / nf);
                        n_cal_snps += 1;
                    }
                }
            }
        }
        if n_cal_snps >= 50 && mom_den > 0.0 {
            let cnv_rho_est = (mom_num / mom_den).clamp(0.015, 0.15);
            baf_rho = cnv_rho_est;
            calibrated_diploid_rho = true;
        }
    }
    if !calibrated_diploid_rho && med_baf_dp >= 25 {
        // Heavily aneuploid high-depth sample with <50 diploid anchor SNPs: prevent genome-wide
        // aneuploidy in `ase.estimated_rho` from masquerading as FFPE technical dropout.
        baf_rho = baf_rho.min(0.045);
    }

    let mut anchor_expr_vals: Vec<f64> = Vec::new();
    if diploid_anchor_keys.len() >= min_diploid_arms_for_cal {
        for key in &diploid_anchor_keys {
            if let Some(idxs) = arm_groups.get(key) {
                for &gi in idxs {
                    if gene_obs[gi].has_expr {
                        anchor_expr_vals.push(gene_obs[gi].log2r);
                    }
                }
            }
        }
    }
    let diploid_anchor_shift = if anchor_expr_vals.len() >= 25 {
        let shift = median_f64(&mut anchor_expr_vals);
        for g in &mut gene_obs {
            if g.has_expr {
                g.log2r -= shift;
            }
            if let Some(ref mut alr) = g.amp_log2r {
                *alr -= shift;
            }
        }
        shift
    } else {
        0.0
    };

    // Sex-aware chrX arm re-centering: when XY male (1-copy chrX) or compared against a
    // sex-mismatched baseline, center chrX expression by its own non-amplicon median so whole-chrX
    // dosage differences do not trigger false HemDel while focal Xq12 AR amplifications stand out.
    {
        let mut chrx_lrs: Vec<f64> = gene_obs
            .iter()
            .filter(|g| g.is_chrx && g.has_expr)
            .map(|g| g.log2r)
            .collect();
        if chrx_lrs.len() >= 15 {
            let chrx_med = median_f64(&mut chrx_lrs);
            let should_recenter_chrx = cfg.inferred_sex_male == Some(true)
                || (matches!(
                    baseline_mode,
                    BaselineMode::External | BaselineMode::CohortMedian
                ) && chrx_med.abs() >= 0.35);
            if should_recenter_chrx {
                for g in &mut gene_obs {
                    if g.is_chrx {
                        if g.has_expr {
                            g.log2r -= chrx_med;
                        }
                        if let Some(ref mut alr) = g.amp_log2r {
                            *alr -= chrx_med;
                        }
                    }
                }
            }
        }
    }

    // Estimate empirical autosomal expression dispersion `sigma_expr`
    let mut centered_expr: Vec<f64> = gene_obs
        .iter()
        .filter(|g| g.has_expr && !g.is_chrx)
        .map(|g| g.log2r)
        .collect();
    if centered_expr.is_empty() {
        centered_expr = gene_obs
            .iter()
            .filter(|g| g.has_expr)
            .map(|g| g.log2r)
            .collect();
    }
    let raw_sigma = mad_sigma(&centered_expr, 0.0);
    let expr_sigma = match baseline_mode {
        BaselineMode::External | BaselineMode::CohortMedian => raw_sigma.clamp(0.35, 1.20),
        BaselineMode::SingleSampleTumorOnly => raw_sigma.clamp(1.20, 3.00),
    };

    // Depth- and library-dropout-aware HomAlt LOH-depletion calibration:
    // Anchor the non-LOH HomAlt expectation directly to this sample's balanced diploid arms
    // (preventing FFPE allelic dropout from collapsing LOH specificity), and smoothly damp the
    // HomAlt bonus when median SNP depth is low or BAF overdispersion `baf_rho` is elevated.
    let use_hom_alt_loh_term = total_hom_alt_snps >= 20;
    let (dip_het_sum, dip_hom_sum): (usize, usize) = arm_baf_summaries
        .iter()
        .filter(|a| a.non_loh && a.med_dev <= 0.125)
        .fold((0usize, 0usize), |(hh, ho), a| (hh + a.n_het, ho + a.n_hom));
    let p_hom_non_loh = if dip_het_sum + dip_hom_sum >= 40 {
        ((dip_hom_sum as f64) / ((dip_het_sum + dip_hom_sum) as f64)).clamp(0.35, 0.78)
    } else {
        0.42
    };
    let p_hom_loh = (p_hom_non_loh + 0.28).clamp(0.72, 0.94);
    let hom_alt_loh_ll = p_hom_loh.ln();
    let hom_alt_non_loh_ll = p_hom_non_loh.ln();
    let het_present_loh_pen = (1.0 - p_hom_loh).ln();
    let het_present_non_loh_ll = (1.0 - p_hom_non_loh).ln();
    let dp_factor = ((med_baf_dp as f64) / 25.0).clamp(0.15, 1.0);
    let rho_factor = if baf_rho <= 0.045 {
        1.0
    } else {
        ((0.13 - baf_rho).max(0.0) / 0.085).clamp(0.15, 1.0)
    };
    let hom_alt_dropout_w = dp_factor * rho_factor;

    // Build HMM transition matrix (log-space)
    let p_t = cfg.transition_prob.clamp(1e-7, 0.05);
    let log_stay = (1.0 - p_t).ln();
    let log_switch = (p_t / ((CnvState::COUNT - 1) as f64)).ln();
    let mut log_trans = [[log_switch; CnvState::COUNT]; CnvState::COUNT];
    for (s, row) in log_trans.iter_mut().enumerate() {
        row[s] = log_stay;
    }

    let mut log_init = [(0.30 / ((CnvState::COUNT - 1) as f64)).ln(); CnvState::COUNT];
    log_init[CnvState::Neutral as usize] = (0.70f64).ln();

    // 5. Run Viterbi + Forward-Backward HMM per chromosome arm
    let mut arm_keys: Vec<(u32, String)> = arm_groups.keys().cloned().collect();
    arm_keys.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

    let mut segments: Vec<CnvSegment> = Vec::new();
    let mut arms: Vec<CnvArmSummary> = Vec::new();
    let mut amplicons: Vec<FocalAmplicon> = Vec::new();

    for (cid, arm_name) in arm_keys {
        let all_idxs = &arm_groups[&(cid, arm_name.clone())];
        // Retain genes that carry either expression or BAF/LOH evidence
        let active: Vec<usize> = all_idxs
            .iter()
            .copied()
            .filter(|&gi| {
                let g = &gene_obs[gi];
                g.has_expr || !g.het_snps.is_empty() || g.hom_alt_snps > 0
            })
            .collect();
        if active.is_empty() {
            continue;
        }

        let t_len = active.len();
        let mut emit = vec![[0.0f64; CnvState::COUNT]; t_len];

        let is_chrx_arm = active.first().is_some_and(|&gi| gene_obs[gi].is_chrx);

        for (t, &gi) in active.iter().enumerate() {
            let g = &gene_obs[gi];

            // Expression emission (heavy-tailed Student-t)
            if g.has_expr {
                // Downweight expression slightly in SingleSampleTumorOnly mode where gene-to-gene baseline is absent
                let expr_w = match baseline_mode {
                    BaselineMode::External | BaselineMode::CohortMedian => 1.0,
                    BaselineMode::SingleSampleTumorOnly => 0.45,
                };
                for (si, &st) in CnvState::ALL.iter().enumerate() {
                    emit[t][si] += expr_w
                        * student_t_loglik(
                            g.log2r,
                            st.expected_log2r(),
                            expr_sigma,
                            cfg.expr_student_df,
                        );
                }
            }

            // Exact 2-component Beta-Binomial BAF emission on biallelic het SNPs (weight-capped per gene).
            // Skip pure-BAF emission on chrX (hemizygous in XY males; clonal X-inactivation in female LCLs).
            if !is_chrx_arm && !g.het_snps.is_empty() {
                let n_het = g.het_snps.len() as f64;
                let w = (cfg.max_snps_per_gene / n_het).min(1.0);
                for &(k, n, _) in &g.het_snps {
                    for (si, &st) in CnvState::ALL.iter().enumerate() {
                        emit[t][si] += w * baf_snp_loglik(k, n, st, baf_null_p0, baf_rho);
                    }
                }
            }

            // Depth- and dropout-calibrated clonal LOH het-depletion term (autosomes only),
            // evaluated symmetrically on `in_hom_domain` SNPs (`!has_gnomad_db || is_confirmed_common_snp`)
            // so exome-only gnomAD DBs never bias Het vs HomAlt ratios via 3'-UTR het asymmetry.
            if !is_chrx_arm && use_hom_alt_loh_term && (g.hom_alt_snps > 0 || !g.het_snps.is_empty())
            {
                let n_hom = (g.hom_alt_snps as f64).min(cfg.max_snps_per_gene);
                let n_common_het = g.het_snps.iter().filter(|&&(_, _, in_dom)| in_dom).count() as f64;
                let n_het_cap = n_common_het.min(cfg.max_snps_per_gene);
                // Only penalize `is_loh_state` for balanced het presence in the same SNP domain; shifted het SNPs already score well on BB.
                let n_bal_het = g
                    .het_snps
                    .iter()
                    .filter(|&&(k, n, in_dom)| {
                        in_dom && ((k as f64) / (n as f64) - baf_null_p0).abs() <= 0.15
                    })
                    .count() as f64;
                let n_bal_cap = n_bal_het.min(n_het_cap);
                if n_hom > 0.0 || n_bal_cap > 0.0 {
                    for (si, &st) in CnvState::ALL.iter().enumerate() {
                        if st.is_loh_state() {
                            emit[t][si] += hom_alt_dropout_w
                                * (n_hom * hom_alt_loh_ll + n_bal_cap * het_present_loh_pen);
                        } else {
                            emit[t][si] += hom_alt_dropout_w
                                * (n_hom * hom_alt_non_loh_ll + n_bal_cap * het_present_non_loh_ll);
                        }
                    }
                }
            }
        }

        // Viterbi decoding
        let mut vit = vec![[f64::NEG_INFINITY; CnvState::COUNT]; t_len];
        let mut back = vec![[0usize; CnvState::COUNT]; t_len];
        for s in 0..CnvState::COUNT {
            vit[0][s] = log_init[s] + emit[0][s];
        }
        for t in 1..t_len {
            for s in 0..CnvState::COUNT {
                let mut best_p = 0usize;
                let mut best_v = f64::NEG_INFINITY;
                for p in 0..CnvState::COUNT {
                    let v = vit[t - 1][p] + log_trans[p][s];
                    if v > best_v {
                        best_v = v;
                        best_p = p;
                    }
                }
                vit[t][s] = best_v + emit[t][s];
                back[t][s] = best_p;
            }
        }

        let mut path = vec![0usize; t_len];
        let mut best_last = 0usize;
        let mut best_last_v = f64::NEG_INFINITY;
        for (s, &v) in vit[t_len - 1].iter().enumerate() {
            if v > best_last_v {
                best_last_v = v;
                best_last = s;
            }
        }
        path[t_len - 1] = best_last;
        for t in (1..t_len).rev() {
            path[t - 1] = back[t][path[t]];
        }

        // Log-space Forward-Backward for posterior state probabilities
        let mut alpha = vec![[f64::NEG_INFINITY; CnvState::COUNT]; t_len];
        for s in 0..CnvState::COUNT {
            alpha[0][s] = log_init[s] + emit[0][s];
        }
        for t in 1..t_len {
            for s in 0..CnvState::COUNT {
                let mut terms = [0.0f64; CnvState::COUNT];
                for p in 0..CnvState::COUNT {
                    terms[p] = alpha[t - 1][p] + log_trans[p][s];
                }
                alpha[t][s] = logsumexp_slice(&terms) + emit[t][s];
            }
        }
        let log_z = logsumexp_slice(&alpha[t_len - 1]);

        let mut beta = vec![[0.0f64; CnvState::COUNT]; t_len];
        for t in (0..t_len - 1).rev() {
            for s in 0..CnvState::COUNT {
                let mut terms = [0.0f64; CnvState::COUNT];
                for nxt in 0..CnvState::COUNT {
                    terms[nxt] = log_trans[s][nxt] + emit[t + 1][nxt] + beta[t + 1][nxt];
                }
                beta[t][s] = logsumexp_slice(&terms);
            }
        }

        let mut post = vec![[0.0f64; CnvState::COUNT]; t_len];
        for t in 0..t_len {
            for s in 0..CnvState::COUNT {
                post[t][s] = (alpha[t][s] + beta[t][s] - log_z).exp().clamp(0.0, 1.0);
            }
        }

        // Convert Viterbi path into contiguous runs, then enforce multi-gene / span concordance
        let mut runs = path_to_runs(&path);
        smooth_short_runs(&mut runs, &active, &gene_obs, cfg);

        let cname = gene_obs[active[0]].chrom_name.clone();

        // Build segment records
        let mut state_gene_counts = [0usize; CnvState::COUNT];
        let mut state_post_sum = [0.0f64; CnvState::COUNT];
        for &(r_start, r_end, st_idx) in &runs {
            let st = CnvState::ALL[st_idx];
            let g_start = gene_obs[active[r_start]].start;
            let g_end = active[r_start..r_end]
                .iter()
                .map(|&gi| gene_obs[gi].end)
                .max()
                .unwrap_or(g_start);
            let span = g_end.saturating_sub(g_start);
            let n_genes = r_end - r_start;

            let mut lrs: Vec<f64> = Vec::new();
            let mut baf_devs: Vec<f64> = Vec::new();
            let mut n_hom = 0usize;
            let mut p_sum = 0.0f64;
            for t in r_start..r_end {
                let g = &gene_obs[active[t]];
                if g.has_expr {
                    lrs.push(g.log2r);
                }
                for &(k, n, _) in &g.het_snps {
                    baf_devs.push(((k as f64) / (n as f64) - baf_null_p0).abs());
                }
                n_hom += g.hom_alt_snps;
                p_sum += post[t][st_idx];
            }
            let mean_post = p_sum / (n_genes as f64);
            state_gene_counts[st_idx] += n_genes;
            state_post_sum[st_idx] += p_sum;

            segments.push(CnvSegment {
                chrom: cname.clone(),
                arm: arm_name.clone(),
                start: g_start,
                end: g_end,
                span_bp: span,
                state: st,
                num_genes: n_genes,
                median_log2r: median_f64(&mut lrs),
                num_het_snps: baf_devs.len(),
                num_hom_alt_snps: n_hom,
                median_abs_baf_dev: median_f64(&mut baf_devs),
                post_prob: mean_post,
            });
        }

        // Build arm-level summary
        let (dom_idx, &dom_genes) = state_gene_counts
            .iter()
            .enumerate()
            .max_by_key(|&(_, cnt)| *cnt)
            .unwrap_or((CnvState::Neutral as usize, &0));
        let mut arm_lrs: Vec<f64> = Vec::new();
        let mut arm_devs: Vec<f64> = Vec::new();
        let mut arm_common_het = 0usize;
        let mut arm_hom = 0usize;
        for &gi in &active {
            let g = &gene_obs[gi];
            if g.has_expr {
                arm_lrs.push(g.log2r);
            }
            for &(k, n, in_dom) in &g.het_snps {
                arm_devs.push(((k as f64) / (n as f64) - baf_null_p0).abs());
                if in_dom {
                    arm_common_het += 1;
                }
            }
            arm_hom += g.hom_alt_snps;
        }
        let arm_het_ratio = if arm_common_het + arm_hom > 0 {
            (arm_common_het as f64) / ((arm_common_het + arm_hom) as f64)
        } else {
            f64::NAN
        };
        let dom_post = if dom_genes > 0 {
            state_post_sum[dom_idx] / (dom_genes as f64)
        } else {
            0.0
        };

        arms.push(CnvArmSummary {
            chrom: cname.clone(),
            arm: arm_name.clone(),
            dominant_state: CnvState::ALL[dom_idx],
            dominant_frac: (dom_genes as f64) / (t_len as f64),
            num_genes: t_len,
            median_log2r: median_f64(&mut arm_lrs),
            num_het_snps: arm_devs.len(),
            num_hom_alt_snps: arm_hom,
            het_ratio: arm_het_ratio,
            median_abs_baf_dev: median_f64(&mut arm_devs),
            post_prob: dom_post,
        });

        // 6. Dedicated Multi-Gene Focal Amplicon Peak Detector on this arm
        // Scan all genes on the arm (including de-novo activated oncogenes like MYCN whose normal baseline TPM < 1)
        detect_arm_focal_amplicons(
            all_idxs,
            &gene_obs,
            &cname,
            &arm_name,
            baseline_mode,
            expr_sigma,
            baf_null_p0,
            cfg,
            &mut amplicons,
        );
    }

    amplicons.sort_by(|a, b| {
        b.peak_z
            .total_cmp(&a.peak_z)
            .then_with(|| b.lead_tpm.total_cmp(&a.lead_tpm))
    });

    CnvResult {
        baseline_mode,
        diploid_anchor_shift,
        expr_sigma,
        baf_null_p0,
        baf_rho,
        sample_het_ratio,
        segments,
        arms,
        amplicons,
    }
}

fn path_to_runs(path: &[usize]) -> Vec<(usize, usize, usize)> {
    let mut runs = Vec::new();
    if path.is_empty() {
        return runs;
    }
    let mut start = 0usize;
    let mut cur = path[0];
    for (i, &st) in path.iter().enumerate().skip(1) {
        if st != cur {
            runs.push((start, i, cur));
            start = i;
            cur = st;
        }
    }
    runs.push((start, path.len(), cur));
    runs
}

/// Merge tiny non-concordant runs (`< min_seg_genes` or `< min_seg_span_bp`) into adjacent runs.
fn smooth_short_runs(
    runs: &mut Vec<(usize, usize, usize)>,
    active: &[usize],
    gene_obs: &[GeneObs],
    cfg: &CnvConfig,
) {
    loop {
        if runs.len() <= 1 {
            break;
        }
        let mut short_idx: Option<usize> = None;
        for (i, &(rs, re, st)) in runs.iter().enumerate() {
            let n_genes = re - rs;
            let g_start = gene_obs[active[rs]].start;
            let g_end = active[rs..re]
                .iter()
                .map(|&gi| gene_obs[gi].end)
                .max()
                .unwrap_or(g_start);
            let span = g_end.saturating_sub(g_start);
            // Allow AmpHigh segments slightly smaller span (1 Mb / 5 genes)
            let (min_g, min_bp) = if st == CnvState::AmpHigh as usize {
                (cfg.min_seg_genes.min(5), cfg.min_seg_span_bp.min(1_000_000))
            } else {
                (cfg.min_seg_genes, cfg.min_seg_span_bp)
            };
            if n_genes < min_g || span < min_bp {
                short_idx = Some(i);
                break;
            }
        }
        let Some(i) = short_idx else {
            break;
        };
        let target_st = if i > 0 && i + 1 < runs.len() {
            let left_len = runs[i - 1].1 - runs[i - 1].0;
            let right_len = runs[i + 1].1 - runs[i + 1].0;
            if left_len >= right_len {
                runs[i - 1].2
            } else {
                runs[i + 1].2
            }
        } else if i > 0 {
            runs[i - 1].2
        } else {
            runs[i + 1].2
        };
        runs[i].2 = target_st;

        // Coalesce adjacent runs with identical state
        let mut merged: Vec<(usize, usize, usize)> = Vec::with_capacity(runs.len());
        for r in runs.drain(..) {
            if let Some(last) = merged.last_mut() {
                if last.2 == r.2 {
                    last.1 = r.1;
                    continue;
                }
            }
            merged.push(r);
        }
        *runs = merged;
    }
}

/// Sliding multi-gene focal amplicon cluster detector along one chromosome arm.
#[allow(clippy::too_many_arguments)]
fn detect_arm_focal_amplicons(
    active: &[usize],
    gene_obs: &[GeneObs],
    chrom_name: &str,
    arm_name: &str,
    baseline_mode: BaselineMode,
    expr_sigma: f64,
    baf_null_p0: f64,
    cfg: &CnvConfig,
    out: &mut Vec<FocalAmplicon>,
) {
    // Collect elevated candidate genes on this arm (excluding housekeeping/immune/histone clusters)
    let mut elevated: Vec<(usize, f64, f64)> = Vec::new();
    for &gi in active {
        let g = &gene_obs[gi];
        let Some(lr) = g.amp_log2r else {
            continue;
        };
        if g.is_masked_cluster {
            continue;
        }
        let z = lr / expr_sigma.max(0.35);
        let passes_gene = match baseline_mode {
            BaselineMode::External | BaselineMode::CohortMedian => {
                z >= cfg.amplicon_gene_z && lr >= 1.25 && g.tpm >= 15.0
            }
            BaselineMode::SingleSampleTumorOnly => {
                z >= cfg.amplicon_gene_z + 0.6 && g.tpm >= 80.0
            }
        };
        if passes_gene {
            elevated.push((gi, z, lr));
        }
    }

    if elevated.len() < cfg.amplicon_min_genes {
        return;
    }

    // Merge consecutive elevated genes within `amplicon_merge_dist_bp`
    let mut clusters: Vec<Vec<(usize, f64, f64)>> = Vec::new();
    let mut cur: Vec<(usize, f64, f64)> = vec![elevated[0]];
    for &(gi, z, lr) in &elevated[1..] {
        let prev_end = gene_obs[cur.last().unwrap().0].end;
        let cur_start = gene_obs[gi].start;
        if cur_start.saturating_sub(prev_end) <= cfg.amplicon_merge_dist_bp {
            cur.push((gi, z, lr));
        } else {
            clusters.push(cur);
            cur = vec![(gi, z, lr)];
        }
    }
    clusters.push(cur);

    for cl in clusters {
        if cl.len() < cfg.amplicon_min_genes {
            continue;
        }
        let mut peak_z = f64::NEG_INFINITY;
        let mut lead_gi = cl[0].0;
        let mut z_sum = 0.0f64;
        let mut lrs = Vec::with_capacity(cl.len());
        let mut baf_devs = Vec::new();
        let mut names = Vec::with_capacity(cl.len());

        let c_start = gene_obs[cl[0].0].start;
        let mut c_end = c_start;

        for &(gi, z, lr) in &cl {
            let g = &gene_obs[gi];
            c_end = c_end.max(g.end);
            z_sum += z;
            if z > peak_z || (z == peak_z && g.tpm > gene_obs[lead_gi].tpm) {
                peak_z = z;
                lead_gi = gi;
            }
            lrs.push(lr);
            for &(k, n, _) in &g.het_snps {
                baf_devs.push(((k as f64) / (n as f64) - baf_null_p0).abs());
            }
            names.push(g.gene_name.clone());
        }

        let mean_z = z_sum / (cl.len() as f64);
        let lead_tpm = gene_obs[lead_gi].tpm;
        let med_baf = median_f64(&mut baf_devs);
        let span_bp = c_end.saturating_sub(c_start);
        // True focal amplicons are localized (<= 10 Mb); reject arm-wide gene-density clusters (e.g. 19p).
        if span_bp > 10_000_000 {
            continue;
        }

        // Require either >= 3 co-amplified genes with strong peak, OR 2 contiguous genes with
        // extreme oncogene-scale spike (e.g. MYCN + DDX1, EGFR + LANCL2, or Xq12 AR + EDA2R).
        // In SingleSampleTumorOnly mode (no matched/cohort baseline), require BAF allelic-imbalance
        // corroboration when het SNPs are present (`>= 3` SNPs) so balanced diploid lineage/housekeeping
        // clusters never fire as false DNA amplicons; on BAF-sparse loci (e.g. hemizygous male chrX AR),
        // require a tight (<= 4 Mb), extreme cis-cluster spike.
        let passes_cluster = match baseline_mode {
            BaselineMode::External | BaselineMode::CohortMedian => {
                if cl.len() >= 3 {
                    peak_z >= cfg.amplicon_min_peak_z && mean_z >= cfg.amplicon_gene_z + 0.25
                } else {
                    peak_z >= cfg.amplicon_min_peak_z + 0.6 && lead_tpm >= 250.0
                }
            }
            BaselineMode::SingleSampleTumorOnly => {
                let has_baf_corrob = baf_devs.len() >= 3 && med_baf >= 0.18;
                let balanced_diploid_veto = baf_devs.len() >= 3 && med_baf < 0.18;
                if balanced_diploid_veto {
                    false
                } else if has_baf_corrob {
                    if cl.len() >= 3 {
                        peak_z >= cfg.amplicon_min_peak_z && mean_z >= cfg.amplicon_gene_z + 0.6
                    } else {
                        peak_z >= cfg.amplicon_min_peak_z + 0.8 && lead_tpm >= 400.0
                    }
                } else {
                    // BAF-sparse locus (e.g., male chrX AR or homozygous ecDNA): strict tight spike
                    span_bp <= 4_000_000
                        && if cl.len() >= 3 {
                            peak_z >= cfg.amplicon_min_peak_z + 0.5
                                && mean_z >= cfg.amplicon_gene_z + 1.2
                                && lead_tpm >= 400.0
                        } else {
                            peak_z >= cfg.amplicon_min_peak_z + 1.0 && lead_tpm >= 800.0
                        }
                }
            }
        };
        if !passes_cluster {
            continue;
        }

        let tier = if !baf_devs.is_empty() && med_baf >= 0.20 {
            "High_MultiGene_BAF"
        } else if cl.len() >= 3 && peak_z >= cfg.amplicon_min_peak_z + 0.5 {
            "High_MultiGene"
        } else {
            "Moderate_Cluster"
        };

        out.push(FocalAmplicon {
            chrom: chrom_name.to_owned(),
            arm: arm_name.to_owned(),
            start: c_start,
            end: c_end,
            span_bp: c_end.saturating_sub(c_start),
            num_genes: cl.len(),
            lead_gene: gene_obs[lead_gi].gene_name.clone(),
            lead_tpm,
            peak_z,
            mean_z,
            median_log2r: median_f64(&mut lrs),
            num_het_snps: baf_devs.len(),
            median_abs_baf_dev: med_baf,
            genes: names,
            tier: tier.to_owned(),
        });
    }
}

/// Write CNV/cnLOH segments (`<prefix>.cnv.segments.tsv`).
pub fn write_cnv_segments_tsv(path: &Path, res: &CnvResult) -> Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "Chrom\tArm\tStart\tEnd\tSpan_Mb\tState\tNum_Genes\tMedian_Log2R\tNum_Het_SNPs\tNum_HomAlt_SNPs\tMedian_Abs_BAF_Dev\tPost_Prob"
    )?;
    for s in &res.segments {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{:.3}\t{}\t{}\t{:.4}\t{:.4}",
            s.chrom,
            s.arm,
            s.start,
            s.end,
            (s.span_bp as f64) / 1e6,
            s.state.as_str(),
            s.num_genes,
            s.median_log2r,
            s.num_het_snps,
            s.num_hom_alt_snps,
            s.median_abs_baf_dev,
            s.post_prob,
        )?;
    }
    w.flush()?;
    Ok(())
}

/// Write chromosome-arm CNV/cnLOH summaries (`<prefix>.cnv.arms.tsv`).
pub fn write_cnv_arms_tsv(path: &Path, res: &CnvResult) -> Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "Chrom\tArm\tDominant_State\tDominant_Frac\tNum_Genes\tMedian_Log2R\tNum_Het_SNPs\tNum_HomAlt_SNPs\tHet_Ratio\tMedian_Abs_BAF_Dev\tPost_Prob"
    )?;
    for a in &res.arms {
        let hr = if a.het_ratio.is_finite() {
            format!("{:.4}", a.het_ratio)
        } else {
            "NA".to_owned()
        };
        writeln!(
            w,
            "{}\t{}\t{}\t{:.3}\t{}\t{:.3}\t{}\t{}\t{}\t{:.4}\t{:.4}",
            a.chrom,
            a.arm,
            a.dominant_state.as_str(),
            a.dominant_frac,
            a.num_genes,
            a.median_log2r,
            a.num_het_snps,
            a.num_hom_alt_snps,
            hr,
            a.median_abs_baf_dev,
            a.post_prob,
        )?;
    }
    w.flush()?;
    Ok(())
}

/// Write focal multi-gene amplicon detections (`<prefix>.cnv.amplicons.tsv`).
pub fn write_cnv_amplicons_tsv(path: &Path, res: &CnvResult) -> Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "Chrom\tArm\tStart\tEnd\tSpan_Mb\tNum_Genes\tLead_Gene\tLead_TPM\tPeak_Z\tMean_Z\tMedian_Log2R\tNum_Het_SNPs\tMedian_Abs_BAF_Dev\tTier\tGenes"
    )?;
    for amp in &res.amplicons {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{:.1}\t{:.2}\t{:.2}\t{:.3}\t{}\t{:.4}\t{}\t{}",
            amp.chrom,
            amp.arm,
            amp.start,
            amp.end,
            (amp.span_bp as f64) / 1e6,
            amp.num_genes,
            amp.lead_gene,
            amp.lead_tpm,
            amp.peak_z,
            amp.mean_z,
            amp.median_log2r,
            amp.num_het_snps,
            amp.median_abs_baf_dev,
            amp.tier,
            amp.genes.join(","),
        )?;
    }
    w.flush()?;
    Ok(())
}
