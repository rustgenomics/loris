//! Paired Case-vs-Control RNA-seq comparison engine (`loris compare`).
//!
//! Designed for both **Drug-Resistant vs. Parental cell lines** (isogenic evolution / relapse vs.
//! primary tumor) and **Tumor vs. Matched Normal** RNA-seq pairs:
//! 1. **Isogenic / Same-Donor Authentication & Contamination Guard:** verifies shared donor SNP
//!    identity (`Concordance`, `Opp_Hom_Rate`) to catch accidental cell-line / tumor-normal swaps
//!    and reports side-by-side DepMap identity, sex QC, cross-contamination, and Mycoplasma/viral/
//!    cross-species screening.
//! 2. **Paired Variant Calling & Differential VAF Classification:** checks exact control depth &
//!    ALT counts at every called SNV, indel, and rescued long ITD, classifying calls into
//!    `Acquired`, `Clonal_Expansion`, `Lost_or_Depleted`, `Control_Unexpressed`, `Shared`, or
//!    `Filtered` with exact two-sided 2x2 Fisher p-values and BH FDR.
//! 3. **Control-Anchored CNV, Acquired Focal Amplicons & Control-Het-Anchored `Delta_BAF` LOH:**
//!    uses the control sample's TPMs as the matched CNV/amplicon baseline (cancelling baseline
//!    parental aneuploidy to isolate newly acquired bypass amplicons & arm changes) AND tracks
//!    `BAF: 0.50 -> 1.00` shifts at control-confirmed heterozygous SNPs for direct `Acquired_cnLOH`
//!    and `Acquired_Del_LOH` proof.
//! 4. **Differential Allele-Specific Expression (`Delta_ASE`):** tests Case vs. Control `(alt, ref)`
//!    counts at shared heterozygous SNPs to distinguish newly acquired cis-regulatory imbalance
//!    from constitutive parental/germline ASE.
//! 5. **Single-Pass Differential Gene Expression (`Log2FC`):** reports control vs. case VBEM TPMs.

use crate::ase::{call_ase, find_clustered_and_editing_keys, AseConfig};
use crate::cis_splice::fisher_exact_2x2;
use crate::cnv::{call_cnv_and_amplicons, grch38_centromere, CnvBaseline, CnvConfig, CnvResult};
use crate::error::{LorisError, Result};
use crate::fingerprint::{
    classify_compare_identity, compute_cohort_pairwise_kinship, fingerprint_sample,
    infer_genetic_sex, rna_seq_fingerprint_config, SampleFingerprintReport, SampleGenotypeVector,
    SampleGenotypeVectorExt, SexQcReport,
};
use crate::indel::IndelKey;
use crate::lann::format::{canonical_chrom, encode_base_2bit, LannBinding, MmapAnn};
use crate::microbial::{summarize_microbial, MicrobialQcReport};
use crate::orf::OrfAnnotator;
use crate::pileup::{pack_genomic_key, unpack_genomic_key, AlleleObsStore, ProfileResult};
use crate::variants::{call_variants, VariantCall, VariantCallConfig, VariantSiteSet};
use flate2::Compression;
use genomics_core::io::bgzf::BgzfWriter;
use langur_core::index::MmapIndex;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Configuration for `loris compare` (Case vs. Control).
#[derive(Clone, Debug)]
pub struct CompareConfig {
    /// Minimum control depth required to classify a variant as `Acquired` vs. `Control_Unexpressed` (default `10`).
    pub min_control_dp: u32,
    /// Maximum control ALT read count allowed for an `Acquired` (de novo / somatic) call (default `1`).
    pub max_control_alt_for_acquired: u32,
    /// Maximum control VAF allowed for an `Acquired` call (default `0.015`).
    pub max_control_vaf_for_acquired: f64,
    /// Minimum `|case_vaf - ctrl_vaf|` for `Clonal_Expansion` or `Lost_or_Depleted` (default `0.15`).
    pub min_delta_vaf: f64,
    /// Maximum Fisher p-value for `Acquired` / `Clonal_Expansion` / `Lost_or_Depleted` (default `0.05`).
    pub max_fisher_p: f64,
    /// Minimum depth in BOTH case and control for `Delta_BAF` LOH & `Delta_ASE` testing (default `15`).
    pub min_paired_snp_dp: u32,
    /// Minimum depth for panel-free same-donor identity kinship SNPs (default `15`).
    pub kinship_min_dp: u32,
    /// Minimum BH FDR for significant `Delta_ASE` (default `0.05`).
    pub max_ase_fdr: f64,
    /// Minimum `|case_alt_frac - ctrl_alt_frac|` for significant `Delta_ASE` (default `0.15`).
    pub min_ase_delta: f64,
    /// Base variant-calling thresholds for both case and control.
    pub var_cfg: VariantCallConfig,
}

impl Default for CompareConfig {
    fn default() -> Self {
        Self {
            min_control_dp: 10,
            max_control_alt_for_acquired: 1,
            max_control_vaf_for_acquired: 0.015,
            min_delta_vaf: 0.15,
            max_fisher_p: 0.05,
            min_paired_snp_dp: 15,
            kinship_min_dp: 15,
            max_ase_fdr: 0.05,
            min_ase_delta: 0.15,
            var_cfg: VariantCallConfig::default(),
        }
    }
}

/// Classification of one variant in a Case-vs-Control comparison.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum CompareVariantClass {
    /// PASS in Case, absent in expressed Control (`ctrl_dp >= min_control_dp`, `ctrl_alt <= 1`, `ctrl_vaf <= 0.015`).
    Acquired,
    /// PASS in Case, present at significantly lower VAF in Control (`delta_vaf >= 0.15`, Fisher `p <= 0.01`).
    ClonalExpansion,
    /// PASS in Control, lost or strongly depleted in expressed Case (`delta_vaf <= -0.15`, Fisher `p <= 0.01` or absent).
    LostOrDepleted,
    /// PASS in Case, but Control has insufficient depth (`ctrl_dp < min_control_dp`) to rule out baseline presence.
    ControlUnexpressed,
    /// Present in both Case and Control with concordant VAF.
    Shared,
    /// Did not pass Case quality/artifact filters.
    Filtered,
}

impl CompareVariantClass {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Acquired => "Acquired",
            Self::ClonalExpansion => "Clonal_Expansion",
            Self::LostOrDepleted => "Lost_or_Depleted",
            Self::ControlUnexpressed => "Control_Unexpressed",
            Self::Shared => "Shared",
            Self::Filtered => "Filtered",
        }
    }

    pub const fn sort_rank(self) -> u8 {
        match self {
            Self::Acquired => 0,
            Self::ClonalExpansion => 1,
            Self::LostOrDepleted => 2,
            Self::ControlUnexpressed => 3,
            Self::Shared => 4,
            Self::Filtered => 5,
        }
    }
}

/// One paired Case-vs-Control variant record.
#[derive(Clone, Debug)]
pub struct PairedVariantCall {
    pub call: VariantCall,
    pub ctrl_dp: u32,
    pub ctrl_ref: u32,
    pub ctrl_alt: u32,
    pub ctrl_vaf: f64,
    pub case_dp: u32,
    pub case_ref: u32,
    pub case_alt: u32,
    pub case_vaf: f64,
    pub delta_vaf: f64,
    pub fisher_p: f64,
    pub q_value: f64,
    pub class: CompareVariantClass,
}

/// One paired differential ASE SNP test (`Case (alt, ref)` vs `Control (alt, ref)`).
#[derive(Clone, Debug)]
pub struct PairedAseSnp {
    pub chrom: String,
    pub pos: u32,
    pub ref_base: u8,
    pub alt_base: u8,
    pub gene_name: String,
    pub ctrl_ref: u32,
    pub ctrl_alt: u32,
    pub ctrl_alt_frac: f64,
    pub case_ref: u32,
    pub case_alt: u32,
    pub case_alt_frac: f64,
    pub delta_alt_frac: f64,
    pub fisher_p: f64,
    pub q_value: f64,
    pub significant: bool,
}

/// Control-het-anchored per-arm `Delta_BAF` & acquired LOH / CNV summary.
#[derive(Clone, Debug)]
pub struct PairedArmLohSummary {
    pub arm: String,
    pub ctrl_het_snps_tested: usize,
    pub median_ctrl_baf: f64,
    pub median_case_baf: f64,
    pub median_delta_baf: f64,
    pub frac_loh_shift: f64,
    pub n_genes_ratio: usize,
    pub median_log2_tpm_ratio: f64,
    pub status: &'static str,
}

/// One gene's differential expression row (Control vs Case VBEM counts & TPMs).
#[derive(Clone, Debug)]
pub struct PairedDegRow {
    pub gene_id: String,
    pub gene_name: String,
    pub chrom: String,
    pub control_counts: f64,
    pub case_counts: f64,
    pub control_tpm: f64,
    pub case_tpm: f64,
    pub log2_fc: f64,
}

/// Pairwise same-donor identity & QC summary for Case vs. Control.
#[derive(Clone, Debug)]
pub struct CompareQcReport {
    pub case_name: String,
    pub control_name: String,
    pub shared_kinship_snps: usize,
    pub concordant_snps: usize,
    pub concordance: f64,
    pub hom_both_count: usize,
    pub opp_hom_count: usize,
    pub opp_hom_rate: f64,
    pub identity_status: &'static str,
    pub case_sex: SexQcReport,
    pub control_sex: SexQcReport,
    pub case_fp: Option<SampleFingerprintReport>,
    pub control_fp: Option<SampleFingerprintReport>,
    pub case_microbial: Option<MicrobialQcReport>,
    pub control_microbial: Option<MicrobialQcReport>,
}

/// Complete result of `compare_profiles` (Case vs. Control).
#[derive(Clone, Debug)]
pub struct CompareResult {
    pub qc: CompareQcReport,
    pub variants: Vec<PairedVariantCall>,
    pub cnv: CnvResult,
    pub arm_loh: Vec<PairedArmLohSummary>,
    pub diff_ase: Vec<PairedAseSnp>,
    pub deg: Vec<PairedDegRow>,
}

fn bh_adjust(pvals: &[f64]) -> Vec<f64> {
    let m = pvals.len();
    if m == 0 {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_unstable_by(|&a, &b| pvals[a].total_cmp(&pvals[b]));
    let mut q = vec![1.0f64; m];
    let mut min_so_far = 1.0f64;
    for rank_rev in (0..m).rev() {
        let idx = order[rank_rev];
        let rank = (rank_rev + 1) as f64;
        let val = (pvals[idx] * (m as f64) / rank).min(min_so_far).clamp(0.0, 1.0);
        min_so_far = val;
        q[idx] = val;
    }
    q
}

fn median_f64(vals: &mut [f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_unstable_by(|a, b| a.total_cmp(b));
    let mid = vals.len() / 2;
    if vals.len() % 2 == 1 {
        vals[mid]
    } else {
        0.5 * (vals[mid - 1] + vals[mid])
    }
}

fn lookup_gene_name_at(idx: &MmapIndex, chrom_id: u32, pos: u32) -> String {
    let chrom = &idx.chroms()[chrom_id as usize];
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
    for g in genes.iter().take(g_end).skip(lo) {
        if g.genomic_start > pos {
            break;
        }
        if pos >= g.genomic_start && pos <= g.genomic_end {
            let gn = idx.get_str(g.gene_name);
            if !gn.is_empty() {
                return gn.to_owned();
            }
            return idx.get_str(g.gene_id).to_owned();
        }
    }
    ".".to_owned()
}

type CallCountMap = FxHashMap<(u32, u32, String, String), (u32, u32, u32)>;

fn lookup_profile_allele_counts<A: AlleleObsStore>(
    idx: &MmapIndex,
    prof: &ProfileResult<A>,
    call: &VariantCall,
    prof_calls_by_key: &CallCountMap,
) -> (u32, u32, u32) {
    let dp = prof.depths.genomic_depth(idx, call.chrom_id, call.pos);
    if !call.is_indel {
        let key = pack_genomic_key(call.chrom_id, call.pos);
        let obs = prof.allele_obs.get_ref_and_counts(key);
        let tot_alt = obs
            .map(|(_, c)| c[0].saturating_add(c[1]).saturating_add(c[2]).saturating_add(c[3]))
            .unwrap_or(0);
        let alt = if let Some(b) = call.alt_seq.as_bytes().first().copied() {
            if let Some(code) = encode_base_2bit(b) {
                obs.map(|(_, c)| c[code as usize]).unwrap_or(0)
            } else {
                0
            }
        } else {
            0
        };
        let eff_dp = dp.max(tot_alt);
        let ref_cnt = eff_dp.saturating_sub(tot_alt);
        (eff_dp, ref_cnt, alt)
    } else {
        let ikey = IndelKey {
            chrom_id: call.chrom_id,
            pos: call.pos,
            ref_seq: call.ref_seq.as_str().into(),
            alt_seq: call.alt_seq.as_str().into(),
        };
        if let Some(obs) = prof.indel_obs.get(&ikey) {
            let eff_dp = dp.max(obs.alt_cnt);
            return (eff_dp, eff_dp.saturating_sub(obs.alt_cnt), obs.alt_cnt);
        }
        if let Some(&(cdp, cref, calt)) = prof_calls_by_key.get(&(
            call.chrom_id,
            call.pos,
            call.ref_seq.clone(),
            call.alt_seq.clone(),
        )) {
            let eff_dp = dp.max(cdp).max(calt);
            let ref_cnt = if eff_dp == cdp {
                cref.min(eff_dp.saturating_sub(calt))
            } else {
                eff_dp.saturating_sub(calt)
            };
            return (eff_dp, ref_cnt, calt);
        }
        (dp, dp, 0)
    }
}

/// Run the full paired Case-vs-Control genomic comparison on two single-pass `ProfileResult`s.
#[allow(clippy::too_many_arguments)]
pub fn compare_profiles<A: AlleleObsStore>(
    idx: &MmapIndex,
    case_name: &str,
    control_name: &str,
    case_prof: &ProfileResult<A>,
    ctrl_prof: &ProfileResult<A>,
    ann: Option<&MmapAnn>,
    binding: Option<&LannBinding>,
    orf: Option<&OrfAnnotator>,
    pon_set: Option<&VariantSiteSet>,
    cfg: &CompareConfig,
) -> CompareResult {
    // 1. Isogenic / Same-Donor SNP Identity + Fingerprinting + Sex + Microbial QC
    let mut gv_case =
        SampleGenotypeVector::from_profile_panel_free(case_name, idx, case_prof, cfg.kinship_min_dp);
    let mut gv_ctrl = SampleGenotypeVector::from_profile_panel_free(
        control_name,
        idx,
        ctrl_prof,
        cfg.kinship_min_dp,
    );
    let mut union_set: FxHashSet<u64> = FxHashSet::default();
    union_set.extend(gv_case.calls.keys().copied());
    union_set.extend(gv_ctrl.calls.keys().copied());
    let mut union_keys: Vec<u64> = union_set.into_iter().collect();
    union_keys.sort_unstable();

    gv_case.backfill_homref_at_sites(idx, case_prof, &union_keys, cfg.kinship_min_dp);
    gv_ctrl.backfill_homref_at_sites(idx, ctrl_prof, &union_keys, cfg.kinship_min_dp);

    let kinship = compute_cohort_pairwise_kinship(&[gv_case, gv_ctrl]);
    let (shared_snps, conc_snps, concordance, hom_both, opp_hom, opp_hom_rate) = kinship
        .first()
        .map(|k| {
            (
                k.shared_sites,
                k.concordant_sites,
                k.concordance,
                k.hom_both_count,
                k.opp_hom_count,
                k.opp_hom_rate,
            )
        })
        .unwrap_or((0, 0, 0.0, 0, 0, 0.0));

    let identity_status =
        classify_compare_identity(shared_snps, hom_both, concordance, opp_hom, opp_hom_rate);

    let fp_cfg = rna_seq_fingerprint_config();
    let case_fp = ann.map(|a| fingerprint_sample(idx, a, case_prof, &fp_cfg));
    let control_fp = ann.map(|a| fingerprint_sample(idx, a, ctrl_prof, &fp_cfg));
    let case_sex = case_fp
        .as_ref()
        .and_then(|f| f.sex_qc.as_ref())
        .map(SexQcReport::from)
        .unwrap_or_else(|| infer_genetic_sex(idx, case_prof, ann));
    let control_sex = control_fp
        .as_ref()
        .and_then(|f| f.sex_qc.as_ref())
        .map(SexQcReport::from)
        .unwrap_or_else(|| infer_genetic_sex(idx, ctrl_prof, ann));

    let case_microbial = ann.and_then(|a| {
        if a.microbial_taxa().is_empty() || a.microbial_kmers().is_empty() {
            None
        } else {
            Some(summarize_microbial(a, &case_prof.microbial, case_prof.total_reads))
        }
    });
    let control_microbial = ann.and_then(|a| {
        if a.microbial_taxa().is_empty() || a.microbial_kmers().is_empty() {
            None
        } else {
            Some(summarize_microbial(a, &ctrl_prof.microbial, ctrl_prof.total_reads))
        }
    });

    let qc = CompareQcReport {
        case_name: case_name.to_owned(),
        control_name: control_name.to_owned(),
        shared_kinship_snps: shared_snps,
        concordant_snps: conc_snps,
        concordance,
        hom_both_count: hom_both,
        opp_hom_count: opp_hom,
        opp_hom_rate,
        identity_status,
        case_sex,
        control_sex,
        case_fp,
        control_fp,
        case_microbial,
        control_microbial,
    };

    // 2. Paired Variant Calling & Differential VAF Classification
    let mut case_vcfg = cfg.var_cfg.clone();
    if let Some(ref fp) = qc.case_fp {
        case_vcfg.sample_contam_alpha = fp.ref_free_contam.estimated_alpha;
    }
    let mut ctrl_vcfg = cfg.var_cfg.clone();
    if let Some(ref fp) = qc.control_fp {
        ctrl_vcfg.sample_contam_alpha = fp.ref_free_contam.estimated_alpha;
    }

    let case_calls = call_variants(idx, case_prof, ann, binding, orf, None, pon_set, &case_vcfg);
    let ctrl_calls = call_variants(idx, ctrl_prof, ann, binding, orf, None, pon_set, &ctrl_vcfg);

    let mut ctrl_call_map: CallCountMap = FxHashMap::default();
    let mut ctrl_pass_keys: FxHashSet<(u32, u32, String, String)> = FxHashSet::default();
    for c in &ctrl_calls {
        let k = (c.chrom_id, c.pos, c.ref_seq.clone(), c.alt_seq.clone());
        ctrl_call_map.insert(k.clone(), (c.dp, c.ref_count, c.alt_count));
        if c.is_pass() {
            ctrl_pass_keys.insert(k);
        }
    }
    let mut case_seen_keys: FxHashSet<(u32, u32, String, String)> = FxHashSet::default();
    let mut case_call_map: CallCountMap = FxHashMap::default();
    for c in &case_calls {
        let k = (c.chrom_id, c.pos, c.ref_seq.clone(), c.alt_seq.clone());
        case_call_map.insert(k, (c.dp, c.ref_count, c.alt_count));
    }

    let mut paired_vars: Vec<PairedVariantCall> = Vec::with_capacity(case_calls.len() + 64);

    for call in case_calls {
        let k = (
            call.chrom_id,
            call.pos,
            call.ref_seq.clone(),
            call.alt_seq.clone(),
        );
        let (ctrl_dp, ctrl_ref, ctrl_alt) =
            lookup_profile_allele_counts(idx, ctrl_prof, &call, &ctrl_call_map);
        let ctrl_vaf = if ctrl_dp > 0 {
            (ctrl_alt as f64) / (ctrl_dp as f64)
        } else {
            0.0
        };
        let case_dp = call.dp.max(call.alt_count);
        let case_alt = call.alt_count;
        let case_ref = call.ref_count.min(case_dp.saturating_sub(case_alt));
        let case_vaf = call.vaf;
        let delta_vaf = case_vaf - ctrl_vaf;
        let case_bi_dp = case_ref.saturating_add(case_alt);
        let ctrl_bi_dp = ctrl_ref.saturating_add(ctrl_alt);
        let bi_delta_vaf = if case_bi_dp > 0 && ctrl_bi_dp > 0 {
            (case_alt as f64) / (case_bi_dp as f64) - (ctrl_alt as f64) / (ctrl_bi_dp as f64)
        } else {
            delta_vaf
        };
        let fisher_p = if ctrl_bi_dp > 0 && case_bi_dp > 0 {
            fisher_exact_2x2(case_alt, case_ref, ctrl_alt, ctrl_ref)
        } else {
            1.0
        };

        if !call.is_pass() {
            let is_ctrl_pass_lost = ctrl_pass_keys.contains(&k)
                && case_dp >= cfg.min_control_dp
                && ((case_alt <= cfg.max_control_alt_for_acquired
                    && case_vaf <= cfg.max_control_vaf_for_acquired
                    && (fisher_p <= cfg.max_fisher_p
                        || (case_alt == 0 && ctrl_alt >= 5 && case_dp >= 15)))
                    || ((delta_vaf <= -cfg.min_delta_vaf || bi_delta_vaf <= -cfg.min_delta_vaf)
                        && fisher_p <= 0.01));
            if is_ctrl_pass_lost {
                continue;
            }
        }
        case_seen_keys.insert(k);

        let class = if !call.is_pass() {
            CompareVariantClass::Filtered
        } else if ctrl_dp < cfg.min_control_dp {
            CompareVariantClass::ControlUnexpressed
        } else if ctrl_alt <= cfg.max_control_alt_for_acquired
            && ctrl_vaf <= cfg.max_control_vaf_for_acquired
            && (fisher_p <= cfg.max_fisher_p
                || (ctrl_alt == 0 && case_alt >= 5 && ctrl_dp >= 15))
        {
            CompareVariantClass::Acquired
        } else if (delta_vaf >= cfg.min_delta_vaf || bi_delta_vaf >= cfg.min_delta_vaf)
            && fisher_p <= 0.01
        {
            CompareVariantClass::ClonalExpansion
        } else if (delta_vaf <= -cfg.min_delta_vaf || bi_delta_vaf <= -cfg.min_delta_vaf)
            && fisher_p <= 0.01
        {
            CompareVariantClass::LostOrDepleted
        } else {
            CompareVariantClass::Shared
        };

        paired_vars.push(PairedVariantCall {
            call,
            ctrl_dp,
            ctrl_ref,
            ctrl_alt,
            ctrl_vaf,
            case_dp,
            case_ref,
            case_alt,
            case_vaf,
            delta_vaf,
            fisher_p,
            q_value: 1.0,
            class,
        });
    }

    // Also capture Control PASS variants that were completely Lost or strongly Depleted in expressed Case!
    for ctrl_call in ctrl_calls {
        if !ctrl_call.is_pass() {
            continue;
        }
        let k = (
            ctrl_call.chrom_id,
            ctrl_call.pos,
            ctrl_call.ref_seq.clone(),
            ctrl_call.alt_seq.clone(),
        );
        if case_seen_keys.contains(&k) {
            continue;
        }
        let (case_dp, case_ref, case_alt) =
            lookup_profile_allele_counts(idx, case_prof, &ctrl_call, &case_call_map);
        if case_dp < cfg.min_control_dp {
            continue;
        }
        let case_vaf = (case_alt as f64) / (case_dp as f64);
        let ctrl_dp = ctrl_call.dp.max(ctrl_call.alt_count);
        let ctrl_alt = ctrl_call.alt_count;
        let ctrl_ref = ctrl_call.ref_count.min(ctrl_dp.saturating_sub(ctrl_alt));
        let ctrl_vaf = ctrl_call.vaf;
        let delta_vaf = case_vaf - ctrl_vaf;
        let case_bi_dp = case_ref.saturating_add(case_alt);
        let ctrl_bi_dp = ctrl_ref.saturating_add(ctrl_alt);
        let bi_delta_vaf = if case_bi_dp > 0 && ctrl_bi_dp > 0 {
            (case_alt as f64) / (case_bi_dp as f64) - (ctrl_alt as f64) / (ctrl_bi_dp as f64)
        } else {
            delta_vaf
        };
        let fisher_p = if ctrl_bi_dp > 0 && case_bi_dp > 0 {
            fisher_exact_2x2(case_alt, case_ref, ctrl_alt, ctrl_ref)
        } else {
            1.0
        };

        let is_lost = (case_alt <= cfg.max_control_alt_for_acquired
            && case_vaf <= cfg.max_control_vaf_for_acquired
            && (fisher_p <= cfg.max_fisher_p
                || (case_alt == 0 && ctrl_alt >= 5 && case_dp >= 15)))
            || ((delta_vaf <= -cfg.min_delta_vaf || bi_delta_vaf <= -cfg.min_delta_vaf)
                && fisher_p <= 0.01);
        if is_lost {
            paired_vars.push(PairedVariantCall {
                call: ctrl_call,
                ctrl_dp,
                ctrl_ref,
                ctrl_alt,
                ctrl_vaf,
                case_dp,
                case_ref,
                case_alt,
                case_vaf,
                delta_vaf,
                fisher_p,
                q_value: 1.0,
                class: CompareVariantClass::LostOrDepleted,
            });
        }
    }

    // BH FDR over tested PASS variants
    let tested_idx: Vec<usize> = paired_vars
        .iter()
        .enumerate()
        .filter(|(_, v)| {
            v.class != CompareVariantClass::Filtered
                && v.class != CompareVariantClass::ControlUnexpressed
        })
        .map(|(i, _)| i)
        .collect();
    let pvals: Vec<f64> = tested_idx.iter().map(|&i| paired_vars[i].fisher_p).collect();
    let qvals = bh_adjust(&pvals);
    for (idx_i, q) in tested_idx.into_iter().zip(qvals) {
        paired_vars[idx_i].q_value = q;
    }

    paired_vars.sort_unstable_by(|a, b| {
        a.class
            .sort_rank()
            .cmp(&b.class.sort_rank())
            .then_with(|| a.fisher_p.total_cmp(&b.fisher_p))
            .then_with(|| a.call.chrom_id.cmp(&b.call.chrom_id))
            .then_with(|| a.call.pos.cmp(&b.call.pos))
            .then_with(|| a.call.ref_seq.cmp(&b.call.ref_seq))
            .then_with(|| a.call.alt_seq.cmp(&b.call.alt_seq))
    });

    // 3. Control-Anchored CNV + Acquired Focal Amplicons
    let case_ase = call_ase(idx, case_prof, ann, binding, &AseConfig::default());
    let ctrl_baseline = CnvBaseline::from_control_tpms(idx, &ctrl_prof.vbem.gene_tpm);
    let cnv = call_cnv_and_amplicons(
        idx,
        case_prof,
        Some(&case_ase),
        ann,
        binding,
        Some(&ctrl_baseline),
        &CnvConfig::default(),
    );

    // 4. Control-Het-Anchored Per-Arm Delta_BAF / Acquired LOH + Paired Differential ASE
    let (ctrl_clust, ctrl_edit) = find_clustered_and_editing_keys(idx, ctrl_prof);
    let (case_clust, case_edit) = find_clustered_and_editing_keys(idx, case_prof);
    let chroms = idx.chroms();

    // Per-arm gene log2 TPM ratios (`case_tpm / ctrl_tpm` for expressed genes)
    let mut arm_log2_ratios: FxHashMap<String, Vec<f64>> = FxHashMap::default();
    let mut deg: Vec<PairedDegRow> = Vec::with_capacity(idx.genes().len());
    for (gid, g) in idx.genes().iter().enumerate() {
        let c_tpm = ctrl_prof.vbem.gene_tpm[gid];
        let t_tpm = case_prof.vbem.gene_tpm[gid];
        let c_cnt = ctrl_prof.vbem.gene_counts[gid];
        let t_cnt = case_prof.vbem.gene_counts[gid];
        let log2_fc = ((t_tpm + 1.0) / (c_tpm + 1.0)).log2();
        let cname = idx.get_str(chroms[g.chrom_id as usize].name);
        if c_tpm >= 2.0 || t_tpm >= 2.0 {
            deg.push(PairedDegRow {
                gene_id: idx.get_str(g.gene_id).to_owned(),
                gene_name: idx.get_str(g.gene_name).to_owned(),
                chrom: cname.to_owned(),
                control_counts: c_cnt,
                case_counts: t_cnt,
                control_tpm: c_tpm,
                case_tpm: t_tpm,
                log2_fc,
            });
        }
        if c_tpm >= 2.0 {
            let canon = canonical_chrom(cname);
            if let Ok(auto_num) = canon.parse::<u32>() {
                if let Some(cent) = grch38_centromere(auto_num) {
                    let mid = g.genomic_start / 2 + g.genomic_end / 2;
                    let arm = if mid < cent {
                        format!("{auto_num}p")
                    } else {
                        format!("{auto_num}q")
                    };
                    arm_log2_ratios.entry(arm).or_default().push(log2_fc);
                }
            }
        }
    }
    deg.sort_unstable_by(|a, b| {
        b.log2_fc
            .abs()
            .total_cmp(&a.log2_fc.abs())
            .then_with(|| a.gene_id.cmp(&b.gene_id))
            .then_with(|| a.chrom.cmp(&b.chrom))
    });

    // Collect candidate heterozygous SNPs across Control & Case for Delta_ASE and Control-het LOH
    let mut snp_keys: FxHashSet<u64> = FxHashSet::default();
    ctrl_prof.allele_obs.for_each_summary(3, |key, _| {
        snp_keys.insert(key);
    });
    case_prof.allele_obs.for_each_summary(3, |key, _| {
        snp_keys.insert(key);
    });
    let mut sorted_keys: Vec<u64> = snp_keys.into_iter().collect();
    sorted_keys.sort_unstable();

    // Per-arm control-het BAF shift accumulators: (ctrl_baf, case_baf, delta_dev, is_loh_shift)
    let mut arm_het_obs: FxHashMap<String, Vec<(f64, f64, f64, bool)>> = FxHashMap::default();
    let mut diff_ase: Vec<PairedAseSnp> = Vec::new();

    for key in sorted_keys {
        if ctrl_clust.contains(&key)
            || ctrl_edit.contains(&key)
            || case_clust.contains(&key)
            || case_edit.contains(&key)
        {
            continue;
        }
        let (cid, pos) = unpack_genomic_key(key);
        let ctrl_dp = ctrl_prof.depths.genomic_depth(idx, cid, pos);
        let case_dp = case_prof.depths.genomic_depth(idx, cid, pos);
        if ctrl_dp < cfg.min_paired_snp_dp || case_dp < cfg.min_paired_snp_dp {
            continue;
        }

        // Skip masked monoallelic regions / REDIportal RNA editing sites if `.lann` is loaded
        if let (Some(a), Some(b)) = (ann, binding) {
            if let Some(aid) = b.lidx_to_ann_chrom[cid as usize] {
                if a.lookup_masked_region(aid, pos).is_some() {
                    continue;
                }
            }
        }

        let ctrl_obs = ctrl_prof.allele_obs.get_ref_and_counts(key);
        let case_obs = case_prof.allele_obs.get_ref_and_counts(key);
        let ref_base = ctrl_obs
            .map(|(rb, _)| rb)
            .or_else(|| case_obs.map(|(rb, _)| rb))
            .unwrap_or(0);
        if ref_base == 0 {
            continue;
        }

        // Choose dominant ALT allele across control + case
        let mut best_code = 0usize;
        let mut best_sum = 0u32;
        for b in 0..4 {
            let s = ctrl_obs.map(|(_, c)| c[b]).unwrap_or(0)
                + case_obs.map(|(_, c)| c[b]).unwrap_or(0);
            if s > best_sum {
                best_sum = s;
                best_code = b;
            }
        }
        if best_sum < 4 {
            continue;
        }
        let alt_base = crate::lann::format::decode_base_2bit(best_code as u8);

        if let (Some(a), Some(b)) = (ann, binding) {
            if let Some(aid) = b.lidx_to_ann_chrom[cid as usize] {
                if a.lookup_redi(aid, pos, alt_base).is_some() {
                    continue;
                }
            }
        }

        let ctrl_tot_alt = ctrl_obs
            .map(|(_, c)| c[0].saturating_add(c[1]).saturating_add(c[2]).saturating_add(c[3]))
            .unwrap_or(0);
        let ctrl_dp_eff = ctrl_dp.max(ctrl_tot_alt);
        let ctrl_alt = ctrl_obs.map(|(_, c)| c[best_code]).unwrap_or(0).min(ctrl_dp_eff);
        let ctrl_ref = ctrl_dp_eff.saturating_sub(ctrl_tot_alt);
        let ctrl_biallelic_dp = ctrl_ref.saturating_add(ctrl_alt);

        let case_tot_alt = case_obs
            .map(|(_, c)| c[0].saturating_add(c[1]).saturating_add(c[2]).saturating_add(c[3]))
            .unwrap_or(0);
        let case_dp_eff = case_dp.max(case_tot_alt);
        let case_alt = case_obs.map(|(_, c)| c[best_code]).unwrap_or(0).min(case_dp_eff);
        let case_ref = case_dp_eff.saturating_sub(case_tot_alt);
        let case_biallelic_dp = case_ref.saturating_add(case_alt);
        if ctrl_biallelic_dp < cfg.min_paired_snp_dp || case_biallelic_dp < cfg.min_paired_snp_dp {
            continue;
        }
        let ctrl_af = (ctrl_alt as f64) / (ctrl_biallelic_dp as f64);
        let case_af = (case_alt as f64) / (case_biallelic_dp as f64);

        let is_ctrl_het_loh = (0.30..=0.70).contains(&ctrl_af);
        let is_ctrl_het_ase = (0.20..=0.80).contains(&ctrl_af);
        let is_case_het_ase = (0.20..=0.80).contains(&case_af);

        // Record control-confirmed heterozygous SNPs for direct per-arm LOH / Delta_BAF tracking
        if is_ctrl_het_loh {
            let cname = idx.get_str(chroms[cid as usize].name);
            let canon = canonical_chrom(cname);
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

        // Test Delta_ASE symmetrically on any SNP heterozygous (`0.20..=0.80`) in Control OR Case
        if is_ctrl_het_ase || is_case_het_ase {
            let p = fisher_exact_2x2(case_alt, case_ref, ctrl_alt, ctrl_ref);
            let delta = case_af - ctrl_af;
            diff_ase.push(PairedAseSnp {
                chrom: idx.get_str(chroms[cid as usize].name).to_owned(),
                pos,
                ref_base,
                alt_base,
                gene_name: lookup_gene_name_at(idx, cid, pos),
                ctrl_ref,
                ctrl_alt,
                ctrl_alt_frac: ctrl_af,
                case_ref,
                case_alt,
                case_alt_frac: case_af,
                delta_alt_frac: delta,
                fisher_p: p,
                q_value: 1.0,
                significant: false,
            });
        }
    }

    let ase_pvals: Vec<f64> = diff_ase.iter().map(|s| s.fisher_p).collect();
    let ase_qvals = bh_adjust(&ase_pvals);
    for (s, q) in diff_ase.iter_mut().zip(ase_qvals) {
        s.q_value = q;
        s.significant = q <= cfg.max_ase_fdr && s.delta_alt_frac.abs() >= cfg.min_ase_delta;
    }
    diff_ase.sort_unstable_by(|a, b| {
        b.significant
            .cmp(&a.significant)
            .then_with(|| a.fisher_p.total_cmp(&b.fisher_p))
            .then_with(|| a.chrom.cmp(&b.chrom))
            .then_with(|| a.pos.cmp(&b.pos))
            .then_with(|| a.alt_base.cmp(&b.alt_base))
    });

    // Summarize per-arm Control-Het-Anchored LOH & Delta_BAF across all autosomal arms 1p..22q
    let mut arm_loh: Vec<PairedArmLohSummary> = Vec::new();
    for auto_num in 1..=22u32 {
        for suffix in ['p', 'q'] {
            let arm = format!("{auto_num}{suffix}");
            let hets = arm_het_obs.get(&arm);
            let ratios = arm_log2_ratios.get(&arm);
            let n_hets = hets.map(|v| v.len()).unwrap_or(0);
            let n_genes = ratios.map(|v| v.len()).unwrap_or(0);
            if n_hets == 0 && n_genes < 5 {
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
            let med_log2 = if let Some(r) = ratios {
                let mut rv = r.clone();
                median_f64(&mut rv)
            } else {
                0.0
            };

            let status = if n_hets >= 5 && frac_loh >= 0.50 {
                if med_log2 <= -0.25 {
                    "Acquired_Del_LOH"
                } else if med_log2 >= 0.30 {
                    "Acquired_Gain_LOH"
                } else {
                    "Acquired_cnLOH"
                }
            } else if n_hets >= 5 && med_delta >= 0.12 && med_log2 >= 0.25 {
                "Acquired_Gain_Imbalance"
            } else if n_genes >= 10 && med_log2 >= 0.35 && med_delta < 0.10 {
                "Acquired_Balanced_Gain"
            } else if n_genes >= 10 && med_log2 <= -0.35 {
                "Acquired_Loss"
            } else {
                "Unchanged"
            };

            arm_loh.push(PairedArmLohSummary {
                arm,
                ctrl_het_snps_tested: n_hets,
                median_ctrl_baf: med_ctrl,
                median_case_baf: med_case,
                median_delta_baf: med_delta,
                frac_loh_shift: frac_loh,
                n_genes_ratio: n_genes,
                median_log2_tpm_ratio: med_log2,
                status,
            });
        }
    }

    CompareResult {
        qc,
        variants: paired_vars,
        cnv,
        arm_loh,
        diff_ase,
        deg,
    }
}

/// Write paired Case-vs-Control QC summary (`<prefix>.compare.qc.tsv`).
pub fn write_compare_qc_tsv(path: &Path, res: &CompareResult) -> Result<()> {
    let f = File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BufWriter::new(f);
    let q = &res.qc;

    let n_acq = res
        .variants
        .iter()
        .filter(|v| v.class == CompareVariantClass::Acquired)
        .count();
    let n_exp = res
        .variants
        .iter()
        .filter(|v| v.class == CompareVariantClass::ClonalExpansion)
        .count();
    let n_lost = res
        .variants
        .iter()
        .filter(|v| v.class == CompareVariantClass::LostOrDepleted)
        .count();
    let n_unexp = res
        .variants
        .iter()
        .filter(|v| v.class == CompareVariantClass::ControlUnexpressed)
        .count();
    let n_shared = res
        .variants
        .iter()
        .filter(|v| v.class == CompareVariantClass::Shared)
        .count();
    let n_loh_arms = res
        .arm_loh
        .iter()
        .filter(|a| a.status != "Unchanged")
        .count();
    let n_sig_ase = res.diff_ase.iter().filter(|a| a.significant).count();

    let fp_label = |fp: &Option<SampleFingerprintReport>| -> String {
        match fp {
            Some(r) => {
                let top = r.top_matches.first().map(|m| m.name.as_str()).unwrap_or("NA");
                format!("{} ({}, contam={:.4})", r.status.as_str(), top, r.ref_free_contam.estimated_alpha)
            }
            None => "NoDB".to_owned(),
        }
    };
    let myco_label = |m: &Option<MicrobialQcReport>| -> String {
        match m {
            Some(r) => format!(
                "{} ({:.1}RPM, top={}, virus={}, xspec={})",
                r.mycoplasma_status,
                r.mycoplasma_rpm,
                r.top_mycoplasma_species,
                r.viral_hits_summary,
                r.cross_species_hits_summary
            ),
            None => "NA".to_owned(),
        }
    };

    writeln!(
        w,
        "Metric\tValue\n\
         Case_Sample\t{}\n\
         Control_Sample\t{}\n\
         Identity_Status\t{}\n\
         Shared_Kinship_SNPs\t{}\n\
         Concordance\t{:.4} ({}/{})\n\
         Opp_Hom_Rate\t{:.4} ({}/{})\n\
         Case_Sex\t{}\n\
         Control_Sex\t{}\n\
         Case_Fingerprint\t{}\n\
         Control_Fingerprint\t{}\n\
         Case_Microbial_QC\t{}\n\
         Control_Microbial_QC\t{}\n\
         Variants_Acquired\t{}\n\
         Variants_Clonal_Expansion\t{}\n\
         Variants_Lost_or_Depleted\t{}\n\
         Variants_Control_Unexpressed\t{}\n\
         Variants_Shared\t{}\n\
         Acquired_LOH_CNV_Arms\t{}\n\
         Acquired_Focal_Amplicons\t{}\n\
         Differential_ASE_SNPs\t{}/{}",
        q.case_name,
        q.control_name,
        q.identity_status,
        q.shared_kinship_snps,
        q.concordance,
        q.concordant_snps,
        q.shared_kinship_snps,
        q.opp_hom_rate,
        q.opp_hom_count,
        q.hom_both_count,
        q.case_sex.inferred_sex,
        q.control_sex.inferred_sex,
        fp_label(&q.case_fp),
        fp_label(&q.control_fp),
        myco_label(&q.case_microbial),
        myco_label(&q.control_microbial),
        n_acq,
        n_exp,
        n_lost,
        n_unexp,
        n_shared,
        n_loh_arms,
        res.cnv.amplicons.len(),
        n_sig_ase,
        res.diff_ase.len(),
    )?;
    w.flush()?;
    Ok(())
}

/// Write paired Case-vs-Control variant table (`<prefix>.compare.variants.tsv.gz`).
pub fn write_compare_variants_tsv_gz(path: &Path, vars: &[PairedVariantCall]) -> Result<()> {
    let f = File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BgzfWriter::new(BufWriter::new(f), Compression::fast());
    writeln!(
        w,
        "Chrom\tPos\tRef\tAlt\tType\tCompare_Class\tFilter\tCase_DP\tCase_ALT\tCase_VAF\tControl_DP\tControl_ALT\tControl_VAF\tDelta_VAF\tFisher_P\tQ_Value\tQUAL\tGene\tConsequence\tHGVS_p\tNMD_Status\tHotspot\tgnomAD_AF"
    )?;
    for v in vars {
        let c = &v.call;
        let nmd_label = if c.orf.nmd_escape != crate::orf::NmdEscape::None {
            c.orf.nmd_escape.as_str()
        } else if c.orf.is_nmd_sensitive {
            "NMD_Sensitive"
        } else {
            "None"
        };
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{:.4}\t{:+.4}\t{:.3e}\t{:.3e}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.chrom,
            c.pos,
            c.ref_seq,
            c.alt_seq,
            if c.is_indel { "INDEL" } else { "SNV" },
            v.class.as_str(),
            c.filter_string(),
            v.case_dp,
            v.case_alt,
            v.case_vaf,
            v.ctrl_dp,
            v.ctrl_alt,
            v.ctrl_vaf,
            v.delta_vaf,
            v.fisher_p,
            v.q_value,
            c.qual,
            if c.orf.gene_name.is_empty() { "." } else { &c.orf.gene_name },
            c.orf.consequence.as_str(),
            if c.orf.hgvsp.is_empty() { "." } else { &c.orf.hgvsp },
            nmd_label,
            c.hotspot_label.as_deref().unwrap_or("."),
            c.gnomad_af.map(|x| format!("{x:.5}")).unwrap_or_else(|| ".".to_owned()),
        )?;
    }
    w.finish()?;
    Ok(())
}

/// Write paired 2-sample (`CASE` + `CONTROL`) VCF v4.2 (`<prefix>.compare.variants.vcf.gz`).
pub fn write_compare_variants_vcf_gz(
    path: &Path,
    case_name: &str,
    control_name: &str,
    idx: &MmapIndex,
    vars: &[PairedVariantCall],
) -> Result<()> {
    let f = File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BgzfWriter::new(BufWriter::new(f), Compression::fast());
    writeln!(w, "##fileformat=VCFv4.2")?;
    writeln!(w, "##source=LorisCompare")?;
    for c in idx.chroms() {
        writeln!(w, "##contig=<ID={}>", idx.get_str(c.name))?;
    }
    writeln!(w, "##INFO=<ID=CMP_CLASS,Number=1,Type=String,Description=\"Case-vs-Control variant class\">")?;
    writeln!(w, "##INFO=<ID=DELTA_VAF,Number=1,Type=Float,Description=\"Case VAF minus Control VAF\">")?;
    writeln!(w, "##INFO=<ID=CMP_PVAL,Number=1,Type=Float,Description=\"Two-sided 2x2 Fisher exact p-value\">")?;
    writeln!(w, "##INFO=<ID=CMP_QVAL,Number=1,Type=Float,Description=\"BH-adjusted FDR\">")?;
    writeln!(w, "##INFO=<ID=GENE,Number=1,Type=String,Description=\"Gene symbol\">")?;
    writeln!(w, "##INFO=<ID=CSQ,Number=1,Type=String,Description=\"Coding consequence\">")?;
    writeln!(w, "##INFO=<ID=HGVSP,Number=1,Type=String,Description=\"Protein HGVS\">")?;
    writeln!(w, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")?;
    writeln!(w, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">")?;
    writeln!(w, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths (REF,ALT)\">")?;
    writeln!(w, "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Variant allele fraction\">")?;
    writeln!(
        w,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\t{}",
        case_name, control_name
    )?;

    // Sort by genomic coordinate for valid VCF order
    let mut sorted: Vec<&PairedVariantCall> = vars.iter().collect();
    sorted.sort_unstable_by(|a, b| {
        a.call
            .chrom_id
            .cmp(&b.call.chrom_id)
            .then_with(|| a.call.pos.cmp(&b.call.pos))
            .then_with(|| a.call.ref_seq.cmp(&b.call.ref_seq))
            .then_with(|| a.call.alt_seq.cmp(&b.call.alt_seq))
    });

    let gt_from_vaf = |dp: u32, alt: u32, vaf: f64| -> &'static str {
        if dp == 0 {
            "./."
        } else if alt <= 1 && vaf < 0.02 {
            "0/0"
        } else if vaf >= 0.85 {
            "1/1"
        } else {
            "0/1"
        }
    };

    for v in sorted {
        let c = &v.call;
        let case_ref = v.case_ref;
        let ctrl_ref = v.ctrl_ref;
        let gene = if c.orf.gene_name.is_empty() {
            "."
        } else {
            &c.orf.gene_name
        };
        let hgvsp = if c.orf.hgvsp.is_empty() {
            "."
        } else {
            &c.orf.hgvsp
        };
        writeln!(
            w,
            "{}\t{}\t.\t{}\t{}\t{:.1}\t{}\tCMP_CLASS={};DELTA_VAF={:.4};CMP_PVAL={:.3e};CMP_QVAL={:.3e};GENE={};CSQ={};HGVSP={}\tGT:DP:AD:AF\t{}:{}:{},{}:{:.4}\t{}:{}:{},{}:{:.4}",
            c.chrom,
            c.pos,
            c.ref_seq,
            c.alt_seq,
            c.qual,
            c.filter_string(),
            v.class.as_str(),
            v.delta_vaf,
            v.fisher_p,
            v.q_value,
            gene,
            c.orf.consequence.as_str(),
            hgvsp,
            gt_from_vaf(v.case_dp, v.case_alt, v.case_vaf),
            v.case_dp,
            case_ref,
            v.case_alt,
            v.case_vaf,
            gt_from_vaf(v.ctrl_dp, v.ctrl_alt, v.ctrl_vaf),
            v.ctrl_dp,
            ctrl_ref,
            v.ctrl_alt,
            v.ctrl_vaf,
        )?;
    }
    w.finish()?;
    Ok(())
}

/// Write Control-het-anchored per-arm `Delta_BAF` & acquired LOH table (`<prefix>.compare.loh.arms.tsv`).
pub fn write_compare_loh_arms_tsv(path: &Path, arms: &[PairedArmLohSummary]) -> Result<()> {
    let f = File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Arm\tControl_Het_SNPs\tMedian_Control_BAF\tMedian_Case_BAF\tMedian_Delta_BAF\tFrac_LOH_Shift\tGenes_Log2R\tMedian_Log2_TPM_Ratio\tStatus"
    )?;
    for a in arms {
        writeln!(
            w,
            "{}\t{}\t{:.4}\t{:.4}\t{:+.4}\t{:.4}\t{}\t{:+.4}\t{}",
            a.arm,
            a.ctrl_het_snps_tested,
            a.median_ctrl_baf,
            a.median_case_baf,
            a.median_delta_baf,
            a.frac_loh_shift,
            a.n_genes_ratio,
            a.median_log2_tpm_ratio,
            a.status,
        )?;
    }
    w.flush()?;
    Ok(())
}

/// Write paired differential ASE SNP table (`<prefix>.compare.ase.tsv.gz`).
pub fn write_compare_ase_tsv_gz(path: &Path, snps: &[PairedAseSnp]) -> Result<()> {
    let f = File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BgzfWriter::new(BufWriter::new(f), Compression::fast());
    writeln!(
        w,
        "Chrom\tPos\tRef\tAlt\tGene\tControl_REF\tControl_ALT\tControl_AltFrac\tCase_REF\tCase_ALT\tCase_AltFrac\tDelta_AltFrac\tFisher_P\tQ_Value\tSignificant"
    )?;
    for s in snps {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{:.4}\t{:+.4}\t{:.3e}\t{:.3e}\t{}",
            s.chrom,
            s.pos,
            s.ref_base as char,
            s.alt_base as char,
            s.gene_name,
            s.ctrl_ref,
            s.ctrl_alt,
            s.ctrl_alt_frac,
            s.case_ref,
            s.case_alt,
            s.case_alt_frac,
            s.delta_alt_frac,
            s.fisher_p,
            s.q_value,
            s.significant,
        )?;
    }
    w.finish()?;
    Ok(())
}

/// Write single-pass paired differential gene expression table (`<prefix>.compare.deg.tsv.gz`).
pub fn write_compare_deg_tsv_gz(path: &Path, deg: &[PairedDegRow]) -> Result<()> {
    let f = File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BgzfWriter::new(BufWriter::new(f), Compression::fast());
    writeln!(
        w,
        "Gene_ID\tGene_Name\tChrom\tControl_Counts\tCase_Counts\tControl_TPM\tCase_TPM\tLog2FC"
    )?;
    for d in deg {
        writeln!(
            w,
            "{}\t{}\t{}\t{:.2}\t{:.2}\t{:.4}\t{:.4}\t{:+.4}",
            d.gene_id,
            d.gene_name,
            d.chrom,
            d.control_counts,
            d.case_counts,
            d.control_tpm,
            d.case_tpm,
            d.log2_fc,
        )?;
    }
    w.finish()?;
    Ok(())
}
