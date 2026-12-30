//! Loris CLI: single-pass zero-BAM genomic profiling directly from bulk RNA-seq FASTQs.

#![forbid(unsafe_code)]

use clap::{Parser, Subcommand, ValueEnum};
use flate2::read::MultiGzDecoder;
use flate2::Compression;
use langur_core::align::StrandMode;
use langur_core::discover::DiscoverConfig;
use langur_core::index::MmapIndex;
use langur_core::io::QuantConfig;
use langur_core::quant::ApaConfig;
use loris_core::align_filter::DecoyNodeMask;
use loris_core::ase::{
    call_ase, write_ase_genes_tsv_gz_with_compression, write_ase_snps_tsv_gz_with_compression,
    AseConfig,
};
use loris_core::cis_splice::{
    call_cis_splice_variants, call_cis_splice_variants_with_jnc,
    write_cis_splice_tsv_gz_with_compression, CisSpliceConfig,
};
use loris_core::cnv::{
    call_cnv_and_amplicons, write_cnv_amplicons_tsv, write_cnv_arms_tsv, write_cnv_segments_tsv,
    CnvBaseline, CnvConfig, CnvState,
};
use loris_core::compare::{
    compare_profiles, write_compare_ase_tsv_gz, write_compare_deg_tsv_gz,
    write_compare_loh_arms_tsv, write_compare_qc_tsv, write_compare_variants_tsv_gz,
    write_compare_variants_vcf_gz, CompareConfig, CompareVariantClass,
};
use loris_core::fingerprint::{
    builtin_depmap_panel, compute_cohort_pairwise_kinship, discover_cohort_samples,
    fingerprint_sample, fingerprint_sample_builtin, infer_genetic_sex, rna_seq_fingerprint_config,
    run_cohort_qc, scan_fastq_qc, write_fastq_qc_outputs, write_fingerprint_tsv,
    write_fp_sites_tsv_gz_with_panel_compression, write_kinship_tsv, CohortQcConfig,
    FastqQcConfig, FastqQcExternalPanels, FastqQcInput, FingerprintPanel, QcAssayMode,
    SampleFingerprintReport, SampleGenotypeVector, SampleGenotypeVectorExt, SexQcReport,
};
use loris_core::io::BgzfWriter;
use loris_core::fusion::{
    extract_fusion_candidates, finalize_fusion_candidates, write_fusions_tsv, FusionConfig,
    StagedFusionCandidates,
};
use loris_core::index_preset::{build_variant_index, LorisIndexConfig, SjFormat};
use loris_core::joint::{
    run_single_pass_joint_compact_deferred, JointDiscoverOptions, JointOptions,
};
use loris_core::lann::{
    bind_lann_to_lidx, bind_lann_to_lidx_with_force, build_gann_from_files, BuildDbConfig,
    LannBinding, MicrobialCategory, MmapAnn,
};
use loris_core::microbial::{
    summarize_microbial, summarize_microbial_builtin, summarize_microbial_with_optional_ann,
    write_microbial_tsv, MicrobialScreenIndex, DEFAULT_MICROBIAL_STRIDE_SHIFT,
};
use loris_core::orf::OrfAnnotator;
use loris_core::pileup::{
    run_single_pass_profile_compact, CompactAlleleObsMap, PendingPostPass, ProfileConfig,
    ProfileResult, TrackedSiteIndex,
};
use loris_core::posthoc_compare::{
    compare_posthoc_replicates, write_posthoc_compare_ase_tsv_gz,
    write_posthoc_compare_fusions_tsv, write_posthoc_compare_kinship_tsv,
    write_posthoc_compare_loh_arms_tsv, write_posthoc_compare_qc_tsv,
    write_posthoc_compare_variants_tsv_gz, PosthocCompareConfig, PosthocVariantClass,
};
use loris_core::variants::{
    extract_variant_candidates, finalize_variant_candidates, write_variants_tsv_gz_with_options,
    write_variants_vcf_gz_with_options, StagedVariantCandidates, VariantCallConfig, VariantSiteSet,
    VariantsFilter,
};
use loris_core::xeno::{build_xeno_file, XenoFilterIndex};
use loris_core::{LorisError, Result};
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::Arc;
use std::time::Instant;

#[derive(Parser)]
#[command(
    name = "loris",
    version,
    about = "Single-pass zero-BAM genomic profiling directly from bulk RNA-seq FASTQs"
)]
struct Cli {
    /// Number of worker threads (default: all available logical CPUs).
    #[arg(short = 't', long = "threads", global = true)]
    threads: Option<usize>,

    #[command(subcommand)]
    command: Commands,
}

#[derive(Copy, Clone, Debug, Eq, PartialEq, ValueEnum)]
enum CliVariantsFilter {
    /// Emit all candidate rows (default).
    All,
    /// Emit only PASS variants (`Filter == "PASS"`).
    Pass,
    /// Exclude germline (`Likely_Germline`) and RNA editing (`RNA_Edit`) rows.
    NonGermline,
    /// Emit only PASS non-germline, non-editing variants (retains hotspots, NMD rescue, and somatic/CRISPR indels).
    SomaticPass,
}

impl From<CliVariantsFilter> for VariantsFilter {
    #[inline]
    fn from(v: CliVariantsFilter) -> Self {
        match v {
            CliVariantsFilter::All => VariantsFilter::All,
            CliVariantsFilter::Pass => VariantsFilter::Pass,
            CliVariantsFilter::NonGermline => VariantsFilter::NonGermline,
            CliVariantsFilter::SomaticPass => VariantsFilter::SomaticPass,
        }
    }
}

#[derive(Subcommand)]
enum Commands {
    /// Build a variant-grade `.lidx v2` splice-graph index (100% Langur-compatible with tightened decoys and optional `--sj` / `--pas` novel splice-junction supplementation).
    Index {
        /// Reference genome FASTA (plain or `.fa.gz`).
        #[arg(long = "fasta")]
        fasta: PathBuf,
        /// Reference GTF2.2 annotation (plain or `.gtf.gz`).
        #[arg(long = "gtf")]
        gtf: PathBuf,
        /// Output `.lidx` path.
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Minimizer k-mer size (odd, 13..=31, default 17).
        #[arg(long = "k", default_value_t = 17)]
        k: usize,
        /// Minimizer window size (default 8).
        #[arg(long = "w", default_value_t = 8)]
        w: usize,
        /// Decoy window padding in bp (variant-grade default: 250).
        #[arg(long = "decoy-pad", default_value_t = 250)]
        decoy_pad: usize,
        /// Minimum distinct CSG-colliding minimizers per decoy cluster (variant-grade default: 2).
        #[arg(long = "decoy-min-hits", default_value_t = 2)]
        decoy_min_hits: usize,
        /// Maximum CSG postings per minimizer eligible to seed decoys (variant-grade default: 128).
        #[arg(long = "decoy-max-csg-occ", default_value_t = 128)]
        decoy_max_csg_occ: usize,
        /// Maximum decoy postings per minimizer (variant-grade default: 64).
        #[arg(long = "max-decoy-occ", default_value_t = 64)]
        max_decoy_occ: usize,
        /// Splice-junction table(s) for novel/cryptic splice-site supplementation
        /// (supports `loris --emit-novel-sj` / `langur discover` TSV, STAR `SJ.out.tab`,
        /// regtools BED12, `.jnc.gz`, or BED6; repeatable or comma-separated).
        #[arg(long = "sj", value_delimiter = ',')]
        sj: Vec<PathBuf>,
        /// Minimum aggregated spliced read support required to incorporate a novel `--sj` splice site (default 1).
        #[arg(long = "sj-min-reads", default_value_t = 1)]
        sj_min_reads: usize,
        /// Minimum depth-invariant anchor junction fraction required to incorporate a novel `--sj` junction (default 0.0 = off).
        #[arg(long = "sj-min-frac", default_value_t = 0.0)]
        sj_min_frac: f64,
        /// Allow `--sj` splice junctions where neither donor nor acceptor is annotated.
        #[arg(long = "sj-both-novel", default_value_t = false)]
        sj_both_novel: bool,
        /// Format of `--sj` input file(s): `auto` (default), `star`, `bed12`, `bed`, `jnc`, or `tsv`.
        #[arg(long = "sj-format", default_value = "auto")]
        sj_format: String,
        /// Optional PAS cleavage-site BED file (PolyASite 2.0 / PolyA_DB / `--emit-novel-pas` / `discover --pas-out`; plain or `.gz`)
        /// used alongside `--sj` to bound orphan intronic spliced-IPA acceptors into exact `AL` terminal exons.
        #[arg(long = "pas")]
        pas: Option<PathBuf>,
        /// Minimum BED col-5 score floor for `--pas` sites when bounding orphan intronic spliced IPA (default 0.0).
        #[arg(long = "pas-min-score", default_value_t = 0.0)]
        pas_min_score: f64,
    },

    /// Inspect a `.lidx v2` splice-graph index (chroms, genes, nodes, decoys, minimizers, optional full CRC32 check).
    InspectIndex {
        /// Path to `.lidx v2` splice-graph index.
        #[arg(short = 'x', long = "index")]
        index: PathBuf,
        /// Verify full parallel CRC32 checksums across all sections including decoys.
        #[arg(long = "verify-crc", default_value_t = false)]
        verify_crc: bool,
    },

    /// Compile open-license annotation & DepMap/CCLE cell-line fingerprint tracks into a canonical `.gann v1` (`GENANN01`) mmap DB.
    BuildDb {
        /// Output `.gann` database path.
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Optional `.lidx v2` index to restrict gnomAD/REDIportal tracks to exonic CSG intervals.
        #[arg(short = 'x', long = "index")]
        index: Option<PathBuf>,
        /// Optional reference genome FASTA (plain or `.fa.gz`) used with `--index` to populate `±20 bp` intronic splice flanks and subtract human microbial k-mers.
        #[arg(long = "fasta")]
        fasta: Option<PathBuf>,
        /// Optional human GTF2.2 annotation (plain or `.gtf.gz`) paired with `--fasta` to subtract spliced human exon-exon junction and 1-bp exonic k-mers from the microbial/cross-species panel.
        #[arg(long = "gtf")]
        gtf: Option<PathBuf>,
        /// Optional gnomAD exonic VCF or TSV (`chrom pos ref alt af_popmax`).
        #[arg(long = "gnomad")]
        gnomad: Option<PathBuf>,
        /// Minimum popmax AF for retaining a gnomAD SNP (default: 1e-4).
        #[arg(long = "min-gnomad-af", default_value_t = 1e-4)]
        min_gnomad_af: f32,
        /// Minimum MAF for flagging a common BAF/ASE SNP (default: 0.01).
        #[arg(long = "common-baf-min-af", default_value_t = 0.01)]
        common_baf_min_af: f32,
        /// Optional REDIportal RNA editing table (TSV or `.gz`).
        #[arg(long = "rediportal")]
        rediportal: Option<PathBuf>,
        /// Optional ClinVar VCF (retains Pathogenic / Likely_pathogenic / Oncogenic entries).
        #[arg(long = "clinvar")]
        clinvar: Option<PathBuf>,
        /// Optional open-license hotspot TSV (CancerHotspots / CIViC / TSG NMD-rescue).
        #[arg(long = "hotspots")]
        hotspots: Option<PathBuf>,
        /// Optional Panel-of-Normals recurrent artifact VCF or TSV.
        #[arg(long = "pon")]
        pon: Option<PathBuf>,
        /// Optional explicit fingerprint SNP list TSV.
        #[arg(long = "fp-snps")]
        fp_snps: Option<PathBuf>,
        /// Optional DepMap/CCLE cell-line metadata CSV/TSV (`Model.csv`).
        #[arg(long = "cell-lines-meta")]
        cell_lines_meta: Option<PathBuf>,
        /// Optional Cellosaurus synonym / PatientID cluster TSV.
        #[arg(long = "cellosaurus-synonyms")]
        cellosaurus_synonyms: Option<PathBuf>,
        /// Optional cell-line genotype matrix (multi-sample VCF or wide TSV/CSV).
        #[arg(long = "cell-lines-gt")]
        cell_lines_gt: Option<PathBuf>,
        /// Optional custom biological masked regions BED/TSV.
        #[arg(long = "masked-regions")]
        masked_regions: Option<PathBuf>,
        /// Disable built-in GRCh38 imprinted/HLA/Ig/TCR masked regions.
        #[arg(long = "no-builtin-masks")]
        no_builtin_masks: bool,
        /// Keep fingerprint SNPs even if they overlap REDIportal editing sites.
        #[arg(long = "keep-editing-fp-snps")]
        keep_editing_fp_snps: bool,
        /// Optional microbial/viral/cross-species contamination panel manifest TSV
        /// (`Name \t Category \t Accession \t Fasta_Path`).
        #[arg(long = "microbial-manifest")]
        microbial_manifest: Option<PathBuf>,
        /// Log2 hash-subsampling stride for microbial k-mers (default 3 => stride 8 = 12.5% density).
        #[arg(long = "microbial-stride-shift", default_value_t = DEFAULT_MICROBIAL_STRIDE_SHIFT)]
        microbial_stride_shift: u8,
    },

    /// Inspect a `.gann`, `.lann`, or `.sann` companion DB and optionally validate REF-base compatibility against a `.lidx v2` index.
    InspectDb {
        /// Path to companion DB file (`.gann`, `.lann`, or `.sann`).
        #[arg(short = 'd', long = "db")]
        db: PathBuf,
        /// Optional `.lidx v2` index to verify chromosome binding and REF-base agreement.
        #[arg(short = 'x', long = "index")]
        index: Option<PathBuf>,
        /// Verify full parallel CRC32 checksums across all DB sections.
        #[arg(long = "verify-crc", default_value_t = false)]
        verify_crc: bool,
    },

    /// Build a compact human-subtracted `.xeno v1` full-transcriptome cross-species read filter
    /// (e.g., full Ensembl `Mus musculus` GRCm39 transcriptome for PDX / MEF-feeder / index-hopping).
    BuildXeno {
        /// One or more non-human reference FASTA files (plain or `.fa.gz`).
        #[arg(long = "fasta", required = true)]
        fasta: Vec<PathBuf>,
        /// Optional human reference genome FASTA (plain or `.fa.gz`) to subtract exact human 25-mers.
        #[arg(long = "human-fasta")]
        human_fasta: Option<PathBuf>,
        /// Optional human `.lidx v2` index to subtract CSG exonic and spliced exon-exon junction 25-mers.
        #[arg(short = 'x', long = "index")]
        index: Option<PathBuf>,
        /// Species label stored in header (max 28 ASCII bytes, default `Mus_musculus_GRCm39`).
        #[arg(long = "label", default_value = "Mus_musculus_GRCm39")]
        label: String,
        /// Log2 hash-subsampling stride (`3` => 1/8 = 12.5% density, ~20 MB for full mouse cDNA).
        #[arg(long = "stride-shift", default_value_t = DEFAULT_MICROBIAL_STRIDE_SHIFT)]
        stride_shift: u8,
        /// Output `.xeno` file path.
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
    },

    /// Run single-pass zero-BAM genomic profiling (pileup, expressed SNVs, TPMs, sex & cell-line QC).
    Profile {
        /// Path to `.lidx v2` splice-graph index.
        #[arg(short = 'x', long = "index")]
        index: PathBuf,
        /// Optional `.gann` / `.lann` / `.sann` companion annotation & cell-line fingerprint DB
        /// (overrides built-in QC with full gnomAD/ClinVar/REDIportal/splice-flanks/PDX tracks).
        #[arg(short = 'd', long = "db")]
        db: Option<PathBuf>,
        /// Disable built-in DepMap cell-line fingerprinting + Mycoplasma/viral/vector QC when `-d`/`--db` is omitted.
        #[arg(long = "no-qc", default_value_t = false)]
        no_qc: bool,
        /// Allow proceeding with a warning if companion DB REF alleles disagree with `.lidx`.
        #[arg(long = "force-db", default_value_t = false)]
        force_db: bool,
        /// Optional reference GTF2.2 for standalone ORF / protein HGVS / 50-nt EJC NMD + NMD_Escape annotation.
        #[arg(long = "gtf")]
        gtf: Option<PathBuf>,
        /// Optional matched normal VCF/TSV for somatic subtraction.
        #[arg(long = "normal")]
        normal: Option<PathBuf>,
        /// Optional Panel of Normals (PoN) VCF/TSV artifact blacklist.
        #[arg(long = "pon")]
        pon: Option<PathBuf>,
        /// Optional diploid normal/panel gene TPM baseline TSV (plain or `.gz`) for CNV log2-ratio calibration.
        #[arg(long = "cnv-baseline")]
        cnv_baseline: Option<PathBuf>,
        /// R1 (or single-end, or interleaved paired-end) FASTQ file(s): plain, `.fastq.gz`,
        /// comma-separated multi-lane paths (`L1_R1.fq.gz,L2_R1.fq.gz`), or `-` for stdin.
        #[arg(short = '1', long = "r1")]
        r1: PathBuf,
        /// Optional R2 paired-end FASTQ file(s): plain, `.fastq.gz`, or comma-separated multi-lane paths.
        #[arg(short = '2', long = "r2")]
        r2: Option<PathBuf>,
        /// Treat `-1` as an interleaved paired-end FASTQ stream (`R1, R2, R1, R2, ...`; e.g., piped from `sracha fastq --split interleaved -Z` or `sracha get <ACC> -Z --split interleaved`).
        #[arg(long = "interleaved", conflicts_with = "r2")]
        interleaved: bool,
        /// Output file prefix (emits `.qc.tsv`, `.fp_sites.tsv.gz`, `.gene.tpm.tsv.gz`, `.variants.{tsv,vcf}.gz`, etc.).
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Optional explicit sample name for VCF header, `.qc.tsv`, and `cohort-qc` (defaults to `-o` filename).
        #[arg(long = "sample-name")]
        sample_name: Option<String>,
        /// UMI handling mode (`none`; unified suite flag).
        #[arg(long = "umi-mode", default_value = "none")]
        umi_mode: String,
        /// Library strandedness (`auto`, `fr`, `rf`, `unstranded`; default `auto`).
        #[arg(long = "stranded", default_value = "auto")]
        stranded: String,
        /// Minimum Phred base quality (default 20).
        #[arg(long = "min-bq", default_value_t = 20)]
        min_bq: u8,
        /// Minimum total depth for variant calling (default 10).
        #[arg(long = "min-dp", default_value_t = 10)]
        min_dp: u32,
        /// Minimum ALT read count for variant calling (default 3).
        #[arg(long = "min-alt", default_value_t = 3)]
        min_alt: u32,
        /// Minimum VAF for baseline PASS calls (default 0.05; guarded NMD rescue reaches 0.03).
        #[arg(long = "min-vaf", default_value_t = 0.05)]
        min_vaf: f64,
        /// Minimum gnomAD popmax AF to classify non-hotspot SNVs as `Likely_Germline` (default 0.001).
        #[arg(long = "germline-gnomad-af", default_value_t = 0.001)]
        germline_gnomad_af: f32,
        /// Minimum alignment-score margin over paralogs (default 6).
        #[arg(long = "paralog-margin", default_value_t = 6)]
        paralog_margin: i32,
        /// Minimum alignment-score margin over genomic decoys (default 6).
        #[arg(long = "decoy-margin", default_value_t = 6)]
        decoy_margin: i32,
        /// Exclude mapped reads carrying mismatches (`>= 2`) or soft-clips (`>= 8 bp`) that match
        /// `>= 2` human-subtracted cross-species k-mers in `.gann`/`.lann` (e.g., *Mus musculus* PDX/feeder/index-hopping)
        /// before pileup, variants, ASE, and TPM/Langur quantification.
        #[arg(long = "filter-xspecies", default_value_t = false)]
        filter_xspecies: bool,
        /// Optional compact full-transcriptome `.xeno v1` cross-species read filter (built via `loris build-xeno`).
        #[arg(long = "xeno-filter")]
        xeno_filter: Option<PathBuf>,
        /// Optional Langur `quant` output prefix to emit splicing PSI, 3'-UTR APA (ON by default),
        /// gene/isoform TPM, junctions, and library QC (`.psi.gz`, `.apa.gz`, `.gene.tpm.gz`,
        /// `.isoform.tpm.gz`, `.jnc.gz`, `.map.gz`) with 5'-hexamer + GC bias correction ON by
        /// default in the exact same single alignment pass (matching standalone `langur quant`).
        /// Skips writing duplicate `<out>.gene.tpm.tsv.gz` (Langur emits `<q_prefix>.gene.tpm.gz`).
        #[arg(long = "emit-langur-quant")]
        emit_langur_quant: Option<PathBuf>,
        /// Skip writing `<out>.variants.vcf.gz` (retains `<out>.variants.tsv.gz`; avoids double
        /// serialization and BGZF compression on large cohorts).
        #[arg(long = "no-vcf", default_value_t = false)]
        no_vcf: bool,
        /// BGZF gzip compression level (`0..=9`; default `1` = fast) applied to Loris-owned `.gz`
        /// outputs and forwarded to Langur when `--emit-langur-quant` is set.
        #[arg(long = "gzip-level", default_value_t = 1)]
        gzip_level: u32,
        /// Emit `.` placeholders for `.psi.gz` columns 12–14 (`Inc_Paths`, `Exc_Paths`, `Edges`)
        /// on expressed events while preserving the exact 15-column lockstep schema (requires `--emit-langur-quant`).
        #[arg(long = "compact-psi", default_value_t = false, requires = "emit_langur_quant")]
        compact_psi: bool,
        /// Skip writing `<q_prefix>.jnc.gz` when `--emit-langur-quant` is set.
        #[arg(long = "no-jnc", default_value_t = false, requires = "emit_langur_quant")]
        no_jnc: bool,
        /// Skip writing `<q_prefix>.isoform.tpm.gz` when `--emit-langur-quant` is set.
        #[arg(long = "no-isoform-tpm", default_value_t = false, requires = "emit_langur_quant")]
        no_isoform_tpm: bool,
        /// Row-level filter applied when serializing `.variants.{tsv,vcf}.gz` (default `all`;
        /// `.qc.tsv` summary counts remain unchanged across all modes).
        #[arg(long = "variants-filter", value_enum, default_value_t = CliVariantsFilter::All)]
        variants_filter: CliVariantsFilter,
        /// Optional external 3'-UTR PAS BED/TSV file (e.g., PolyASite 2.0) overriding the default
        /// GTF-derived `.lidx` PAS sites for Langur APA quantification (requires `--emit-langur-quant`).
        #[arg(long = "apa-bed", alias = "pas", conflicts_with = "no_apa")]
        apa_bed: Option<PathBuf>,
        /// Disable Langur 3'-UTR APA quantification (`.apa.gz`) when `--emit-langur-quant` is set.
        #[arg(long = "no-apa", default_value_t = false)]
        no_apa: bool,
        /// Disable Langur 5'-hexamer + GC bias correction when `--emit-langur-quant` is set.
        #[arg(long = "no-biascorrect", visible_alias = "no-bias-correct", default_value_t = false)]
        no_biascorrect: bool,
        /// Number of complex-event Gibbs posterior draws for Langur PSI (default 100; 0 disables Gibbs).
        #[arg(long = "gibbs-samples", default_value_t = 100)]
        gibbs_samples: usize,
        /// Optional single-pass novel cryptic splice-junction TSV output (requires `--genome-fasta`; no `.lidx` rebuild).
        #[arg(long = "emit-novel-sj")]
        emit_novel_sj: Option<PathBuf>,
        /// Optional single-pass de novo poly(A) cleavage-site BED output (requires `--genome-fasta`; no `.lidx` rebuild).
        #[arg(long = "emit-novel-pas")]
        emit_novel_pas: Option<PathBuf>,
        /// Reference genome FASTA (ideally with companion `.fai`) for Pass-2 resolution of `--emit-novel-sj` / `--emit-novel-pas`.
        #[arg(long = "genome-fasta")]
        genome_fasta: Option<PathBuf>,
        /// Minimum supporting reads per discovered novel junction/PAS (default 3).
        #[arg(long = "discover-min-reads", default_value_t = 3)]
        discover_min_reads: u32,
    },

    /// Fast, alignment-free, zero-index forensic QC on raw FASTQ/FASTA streams (cell-line auth,
    /// contamination, Mycoplasma/viral/vector screen, sex QC, and cohort-qc `.fp_sites.tsv.gz`).
    Qc {
        /// Input R1 (or single-end / interleaved) FASTQ/FASTA file (`.gz`/BGZF or `-` for stdin).
        #[arg(short = '1', long = "r1")]
        r1: PathBuf,
        /// Optional input R2 FASTQ/FASTA file for paired-end libraries.
        #[arg(short = '2', long = "r2", conflicts_with = "interleaved")]
        r2: Option<PathBuf>,
        /// Treat `-1`/`--r1` as an interleaved paired-end stream (e.g. from `sracha get ... -Z --split interleaved`).
        #[arg(long = "interleaved", default_value_t = false)]
        interleaved: bool,
        /// Optional `.gann` / `.lann` companion DB (built-in DepMap + Mycoplasma/viral/vector panels used automatically when omitted).
        #[arg(short = 'd', long = "db")]
        db: Option<PathBuf>,
        /// Output file prefix (writes `<out>.qc.tsv`, `<out>.fp_sites.tsv.gz`, `<out>.fingerprint.tsv`, `<out>.microbial.tsv`).
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Sample name emitted in output tables (defaults to basename of `-o`/`--out`).
        #[arg(long = "sample-name")]
        sample_name: Option<String>,
        /// Maximum reads (SE) or read pairs (PE/interleaved) to scan (`0` = unlimited, default 5000000).
        #[arg(long = "max-reads", default_value_t = 5_000_000)]
        max_reads: usize,
        /// Assay classification mode (`auto`, `rna`, or `dna`; default `auto`).
        #[arg(long = "assay", default_value = "auto")]
        assay: String,
        /// Minimum Phred base quality at the SNP base position (ignored for FASTA; default 20).
        #[arg(long = "min-bq", default_value_t = 20)]
        min_bq: u8,
    },

    /// Unified cross-assay cohort QC & pairwise sample-swap kinship: merge outputs from any of
    /// `loris`, `spurfowl`, or `drongo` (directories, prefixes, `.qc.tsv`, `.fp_sites.tsv.gz`, or
    /// manifests), OR batch-profile a FASTQ sample sheet (`-s` + `-x`).
    CohortQc {
        /// One or more directories, sample prefixes, `.qc.tsv`, `.fp_sites.tsv.gz`, or manifest
        /// files from any of `loris`, `spurfowl`, or `drongo` (post-hoc cross-assay merge mode).
        #[arg(short = 'i', long = "inputs", num_args = 1..)]
        inputs: Vec<PathBuf>,
        /// Positional input paths (alternative to `-i`/`--inputs`).
        #[arg(value_name = "INPUT")]
        positional_inputs: Vec<PathBuf>,
        /// Output prefix in post-hoc merge mode (writes `<out>.cohort_qc.tsv`,
        /// `<out>.cohort_kinship.tsv`, `<out>.cohort_swaps.tsv`, and optional
        /// `<out>.cohort_median_baseline.tsv` when >= 3 RNA-seq TPM tables are present), or
        /// output directory in `--samples` batch mode.
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Optional FASTQ sample sheet TSV (`sample_name \t r1_path [\t r2_path]`) for single-process batch profiling (requires `-x`/`--index`).
        #[arg(short = 's', long = "samples")]
        samples: Option<PathBuf>,
        /// Path to `.lidx v2` splice-graph index (required only when `--samples` is given).
        #[arg(short = 'x', long = "index")]
        index: Option<PathBuf>,
        /// Optional `.gann` / `.lann` / `.sann` companion annotation & cell-line fingerprint DB (batch mode).
        #[arg(short = 'd', long = "db")]
        db: Option<PathBuf>,
        /// Allow proceeding with a warning if companion DB REF alleles disagree with `.lidx` (batch mode).
        #[arg(long = "force-db", default_value_t = false)]
        force_db: bool,
        /// Optional reference GTF2.2 for standalone ORF / protein HGVS / NMD annotation (batch mode).
        #[arg(long = "gtf")]
        gtf: Option<PathBuf>,
        /// Library strandedness (`auto`, `fr`, `rf`, `unstranded`; default `auto`; batch mode).
        #[arg(long = "stranded", default_value = "auto")]
        stranded: String,
        /// Minimum site depth for pairwise kinship SNPs (default 10).
        #[arg(long = "kinship-min-dp", default_value_t = 10)]
        kinship_min_dp: u32,
        /// Minimum shared sites required to classify a sample pair in post-hoc merge mode (default 15).
        #[arg(long = "min-shared-sites", default_value_t = 15)]
        min_shared_sites: usize,
        /// Optional diploid normal/panel gene TPM baseline TSV (plain or `.gz`) for per-sample CNV calling (batch mode).
        #[arg(long = "cnv-baseline")]
        cnv_baseline: Option<PathBuf>,
        /// Exclude mapped reads matching human-subtracted cross-species k-mers in DB (batch mode).
        #[arg(long = "filter-xspecies", default_value_t = false)]
        filter_xspecies: bool,
        /// Optional compact full-transcriptome `.xeno v1` cross-species read filter (batch mode).
        #[arg(long = "xeno-filter")]
        xeno_filter: Option<PathBuf>,
    },

    /// Compare Case vs. Control RNA-seq (either post-hoc multi-replicate from existing `loris profile`
    /// outputs via `--case-prefixes`/`--control-prefixes`, or 1-vs-1 directly from FASTQs via `-x` +
    /// `--case-r1`/`--control-r1`).
    Compare {
        /// Case `loris profile` output prefixes for post-hoc multi-replicate comparison (comma-separated or repeatable; zero re-alignment).
        #[arg(
            long = "case-prefixes",
            value_delimiter = ',',
            num_args = 1..,
            conflicts_with_all = ["index", "case_r1", "case_r2", "control_r1", "control_r2"],
            help_heading = "Post-Hoc Replicate Inputs"
        )]
        case_prefixes: Vec<PathBuf>,
        /// Control `loris profile` output prefixes for post-hoc multi-replicate comparison (comma-separated or repeatable; zero re-alignment).
        #[arg(
            long = "control-prefixes",
            value_delimiter = ',',
            num_args = 1..,
            conflicts_with_all = ["index", "case_r1", "case_r2", "control_r1", "control_r2"],
            help_heading = "Post-Hoc Replicate Inputs"
        )]
        control_prefixes: Vec<PathBuf>,
        /// Minimum PASS Case replicates for `Putative_Acquired`/`Clonal_Expansion`/`Acquired_Fusion`
        /// in post-hoc mode (default: strict majority `(N/2 + 1).min(N)`).
        #[arg(long = "min-case-reps", requires = "case_prefixes", help_heading = "Post-Hoc Replicate Inputs")]
        min_case_reps: Option<usize>,
        /// Minimum PASS Control replicates for `Lost_or_Depleted`/`Lost_Fusion` in post-hoc mode
        /// (default: strict majority `(M/2 + 1).min(M)`).
        #[arg(long = "min-control-reps", requires = "control_prefixes", help_heading = "Post-Hoc Replicate Inputs")]
        min_control_reps: Option<usize>,
        /// Minimum mean Control gene TPM to call `Putative_Acquired` vs. `Control_Gene_Unexpressed` in post-hoc mode (default 1.0).
        #[arg(long = "min-ctrl-gene-tpm", default_value_t = 1.0, requires = "case_prefixes", help_heading = "Post-Hoc Replicate Inputs")]
        min_ctrl_gene_tpm: f64,
        /// BGZF compression level (`0..=9`; default `1` = fast) for `.gz` outputs in post-hoc mode.
        #[arg(long = "gzip-level", default_value_t = 1, help_heading = "Post-Hoc Replicate Inputs")]
        gzip_level: u32,
        /// Path to `.lidx v2` splice-graph index (1-vs-1 FASTQ mode).
        #[arg(short = 'x', long = "index", help_heading = "1-vs-1 FASTQ Inputs")]
        index: Option<PathBuf>,
        /// Optional `.gann` / `.lann` / `.sann` companion annotation & cell-line/microbial DB (1-vs-1 FASTQ mode).
        #[arg(short = 'd', long = "db", help_heading = "1-vs-1 FASTQ Inputs")]
        db: Option<PathBuf>,
        /// Allow proceeding with a warning if companion DB REF alleles disagree with `.lidx`.
        #[arg(long = "force-db", default_value_t = false, help_heading = "1-vs-1 FASTQ Inputs")]
        force_db: bool,
        /// Optional reference GTF2.2 for standalone ORF / protein HGVS / NMD annotation (1-vs-1 FASTQ mode).
        #[arg(long = "gtf", help_heading = "1-vs-1 FASTQ Inputs")]
        gtf: Option<PathBuf>,
        /// Optional Panel of Normals (PoN) VCF/TSV artifact blacklist (1-vs-1 FASTQ mode).
        #[arg(long = "pon", help_heading = "1-vs-1 FASTQ Inputs")]
        pon: Option<PathBuf>,
        /// Case sample/group label (e.g., `HCC827_GR` or `Resistant`, default `CASE`).
        #[arg(long = "case-name", default_value = "CASE")]
        case_name: String,
        /// Case R1 (or single-end) FASTQ file (1-vs-1 FASTQ mode).
        #[arg(long = "case-r1", help_heading = "1-vs-1 FASTQ Inputs")]
        case_r1: Option<PathBuf>,
        /// Optional Case R2 paired-end FASTQ file (1-vs-1 FASTQ mode).
        #[arg(long = "case-r2", help_heading = "1-vs-1 FASTQ Inputs")]
        case_r2: Option<PathBuf>,
        /// Control sample/group label (e.g., `HCC827_Par` or `Parental`, default `CONTROL`).
        #[arg(long = "control-name", default_value = "CONTROL")]
        control_name: String,
        /// Control R1 (or single-end) FASTQ file (1-vs-1 FASTQ mode).
        #[arg(long = "control-r1", help_heading = "1-vs-1 FASTQ Inputs")]
        control_r1: Option<PathBuf>,
        /// Optional Control R2 paired-end FASTQ file (1-vs-1 FASTQ mode).
        #[arg(long = "control-r2", help_heading = "1-vs-1 FASTQ Inputs")]
        control_r2: Option<PathBuf>,
        /// Output prefix (post-hoc mode emits `.compare.{qc,kinship,fusions,loh.arms}.tsv` + `.compare.{variants,ase}.tsv.gz`; FASTQ mode emits `.compare.qc.tsv`, `.compare.variants.{tsv,vcf}.gz`, `.compare.loh.arms.tsv`, `.compare.cnv.{arms,segments,amplicons}.tsv`, `.compare.ase.tsv.gz`, `.compare.deg.tsv.gz`).
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Library strandedness (`auto`, `fr`, `rf`, `unstranded`; default `auto`).
        #[arg(long = "stranded", default_value = "auto")]
        stranded: String,
        /// Minimum Phred base quality (default 20).
        #[arg(long = "min-bq", default_value_t = 20)]
        min_bq: u8,
        /// Minimum total depth for variant calling (default 10).
        #[arg(long = "min-dp", default_value_t = 10)]
        min_dp: u32,
        /// Minimum ALT read count for variant calling (default 3).
        #[arg(long = "min-alt", default_value_t = 3)]
        min_alt: u32,
        /// Minimum VAF for baseline PASS calls (default 0.05).
        #[arg(long = "min-vaf", default_value_t = 0.05)]
        min_vaf: f64,
        /// Minimum gnomAD popmax AF to classify non-hotspot SNVs as `Likely_Germline` (default 0.001).
        #[arg(long = "germline-gnomad-af", default_value_t = 0.001)]
        germline_gnomad_af: f32,
        /// Minimum alignment-score margin over paralogs (default 6).
        #[arg(long = "paralog-margin", default_value_t = 6)]
        paralog_margin: i32,
        /// Minimum alignment-score margin over genomic decoys (default 6).
        #[arg(long = "decoy-margin", default_value_t = 6)]
        decoy_margin: i32,
        /// Exclude mapped reads matching human-subtracted cross-species k-mers in `.lann` (PDX/feeder/index-hopping).
        #[arg(long = "filter-xspecies", default_value_t = false)]
        filter_xspecies: bool,
        /// Optional compact full-transcriptome `.xeno v1` cross-species read filter (built via `loris build-xeno`).
        #[arg(long = "xeno-filter")]
        xeno_filter: Option<PathBuf>,
    },
}

struct CohortSampleSummary {
    // Unified 10 leading columns (shared with Spurfowl & Drongo)
    sample: String,
    total_fragments: u64,
    mapped_pct: String,
    duplicate_pct: String,
    inferred_sex: String,
    contam_alpha: String,
    contam_status: String,
    fp_status: String,
    fp_top_match: String,
    myco_status: String,
    // Loris RNA-seq columns
    variant_pass_pct: String,
    strand: String,
    fp_top_lod: String,
    fp_mixture: String,
    myco_rpm: String,
    top_myco: String,
    viral_hits: String,
    cross_species_hits: String,
    vector_hits: String,
    pass_snvs: String,
    pass_indels: String,
    pass_fusions: String,
    top_fusion: String,
    sig_ase_genes: String,
    sig_cis_asts: String,
    altered_cnv_arms: String,
    focal_amplicons: String,
    top_amplicon: String,
}

#[derive(Copy, Clone)]
struct ProfileQcMetrics {
    total_reads: u64,
    mapped_reads: u64,
    variant_pass_reads: u64,
    paralog_filtered_reads: u64,
    decoy_filtered_reads: u64,
    xspecies_filtered_reads: u64,
    overlapping_gene_tie_reads: u64,
    resolved_strand_mode: StrandMode,
    mean_read_len: f64,
    mean_frag_len: Option<f64>,
    elapsed_secs: f64,
}

impl ProfileQcMetrics {
    fn from_profile<A>(profile: &ProfileResult<A>) -> Self {
        Self {
            total_reads: profile.total_reads,
            mapped_reads: profile.mapped_reads,
            variant_pass_reads: profile.variant_pass_reads,
            paralog_filtered_reads: profile.paralog_filtered_reads,
            decoy_filtered_reads: profile.decoy_filtered_reads,
            xspecies_filtered_reads: profile.xspecies_filtered_reads,
            overlapping_gene_tie_reads: profile.overlapping_gene_tie_reads,
            resolved_strand_mode: profile.resolved_strand_mode,
            mean_read_len: profile.mean_read_len,
            mean_frag_len: profile.mean_frag_len,
            elapsed_secs: profile.elapsed_secs,
        }
    }
}

struct StagedProfileOutputs {
    metrics: ProfileQcMetrics,
    eff_var_cfg: VariantCallConfig,
    staged_variants: StagedVariantCandidates,
    staged_fusions: StagedFusionCandidates,
    fp_rep_opt: Option<SampleFingerprintReport>,
    sex_opt: Option<SexQcReport>,
    ase_null_alt_frac: f64,
    ase_estimated_rho: f64,
    ase_snps_len: usize,
    sig_ase_genes: usize,
    cis_calls_len: usize,
    sig_cis_hits: usize,
    cnv_baseline_mode: &'static str,
    altered_arms: usize,
    cnv_arms_len: usize,
    focal_amps: usize,
    top_amplicon: String,
    has_micro_rep: bool,
    myco_status: String,
    myco_reads: u64,
    myco_rpm: String,
    myco_unique_kmers: usize,
    top_myco: String,
    viral_hits: String,
    cross_species_hits: String,
    vector_hits: String,
}

fn verify_readable_file(path: &Path) -> Result<()> {
    let _ = File::open(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    Ok(())
}

fn drop_profile_parallel<A: Send>(profile: ProfileResult<A>) {
    let ProfileResult {
        allele_obs,
        indel_obs,
        jnc_reach,
        cis_alt_jnc,
        clip_clusters,
        fp_counts,
        microbial,
        fusions,
        depths,
        vbem,
        ..
    } = profile;
    rayon::scope(|s| {
        s.spawn(|_| drop(depths));
        s.spawn(|_| drop(allele_obs));
        s.spawn(|_| {
            drop(indel_obs);
            drop(clip_clusters);
        });
        drop(jnc_reach);
        drop(cis_alt_jnc);
        drop(fp_counts);
        drop(microbial);
        drop(fusions);
        drop(vbem);
    });
}

struct NonOrfTailSummary {
    eff_var_cfg: VariantCallConfig,
    fp_rep_opt: Option<SampleFingerprintReport>,
    sex_opt: Option<SexQcReport>,
    ase_null_alt_frac: f64,
    ase_estimated_rho: f64,
    ase_snps_len: usize,
    sig_ase_genes: usize,
    cis_calls_len: usize,
    sig_cis_hits: usize,
    cnv_baseline_mode: &'static str,
    altered_arms: usize,
    cnv_arms_len: usize,
    focal_amps: usize,
    top_amplicon: String,
    has_micro_rep: bool,
    myco_status: String,
    myco_reads: u64,
    myco_rpm: String,
    myco_unique_kmers: usize,
    top_myco: String,
    viral_hits: String,
    cross_species_hits: String,
    vector_hits: String,
}

fn write_gene_tpm_tsv_gz(
    tpm_path: &Path,
    idx: &MmapIndex,
    profile: &ProfileResult<CompactAlleleObsMap>,
    compression: Compression,
) -> Result<()> {
    let f = File::create(tpm_path)?;
    let mut w = BgzfWriter::new(f, compression);
    writeln!(w, "Gene_ID\tGene_Name\tChrom\tStrand\tCounts\tTPM")?;
    let chroms = idx.chroms();
    for (gid, g) in idx.genes().iter().enumerate() {
        let strand = if g.is_pos_strand() { '+' } else { '-' };
        let cname = idx.get_str(chroms[g.chrom_id as usize].name);
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.3}\t{:.4}",
            idx.get_str(g.gene_id),
            idx.get_str(g.gene_name),
            cname,
            strand,
            profile.vbem.gene_counts[gid],
            profile.vbem.gene_tpm[gid]
        )?;
    }
    w.finish()?;
    Ok(())
}

struct MicroTailSummary {
    has_micro_rep: bool,
    myco_status: String,
    myco_reads: u64,
    myco_rpm: String,
    myco_unique_kmers: usize,
    top_myco: String,
    viral_hits: String,
    cross_species_hits: String,
    vector_hits: String,
}

struct AseCnvTailSummary {
    ase_null_alt_frac: f64,
    ase_estimated_rho: f64,
    ase_snps_len: usize,
    sig_ase_genes: usize,
    cnv_baseline_mode: &'static str,
    altered_arms: usize,
    cnv_arms_len: usize,
    focal_amps: usize,
    top_amplicon: String,
}

#[derive(Copy, Clone, Eq, PartialEq)]
enum BuiltinQcMode {
    /// When `-d`/`--db` is omitted, automatically run built-in GRCh38 DepMap (8,000 SNPs × 1,069
    /// cell lines) + built-in 35 microbial/viral/cross-species taxa / 17 PerturbAtlas vector cassettes.
    AutoBuiltin,
    /// Skip built-in DepMap FP and microbial/vector screening when `-d`/`--db` is omitted (`--no-qc`).
    Disabled,
}

/// Run all post-pass stages and file writers that read `ProfileResult` without requiring
/// `OrfAnnotator` or modifying `ProfileResult`, optionally in parallel across the Rayon pool.
#[allow(clippy::too_many_arguments)]
fn run_non_orf_tail_outputs(
    out_prefix: &Path,
    idx: &MmapIndex,
    ann: Option<&MmapAnn>,
    binding: Option<&LannBinding>,
    cnv_baseline: Option<&CnvBaseline>,
    profile: &ProfileResult<CompactAlleleObsMap>,
    pending: Option<&PendingPostPass>,
    var_cfg: &VariantCallConfig,
    builtin_qc: BuiltinQcMode,
    write_gene_tpm: bool,
    gz_compression: Compression,
    split_parallel: bool,
) -> Result<NonOrfTailSummary> {
    let use_builtin = ann.is_none() && builtin_qc == BuiltinQcMode::AutoBuiltin;
    let run_micro = || -> Result<MicroTailSummary> {
        let micro_rep_opt = if let Some(a) = ann {
            if a.microbial_taxa().is_empty() || a.microbial_kmers().is_empty() {
                None
            } else {
                Some(summarize_microbial(a, &profile.microbial, profile.total_reads))
            }
        } else if use_builtin {
            Some(summarize_microbial_builtin(
                &profile.microbial,
                profile.total_reads,
            ))
        } else {
            None
        };
        let has_micro_rep = micro_rep_opt.is_some();
        let summary = if let Some(ref mr) = micro_rep_opt {
            let micro_path = PathBuf::from(format!("{}.microbial.tsv", out_prefix.display()));
            write_microbial_tsv(&micro_path, mr)?;
            MicroTailSummary {
                has_micro_rep,
                myco_status: mr.mycoplasma_status.to_owned(),
                myco_reads: mr.mycoplasma_reads,
                myco_rpm: format!("{:.2}", mr.mycoplasma_rpm),
                myco_unique_kmers: mr.mycoplasma_unique_kmers,
                top_myco: mr.top_mycoplasma_species.clone(),
                viral_hits: mr.viral_hits_summary.clone(),
                cross_species_hits: mr.cross_species_hits_summary.clone(),
                vector_hits: mr.vector_hits_summary.clone(),
            }
        } else if ann.is_some() {
            let vec_mr = summarize_microbial_with_optional_ann(
                None,
                &profile.microbial,
                profile.total_reads,
            );
            if !vec_mr.all_detected.is_empty() {
                let micro_path = PathBuf::from(format!("{}.microbial.tsv", out_prefix.display()));
                write_microbial_tsv(&micro_path, &vec_mr)?;
            }
            MicroTailSummary {
                has_micro_rep,
                myco_status: "NA".to_owned(),
                myco_reads: 0,
                myco_rpm: "NA".to_owned(),
                myco_unique_kmers: 0,
                top_myco: "NA".to_owned(),
                viral_hits: "NA".to_owned(),
                cross_species_hits: "NA".to_owned(),
                vector_hits: vec_mr.vector_hits_summary,
            }
        } else {
            MicroTailSummary {
                has_micro_rep: false,
                myco_status: "NA".to_owned(),
                myco_reads: 0,
                myco_rpm: "NA".to_owned(),
                myco_unique_kmers: 0,
                top_myco: "NA".to_owned(),
                viral_hits: "NA".to_owned(),
                cross_species_hits: "NA".to_owned(),
                vector_hits: "NA".to_owned(),
            }
        };
        Ok(summary)
    };

    let run_cis = || -> Result<(usize, usize)> {
        let cis_calls = if let Some(p) = pending {
            let jnc_lookup = p.jnc_reach_lookup();
            call_cis_splice_variants_with_jnc(idx, profile, &jnc_lookup, &CisSpliceConfig::default())
        } else {
            call_cis_splice_variants(idx, profile, &CisSpliceConfig::default())
        };
        let cis_path = PathBuf::from(format!("{}.cis_splice.tsv.gz", out_prefix.display()));
        write_cis_splice_tsv_gz_with_compression(&cis_path, &cis_calls, gz_compression)?;
        let cis_calls_len = cis_calls.len();
        let sig_cis_hits = cis_calls.iter().filter(|c| c.significant).count();
        Ok((cis_calls_len, sig_cis_hits))
    };

    let run_tpm = || -> Result<()> {
        if !write_gene_tpm {
            return Ok(());
        }
        let tpm_path = PathBuf::from(format!("{}.gene.tpm.tsv.gz", out_prefix.display()));
        write_gene_tpm_tsv_gz(&tpm_path, idx, profile, gz_compression)
    };

    let run_fp = || -> Result<(VariantCallConfig, Option<SampleFingerprintReport>, Option<SexQcReport>)> {
        let mut eff_var_cfg = var_cfg.clone();
        let fp_sites_path = PathBuf::from(format!("{}.fp_sites.tsv.gz", out_prefix.display()));
        let (fp_rep_opt, sex_opt) = if let Some(a) = ann {
            let fp = fingerprint_sample(idx, a, profile, &rna_seq_fingerprint_config());
            eff_var_cfg.sample_contam_alpha = fp.ref_free_contam.estimated_alpha;
            write_fp_sites_tsv_gz_with_panel_compression(
                &fp_sites_path,
                idx,
                Some(a),
                profile,
                10,
                gz_compression,
            )?;
            (Some(fp), None)
        } else if use_builtin {
            let fp = fingerprint_sample_builtin(idx, profile, &rna_seq_fingerprint_config());
            eff_var_cfg.sample_contam_alpha = fp.ref_free_contam.estimated_alpha;
            write_fp_sites_tsv_gz_with_panel_compression(
                &fp_sites_path,
                idx,
                Some(builtin_depmap_panel()),
                profile,
                10,
                gz_compression,
            )?;
            (Some(fp), None)
        } else {
            (None, Some(infer_genetic_sex(idx, profile, None)))
        };
        Ok((eff_var_cfg, fp_rep_opt, sex_opt))
    };

    let run_ase_cnv = || -> Result<AseCnvTailSummary> {
        let ase_res = call_ase(idx, profile, ann, binding, &AseConfig::default());
        let ase_snps_path = PathBuf::from(format!("{}.ase.snps.tsv.gz", out_prefix.display()));
        let ase_genes_path = PathBuf::from(format!("{}.ase.genes.tsv.gz", out_prefix.display()));

        let write_ase = || -> Result<()> {
            if split_parallel {
                let (s_res, g_res) = rayon::join(
                    || write_ase_snps_tsv_gz_with_compression(&ase_snps_path, &ase_res, gz_compression),
                    || write_ase_genes_tsv_gz_with_compression(&ase_genes_path, &ase_res, gz_compression),
                );
                s_res?;
                g_res?;
            } else {
                write_ase_snps_tsv_gz_with_compression(&ase_snps_path, &ase_res, gz_compression)?;
                write_ase_genes_tsv_gz_with_compression(&ase_genes_path, &ase_res, gz_compression)?;
            }
            Ok(())
        };

        let run_cnv = || -> Result<(&'static str, usize, usize, usize, String)> {
            let sex_for_cnv = infer_genetic_sex(idx, profile, ann);
            let inferred_sex_male = match sex_for_cnv.inferred_sex {
                "XY_Male" => Some(true),
                "XX_Female" => Some(false),
                _ => None,
            };
            let cnv_cfg = CnvConfig {
                inferred_sex_male,
                ..CnvConfig::default()
            };
            let cnv_res = call_cnv_and_amplicons(
                idx,
                profile,
                Some(&ase_res),
                ann,
                binding,
                cnv_baseline,
                &cnv_cfg,
            );
            let cnv_seg_path = PathBuf::from(format!("{}.cnv.segments.tsv", out_prefix.display()));
            let cnv_arm_path = PathBuf::from(format!("{}.cnv.arms.tsv", out_prefix.display()));
            let cnv_amp_path = PathBuf::from(format!("{}.cnv.amplicons.tsv", out_prefix.display()));
            write_cnv_segments_tsv(&cnv_seg_path, &cnv_res)?;
            write_cnv_arms_tsv(&cnv_arm_path, &cnv_res)?;
            write_cnv_amplicons_tsv(&cnv_amp_path, &cnv_res)?;
            let cnv_baseline_mode = cnv_res.baseline_mode.as_str();
            let altered_arms = cnv_res
                .arms
                .iter()
                .filter(|a| a.dominant_state != CnvState::Neutral)
                .count();
            let cnv_arms_len = cnv_res.arms.len();
            let focal_amps = cnv_res.amplicons.len();
            let top_amplicon = cnv_res
                .amplicons
                .first()
                .map(|a| format!("{}:{}({:.0}TPM)", a.arm, a.lead_gene, a.lead_tpm))
                .unwrap_or_else(|| "None".to_owned());
            Ok((
                cnv_baseline_mode,
                altered_arms,
                cnv_arms_len,
                focal_amps,
                top_amplicon,
            ))
        };

        let (ase_w_res, cnv_res) = if split_parallel {
            rayon::join(write_ase, run_cnv)
        } else {
            (write_ase(), run_cnv())
        };
        ase_w_res?;
        let (cnv_baseline_mode, altered_arms, cnv_arms_len, focal_amps, top_amplicon) = cnv_res?;
        let ase_null_alt_frac = ase_res.null_alt_frac;
        let ase_estimated_rho = ase_res.estimated_rho;
        let ase_snps_len = ase_res.snps.len();
        let sig_ase_genes = ase_res.genes.iter().filter(|g| g.significant).count();
        Ok(AseCnvTailSummary {
            ase_null_alt_frac,
            ase_estimated_rho,
            ase_snps_len,
            sig_ase_genes,
            cnv_baseline_mode,
            altered_arms,
            cnv_arms_len,
            focal_amps,
            top_amplicon,
        })
    };

    let (micro_res, cis_res, tpm_res, fp_res, ase_cnv_res) = if split_parallel {
        let (ase_cnv_res, (cis_res, (fp_res, (tpm_res, micro_res)))) = rayon::join(
            run_ase_cnv,
            || rayon::join(run_cis, || rayon::join(run_fp, || rayon::join(run_tpm, run_micro))),
        );
        (micro_res, cis_res, tpm_res, fp_res, ase_cnv_res)
    } else {
        let micro_res = run_micro();
        let cis_res = run_cis();
        let tpm_res = run_tpm();
        let fp_res = run_fp();
        let ase_cnv_res = run_ase_cnv();
        (micro_res, cis_res, tpm_res, fp_res, ase_cnv_res)
    };

    let micro = micro_res?;
    let (cis_calls_len, sig_cis_hits) = cis_res?;
    tpm_res?;
    let (eff_var_cfg, fp_rep_opt, sex_opt) = fp_res?;
    let ase_cnv = ase_cnv_res?;

    Ok(NonOrfTailSummary {
        eff_var_cfg,
        fp_rep_opt,
        sex_opt,
        ase_null_alt_frac: ase_cnv.ase_null_alt_frac,
        ase_estimated_rho: ase_cnv.ase_estimated_rho,
        ase_snps_len: ase_cnv.ase_snps_len,
        sig_ase_genes: ase_cnv.sig_ase_genes,
        cis_calls_len,
        sig_cis_hits,
        cnv_baseline_mode: ase_cnv.cnv_baseline_mode,
        altered_arms: ase_cnv.altered_arms,
        cnv_arms_len: ase_cnv.cnv_arms_len,
        focal_amps: ase_cnv.focal_amps,
        top_amplicon: ase_cnv.top_amplicon,
        has_micro_rep: micro.has_micro_rep,
        myco_status: micro.myco_status,
        myco_reads: micro.myco_reads,
        myco_rpm: micro.myco_rpm,
        myco_unique_kmers: micro.myco_unique_kmers,
        top_myco: micro.top_myco,
        viral_hits: micro.viral_hits,
        cross_species_hits: micro.cross_species_hits,
        vector_hits: micro.vector_hits,
    })
}

fn assemble_staged_outputs(
    metrics: ProfileQcMetrics,
    staged_variants: StagedVariantCandidates,
    staged_fusions: StagedFusionCandidates,
    tail: NonOrfTailSummary,
) -> StagedProfileOutputs {
    StagedProfileOutputs {
        metrics,
        eff_var_cfg: tail.eff_var_cfg,
        staged_variants,
        staged_fusions,
        fp_rep_opt: tail.fp_rep_opt,
        sex_opt: tail.sex_opt,
        ase_null_alt_frac: tail.ase_null_alt_frac,
        ase_estimated_rho: tail.ase_estimated_rho,
        ase_snps_len: tail.ase_snps_len,
        sig_ase_genes: tail.sig_ase_genes,
        cis_calls_len: tail.cis_calls_len,
        sig_cis_hits: tail.sig_cis_hits,
        cnv_baseline_mode: tail.cnv_baseline_mode,
        altered_arms: tail.altered_arms,
        cnv_arms_len: tail.cnv_arms_len,
        focal_amps: tail.focal_amps,
        top_amplicon: tail.top_amplicon,
        has_micro_rep: tail.has_micro_rep,
        myco_status: tail.myco_status,
        myco_reads: tail.myco_reads,
        myco_rpm: tail.myco_rpm,
        myco_unique_kmers: tail.myco_unique_kmers,
        top_myco: tail.top_myco,
        viral_hits: tail.viral_hits,
        cross_species_hits: tail.cross_species_hits,
        vector_hits: tail.vector_hits,
    }
}

/// Execute all post-pass stages that read `ProfileResult` without requiring `OrfAnnotator`,
/// staging raw variant and fusion candidates so the caller can drop `ProfileResult` before
/// loading `OrfAnnotator` from `--gtf`.
#[allow(clippy::too_many_arguments)]
fn stage_non_orf_profile_outputs(
    out_prefix: &Path,
    idx: &MmapIndex,
    ann: Option<&MmapAnn>,
    binding: Option<&LannBinding>,
    normal_set: Option<&VariantSiteSet>,
    pon_set: Option<&VariantSiteSet>,
    cnv_baseline: Option<&CnvBaseline>,
    profile: &mut ProfileResult<CompactAlleleObsMap>,
    mut pending: Option<PendingPostPass>,
    var_cfg: &VariantCallConfig,
    eager_release: bool,
) -> Result<StagedProfileOutputs> {
    if let Some(parent) = out_prefix.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }

    let mut metrics = ProfileQcMetrics::from_profile(profile);

    // 1. Solve deferred VBEM first (right after streaming-only indices were dropped and before
    //    assembling any large post-pass hash maps) so `ec_shards` and `ecs` are freed early.
    if let Some(ref mut p) = pending {
        let t_vbem = Instant::now();
        profile.vbem = p.solve_vbem(idx);
        metrics.elapsed_secs += t_vbem.elapsed().as_secs_f64();
        p.take_deferred_maps(profile);
    }

    let split_parallel = rayon::current_num_threads() > 1;
    let ((staged_fusions, staged_variants), tail_res) = if split_parallel {
        rayon::join(
            || {
                rayon::join(
                    || extract_fusion_candidates(idx, &profile.fusions, &FusionConfig::default()),
                    || {
                        extract_variant_candidates(
                            idx,
                            profile,
                            ann,
                            binding,
                            normal_set,
                            pon_set,
                            var_cfg,
                        )
                    },
                )
            },
            || {
                run_non_orf_tail_outputs(
                    out_prefix,
                    idx,
                    ann,
                    binding,
                    cnv_baseline,
                    profile,
                    pending.as_ref(),
                    var_cfg,
                    BuiltinQcMode::Disabled,
                    true,
                    Compression::fast(),
                    true,
                )
            },
        )
    } else {
        let sf = extract_fusion_candidates(idx, &profile.fusions, &FusionConfig::default());
        let sv = extract_variant_candidates(
            idx,
            profile,
            ann,
            binding,
            normal_set,
            pon_set,
            var_cfg,
        );
        let tr = run_non_orf_tail_outputs(
            out_prefix,
            idx,
            ann,
            binding,
            cnv_baseline,
            profile,
            pending.as_ref(),
            var_cfg,
            BuiltinQcMode::Disabled,
            true,
            Compression::fast(),
            false,
        );
        ((sf, sv), tr)
    };

    if eager_release {
        profile.microbial = Default::default();
        profile.fusions = Default::default();
        profile.cis_alt_jnc = Default::default();
        profile.jnc_reach = Default::default();
        profile.fp_counts = Vec::new();
        if let Some(mut p) = pending {
            p.drop_jnc_reach();
        }
    }

    let tail = tail_res?;
    Ok(assemble_staged_outputs(metrics, staged_variants, staged_fusions, tail))
}

/// Complete ORF annotation for staged variants and fusions, and emit `.variants.*`,
/// `.fusions.tsv`, `.qc.tsv`, and `.fingerprint.tsv`.
#[allow(clippy::too_many_arguments)]
fn finish_orf_profile_outputs(
    out_prefix: &Path,
    sample_name_override: Option<&str>,
    idx: &MmapIndex,
    orf: Option<&OrfAnnotator>,
    staged: StagedProfileOutputs,
    write_vcf: bool,
    variants_filter: VariantsFilter,
    gz_compression: Compression,
) -> Result<(CohortSampleSummary, String)> {
    let StagedProfileOutputs {
        metrics,
        eff_var_cfg,
        staged_variants,
        staged_fusions,
        fp_rep_opt,
        sex_opt,
        ase_null_alt_frac,
        ase_estimated_rho,
        ase_snps_len,
        sig_ase_genes,
        cis_calls_len,
        sig_cis_hits,
        cnv_baseline_mode,
        altered_arms,
        cnv_arms_len,
        focal_amps,
        top_amplicon,
        has_micro_rep,
        myco_status,
        myco_reads,
        myco_rpm,
        myco_unique_kmers,
        top_myco,
        viral_hits,
        cross_species_hits,
        vector_hits,
    } = staged;

    let sample_name = sample_name_override
        .filter(|s| !s.trim().is_empty())
        .or_else(|| out_prefix.file_name().and_then(|s| s.to_str()))
        .unwrap_or("SAMPLE");

    // 1. Finalize ORF-annotated variants & fusions -> `.variants.{tsv,vcf}.gz` & `.fusions.tsv`
    let calls = finalize_variant_candidates(idx, staged_variants, orf, &eff_var_cfg);
    let tsv_path = PathBuf::from(format!("{}.variants.tsv.gz", out_prefix.display()));
    let vcf_path = PathBuf::from(format!("{}.variants.vcf.gz", out_prefix.display()));
    let fusions_path = PathBuf::from(format!("{}.fusions.tsv", out_prefix.display()));
    let ((tsv_res, vcf_res), fusion_res) = rayon::join(
        || {
            rayon::join(
                || {
                    write_variants_tsv_gz_with_options(
                        &tsv_path,
                        &calls,
                        variants_filter,
                        gz_compression,
                    )
                },
                || {
                    if write_vcf {
                        write_variants_vcf_gz_with_options(
                            &vcf_path,
                            sample_name,
                            idx,
                            &calls,
                            variants_filter,
                            gz_compression,
                        )
                    } else {
                        Ok(())
                    }
                },
            )
        },
        || -> Result<(usize, String)> {
            let fusion_calls = finalize_fusion_candidates(staged_fusions, orf);
            write_fusions_tsv(&fusions_path, &fusion_calls)?;
            let pass_fusions = fusion_calls.iter().filter(|f| f.is_pass()).count();
            let top_fusion = fusion_calls
                .iter()
                .find(|f| f.is_pass())
                .map(|f| {
                    format!(
                        "{}-{}({}s/{}p,{})",
                        f.gene_5p, f.gene_3p, f.split_reads, f.spanning_pairs, f.reading_frame
                    )
                })
                .unwrap_or_else(|| "None".to_owned());
            Ok((pass_fusions, top_fusion))
        },
    );
    tsv_res?;
    vcf_res?;
    let (pass_fusions, top_fusion) = fusion_res?;

    let emitted_total = calls.len();
    let pass_snvs = calls.iter().filter(|c| c.is_pass() && !c.is_indel).count();
    let pass_indels = calls.iter().filter(|c| c.is_pass() && c.is_indel).count();
    drop(calls);

    // 3. Sex QC + optional Cell-Line Fingerprinting report (unified 2-line horizontal `<prefix>.qc.tsv` & `<prefix>.fingerprint.tsv`)
    let qc_path = PathBuf::from(format!("{}.qc.tsv", out_prefix.display()));
    let summary_line;
    let summary_row;
    {
        let mut w = BufWriter::new(File::create(&qc_path)?);
        let mapped_pct = if metrics.total_reads > 0 {
            100.0 * (metrics.mapped_reads as f64) / (metrics.total_reads as f64)
        } else {
            0.0
        };
        let pass_pct = if metrics.total_reads > 0 {
            100.0 * (metrics.variant_pass_reads as f64) / (metrics.total_reads as f64)
        } else {
            0.0
        };
        let mean_frag_str = metrics
            .mean_frag_len
            .map(|v| format!("{v:.1}"))
            .unwrap_or_else(|| "NA".to_owned());

        let (
            sex_rep,
            contam_alpha,
            contam_status,
            fp_status,
            fp_top_match,
            fp_sites_covered,
            fp_top_lod,
            fp_mixture,
        ) = if let Some(fp_rep) = fp_rep_opt {
            let fp_sex = SexQcReport::from(
                fp_rep
                    .sex_qc
                    .as_ref()
                    .expect("fingerprint_sample always populates sex_qc"),
            );
            let top_name = fp_rep
                .top_matches
                .first()
                .map(|m| m.name.as_str())
                .unwrap_or("NA")
                .to_owned();
            let top_lod = fp_rep
                .top_matches
                .first()
                .map(|m| format!("{:.2}", m.lod_score))
                .unwrap_or_else(|| "NA".to_owned());
            let mix_str = fp_rep
                .mixture
                .as_ref()
                .map(|m| format!("{}:{:.3}", m.contaminant_name, m.alpha))
                .unwrap_or_else(|| "None".to_owned());

            let fp_path = PathBuf::from(format!("{}.fingerprint.tsv", out_prefix.display()));
            write_fingerprint_tsv(&fp_path, sample_name, &fp_rep)?;

            let micro_tag = if has_micro_rep {
                format!(
                    " myco={}({}RPM) virus={} xspec={} vec={}",
                    myco_status, myco_rpm, viral_hits, cross_species_hits, vector_hits
                )
            } else if vector_hits != "None" && vector_hits != "NA" {
                format!(" vec={}", vector_hits)
            } else {
                String::new()
            };
            summary_line = format!(
                "sex={} fp={} ({} LOD={}) mix={}{} pass_snvs={} pass_indels={} fusions={} ase_genes={} cis_asts={} cnv_arms={} amps={}",
                fp_sex.inferred_sex,
                fp_rep.status.as_str(),
                top_name,
                top_lod,
                mix_str,
                micro_tag,
                pass_snvs,
                pass_indels,
                pass_fusions,
                sig_ase_genes,
                sig_cis_hits,
                altered_arms,
                focal_amps,
            );
            (
                fp_sex,
                format!("{:.4}", fp_rep.ref_free_contam.estimated_alpha),
                fp_rep.ref_free_contam.status.to_owned(),
                fp_rep.status.as_str().to_owned(),
                top_name,
                format!("{}/{}", fp_rep.sites_covered, fp_rep.total_fp_snps),
                top_lod,
                mix_str,
            )
        } else {
            let sex = sex_opt.expect("sex_opt populated when ann is None");
            let vec_tag = if vector_hits != "None" && vector_hits != "NA" {
                format!(" vec={}", vector_hits)
            } else {
                String::new()
            };
            summary_line = format!(
                "sex={} (chrY={:.1} XIST={:.1} chrX_het={:.2}){} pass_snvs={} pass_indels={} fusions={} ase_genes={} cis_asts={} cnv_arms={} amps={}",
                sex.inferred_sex,
                sex.chry_tpm_sum,
                sex.xist_tpm,
                sex.chrx_het_rate,
                vec_tag,
                pass_snvs,
                pass_indels,
                pass_fusions,
                sig_ase_genes,
                sig_cis_hits,
                altered_arms,
                focal_amps,
            );
            (
                sex,
                "NA".to_owned(),
                "NA".to_owned(),
                "NoDB".to_owned(),
                "NA".to_owned(),
                "NA".to_owned(),
                "NA".to_owned(),
                "NA".to_owned(),
            )
        };

        // Unified 2-line horizontal `.qc.tsv` (10 suite-wide leading columns + Loris RNA-seq columns;
        // intentionally omits wall-clock `Elapsed_Secs` so `.qc.tsv` is 100% SHA-256 deterministic).
        writeln!(
            w,
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tVariant_Pass_Pct\tParalog_Filtered\tDecoy_Filtered\tXSpecies_Filtered\tOverlapping_Gene_Ties\tStrand\tMean_Read_Len\tMean_Frag_Len\tEmitted_Variants\tPASS_SNVs\tPASS_Indels\tPASS_Fusions\tTop_Fusion\tASE_Het_SNPs\tASE_Sig_Genes\tCis_Splice_Tests\tSig_ASTS\tCNV_Altered_Arms\tCNV_Focal_Amplicons\tTop_Amplicon\tChrY_TPM_Sum\tXIST_TPM\tChrX_Het_Rate\tFP_Sites_Covered\tFP_Top_LOD\tFP_Mixture\tMycoplasma_RPM\tTop_Mycoplasma\tViral_Hits\tCross_Species_Hits\tVector_Hits"
        )?;
        writeln!(
            w,
            "{}\t{}\t{:.2}\tNA\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            sample_name,
            metrics.total_reads,
            mapped_pct,
            sex_rep.inferred_sex,
            contam_alpha,
            contam_status,
            fp_status,
            fp_top_match,
            myco_status,
            pass_pct,
            metrics.paralog_filtered_reads,
            metrics.decoy_filtered_reads,
            metrics.xspecies_filtered_reads,
            metrics.overlapping_gene_tie_reads,
            metrics.resolved_strand_mode.short_code(),
            metrics.mean_read_len,
            mean_frag_str,
            emitted_total,
            pass_snvs,
            pass_indels,
            pass_fusions,
            top_fusion,
            ase_snps_len,
            sig_ase_genes,
            cis_calls_len,
            sig_cis_hits,
            altered_arms,
            focal_amps,
            top_amplicon,
            sex_rep.chry_tpm_sum,
            sex_rep.xist_tpm,
            sex_rep.chrx_het_rate,
            fp_sites_covered,
            fp_top_lod,
            fp_mixture,
            myco_rpm,
            top_myco,
            viral_hits,
            cross_species_hits,
            vector_hits,
        )?;
        w.flush()?;

        let _ = (
            ase_null_alt_frac,
            ase_estimated_rho,
            cnv_baseline_mode,
            cnv_arms_len,
            myco_reads,
            myco_unique_kmers,
        );

        summary_row = CohortSampleSummary {
            sample: sample_name.to_owned(),
            total_fragments: metrics.total_reads,
            mapped_pct: format!("{mapped_pct:.2}"),
            duplicate_pct: "NA".to_owned(),
            inferred_sex: sex_rep.inferred_sex.to_owned(),
            contam_alpha,
            contam_status,
            fp_status,
            fp_top_match,
            myco_status,
            variant_pass_pct: format!("{pass_pct:.2}"),
            strand: metrics.resolved_strand_mode.short_code().to_owned(),
            fp_top_lod,
            fp_mixture,
            myco_rpm,
            top_myco,
            viral_hits,
            cross_species_hits,
            vector_hits,
            pass_snvs: pass_snvs.to_string(),
            pass_indels: pass_indels.to_string(),
            pass_fusions: pass_fusions.to_string(),
            top_fusion,
            sig_ase_genes: sig_ase_genes.to_string(),
            sig_cis_asts: sig_cis_hits.to_string(),
            altered_cnv_arms: altered_arms.to_string(),
            focal_amplicons: focal_amps.to_string(),
            top_amplicon,
        };
    }

    Ok((summary_row, summary_line))
}

#[allow(clippy::too_many_arguments)]
fn write_profile_outputs(
    out_prefix: &Path,
    sample_name_override: Option<&str>,
    idx: &MmapIndex,
    ann: Option<&MmapAnn>,
    binding: Option<&LannBinding>,
    orf: Option<&OrfAnnotator>,
    normal_set: Option<&VariantSiteSet>,
    pon_set: Option<&VariantSiteSet>,
    cnv_baseline: Option<&CnvBaseline>,
    profile: &mut ProfileResult<CompactAlleleObsMap>,
    var_cfg: &VariantCallConfig,
) -> Result<(CohortSampleSummary, String)> {
    let staged = stage_non_orf_profile_outputs(
        out_prefix,
        idx,
        ann,
        binding,
        normal_set,
        pon_set,
        cnv_baseline,
        profile,
        None,
        var_cfg,
        false,
    )?;
    finish_orf_profile_outputs(
        out_prefix,
        sample_name_override,
        idx,
        orf,
        staged,
        true,
        VariantsFilter::All,
        Compression::fast(),
    )
}

fn write_cohort_summary_tsv(path: &Path, summaries: &[CohortSampleSummary]) -> Result<()> {
    let mut sw = BufWriter::new(File::create(path)?);
    writeln!(
        sw,
        "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tVariant_Pass_Pct\tStrand\tFP_Top_LOD\tFP_Mixture\tMycoplasma_RPM\tTop_Mycoplasma\tViral_Hits\tCross_Species_Hits\tVector_Hits\tPASS_SNVs\tPASS_Indels\tPASS_Fusions\tTop_Fusion\tSig_ASE_Genes\tSig_Cis_ASTS\tAltered_CNV_Arms\tFocal_Amplicons\tTop_Amplicon"
    )?;
    for r in summaries {
        writeln!(
            sw,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.sample,
            r.total_fragments,
            r.mapped_pct,
            r.duplicate_pct,
            r.inferred_sex,
            r.contam_alpha,
            r.contam_status,
            r.fp_status,
            r.fp_top_match,
            r.myco_status,
            r.variant_pass_pct,
            r.strand,
            r.fp_top_lod,
            r.fp_mixture,
            r.myco_rpm,
            r.top_myco,
            r.viral_hits,
            r.cross_species_hits,
            r.vector_hits,
            r.pass_snvs,
            r.pass_indels,
            r.pass_fusions,
            r.top_fusion,
            r.sig_ase_genes,
            r.sig_cis_asts,
            r.altered_cnv_arms,
            r.focal_amplicons,
            r.top_amplicon,
        )?;
    }
    sw.flush()?;
    Ok(())
}

fn write_cohort_baseline_tsv(path: &Path, med_base: &CnvBaseline) -> Result<()> {
    let mut bw = BufWriter::new(File::create(path)?);
    writeln!(bw, "Gene_ID\tMedian_TPM")?;
    let mut keys: Vec<&String> = med_base.gene_tpm.keys().collect();
    keys.sort_unstable();
    for k in keys {
        writeln!(bw, "{}\t{:.4}", k, med_base.gene_tpm[k])?;
    }
    bw.flush()?;
    Ok(())
}

fn read_gene_tpm_file(path: &Path) -> Result<Vec<(String, String, f64)>> {
    let mut f = File::open(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    f.seek(SeekFrom::Start(0))?;
    let mut br: Box<dyn BufRead> = if n == 2 && magic == [0x1F, 0x8B] {
        Box::new(BufReader::new(MultiGzDecoder::new(BufReader::new(f))))
    } else {
        Box::new(BufReader::new(f))
    };

    #[derive(Copy, Clone)]
    enum TpmSchema {
        Unknown,
        /// Loris 6-column `.gene.tpm.tsv.gz`: `Gene_ID  Gene_Name  Chrom  Strand  Est_Count  TPM`
        Loris6Col,
        /// Langur `.gene.tpm.gz`: `Gene  TpM  [Read_Counts]`
        Langur,
    }

    let mut schema = TpmSchema::Unknown;
    let mut out = Vec::new();
    let mut line = String::new();
    loop {
        line.clear();
        if br.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() {
            continue;
        }
        if s.starts_with("Gene_ID\t") {
            schema = TpmSchema::Loris6Col;
            continue;
        }
        if s.starts_with("Gene\t") {
            schema = TpmSchema::Langur;
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        match schema {
            TpmSchema::Loris6Col => {
                if cols.len() >= 6 {
                    if let Ok(tpm) = cols[5].parse::<f64>() {
                        out.push((cols[0].to_owned(), cols[1].to_owned(), tpm));
                    }
                }
            }
            TpmSchema::Langur => {
                if cols.len() >= 2 {
                    if let Ok(tpm) = cols[1].parse::<f64>() {
                        out.push((cols[0].to_owned(), cols[0].to_owned(), tpm));
                    }
                }
            }
            TpmSchema::Unknown => {
                if cols.len() >= 6 {
                    if let Ok(tpm) = cols[5].parse::<f64>() {
                        out.push((cols[0].to_owned(), cols[1].to_owned(), tpm));
                    }
                } else if cols.len() >= 2 {
                    if let Ok(tpm) = cols[1].parse::<f64>() {
                        out.push((cols[0].to_owned(), cols[0].to_owned(), tpm));
                    }
                }
            }
        }
    }
    Ok(out)
}

fn run(cli: Cli) -> Result<()> {
    let cli_threads = cli.threads;
    if let Some(t) = cli_threads {
        if t > 0 {
            let _ = rayon::ThreadPoolBuilder::new()
                .num_threads(t)
                .build_global();
        }
    }

    match cli.command {
        Commands::Index {
            fasta,
            gtf,
            out,
            k,
            w,
            decoy_pad,
            decoy_min_hits,
            decoy_max_csg_occ,
            max_decoy_occ,
            sj,
            sj_min_reads,
            sj_min_frac,
            sj_both_novel,
            sj_format,
            pas,
            pas_min_score,
        } => {
            let parsed_sj_format = SjFormat::parse_flag(&sj_format)?;
            if let Some(ref pas_path) = pas {
                if sj.is_empty() && pas_path.is_file() {
                    eprintln!(
                        "loris index: WARNING — --pas '{}' is only used alongside --sj to bound orphan intronic spliced-IPA acceptors; ignoring --pas because no --sj files were provided.",
                        pas_path.display()
                    );
                }
            }
            let lcfg = LorisIndexConfig {
                minimizer_k: k,
                minimizer_w: w,
                decoy_window_pad: decoy_pad,
                decoy_min_cluster_hits: decoy_min_hits,
                decoy_max_csg_occ,
                max_decoy_occ,
                sj_paths: sj.clone(),
                sj_min_reads,
                sj_min_frac,
                sj_both_novel,
                sj_format: parsed_sj_format,
                pas_bed: pas,
                pas_min_score,
            };
            let cfg = lcfg.to_index_build_config()?;

            let stats = build_variant_index(&fasta, &gtf, &out, &cfg)?;
            if stats.sj_junctions_loaded > 0 || !sj.is_empty() {
                eprintln!(
                    "  --sj supplementation: {} novel splice sites added from {} unique junctions ({} file(s), min_reads={})",
                    stats.sj_novel_ss,
                    stats.sj_junctions_loaded,
                    sj.len(),
                    sj_min_reads,
                );
            }
            println!(
                "Built variant-grade .lidx v2: {} ({:.2} MB) | chroms={} genes={} nodes={} anno_jncs={} decoys={} keys={}",
                out.display(),
                (stats.file_size_bytes as f64) / (1024.0 * 1024.0),
                stats.num_chroms,
                stats.num_genes,
                stats.num_nodes,
                stats.num_anno_junctions,
                stats.num_decoys,
                stats.num_min_keys,
            );
        }

        Commands::InspectIndex { index, verify_crc } => {
            let idx = if verify_crc {
                MmapIndex::open(&index)?
            } else {
                MmapIndex::open_no_decoys(&index)?
            };
            let hdr = idx.header();
            let crc_note = if verify_crc {
                "all sections verified"
            } else {
                "core sections verified (use --verify-crc for decoys)"
            };
            println!(
                "Langur .lidx v{} ({:.2} MB) | chroms={} genes={} transcripts={} nodes={} decoys={} minimizers={} (k={} w={}) | crc32=OK ({})",
                hdr.format_version,
                (idx.file_size_bytes() as f64) / (1024.0 * 1024.0),
                hdr.num_chroms,
                hdr.num_genes,
                hdr.num_transcripts,
                hdr.num_nodes,
                idx.decoys().len(),
                hdr.num_min_keys,
                hdr.minimizer_k,
                hdr.minimizer_w,
                crc_note,
            );
        }

        Commands::BuildDb {
            out,
            index,
            fasta,
            gtf,
            gnomad,
            min_gnomad_af,
            common_baf_min_af,
            rediportal,
            clinvar,
            hotspots,
            pon,
            fp_snps,
            cell_lines_meta,
            cellosaurus_synonyms,
            cell_lines_gt,
            masked_regions,
            no_builtin_masks,
            keep_editing_fp_snps,
            microbial_manifest,
            microbial_stride_shift,
        } => {
            let cfg = BuildDbConfig {
                lidx_path: index,
                fasta_path: fasta,
                gtf_path: gtf,
                gnomad_path: gnomad,
                min_gnomad_af,
                common_baf_min_af,
                rediportal_path: rediportal,
                clinvar_path: clinvar,
                hotspots_path: hotspots,
                pon_path: pon,
                fp_snps_path: fp_snps,
                cell_lines_meta_path: cell_lines_meta,
                cellosaurus_synonyms_path: cellosaurus_synonyms,
                cell_lines_gt_path: cell_lines_gt,
                masked_regions_path: masked_regions,
                include_builtin_grch38_masks: !no_builtin_masks,
                purge_editing_fp_snps: !keep_editing_fp_snps,
                microbial_manifest_path: microbial_manifest,
                microbial_stride_shift,
                ..BuildDbConfig::default()
            };
            let stats = build_gann_from_files(&out, &cfg)?;
            println!(
                "Built genomics-rs .gann v1: {} ({:.2} MB) | chroms={} gnomad={} (common_baf={}) gnomad_indels={} redi={} hotspots={} pon={} fp_snps={} (purged_editing={}) cell_lines={} masks={} flanks={} microbial_taxa={} microbial_kmers={} (human_subtracted={})",
                out.display(),
                (stats.file_size_bytes as f64) / (1024.0 * 1024.0),
                stats.num_chroms,
                stats.num_gnomad_snps,
                stats.num_common_baf_snps,
                stats.num_gnomad_indels,
                stats.num_redi_sites,
                stats.num_hotspots,
                stats.num_pon_sites,
                stats.num_fp_snps,
                stats.num_fp_snps_purged_editing,
                stats.num_cell_lines,
                stats.num_masked_regions,
                stats.num_splice_flanks,
                stats.num_microbial_taxa,
                stats.num_microbial_kmers,
                stats.num_microbial_kmers_subtracted_human,
            );
        }

        Commands::InspectDb {
            db,
            index,
            verify_crc,
        } => {
            let ann = MmapAnn::open_header_only(&db)?;
            if verify_crc {
                ann.verify_section_crcs()?;
            }
            let s = ann.summary();
            println!(
                "{} ({:.2} MB) | chroms={} gnomad={} gnomad_indels={} redi={} hotspots={} pon={} fp_snps={} cell_lines={} masks={} flanks={} microbial_taxa={} microbial_kmers={} (k={} stride={}){}",
                ann.format().as_str(),
                (ann.file_size_bytes() as f64) / (1024.0 * 1024.0),
                s.num_chroms,
                s.num_gnomad_snps,
                s.num_gnomad_indels,
                s.num_redi_sites,
                s.num_hotspots,
                s.num_pon_sites,
                s.num_fp_snps,
                s.num_cell_lines,
                s.num_masked_regions,
                s.num_splice_flanks,
                s.num_microbial_taxa,
                s.num_microbial_kmers,
                ann.microbial_k(),
                1u32 << ann.microbial_stride_shift().min(12),
                if verify_crc { " | CRC32 OK" } else { "" },
            );
            if !ann.microbial_taxa().is_empty() {
                for t in ann.microbial_taxa() {
                    println!(
                        "  microbial_taxon: {} [{}] ({}) indexed_kmers={}",
                        ann.get_str(t.name),
                        MicrobialCategory::from_u32(t.category).as_str(),
                        ann.get_str(t.accession),
                        t.indexed_kmers,
                    );
                }
            }
            if let Some(lp) = index {
                let idx = MmapIndex::open_no_decoys(&lp)?;
                let binding = bind_lann_to_lidx(&ann, &idx)?;
                let matched_chroms = binding.ann_to_lidx_chrom.iter().filter(|x| x.is_some()).count();
                println!(
                    "Index binding OK: matched_chroms={}/{} | ref_sites_checked={} ref_mismatches={}",
                    matched_chroms,
                    s.num_chroms,
                    binding.ref_sites_checked,
                    binding.ref_sites_mismatched,
                );
            }
        }

        Commands::BuildXeno {
            fasta,
            human_fasta,
            index,
            label,
            stride_shift,
            out,
        } => {
            let t0 = Instant::now();
            let sum = build_xeno_file(
                &fasta,
                human_fasta.as_deref(),
                index.as_deref(),
                &label,
                stride_shift,
                &out,
            )?;
            println!(
                "Built .xeno v1 in {:.2}s: {} ({:.2} MB) | label={} stride={} raw_kmers={} human_subtracted={} retained_kmers={}",
                t0.elapsed().as_secs_f64(),
                out.display(),
                (sum.file_bytes as f64) / 1_048_576.0,
                sum.label,
                1u32 << sum.stride_shift,
                sum.raw_candidate_kmers,
                sum.human_subtracted,
                sum.retained_kmers,
            );
        }

        Commands::Profile {
            index,
            db,
            no_qc,
            force_db,
            gtf,
            normal,
            pon,
            cnv_baseline,
            r1,
            r2,
            interleaved,
            out,
            sample_name,
            umi_mode,
            stranded,
            min_bq,
            min_dp,
            min_alt,
            min_vaf,
            germline_gnomad_af,
            paralog_margin,
            decoy_margin,
            filter_xspecies,
            xeno_filter,
            emit_langur_quant,
            no_vcf,
            gzip_level,
            compact_psi,
            no_jnc,
            no_isoform_tpm,
            variants_filter,
            apa_bed,
            no_apa,
            no_biascorrect,
            gibbs_samples,
            emit_novel_sj,
            emit_novel_pas,
            genome_fasta,
            discover_min_reads,
        } => {
            if !umi_mode.eq_ignore_ascii_case("none") {
                return Err(LorisError::InvalidParam(format!(
                    "unsupported --umi-mode '{umi_mode}' (Loris RNA-seq currently supports 'none')"
                )));
            }
            if !min_vaf.is_finite() || !(0.0..=1.0).contains(&min_vaf) {
                return Err(LorisError::InvalidParam(format!(
                    "invalid --min-vaf value {min_vaf} (expected finite value in 0.0..=1.0)"
                )));
            }
            if !germline_gnomad_af.is_finite() || !(0.0..=1.0).contains(&germline_gnomad_af) {
                return Err(LorisError::InvalidParam(format!(
                    "invalid --germline-gnomad-af value {germline_gnomad_af} (expected finite value in 0.0..=1.0)"
                )));
            }
            if paralog_margin < 0 || decoy_margin < 0 {
                return Err(LorisError::InvalidParam(format!(
                    "invalid alignment margins (--paralog-margin={paralog_margin}, --decoy-margin={decoy_margin}; expected >= 0)"
                )));
            }
            if gzip_level > 9 {
                return Err(LorisError::InvalidParam(format!(
                    "invalid --gzip-level {gzip_level} (expected 0..=9)"
                )));
            }
            let gz_compression = Compression::new(gzip_level);
            let eff_variants_filter: VariantsFilter = variants_filter.into();
            let strand_mode = StrandMode::parse_keyword(&stranded).ok_or_else(|| {
                LorisError::InvalidParam(format!(
                    "invalid --stranded value '{stranded}' (expected auto|fr|rf|unstranded)"
                ))
            })?;
            if apa_bed.is_some() && emit_langur_quant.is_none() {
                return Err(LorisError::InvalidParam(
                    "--apa-bed requires --emit-langur-quant <prefix>".into(),
                ));
            }
            if (emit_novel_sj.is_some() || emit_novel_pas.is_some()) && genome_fasta.is_none() {
                return Err(LorisError::InvalidParam(
                    "--emit-novel-sj / --emit-novel-pas requires --genome-fasta <path>".into(),
                ));
            }
            if let Some(ref gp) = gtf {
                verify_readable_file(gp)?;
            }
            if let Some(ref np) = normal {
                verify_readable_file(np)?;
            }
            if let Some(ref pp) = pon {
                verify_readable_file(pp)?;
            }
            if let Some(ref bp) = cnv_baseline {
                verify_readable_file(bp)?;
            }
            if let Some(ref ap) = apa_bed {
                verify_readable_file(ap)?;
            }
            if let Some(ref fa) = genome_fasta {
                verify_readable_file(fa)?;
            }
            let builtin_qc = if no_qc {
                BuiltinQcMode::Disabled
            } else {
                BuiltinQcMode::AutoBuiltin
            };
            let use_builtin_qc = db.is_none() && builtin_qc == BuiltinQcMode::AutoBuiltin;
            let (idx_res, (ann_res, (xeno_res, builtin_micro_opt))) = rayon::join(
                || MmapIndex::open(&index),
                || {
                    rayon::join(
                        || db.as_ref().map(|p| MmapAnn::open(p)).transpose(),
                        || {
                            rayon::join(
                                || {
                                    xeno_filter
                                        .as_ref()
                                        .map(|xp| XenoFilterIndex::open(xp).map(Arc::new))
                                        .transpose()
                                },
                                || {
                                    if use_builtin_qc {
                                        let (_, ms) = rayon::join(
                                            || {
                                                let _ = builtin_depmap_panel();
                                            },
                                            MicrobialScreenIndex::from_builtin,
                                        );
                                        Some(ms)
                                    } else {
                                        None
                                    }
                                },
                            )
                        },
                    )
                },
            );
            let idx = idx_res?;
            let ann_opt = ann_res?;
            let (decoy_mask, (bind_tracked_res, microbial_screen)) = rayon::join(
                || DecoyNodeMask::build(&idx),
                || {
                    rayon::join(
                        || -> Result<(Option<LannBinding>, TrackedSiteIndex)> {
                            if let Some(ref ann) = ann_opt {
                                let binding = bind_lann_to_lidx_with_force(ann, &idx, force_db)?;
                                let tr = TrackedSiteIndex::build(&idx, ann, &binding);
                                Ok((Some(binding), tr))
                            } else if use_builtin_qc {
                                Ok((None, TrackedSiteIndex::build_from_builtin_depmap(&idx)))
                            } else {
                                Ok((None, TrackedSiteIndex::empty()))
                            }
                        },
                        || {
                            if let Some(ref ann) = ann_opt {
                                MicrobialScreenIndex::from_ann(Some(ann))
                            } else if let Some(ms) = builtin_micro_opt {
                                ms
                            } else {
                                MicrobialScreenIndex::empty()
                            }
                        },
                    )
                },
            );
            let (binding_opt, tracked) = bind_tracked_res?;
            let xeno_idx = xeno_res?;
            let mut cfg = ProfileConfig {
                r1: r1.clone(),
                r2: r2.clone(),
                interleaved,
                min_bq,
                paralog_margin,
                decoy_margin,
                filter_xspecies,
                xeno_filter: xeno_idx,
                ..ProfileConfig::default()
            };
            cfg.align.strand_mode = strand_mode;

            let write_gene_tpm = emit_langur_quant.is_none();
            let write_vcf = !no_vcf;
            let joint_quant = emit_langur_quant.map(|q_prefix| {
                let mut qcfg = QuantConfig {
                    r1: r1.clone(),
                    r2: r2.clone(),
                    interleaved,
                    out_prefix: q_prefix,
                    index_label: index.display().to_string(),
                    bias_correct: !no_biascorrect,
                    gzip_level,
                    compact_psi,
                    emit_jnc: !no_jnc,
                    emit_isoform_tpm: !no_isoform_tpm,
                    ..QuantConfig::default()
                };
                qcfg.align.strand_mode = strand_mode;
                qcfg.events.gibbs_samples = gibbs_samples;
                qcfg.apa = ApaConfig {
                    enabled: !no_apa,
                    pas_bed: apa_bed.clone(),
                    ..ApaConfig::default()
                };
                qcfg
            });
            let joint_discover = if emit_novel_sj.is_some() || emit_novel_pas.is_some() {
                Some(JointDiscoverOptions {
                    genome_fasta: genome_fasta.expect("validated above"),
                    sj_out: emit_novel_sj,
                    pas_out: emit_novel_pas.clone(),
                    config: DiscoverConfig {
                        strand_mode,
                        min_reads: discover_min_reads,
                        discover_pas: emit_novel_pas.is_some(),
                        ..DiscoverConfig::default()
                    },
                })
            } else {
                None
            };
            let joint_opts = JointOptions {
                quant: joint_quant,
                discover: joint_discover,
            };

            let (mut profile, mut pending_vbem, mut pending_joint) =
                run_single_pass_joint_compact_deferred(
                    &idx,
                    &decoy_mask,
                    &tracked,
                    Some(&microbial_screen),
                    &cfg,
                    &joint_opts,
                )?;
            // Streaming-only pre-pass indices are never read in post-pass; drop immediately.
            drop(microbial_screen);
            drop(tracked);
            drop(decoy_mask);

            if let Some(parent) = out.parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent)?;
                }
            }

            let normal_opt = if let Some(ref np) = normal {
                Some(VariantSiteSet::load(np)?)
            } else {
                None
            };
            let pon_opt = if let Some(ref pp) = pon {
                Some(VariantSiteSet::load(pp)?)
            } else {
                None
            };
            let cnv_base_opt = if let Some(ref bp) = cnv_baseline {
                Some(CnvBaseline::from_tsv(bp)?)
            } else {
                None
            };
            let var_cfg = VariantCallConfig {
                min_dp,
                min_alt,
                min_vaf,
                germline_gnomad_af,
                ..VariantCallConfig::default()
            };

            let mut metrics = ProfileQcMetrics::from_profile(&profile);
            // 1. Solve deferred VBEM first so `ec_shards` and `ecs` are freed early before
            //    assembling the remaining sharded maps.
            {
                let t_vbem = Instant::now();
                profile.vbem = pending_vbem.solve_vbem(&idx);
                metrics.elapsed_secs += t_vbem.elapsed().as_secs_f64();
            }
            pending_vbem.take_deferred_maps(&mut profile);

            // 2. Stage raw variant and fusion candidates concurrently so `OrfAnnotator::from_gtf_for_loci`
            //    can overlap with all independent non-ORF post-pass stages, file writers, and cleanup.
            let (staged_fusions, staged_variants) = rayon::join(
                || extract_fusion_candidates(&idx, &profile.fusions, &FusionConfig::default()),
                || {
                    extract_variant_candidates(
                        &idx,
                        &profile,
                        ann_opt.as_ref(),
                        binding_opt.as_ref(),
                        normal_opt.as_ref(),
                        pon_opt.as_ref(),
                        &var_cfg,
                    )
                },
            );
            profile.fusions = Default::default();
            profile.indel_obs = Default::default();
            profile.clip_clusters = Default::default();
            drop(normal_opt);
            drop(pon_opt);

            let (tail, orf_opt) = if let Some(ref gp) = gtf {
                if rayon::current_num_threads() > 1 {
                    let split_tail = rayon::current_num_threads() >= 3;
                    let mut tail_slot: Option<Result<NonOrfTailSummary>> = None;
                    let mut orf_slot: Option<Result<OrfAnnotator>> = None;
                    rayon::in_place_scope(|s| {
                        let tail_out = &mut tail_slot;
                        let idx_ref = &idx;
                        let out_ref = &out;
                        let var_cfg_ref = &var_cfg;
                        s.spawn(move |_| {
                            let res = run_non_orf_tail_outputs(
                                out_ref,
                                idx_ref,
                                ann_opt.as_ref(),
                                binding_opt.as_ref(),
                                cnv_base_opt.as_ref(),
                                &profile,
                                Some(&pending_vbem),
                                var_cfg_ref,
                                builtin_qc,
                                write_gene_tpm,
                                gz_compression,
                                split_tail,
                            );
                            drop_profile_parallel(profile);
                            drop(pending_vbem);
                            drop(cnv_base_opt);
                            drop(binding_opt);
                            drop(ann_opt);
                            *tail_out = Some(res);
                        });
                        // Calling thread remains outside the Rayon pool (`current_thread_index().is_none()`),
                        // enabling pipelined `.gtf.gz` decompression + parallel slab parsing while Rayon
                        // workers concurrently finish the non-ORF tail and release `ProfileResult`.
                        orf_slot = Some(OrfAnnotator::from_gtf_for_loci(
                            gp,
                            &idx,
                            &staged_variants,
                            &staged_fusions,
                        ));
                    });
                    let tail = tail_slot.expect("non-orf post-pass task ran")?;
                    let orf = orf_slot.expect("orf load ran")?;
                    (tail, Some(orf))
                } else {
                    let res = run_non_orf_tail_outputs(
                        &out,
                        &idx,
                        ann_opt.as_ref(),
                        binding_opt.as_ref(),
                        cnv_base_opt.as_ref(),
                        &profile,
                        Some(&pending_vbem),
                        &var_cfg,
                        builtin_qc,
                        write_gene_tpm,
                        gz_compression,
                        false,
                    );
                    drop_profile_parallel(profile);
                    drop(pending_vbem);
                    drop(cnv_base_opt);
                    drop(binding_opt);
                    drop(ann_opt);
                    let tail = res?;
                    let orf = OrfAnnotator::from_gtf_for_loci(
                        gp,
                        &idx,
                        &staged_variants,
                        &staged_fusions,
                    )?;
                    (tail, Some(orf))
                }
            } else {
                let split_tail = rayon::current_num_threads() > 1;
                let res = run_non_orf_tail_outputs(
                    &out,
                    &idx,
                    ann_opt.as_ref(),
                    binding_opt.as_ref(),
                    cnv_base_opt.as_ref(),
                    &profile,
                    Some(&pending_vbem),
                    &var_cfg,
                    builtin_qc,
                    write_gene_tpm,
                    gz_compression,
                    split_tail,
                );
                drop_profile_parallel(profile);
                drop(pending_vbem);
                drop(cnv_base_opt);
                drop(binding_opt);
                drop(ann_opt);
                (res?, None)
            };

            let staged = assemble_staged_outputs(metrics, staged_variants, staged_fusions, tail);
            let (_, summary) = finish_orf_profile_outputs(
                &out,
                sample_name.as_deref(),
                &idx,
                orf_opt.as_ref(),
                staged,
                write_vcf,
                eff_variants_filter,
                gz_compression,
            )?;
            drop(orf_opt);
            eprintln!(
                "Loris profile done in {:.2}s | reads={} mapped={:.1}% variant_pass={:.1}% (paralog_drop={} decoy_drop={} xsp_drop={} overlap_ties={}) strand={} | {}",
                metrics.elapsed_secs,
                metrics.total_reads,
                100.0 * (metrics.mapped_reads as f64) / (metrics.total_reads.max(1) as f64),
                100.0 * (metrics.variant_pass_reads as f64) / (metrics.total_reads.max(1) as f64),
                metrics.paralog_filtered_reads,
                metrics.decoy_filtered_reads,
                metrics.xspecies_filtered_reads,
                metrics.overlapping_gene_tie_reads,
                metrics.resolved_strand_mode.short_code(),
                summary,
            );
            // Run Langur post-passes sequentially AFTER all Loris heap is released so Peak #2 never overlaps.
            if let Some(qsum) = pending_joint.finish_quant(&idx)? {
                println!(
                    "Langur quant (joint) done | events={} apa_genes={} strand={} (vbem={:.2}s events={:.2}s write={:.2}s)",
                    qsum.num_events,
                    qsum.num_apa_genes,
                    qsum.resolved_strand_mode.short_code(),
                    qsum.vbem_secs,
                    qsum.events_secs,
                    qsum.write_secs,
                );
            }
            if let Some((jncs, pas, dsum)) = pending_joint.finish_discover(&idx)? {
                println!(
                    "Langur discover (joint) done | novel_sj={} novel_pas={} (clips={} polya={} pass2={:.2}s)",
                    jncs.len(),
                    pas.len(),
                    dsum.boundary_clips_collected,
                    dsum.polya_clips_collected,
                    dsum.pass2_secs,
                );
            }
        }

        Commands::Qc {
            r1,
            r2,
            interleaved,
            db,
            out,
            sample_name,
            max_reads,
            assay,
            min_bq,
        } => {
            let t0 = Instant::now();
            let parsed_assay = QcAssayMode::parse(&assay).ok_or_else(|| {
                LorisError::InvalidParam(format!(
                    "invalid --assay '{assay}' (expected auto, rna, or dna)"
                ))
            })?;
            let resolved_name = sample_name.unwrap_or_else(|| {
                out.file_name()
                    .and_then(|s| s.to_str())
                    .filter(|s| !s.is_empty())
                    .unwrap_or("SAMPLE")
                    .to_owned()
            });
            let input = if interleaved {
                FastqQcInput::Interleaved(r1)
            } else if let Some(r2_path) = r2 {
                FastqQcInput::PairedEnd { r1, r2: r2_path }
            } else {
                FastqQcInput::SingleEnd(r1)
            };
            let cfg = FastqQcConfig {
                sample_name: resolved_name,
                max_reads,
                threads: cli_threads.unwrap_or(4).max(1),
                min_bq,
                assay: parsed_assay,
                ..FastqQcConfig::default()
            };

            let ann = match &db {
                Some(path) => Some(MmapAnn::open(path)?),
                None => None,
            };
            let fp_panel_ref: Option<&dyn FingerprintPanel> = ann
                .as_ref()
                .filter(|a| !a.cell_lines().is_empty() && !a.fp_snps().is_empty())
                .map(|a| a as &dyn FingerprintPanel);
            let ext_micro = ann
                .as_ref()
                .filter(|a| !a.microbial_taxa().is_empty() && !a.microbial_kmers().is_empty())
                .map(|a| MicrobialScreenIndex::from_ann(Some(a)));
            let panels = FastqQcExternalPanels {
                fp_panel: fp_panel_ref,
                microbial_index: ext_micro.as_ref().and_then(MicrobialScreenIndex::inner),
            };

            let report = scan_fastq_qc(&input, &cfg, panels)?;
            let paths = write_fastq_qc_outputs(&out, &report, fp_panel_ref)?;

            let top_match = report
                .fingerprint
                .top_matches
                .first()
                .map(|m| format!("{} (LOD={:.1})", m.name, m.lod_score))
                .unwrap_or_else(|| "None".to_owned());
            eprintln!(
                "[loris qc] sample={} assay={} scanned={} fp_snps={} (mean_dp={:.1}) fp={} top={} contam={:.4}({}) sex={} myco={} vec={} micro={} elapsed={:.2}s -> {}",
                report.sample_name,
                report.assay_inferred.as_str(),
                report.reads_scanned,
                report.fp_covered_snps,
                report.fp_mean_dp,
                report.fingerprint.status.as_str(),
                top_match,
                report.fingerprint.ref_free_contam.estimated_alpha,
                report.contam_status,
                report.sex.inferred_sex,
                report.microbial.mycoplasma_status,
                report.vector_top_hit,
                report.microbial_top_hit,
                t0.elapsed().as_secs_f64(),
                paths.qc_tsv.display(),
            );
        }

        Commands::CohortQc {
            mut inputs,
            positional_inputs,
            out,
            samples,
            index,
            db,
            force_db,
            gtf,
            stranded,
            kinship_min_dp,
            min_shared_sites,
            cnv_baseline,
            filter_xspecies,
            xeno_filter,
        } => {
            inputs.extend(positional_inputs);

            if let Some(samples_path) = samples {
                std::fs::create_dir_all(&out)?;
                let index_path = index.ok_or_else(|| {
                    LorisError::InvalidParam(
                        "cohort-qc --samples batch mode requires -x / --index <PATH>".into(),
                    )
                })?;
                let strand_mode = StrandMode::parse_keyword(&stranded).ok_or_else(|| {
                    LorisError::InvalidParam(format!(
                        "invalid --stranded value '{stranded}' (expected auto|fr|rf|unstranded)"
                    ))
                })?;

                let idx = MmapIndex::open(&index_path)?;
                let decoy_mask = DecoyNodeMask::build(&idx);
                let (ann_opt, binding_opt, tracked) = if let Some(ref db_path) = db {
                    let ann = MmapAnn::open(db_path)?;
                    let binding = bind_lann_to_lidx_with_force(&ann, &idx, force_db)?;
                    let tr = TrackedSiteIndex::build(&idx, &ann, &binding);
                    (Some(ann), Some(binding), tr)
                } else {
                    (None, None, TrackedSiteIndex::empty())
                };

                let sheet = std::fs::read_to_string(&samples_path)?;
                let mut entries: Vec<(String, PathBuf, Option<PathBuf>)> = Vec::new();
                for line in sheet.lines() {
                    let s = line.trim();
                    if s.is_empty() || s.starts_with('#') {
                        continue;
                    }
                    let cols: Vec<&str> = s.split('\t').collect();
                    if cols.len() < 2
                        || cols[0].eq_ignore_ascii_case("sample")
                        || cols[0].eq_ignore_ascii_case("sample_name")
                        || cols[0].eq_ignore_ascii_case("sample_id")
                    {
                        continue;
                    }
                    let name = cols[0].trim().to_owned();
                    let r1 = PathBuf::from(cols[1].trim());
                    let r2 = cols
                        .get(2)
                        .filter(|c| !c.trim().is_empty())
                        .map(|c| PathBuf::from(c.trim()));
                    entries.push((name, r1, r2));
                }

                let orf_opt = if let Some(ref gp) = gtf {
                    Some(OrfAnnotator::from_gtf(gp, &idx)?)
                } else {
                    None
                };
                let cnv_base_opt = if let Some(ref bp) = cnv_baseline {
                    Some(CnvBaseline::from_tsv(bp)?)
                } else {
                    None
                };
                let mut cov_masks = Vec::with_capacity(entries.len());
                let mut gt_vecs: Vec<SampleGenotypeVector> = Vec::with_capacity(entries.len());
                let mut cohort_tpms: Vec<Vec<f64>> = Vec::with_capacity(entries.len());
                let mut cohort_summaries: Vec<CohortSampleSummary> =
                    Vec::with_capacity(entries.len());

                let xeno_idx = match xeno_filter {
                    Some(ref xp) => Some(Arc::new(XenoFilterIndex::open(xp)?)),
                    None => None,
                };
                let microbial_screen = MicrobialScreenIndex::from_ann(ann_opt.as_ref());
                for (name, r1, r2) in entries {
                    let mut cfg = ProfileConfig {
                        r1,
                        r2,
                        filter_xspecies,
                        xeno_filter: xeno_idx.clone(),
                        ..ProfileConfig::default()
                    };
                    cfg.align.strand_mode = strand_mode;
                    let mut profile = run_single_pass_profile_compact(
                        &idx,
                        &decoy_mask,
                        &tracked,
                        Some(&microbial_screen),
                        &cfg,
                    )?;
                    let prefix = out.join(&name);
                    let (srow, summary) = write_profile_outputs(
                        &prefix,
                        Some(name.as_str()),
                        &idx,
                        ann_opt.as_ref(),
                        binding_opt.as_ref(),
                        orf_opt.as_ref(),
                        None,
                        None,
                        cnv_base_opt.as_ref(),
                        &mut profile,
                        &VariantCallConfig::default(),
                    )?;
                    cohort_summaries.push(srow);
                    eprintln!(
                        "[{name}] {:.2}s | reads={} mapped={:.1}% pass={:.1}% strand={} | {}",
                        profile.elapsed_secs,
                        profile.total_reads,
                        100.0 * (profile.mapped_reads as f64) / (profile.total_reads.max(1) as f64),
                        100.0 * (profile.variant_pass_reads as f64)
                            / (profile.total_reads.max(1) as f64),
                        profile.resolved_strand_mode.short_code(),
                        summary,
                    );
                    let gv = SampleGenotypeVector::from_profile_panel_free(
                        &name,
                        &idx,
                        &profile,
                        kinship_min_dp,
                    );
                    let mask = profile.to_homref_eligible_mask(&idx, kinship_min_dp);
                    gt_vecs.push(gv);
                    cov_masks.push(mask);
                    cohort_tpms.push(profile.vbem.gene_tpm.clone());
                }

                write_cohort_summary_tsv(&out.join("cohort_summary.tsv"), &cohort_summaries)?;

                if let Some(med_base) = CnvBaseline::from_cohort_tpms(&idx, &cohort_tpms) {
                    write_cohort_baseline_tsv(&out.join("cohort_median_baseline.tsv"), &med_base)?;
                }

                let mut union_set: FxHashSet<u64> = FxHashSet::default();
                for gv in &gt_vecs {
                    union_set.extend(gv.calls.keys().copied());
                }
                let mut union_keys: Vec<u64> = union_set.into_iter().collect();
                union_keys.sort_unstable();
                for (gv, mask) in gt_vecs.iter_mut().zip(cov_masks.iter()) {
                    gv.backfill_homref_from_mask(&idx, mask, &union_keys);
                }

                let kinship = compute_cohort_pairwise_kinship(&gt_vecs);
                let kin_path = out.join("cohort_pairwise_kinship.tsv");
                write_kinship_tsv(&kin_path, &kinship)?;
                println!(
                    "Wrote cohort pairwise kinship ({} pairs, {} union SNP loci): {}",
                    kinship.len(),
                    union_keys.len(),
                    kin_path.display()
                );
            } else {
                if inputs.is_empty() {
                    return Err(LorisError::InvalidParam(
                        "cohort-qc requires at least one input path (-i/--inputs or positional) or --samples <TSV> -x <INDEX>".into(),
                    ));
                }

                let cohort_cfg = CohortQcConfig {
                    min_dp: kinship_min_dp,
                    min_shared_sites,
                    ..CohortQcConfig::default()
                };
                let stats = run_cohort_qc(&inputs, &out, &cohort_cfg)?;

                // Optional Loris RNA-seq value-add: emit `<out>.cohort_median_baseline.tsv` when
                // >= 3 RNA-seq `.gene.tpm.tsv.gz` (or Langur `.gene.tpm.gz`) tables are discovered
                // alongside inputs.
                let discovered = discover_cohort_samples(&inputs)?;
                let mut gene_index: FxHashMap<String, usize> = FxHashMap::default();
                let mut gene_tpms: Vec<(String, String, Vec<f64>)> = Vec::new();
                let mut tpm_samples_loaded = 0usize;
                for sample in &discovered {
                    let loris_tpm =
                        PathBuf::from(format!("{}.gene.tpm.tsv.gz", sample.prefix.display()));
                    let langur_tpm =
                        PathBuf::from(format!("{}.gene.tpm.gz", sample.prefix.display()));
                    let tpm_path = if loris_tpm.exists() {
                        Some(loris_tpm)
                    } else if langur_tpm.exists() {
                        Some(langur_tpm)
                    } else {
                        None
                    };
                    if let Some(tpm_path) = tpm_path {
                        let rows = read_gene_tpm_file(&tpm_path)?;
                        for (gid, gname, tpm) in rows {
                            if let Some(&slot) = gene_index.get(&gid) {
                                gene_tpms[slot].2.push(tpm);
                            } else {
                                let slot = gene_tpms.len();
                                gene_index.insert(gid.clone(), slot);
                                let mut v = Vec::with_capacity(discovered.len());
                                v.push(tpm);
                                gene_tpms.push((gid, gname, v));
                            }
                        }
                        tpm_samples_loaded += 1;
                    }
                }
                let mut baseline_genes = 0usize;
                if tpm_samples_loaded >= 3 {
                    if let Some(med_base) = CnvBaseline::from_named_cohort_tpms(&gene_tpms) {
                        baseline_genes = med_base.gene_tpm.len();
                        let base_out = PathBuf::from(format!(
                            "{}.cohort_median_baseline.tsv",
                            out.display()
                        ));
                        write_cohort_baseline_tsv(&base_out, &med_base)?;
                    }
                }

                println!(
                    "Cohort QC merged {} samples ({} with fp_sites) | pairs={} same_donor={} flagged_swaps={} | qc={}.cohort_qc.tsv kinship={}.cohort_kinship.tsv swaps={}.cohort_swaps.tsv baseline_genes={}",
                    stats.num_samples,
                    stats.num_fp_samples,
                    stats.num_pairs_tested,
                    stats.num_same_donor_pairs,
                    stats.num_flagged_swaps,
                    out.display(),
                    out.display(),
                    out.display(),
                    baseline_genes,
                );
            }
        }

        Commands::Compare {
            case_prefixes,
            control_prefixes,
            min_case_reps,
            min_control_reps,
            min_ctrl_gene_tpm,
            gzip_level,
            index,
            db,
            force_db,
            gtf,
            pon,
            case_name,
            case_r1,
            case_r2,
            control_name,
            control_r1,
            control_r2,
            out,
            stranded,
            min_bq,
            min_dp,
            min_alt,
            min_vaf,
            germline_gnomad_af,
            paralog_margin,
            decoy_margin,
            filter_xspecies,
            xeno_filter,
        } => {
            if gzip_level > 9 {
                return Err(LorisError::InvalidParam(format!(
                    "invalid --gzip-level {gzip_level} (expected 0..=9)"
                )));
            }
            if let Some(parent) = out.parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent)?;
                }
            }

            let posthoc_mode = !case_prefixes.is_empty() || !control_prefixes.is_empty();
            if posthoc_mode {
                if case_prefixes.is_empty() || control_prefixes.is_empty() {
                    return Err(LorisError::InvalidParam(
                        "post-hoc compare mode requires both --case-prefixes and --control-prefixes"
                            .into(),
                    ));
                }
                if !min_ctrl_gene_tpm.is_finite() || min_ctrl_gene_tpm < 0.0 {
                    return Err(LorisError::InvalidParam(format!(
                        "invalid --min-ctrl-gene-tpm {min_ctrl_gene_tpm} (expected finite >= 0.0)"
                    )));
                }
                if min_case_reps == Some(0) || min_control_reps == Some(0) {
                    return Err(LorisError::InvalidParam(
                        "--min-case-reps and --min-control-reps must be >= 1".into(),
                    ));
                }
                let t0 = Instant::now();
                let ph_cfg = PosthocCompareConfig {
                    min_case_reps,
                    min_ctrl_reps: min_control_reps,
                    min_ctrl_gene_tpm,
                    ..PosthocCompareConfig::default()
                };
                let res = compare_posthoc_replicates(
                    &case_name,
                    &case_prefixes,
                    &control_name,
                    &control_prefixes,
                    &ph_cfg,
                )?;
                let comp = Compression::new(gzip_level);
                write_posthoc_compare_qc_tsv(
                    &PathBuf::from(format!("{}.compare.qc.tsv", out.display())),
                    &res,
                )?;
                write_posthoc_compare_kinship_tsv(
                    &PathBuf::from(format!("{}.compare.kinship.tsv", out.display())),
                    &res.kinship,
                )?;
                write_posthoc_compare_variants_tsv_gz(
                    &PathBuf::from(format!("{}.compare.variants.tsv.gz", out.display())),
                    &res.variants,
                    comp,
                )?;
                write_posthoc_compare_fusions_tsv(
                    &PathBuf::from(format!("{}.compare.fusions.tsv", out.display())),
                    &res.fusions,
                )?;
                write_posthoc_compare_loh_arms_tsv(
                    &PathBuf::from(format!("{}.compare.loh.arms.tsv", out.display())),
                    &res.arm_loh,
                )?;
                write_posthoc_compare_ase_tsv_gz(
                    &PathBuf::from(format!("{}.compare.ase.tsv.gz", out.display())),
                    &res.diff_ase,
                    comp,
                )?;

                let n_acq = res
                    .variants
                    .iter()
                    .filter(|v| v.class == PosthocVariantClass::PutativeAcquired)
                    .count();
                let n_exp = res
                    .variants
                    .iter()
                    .filter(|v| v.class == PosthocVariantClass::ClonalExpansion)
                    .count();
                let n_lost = res
                    .variants
                    .iter()
                    .filter(|v| v.class == PosthocVariantClass::LostOrDepleted)
                    .count();
                let n_unexp = res
                    .variants
                    .iter()
                    .filter(|v| v.class == PosthocVariantClass::ControlGeneUnexpressed)
                    .count();
                let n_acq_fus = res
                    .fusions
                    .iter()
                    .filter(|f| f.compare_class == "Acquired_Fusion")
                    .count();
                let n_loh = res
                    .arm_loh
                    .iter()
                    .filter(|a| a.status != "Unchanged")
                    .count();
                let n_ase = res.diff_ase.iter().filter(|s| s.significant).count();
                println!(
                    "Loris compare (post-hoc {}v{}) done in {:.2}s | {} vs {} | identity={} (swaps={}) | acquired={} expanded={} lost={} ctrl_unexpr={} | acq_fusions={} loh_arms={} diff_ase={}/{}",
                    res.case_n,
                    res.ctrl_n,
                    t0.elapsed().as_secs_f64(),
                    res.case_label,
                    res.control_label,
                    res.identity_status,
                    res.swapped_pairs,
                    n_acq,
                    n_exp,
                    n_lost,
                    n_unexp,
                    n_acq_fus,
                    n_loh,
                    n_ase,
                    res.diff_ase.len(),
                );
                return Ok(());
            }

            let index = index.ok_or_else(|| {
                LorisError::InvalidParam(
                    "loris compare requires either (--case-prefixes & --control-prefixes) or (-x/--index, --case-r1 & --control-r1)".into(),
                )
            })?;
            let case_r1 = case_r1.ok_or_else(|| {
                LorisError::InvalidParam(
                    "1-vs-1 FASTQ compare mode requires --case-r1 (or use --case-prefixes & --control-prefixes for post-hoc mode)".into(),
                )
            })?;
            let control_r1 = control_r1.ok_or_else(|| {
                LorisError::InvalidParam(
                    "1-vs-1 FASTQ compare mode requires --control-r1 (or use --case-prefixes & --control-prefixes for post-hoc mode)".into(),
                )
            })?;

            if !min_vaf.is_finite() || !(0.0..=1.0).contains(&min_vaf) {
                return Err(LorisError::InvalidParam(format!(
                    "invalid --min-vaf value {min_vaf} (expected finite value in 0.0..=1.0)"
                )));
            }
            if !germline_gnomad_af.is_finite() || !(0.0..=1.0).contains(&germline_gnomad_af) {
                return Err(LorisError::InvalidParam(format!(
                    "invalid --germline-gnomad-af value {germline_gnomad_af} (expected finite value in 0.0..=1.0)"
                )));
            }
            if paralog_margin < 0 || decoy_margin < 0 {
                return Err(LorisError::InvalidParam(format!(
                    "invalid alignment margins (--paralog-margin={paralog_margin}, --decoy-margin={decoy_margin}; expected >= 0)"
                )));
            }
            let strand_mode = StrandMode::parse_keyword(&stranded).ok_or_else(|| {
                LorisError::InvalidParam(format!(
                    "invalid --stranded value '{stranded}' (expected auto|fr|rf|unstranded)"
                ))
            })?;

            if let Some(ref gp) = gtf {
                verify_readable_file(gp)?;
            }
            if let Some(ref pp) = pon {
                verify_readable_file(pp)?;
            }
            let idx = MmapIndex::open(&index)?;
            let decoy_mask = DecoyNodeMask::build(&idx);
            let (ann_opt, binding_opt, tracked) = if let Some(ref db_path) = db {
                let ann = MmapAnn::open(db_path)?;
                let binding = bind_lann_to_lidx_with_force(&ann, &idx, force_db)?;
                let tr = TrackedSiteIndex::build(&idx, &ann, &binding);
                (Some(ann), Some(binding), tr)
            } else {
                (None, None, TrackedSiteIndex::empty())
            };
            let microbial_screen = MicrobialScreenIndex::from_ann(ann_opt.as_ref());

            let xeno_idx = match xeno_filter {
                Some(ref xp) => Some(Arc::new(XenoFilterIndex::open(xp)?)),
                None => None,
            };
            let mut ctrl_cfg = ProfileConfig {
                r1: control_r1,
                r2: control_r2,
                min_bq,
                paralog_margin,
                decoy_margin,
                filter_xspecies,
                xeno_filter: xeno_idx.clone(),
                ..ProfileConfig::default()
            };
            ctrl_cfg.align.strand_mode = strand_mode;
            let ctrl_prof = run_single_pass_profile_compact(
                &idx,
                &decoy_mask,
                &tracked,
                Some(&microbial_screen),
                &ctrl_cfg,
            )?;

            let mut case_cfg = ProfileConfig {
                r1: case_r1,
                r2: case_r2,
                min_bq,
                paralog_margin,
                decoy_margin,
                filter_xspecies,
                xeno_filter: xeno_idx,
                ..ProfileConfig::default()
            };
            case_cfg.align.strand_mode = strand_mode;
            let case_prof = run_single_pass_profile_compact(
                &idx,
                &decoy_mask,
                &tracked,
                Some(&microbial_screen),
                &case_cfg,
            )?;
            drop(microbial_screen);
            drop(tracked);
            drop(decoy_mask);

            let orf_opt = if let Some(ref gp) = gtf {
                Some(OrfAnnotator::from_gtf(gp, &idx)?)
            } else {
                None
            };
            let pon_opt = if let Some(ref pp) = pon {
                Some(VariantSiteSet::load(pp)?)
            } else {
                None
            };

            let mut cmp_cfg = CompareConfig::default();
            cmp_cfg.var_cfg.min_dp = min_dp;
            cmp_cfg.var_cfg.min_alt = min_alt;
            cmp_cfg.var_cfg.min_vaf = min_vaf;
            cmp_cfg.var_cfg.germline_gnomad_af = germline_gnomad_af;

            let cmp = compare_profiles(
                &idx,
                &case_name,
                &control_name,
                &case_prof,
                &ctrl_prof,
                ann_opt.as_ref(),
                binding_opt.as_ref(),
                orf_opt.as_ref(),
                pon_opt.as_ref(),
                &cmp_cfg,
            );

            write_compare_qc_tsv(
                &PathBuf::from(format!("{}.compare.qc.tsv", out.display())),
                &cmp,
            )?;
            write_compare_variants_tsv_gz(
                &PathBuf::from(format!("{}.compare.variants.tsv.gz", out.display())),
                &cmp.variants,
            )?;
            write_compare_variants_vcf_gz(
                &PathBuf::from(format!("{}.compare.variants.vcf.gz", out.display())),
                &case_name,
                &control_name,
                &idx,
                &cmp.variants,
            )?;
            write_compare_loh_arms_tsv(
                &PathBuf::from(format!("{}.compare.loh.arms.tsv", out.display())),
                &cmp.arm_loh,
            )?;
            write_cnv_arms_tsv(
                &PathBuf::from(format!("{}.compare.cnv.arms.tsv", out.display())),
                &cmp.cnv,
            )?;
            write_cnv_segments_tsv(
                &PathBuf::from(format!("{}.compare.cnv.segments.tsv", out.display())),
                &cmp.cnv,
            )?;
            write_cnv_amplicons_tsv(
                &PathBuf::from(format!("{}.compare.cnv.amplicons.tsv", out.display())),
                &cmp.cnv,
            )?;
            write_compare_ase_tsv_gz(
                &PathBuf::from(format!("{}.compare.ase.tsv.gz", out.display())),
                &cmp.diff_ase,
            )?;
            write_compare_deg_tsv_gz(
                &PathBuf::from(format!("{}.compare.deg.tsv.gz", out.display())),
                &cmp.deg,
            )?;

            let n_acq = cmp
                .variants
                .iter()
                .filter(|v| v.class == CompareVariantClass::Acquired)
                .count();
            let n_exp = cmp
                .variants
                .iter()
                .filter(|v| v.class == CompareVariantClass::ClonalExpansion)
                .count();
            let n_lost = cmp
                .variants
                .iter()
                .filter(|v| v.class == CompareVariantClass::LostOrDepleted)
                .count();
            let n_unexp = cmp
                .variants
                .iter()
                .filter(|v| v.class == CompareVariantClass::ControlUnexpressed)
                .count();
            let n_loh = cmp
                .arm_loh
                .iter()
                .filter(|a| a.status != "Unchanged")
                .count();
            let n_ase = cmp.diff_ase.iter().filter(|a| a.significant).count();

            println!(
                "Loris compare ({} vs {}) done in {:.2}s | identity={} (conc={:.3} opp_hom={:.4} n={}) | acquired={} expanded={} lost={} ctrl_unexpr={} | loh_arms={} amps={} diff_ase={}",
                case_name,
                control_name,
                ctrl_prof.elapsed_secs + case_prof.elapsed_secs,
                cmp.qc.identity_status,
                cmp.qc.concordance,
                cmp.qc.opp_hom_rate,
                cmp.qc.shared_kinship_snps,
                n_acq,
                n_exp,
                n_lost,
                n_unexp,
                n_loh,
                cmp.cnv.amplicons.len(),
                n_ase,
            );
        }
    }
    Ok(())
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match run(cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
