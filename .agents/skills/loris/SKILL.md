---
name: loris
description: >-
  Use this skill when running single-pass, zero-BAM genomic profiling directly from
  bulk short-read RNA-seq FASTQs with Loris (`loris index`, `loris inspect-index`,
  `loris build-db`, `loris inspect-db`, `loris build-xeno`, `loris profile`,
  `loris qc`, `loris cohort-qc`, `loris compare`): calling expressed SNVs, indels, canonical
  ±20 bp splice-flank mutations, and 24–180 bp long ITDs (e.g., FLT3-ITD) with
  ORF/HGVS and 50-nt EJC NMD/NMD_Escape annotation, detecting exon-boundary gene
  fusions (e.g., EML4–ALK), quantifying WASP-verified allele-specific expression
  (ASE) and cis-linked splice-altering (ASTS) variants, inferring arm-level/sub-arm
  CNVs, cnLOH, and focal oncogene amplicons, authenticating DepMap/CCLE cell lines
  and 2-line mixtures (zero-setup built-in QC by default or full `.gann v1` DB),
  screening Mycoplasma, viruses, cross-species PDX/mouse reads, and 17 PerturbAtlas
  vector cassettes, running 4-way cross-assay cohort kinship (`loris`/`langur`/
  `spurfowl`/`drongo`), emitting single-pass joint Langur splicing/APA quant, or
  comparing paired Case-vs-Control RNA-seq samples.
---

# Loris Zero-BAM RNA-seq Genomic Profiling Workflow

**Loris** (`v0.5.5`) is a standalone, multithreaded, bitwise-deterministic safe-Rust (`#![forbid(unsafe_code)]`) CLI built on [Langur](https://github.com/rustgenomics/langur)'s memory-mapped Contiguous Splice Graph (`.lidx v2`) and [`genomics-rs`](https://github.com/rustgenomics/genomics-rs) (`genomics-qc 0.4.5`). In a single streaming FASTQ pass (~14–18 s per 10M PE pairs, `~1.34–1.65 GB` dirty footprint, **0 GB intermediate BAMs**), Loris consolidates variant calling (including heterozygous `25–100%` VAF `±20 bp` splice-flank mutations with protected canonical `±1–2 bp` GT/AG drivers, left-normalized `24–180 bp` long ITDs, and gap-margin-trimmed CIGAR-`M` cis-indel pileup), zero-BAM gene fusions (with two-layer sequence-homology paralog filtering), WASP-verified ASE, cis-ASTS, CNV/cnLOH, cell-line/microbial/vector forensic QC (plus instant zero-index `loris qc`), optional joint Langur `quant` + novel-SJ/PAS discovery, cross-assay `cohort-qc`, and symmetric Case-vs-Control `compare` across 9 subcommands:

`index` · `inspect-index` · `build-db` · `inspect-db` · `build-xeno` · `profile` · `qc` · `cohort-qc` · `compare`

## Scope & Tool Selection

- **Use `loris` for:** Expressed SNVs/indels/left-normalized long-ITDs (`FLT3-ITD`) & heterozygous `±20 bp` splice-flank calling (with protected canonical `±1–2 bp` GT/AG drivers), zero-BAM gene fusions (`EML4–ALK`, spliced-skipping recovery, and two-layer sequence-homology paralog filtering: Layer 1 codon-wobble spaced-seed + banded SW with low-complexity/`N`-base guards & causal `±150 bp` split flanks; Layer 2 synthesized `±50 bp` chimeric probe via `langur-core`'s spliced CSG aligner covering parent & 3rd-gene readthrough/paralog suppression; compact index-verified `P<digits>` pseudogene guard), single-pass CSG-WASP Beta-Binomial ASE, overdispersed cis-phased splice-altering variants (ASTS), 7-state arm-level CNV + `cnLOH` + sex-aware `chrX` / focal oncogene amplicons, zero-setup `8,000`-SNP × `1,069`-line DepMap/CCLE cell-line auth + 2-line mixture + reference-free contamination estimation + genetic sex + `35`-taxon *Mycoplasma*/viral/PDX + `17`-cassette vector QC (`genomics-qc 0.4.5`), cross-assay `cohort-qc`, and symmetric Case-vs-Control `compare`.
- **Use `langur` for:** Standalone bulk RNA-seq alternative splicing (`PSI`), 3'-UTR APA, circular RNA (`--circ`), cohort-wide novel junction/PAS discovery (`langur discover`), covariate-aware differential splicing/APA/DGE (`langur delta`), splicing NMD annotation (`langur annotate`), and interactive Marimo reports (`langur report`).
- **Joint single-pass (`loris` → `langur delta`):** Pass `--emit-langur-quant <PREFIX>` to `loris profile` to emit bit-exact multi-wave Langur `.psi.gz`, `.apa.gz`, `.gene.tpm.gz`, `.isoform.tpm.gz`, `.jnc.gz`, and `.map.gz` (`-t 1 == -t 4 == -t 8`, matching standalone `langur quant` defaults: `chunks_per_wave = 32`, 3'-UTR APA and 5'-hexamer + GC bias correction ON by default; pass `--apa-bed`/`--pas` for curated PAS sites, or `--no-apa` / `--no-biascorrect` to disable), then feed those outputs directly into `langur delta`. Both tools share `.lidx v2` binary indexes and emit compatible `.qc.tsv` + `.fp_sites.tsv.gz`.
- **Out of scope:** Unexpressed genes, deep intronic/intergenic mutations outside `±20 bp` splice flanks, purely intronic/intergenic fusions, single-cell RNA-seq, and long-read (HiFi/ONT) calling.

---

## 1. Build & Verify a Variant-Grade `.lidx v2` Index (`index`, `inspect-index`)

`loris index` uses tightened selective decoy parameters (`--decoy-pad 250 --decoy-min-hits 2 --decoy-max-csg-occ 128 --max-decoy-occ 64`) to block processed-pseudogene/paralog leakage while remaining 100% compatible with `langur`.

```bash
loris index -t 16 \
  --fasta GRCh38.primary_assembly.genome.fa.gz \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  -o grch38_v50_variant.lidx

loris inspect-index -x grch38_v50_variant.lidx --verify-crc
```

- **Novel-junction & PAS-bounded spliced-IPA supplementation (Seed Pass → Production Index):** After running a seed pass (`loris profile --emit-novel-sj ... --emit-novel-pas ... --genome-fasta ...` or `langur discover`), rebuild a single variant-grade `.lidx v2` incorporating novel cryptic exons and PAS-bounded `AL` terminal exons while preserving tightened decoys:
  ```bash
  loris index -t 16 \
    --fasta GRCh38.primary_assembly.genome.fa.gz \
    --gtf gencode.v50.basic.annotation.gtf.gz \
    --sj novel.sj.tsv \
    --sj-min-reads 5 --sj-min-frac 0.01 \
    --pas novel.pas.bed \
    -o grch38_v50_variant_sj.lidx
  ```
- Key flags: `--k 17` (odd `13..=31`), `--w 8`, `--decoy-pad 250`, `--decoy-min-hits 2`, `--decoy-max-csg-occ 128`, `--max-decoy-occ 64`, `--sj <PATH>` (repeatable/comma-separated; `loris --emit-novel-sj` / `langur discover` TSV, STAR `SJ.out.tab`, regtools BED12, `.jnc.gz`, BED6), `--sj-min-reads 1`, `--sj-min-frac 0.0`, `--sj-both-novel`, `--sj-format auto` (`auto|star|bed12|bed|jnc|tsv`), `--pas <BED>`, `--pas-min-score 0.0`.
- Ensure chromosome naming matches between FASTA and GTF (both `chr1` or both `1`).

---

## 2. Optional `.gann v1` Companion DB & `.xeno v1` Filter (`build-db`, `inspect-db`, `build-xeno`)

`loris build-db` compiles open-license plain or `.gz` tracks into a canonical **`.gann v1` (`GENANN01`)** memory-mapped database shared across `loris`, `spurfowl`, and `drongo` *(legacy `.lann v1` and `.sann v1` DBs remain transparently readable via `-d` and `inspect-db`)*.

```bash
loris build-db -t 16 \
  -x grch38_v50_variant.lidx \
  --fasta GRCh38.primary_assembly.genome.fa.gz \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  --gnomad gnomad.exomes.v4.sites.tsv.gz \
  --rediportal REDIportal_GRCh38.tsv.gz \
  --clinvar clinvar_grch38.vcf.gz \
  --hotspots cancer_hotspots_open.tsv \
  --pon pon_artifacts.vcf.gz \
  --fp-snps depmap_fp_snps.tsv \
  --cell-lines-meta Model.csv \
  --cellosaurus-synonyms cellosaurus_synonyms.tsv \
  --cell-lines-gt ccle_genotypes.vcf.gz \
  --microbial-manifest microbial_manifest.tsv \
  --microbial-stride-shift 3 \
  -o genomics_grch38.gann

loris inspect-db -d genomics_grch38.gann -x grch38_v50_variant.lidx --verify-crc
```

- Pass `-x` + `--fasta` to restrict `gnomAD`/`REDIportal` to exonic CSG intervals, extract `±20 bp` intronic splice flanks, and subtract human genome + CSG/junction 25-mers from the microbial panel (`chrEBV` decoy contigs are skipped automatically).
- Useful flags: `--min-gnomad-af 0.0001`, `--common-baf-min-af 0.01`, `--masked-regions <BED/TSV>`, `--no-builtin-masks` (for non-GRCh38 assemblies), `--keep-editing-fp-snps`, `--microbial-stride-shift 3` (stride `8` = 12.5% density).
- **Microbial manifest TSV:** `Name \t Category \t Accession \t Fasta_Path` (`Category`: `Mycoplasma`, `Virus`, `CrossSpecies`, `BacteriaOther`).

### Full-Transcriptome Xenograft / Cross-Species Filter (`build-xeno`)

```bash
loris build-xeno -t 16 \
  --fasta GRCm39.transcripts.fa.gz \
  --human-fasta GRCh38.primary_assembly.genome.fa.gz \
  -x grch38_v50_variant.lidx \
  --label Mus_musculus_GRCm39 \
  --stride-shift 3 \
  -o mus_musculus_grcm39.xeno
```

---

## 3. Single-Sample Profiling (`profile`)

### Zero-Setup Default (Built-In Forensic QC Enabled Automatically)

When `-d`/`--db` is omitted and `--no-qc` is not set, `loris profile` automatically runs lazy-loaded built-in QC (`genomics-qc 0.4.5`):
- **GRCh38 DepMap/CCLE cell-line authentication** (`8,000` SNPs × `1,069` cell lines: 1,042 DepMap + 15 workhorse + 10 Ewing sarcoma + 2 iPSC lines `WTC11`/`GM23338`, 2-line mixture deconvolution, reference-free contamination `Contam_Alpha`, SAMv1 BGZF `.fp_sites.tsv.gz`, `.fingerprint.tsv`; cleanly 0 active sites on non-human genomes).
- **Unmapped-read contamination screen:** `35` microbial/viral/cross-species taxa (`SV40` and `Ad5` separated into `#Immortalization_Vector_Hits`) + `17` PerturbAtlas engineering/selection vector cassettes → `.microbial.tsv` and populated `.qc.tsv`.
- Pass `--no-qc` (without `-d`) to disable built-in DepMap + microbial/vector QC completely.

```bash
# Minimal zero-setup run (built-in DepMap + Mycoplasma/viral/vector QC active)
loris profile -t 8 \
  -x grch38_v50_variant.lidx \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  -o results/sample1
```

### Full Profiling with `.gann v1`, ORF/NMD, PDX Filtering & Joint Langur `quant`

Supplying `-d <.gann>` overrides built-in QC with full `gnomAD`, `ClinVar`, `REDIportal`, `±20 bp` splice flanks, custom `PoN`, and 19-taxon microbial/cross-species tracks:

```bash
loris profile -t 16 \
  -x grch38_v50_variant.lidx \
  -d genomics_grch38.gann \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  --cnv-baseline diploid_normal_tpm.tsv \
  --normal matched_normal.vcf.gz \
  --pon panel_of_normals.vcf.gz \
  --filter-xspecies \
  --xeno-filter mus_musculus_grcm39.xeno \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  --sample-name SAMPLE1 \
  -o results/sample1 \
  --emit-langur-quant results/sample1_langur \
  --apa-bed polyasite_grch38.bed.gz \
  --emit-novel-sj results/sample1.novel_sj.tsv \
  --emit-novel-pas results/sample1.novel_pas.bed \
  --genome-fasta GRCh38.primary_assembly.genome.fa
```

- **Inputs & streaming:** Omit `-2` for single-end; supports comma-separated multi-lane paths (`-1 L1_R1.fq.gz,L2_R1.fq.gz`), `--interleaved -1 -` (PE stdin), and `-1 -` (SE stdin). When piping from `sracha`, **always pass `--split interleaved -Z` even for single-end runs** (`sracha -Z` rejects `--split split-spot` with 0 stdout bytes and rejects `--no-gzip`; toggle PE vs. SE solely by passing or omitting `--interleaved` on `loris`):
  ```bash
  sracha fastq RUN.sra --split interleaved --qual-defline '+' -t 4 -Z --no-progress \
    | loris -t 8 profile -x grch38_v50_variant.lidx -d genomics_grch38.gann \
        --gtf gencode.v50.basic.annotation.gtf --interleaved -1 - --sample-name RUN \
        -o results/RUN --emit-langur-quant results/RUN_langur
  ```
- **Joint Langur defaults, output hygiene & double-QC guarantee:** `--emit-langur-quant` enables GTF-derived `.lidx` 3'-UTR APA (override with `--apa-bed`/`--pas`, disable with `--no-apa`) and 5'-hexamer + GC bias correction (disable with `--no-biascorrect`) by default, matching standalone `langur quant`. It uses `langur-core`'s low-level `QuantShard` hooks (`enable_builtin_qc == false`), so forensic QC runs strictly once inside Loris, and automatically skips writing duplicate `<out>.gene.tpm.tsv.gz` (keeping internal VBEM intact in memory for CNV/Sex QC while letting Langur write bias-corrected `<prefix>.gene.tpm.gz`).
- **Key flags & defaults:** `--stranded auto` (`auto|fr|rf|unstranded`), `--min-bq 20`, `--min-dp 10`, `--min-alt 3`, `--min-vaf 0.05` (guarded `LOW_VAF_NMD_RESCUE` reaches `0.03`), `--germline-gnomad-af 0.001`, `--paralog-margin 6`, `--decoy-margin 6`, `--umi-mode none`, `--no-vcf` (skip `.variants.vcf.gz`), `--gzip-level 1` (`0..=9`, forwarded to Langur when `--emit-langur-quant` is set), `--compact-psi` / `--no-jnc` / `--no-isoform-tpm` (require `--emit-langur-quant`), `--variants-filter all` (`all|pass|non-germline|somatic-pass`, preserving `.qc.tsv` counts), `--force-db` (warn instead of abort on REF mismatch), `--gibbs-samples 100`, `--discover-min-reads 3`.

---

## 4. Alignment-Free, Zero-Index Forensic QC (`qc`)

Screen raw FASTQ/FASTA or stdin streams (`sracha get ... -Z --split interleaved`) with **zero index required** (~2.4 s / ~28 MB RSS on 5M PE reads; `-t 1 == -t 4 == -t 8` bitwise deterministic). Uses built-in DepMap + *Mycoplasma*/viral/17-cassette PerturbAtlas vector panels by default, or optional `-d <.gann>` override:

```bash
loris qc -t 4 \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  --sample-name SAMPLE1 \
  -o results/sample1_qc
```

- Flags: `-1`/`--r1` (`-` for stdin), `-2`/`--r2`, `--interleaved`, `-d`/`--db`, `-o`/`--out`, `--sample-name`, `--max-reads 5000000` (`0` = unlimited), `--assay auto` (`auto|rna|dna`), `--min-bq 20`, `-t`/`--threads`.
- Emits `.qc.tsv`, `.fp_sites.tsv.gz`, `.fingerprint.tsv`, and `.microbial.tsv` (directly consumable by `cohort-qc`).

---

## 5. Cross-Assay Cohort QC & Sample-Swap Kinship (`cohort-qc`)

### Post-Hoc Cross-Assay Merge (Recommended)

Delegates directly to `genomics_qc::cohort::run_cohort_qc` — ingests any combination of directories, sample prefixes, `.qc.tsv`, `.fp_sites.tsv.gz`, or manifests across **`loris` (RNA-seq), `langur` (RNA-seq), `spurfowl` (WES/panel), and `drongo` (ATAC/CUT&RUN/ChIP/Hi-C)**, normalizing chromosome names (`chr1` ↔ `1`) and parsing both 2-line horizontal and legacy vertical `.qc.tsv`:

```bash
loris cohort-qc \
  -i results/loris_dir results/spurfowl_dir results/drongo_dir \
  -o results/cohort_merged \
  --kinship-min-dp 10 \
  --min-shared-sites 15
```

Emits deterministic `<out>.cohort_qc.tsv`, `<out>.cohort_kinship.tsv`, `<out>.cohort_swaps.tsv`, plus `<out>.cohort_median_baseline.tsv` automatically whenever `>= 3` Loris `.gene.tpm.tsv.gz` (or fallback Langur `.gene.tpm.gz`) tables are discovered.

### Single-Process Batch Profiling (`-s` + `-x`)

Memory-maps `.lidx` and optional `.gann` once across a FASTQ sample sheet (`sample_name \t r1_path [\t r2_path]`):

```bash
loris cohort-qc -t 16 \
  -x grch38_v50_variant.lidx \
  -d genomics_grch38.gann \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  -s samples.tsv \
  -o results/cohort_dir
```

In batch mode `-o` is an output directory writing per-sample `<out>/<sample>.*`, `cohort_summary.tsv`, `cohort_pairwise_kinship.tsv`, and `cohort_median_baseline.tsv`.

---

## 6. Case vs. Control Comparison (`compare`)

Supports two mutually exclusive modes — **post-hoc multi-replicate** (zero re-alignment on existing `loris profile` outputs) and **1-vs-1 FASTQ** (exact raw-pileup control depth):

```bash
# Post-hoc multi-replicate (3v3 Resistant vs. Parental; zero re-alignment, compatible with --no-vcf & --emit-langur-quant):
loris compare \
  --case-name Resistant --case-prefixes results/R1,results/R2,results/R3 \
  --control-name Parental --control-prefixes results/P1,results/P2,results/P3 \
  --gzip-level 6 \
  -o results/Res_vs_Par

# 1-vs-1 directly from FASTQs:
loris compare -t 16 \
  -x grch38_v50_variant.lidx \
  -d genomics_grch38.gann \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  --case-name HCC827_GR --case-r1 res_R1.fastq.gz --case-r2 res_R2.fastq.gz \
  --control-name HCC827_Par --control-r1 par_R1.fastq.gz --control-r2 par_R2.fastq.gz \
  --filter-xspecies \
  --xeno-filter mus_musculus_grcm39.xeno \
  -o results/HCC827_GR_vs_Par
```

Post-hoc mode verifies all-pairs same-donor identity across all `N + M` replicates (`.compare.kinship.tsv`), emits replicate-concordant variants (`.compare.variants.tsv.gz`: `Putative_Acquired`, `Control_Gene_Unexpressed`, `SingleRep_Case`, `Clonal_Expansion`, `Lost_or_Depleted`, `Shared`; optional `--min-case-reps`, `--min-control-reps`, `--min-ctrl-gene-tpm`), replicate-concordant fusions (`.compare.fusions.tsv`), Control-anchored arm CNV/`Delta_BAF` LOH (`.compare.loh.arms.tsv`), and Welch+Fisher replicate-aware `Delta_ASE` (`.compare.ase.tsv.gz`). FASTQ mode verifies 1-vs-1 same-donor identity (`Same_Donor_Confirmed`, `Same_Donor_Subline`, `Same_Donor_High_LOH`, `Related_or_Contaminated`, vs. `SAMPLE_SWAP_MISMATCH`), classifies variants (`Acquired`, `Clonal_Expansion`, `Lost_or_Depleted`, `Control_Unexpressed`, `Shared`), and emits control-anchored CNV/amplicons, acquired arm-level LOH (`Delta_BAF`), `Delta_ASE`, and `DEG`.

---

## Output File Schemas

| File | Key Columns / Format |
| :--- | :--- |
| `<prefix>.qc.tsv` | **Deterministic 2-line horizontal TSV** (no wall-clock `Elapsed_Secs`); 10 suite-wide leading columns: `Sample`, `Total_Fragments`, `Mapped_Pct`, `Duplicate_Pct` (`NA` for RNA-seq), `Inferred_Sex`, `Contam_Alpha`, `Contam_Status`, `FP_Status`, `FP_TopMatch`, `Mycoplasma_Status`, followed by RNA-seq metrics (`Variant_Pass_Pct`, `Strand`, `PASS_SNVs`, `PASS_Indels`, `PASS_Fusions`, `ASE_Sig_Genes`, `Sig_ASTS`, `CNV_Altered_Arms`, `CNV_Focal_Amplicons`, `ChrY_TPM_Sum`, `XIST_TPM`, `ChrX_Het_Rate`, `FP_Sites_Covered`, `FP_Top_LOD`, `FP_Mixture`, `Mycoplasma_RPM`, `Viral_Hits`, `Cross_Species_Hits`, `Vector_Hits`). |
| `<prefix>.fp_sites.tsv.gz` | SAMv1 BGZF (`28`-byte EOF marker), bare canonical chroms (`1`, `X`): `Chrom`, `Pos`, `GT` (`0`/`1`/`2`), `VAF`, `DP`. |
| `<prefix>.variants.{tsv,vcf}.gz` | BGZF TSV & VCF 4.2 (`0` `bcftools` warnings; `.vcf.gz` omitted with `--no-vcf`): `QUAL` (Beta-Binomial Phred), `FILTER`, `DP`/`ALT`/`VAF`, `gnomAD_AF`, `Hotspot`, `Gene`, `HGVSp`, `Consequence`, `NMD_Status` / `NMD_Escape`. |
| `<prefix>.fusions.tsv` | Exon-boundary, spliced-skipping, and discordant-pair fusions with `Gene_5p`, `Gene_3p`, `Split_Reads`, `Spanning_Pairs`, `Reading_Frame`, `Confidence`, `Filter` (screened by two-layer sequence-homology paralog + 3rd-gene CSG + index-verified pseudogene filters). |
| `<prefix>.ase.{snps,genes}.tsv.gz` | BGZF single-pass CSG-WASP SNP-level and Simes gene-level Beta-Binomial ASE (`p0_hat`, `rho_hat`, `BH_FDR`, biological masks). |
| `<prefix>.cis_splice.tsv.gz` | BGZF phased cis-ASTS (`DeltaPsi_Cis`, matched `cis_ref`/`cis_alt` overdispersed Beta-Binomial p-value, BH FDR). |
| `<prefix>.cnv.{arms,segments,amplicons}.tsv` | 7-state CNV/cnLOH segments (`HomDel`, `HemDel`, `Neutral`, `cnLOH`, `Gain_2_1`, `BalGain_2_2`, `Amp_High`), per-arm calls, and multi-gene focal amplicons. |
| `<prefix>.gene.tpm.tsv.gz` | BGZF VBEM expression: `Gene_ID`, `Gene_Name`, `Chrom`, `Strand`, `Counts`, `TPM` (skipped when `--emit-langur-quant` emits bias-corrected `.gene.tpm.gz`; `cohort-qc` reads both). |
| `<prefix>.fingerprint.tsv` | DepMap/CCLE top matches, Beta-Binomial LOD scores, 2-line mixture call (`BIC`), reference-free contamination `Contam_Alpha`, and sex QC. |
| `<prefix>.microbial.tsv` | Detected *Mycoplasma*, viral, cross-species, and 17-cassette PerturbAtlas vector hits with `Reads`, `RPM`, `Unique_Kmers`, and breadth. |
| `<out>.cohort_{qc,kinship,swaps,median_baseline}.tsv` | Unified cross-assay cohort QC (10 canonical cols + `Assay`, `FP_Sites_Loaded`), pairwise kinship (`Sample_A`, `Sample_B`, `Shared_Sites`, `Discordant_Hom`, `Concordant_Sites`, `IBS_Rate`, `Kinship_Phi`, `Relationship`), flagged swap alerts (`Flag_Reason`), and optional `Gene_ID\tMedian_TPM` baseline. |
| `<prefix>.compare.*` | `.compare.qc.tsv`, `.compare.variants.{tsv,vcf}.gz`, `.compare.loh.arms.tsv`, `.compare.cnv.{arms,segments,amplicons}.tsv`, `.compare.ase.tsv.gz`, `.compare.deg.tsv.gz`. |

---

## Verification & Common Pitfalls

1. **Thread determinism (`-t`):** All `loris` subcommands are strictly bitwise deterministic across thread counts (`-t 1 == -t N`), including `.qc.tsv` (wall-clock timing is logged only to stderr) and BGZF `.gz` outputs.
2. **Always inspect `.qc.tsv` first:** Check `FP_Status` / `FP_TopMatch`, `Contam_Alpha` (clean `< 0.02`), `Mycoplasma_Status` (`Clean`, `Low_Trace`, `Contaminated`), `Viral_Hits`, `Cross_Species_Hits`, `Vector_Hits`, and `Inferred_Sex`.
3. **Genome build mismatches:** `loris` validates `.gann` REF bases against `.lidx` at startup and aborts on GRCh37/GRCh38 mismatches (override only intentionally with `--force-db`).
4. **Canonical `.gann v1` vs. legacy DBs:** Prefer `.gann` for all new `build-db` runs; `-d` and `inspect-db` still transparently open legacy `.lann` and `.sann` files.
5. **CNV baseline matching:** Tumor-only mode yields >94% arm-LOH accuracy via BAF, while directional gain/loss on polyploid tumors improves substantially when passing a library-matched `--cnv-baseline` (or a cohort's `<out>.cohort_median_baseline.tsv`).
6. **PDX / index-hopping:** For PDX, MEF-feeder, or multiplexed human+mouse runs, pass `--xeno-filter <mus_musculus.xeno>` (and `--filter-xspecies` when using a `.gann` with cross-species k-mers) to exclude mouse reads before pileup, ASE, and TPM quantification.
7. **Post-hoc vs. batch `cohort-qc` `-o` semantics:** In post-hoc merge mode (`-i`), `-o` is an output **prefix** (`<out>.cohort_{qc,kinship,swaps}.tsv`); in `-s`/`--samples` batch mode, `-o` is an output **directory**.
