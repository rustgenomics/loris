# Loris

<img src="docs/figures/loris_logo.png" align="right" width="165" alt="Loris logo" />

[![CI](https://github.com/rustgenomics/loris/actions/workflows/ci.yml/badge.svg)](https://github.com/rustgenomics/loris/actions/workflows/ci.yml)
[![Crates.io](https://img.shields.io/crates/v/loris.svg)](https://crates.io/crates/loris)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25722251.svg)](https://doi.org/10.5281/zenodo.25722251)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Single-pass, zero-BAM genomic profiling directly from bulk RNA-seq FASTQs.**

Loris is written in safe Rust (`#![forbid(unsafe_code)]`, zero direct `memmap2`) on top of [Langur](https://github.com/rustgenomics/langur)'s memory-mapped Contiguous Splice Graph (`.lidx v2`) and [`genomics-rs`](https://github.com/rustgenomics/genomics-rs). It replaces multi-tool `STAR` + `GATK` + `Arriba` + `STAR-WASP` + `RNAseqCNV` + `Somalier` pipelines with one streaming pass—profiling 32.0M `2×150 bp` PE `GM12878` pairs in **`41.60 s`** (`-t 16`, `44.87 s` at `-t 12`) with single-pass CSG-WASP + 8,000-SNP DepMap QC + `--xeno-filter`, ~54.5 s per 64M-pair cancer line (`5.45 min` across 386.5M PE LongBench pairs at `-t 16`), **`1.53 GiB`** dirty footprint (`3.23 GiB` RSS incl. mmap), and **0 GB intermediate BAMs**—with direct stdin piping from `sracha`.

<br clear="right" />

---

## Installation

### From crates.io
Requires Rust >= 1.87 (pure-Rust SIMD `zlib-rs` backend):
```bash
cargo install loris
```

### Prebuilt Binaries
Download standalone Linux and macOS archives (`x86_64`, `aarch64`) from [GitHub Releases](https://github.com/rustgenomics/loris/releases).

### From Source
```bash
git clone https://github.com/rustgenomics/loris.git
cd loris
cargo build --release
./target/release/loris --help
```

---

## Capabilities

- **Expressed SNVs, Indels & Long ITDs** — Decoy- and paralog-gated pileup (including gap-margin-trimmed CIGAR-`M` extraction around cis-indels) with banded Gotoh indel realignment (`±48 bp`, left-normalized), soft-clip rescue for left-normalized `24–180 bp` ITDs (`FLT3-ITD`, both strands) and heterozygous `25–100%` VAF `±20 bp` canonical splice-flank mutations (`u32` clip votes, protected canonical `±1–2 bp` GT/AG drivers), `GnomadIndels` tagging, Beta-Binomial `QUAL`, ORF/HGVS and 50-nt EJC NMD/`NMD_Escape` annotation (VCF 4.2, 0 `bcftools` warnings), and optional `--normal`, `--pon`, and cross-species/PDX (`--filter-xspecies`, `--xeno-filter`) filtering.
- **Allele-Specific Expression (ASE)** — Single-pass CSG-WASP allele-flip verification paired with sample-calibrated Beta-Binomial SNP-level and Simes gene-level testing, with built-in biological monoallelic masking (`Imprinted`, `HLA`, `Ig_TCR`).
- **Arm-Level CNV, `cnLOH` & Focal Amplicons** — 7-state joint Log2-TPM and BAF HMM (`HomDel` through `Amp_High` and `cnLOH`) with matched-normal, cohort-median, or tumor-only baselines plus sex-aware `chrX` (`AR`) and multi-gene focal oncogene amplicon calling.
- **Cis-Linked Splice-Altering Variants (ASTS)** — Single-pass phased `allele × splice-junction` testing on shared flanking exons using matched PCR-capped `cis_ref`/`cis_alt` counts and overdispersed Beta-Binomial testing with BH FDR.
- **Zero-BAM Gene Fusions** — Discordant spanning mate pairs, exon-boundary split reads, and multi-exon spliced-skipping fallback screened with a **two-layer sequence-homology paralog filter** (Layer 1: single-pass canonical codon-wobble spaced-seed + banded local Smith-Waterman with low-complexity/`N`-base guards and causal `±150 bp` split flanks; Layer 2: synthesized `±50 bp` chimeric probe scored via `langur-core`'s spliced CSG aligner covering parent and 3rd-gene readthrough/paralog suppression), an index-verified `P<digits>` pseudogene guard, cis-readthrough, and immune/ribosomal filters plus ORF reading-frame annotation.
- **Paired Case vs. Control (`loris compare`)** — Symmetric Case-vs-Control calling that verifies same-donor identity (tolerant of high somatic LOH) and calls acquired, expanded, and lost variants alongside acquired arm-level LOH, control-anchored CNV/amplicons, differential ASE, and differential gene expression.
- **Zero-Setup Forensic & Contamination QC** — Runs automatically by default in `loris profile` (`genomics-qc 0.4.5`, ~2.3% streaming overhead) using an embedded GRCh38 DepMap/CCLE panel (`8,000` SNPs × `1,069` cell lines: 1,042 DepMap + 15 workhorse + 10 Ewing sarcoma + 2 canonical iPSC lines `WTC11`/`GM23338`, 2-line mixture deconvolution, native pure-Rust reference-free contamination MLE analogous to the sequence-only likelihood model of VerifyBamID with no BAM or external dependency), genetic sex QC (`chrY`, `XIST`, non-PAR `chrX`), and unmapped-read screening for `35` microbial/viral/cross-species taxa (`SV40` and `Ad5` reported separately as immortalization vectors) and `17` PerturbAtlas vector cassettes (`--no-qc` opts out; `-d <.gann>` overrides with full gnomAD, ClinVar, REDIportal, splice-flank, and PDX/cross-species tracks).

---

## Benchmark Summary

### 1. GIAB NIST v4.2.1 `GM12878` (`SRR19762225`, 32.0M `2×150 bp` PE Pairs)

Evaluated on Apple Silicon (`arm64`, 16 CPUs, 64 GB RAM, `-t 16`) against GIAB NIST v4.2.1 GRCh38 truth in GENCODE v50 exons using a caller-independent `samtools mpileup` (`DP >= 20`, `26.07 Mb`) expressed-variant denominator:

| Caller | Mode | SNV Prec (Non-A>G/T>C) | SNV Rec | SNV F1 | Indel Prec | Indel Rec | Indel F1 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Loris `v0.5.2` + `.xeno`** | Germline-matched (`VAF >= 20%`, `41.6 s`)¹ | **`95.82%`** (`95.72%`) | **`97.26%`** | **`96.53%`** | **`95.18%`** | `74.15%` | `83.36%` |
| **Loris `v0.5.2` + `.xeno`** | Default somatic (`VAF >= 5%`, `41.6 s`)¹ | `92.38%` (`91.66%`) | **`97.70%`** | `94.97%` | `93.55%` | `74.87%` | `83.17%` |
| **`STAR 2.7.11b + GATK HC`** | Diploid germline (`175.9 min`) | `88.45%` (`96.10%`) | `95.83%` | `91.99%` | `56.52%` | **`96.17%`** | `71.20%` |
| **`STAR 2.7.11b + bcftools`** | Diploid germline (`45.2 min`) | `84.57%` (`96.11%`) | `97.36%` | `90.52%` | `89.99%` | `79.83%` | **`84.61%`** |

*¹Measured with the canonical 8,000-SNP `grch38_v045.gann` (`gnomad_indels = 0`, applying the strict `HOMOPOLYMER_INDEL` filter). With a gnomAD-indel-populated `.gann` (`815,650` `GnomadIndels`), Loris `v0.5.2` germline-matched (`VAF >= 20%`) reaches **`96.95%` SNV F1** (`95.67%` P / `98.27%` R) and **`87.29%` Indel F1** (`83.60%` P / `91.31%` R).*

On `GM12878`, Loris `v0.5.2` calls `XX_Female`, **`Confirmed_Match: GM12878`** (`LOD = 270.09`, `97.02%` concordance across `738` sites), `Mycoplasma = Clean` (`3.19 RPM`, below genome-breadth guard), `EBV: 9,320 RPM` (`93.1%` breadth), diploid CNV **`41/43` (`95.3%`) Neutral with `0/43` false LOH**, and `0` vector hits, while `--xeno-filter` removes `121,124` index-hopped `Mus_musculus` pairs (`4,481 RPM`).

### 2. Six LongBench Human Cancer Cell Lines (`386.5M` PE Pairs)

Measured at `-t 16` across `HCC827`, `H1975`, `H2228`, `H146`, `H69`, and `SHP77` against DepMap 24Q4 DNA somatic mutation, fusion, and copy-number/LOH truth (`samtools mpileup` denominator):

| Task / Metric | **Loris `v0.5.2` (single-pass, zero-BAM)** | Multi-tool BAM Competitors |
| :--- | :--- | :--- |
| **Total wall-clock (all 6 lines, all modules)** | **`5.45 min`** profile (`5.72 min` real, **`54.5 s`/line**) | `56.4 min` (`STAR`) / `66.2 min` (`STAR+Arriba`) / `359 min` (`STAR+GATK`) |
| **Peak RAM / Intermediate BAM disk** | **`1.53 GiB` dirty (`3.23 GiB` RSS incl. mmap) / `0.0 GB` BAMs** | `38–59 GB` RSS / `92.6 GB` BAMs |
| **Callable DNA somatic SNV recall (`DP >= 10`, `n=660`)** | **`94.7%`** (`625/660`, `220.2k` SNVs, `Ti/Tv 2.28`, `32.7%` A>G+T>C) | `STAR+GATK`: `90.5%` (`p = 1.29e-3`, `546.6k` SNVs) · `STAR+bcftools`: `81.4%` (`1.61M` SNVs) |
| **DepMap strong fusions (`J+S >= 20`, `n=34`)** | **`26/34` (`76.5%`, `26/26` H+M)**, `148` H+M / `307` PASS (`EML4::ALK` High In_Frame `18s/8p`, `441` paralogs filtered, `0` blacklist) | `STAR+Arriba v2.4.0`: `25/34` (`73.5%`, `p = 1.0`), `744` PASS (`2.42×` burden, 55 MB blacklist) |
| **ASE vs. two-pass `STAR-WASP + ASEReadCounter`** | **`Pearson r = 0.9770`, `MAE = 0.0152`** (`25,625` hets, 0 extra passes) | `78.2 min` + `25.9 GB` extra WASP BAMs (3 lines) |
| **Arm-level CNV / LOH (5 lines, 195 arms, tumor-only)** | **`57.4%` 3-state CNV acc** · **`93.4%` Arm-LOH F1** (`93.4%` rec, `93.4%` prec)² | `RNAseqCNV v1.2.2`: `59.5%` 3-state CNV acc (no LOH table) |
| **Biosample QC & Contamination Screen** | **`6/6` DepMap matches (`LOD 365.2–461.5`)**, `Contam_Alpha = 0.0000`, `0/6` false mixtures/myco/vectors | `Somalier v0.3.7`: `3.7–9.5%` false `CHARR` contam on clean RNA-seq |

*²Includes the symmetric `Het`/`HomAlt` common-SNP domain + diploid-arm `baf_rho` calibration fix in `cnv.rs`.*

---

## Quick Start

### 1. Build & Inspect a `.lidx v2` Splice-Graph Index
```bash
loris index \
  --fasta GRCh38.primary_assembly.genome.fa.gz \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  -o grch38_v50_variant.lidx

loris inspect-index -x grch38_v50_variant.lidx --verify-crc
```
*(Optional: rebuild with novel cryptic junctions and PAS-bounded spliced-IPA terminal exons from a seed `loris profile --emit-novel-sj ... --emit-novel-pas ...` or `langur discover` pass via `loris index --sj novel.sj.tsv --sj-min-reads 5 --pas novel.pas.bed ...` while keeping variant-grade decoys.)*

### 2. Profile a Bulk RNA-seq Sample
Built-in DepMap cell-line authentication, contamination, sex, *Mycoplasma*/viral, and vector QC run automatically with no external DB (`--no-qc` disables built-in QC):
```bash
loris profile -t 8 \
  -x grch38_v50_variant.lidx \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  -o results/sample1
```

For full population/clinical annotation (`gnomAD`, `ClinVar`, `REDIportal`, splice flanks, PDX screening), ORF/NMD annotation, and single-pass joint Langur quantification:
```bash
loris profile -t 8 \
  -x grch38_v50_variant.lidx \
  -d genomics_grch38.gann \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  --cnv-baseline diploid_normal_tpm.tsv \
  --filter-xspecies \
  --xeno-filter mus_musculus_grcm39.xeno \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  -o results/sample1 \
  --emit-langur-quant results/sample1_langur \
  --emit-novel-sj results/sample1.novel_sj.tsv \
  --emit-novel-pas results/sample1.novel_pas.bed \
  --genome-fasta GRCh38.primary_assembly.genome.fa
```

#### Zero-Disk Streaming Pipe from `sracha`
```bash
# Paired-end (`-Z` streams uncompressed FASTQ to stdout):
sracha fastq RUN.sra --split interleaved --qual-defline '+' -t 4 -Z --no-progress \
  | loris -t 8 profile \
      -x grch38_v50_variant.lidx \
      -d genomics_grch38.gann \
      --gtf gencode.v50.basic.annotation.gtf \
      --interleaved -1 - \
      --sample-name RUN \
      -o results/RUN \
      --emit-langur-quant results/RUN_langur

# Single-end (still pass `--split interleaved -Z` on `sracha`, omitting `--interleaved` on `loris`):
sracha fastq RUN.sra --split interleaved --qual-defline '+' -t 2 -Z --no-progress \
  | loris -t 4 profile \
      -x grch38_v50_variant.lidx \
      -d genomics_grch38.gann \
      --gtf gencode.v50.basic.annotation.gtf \
      -1 - \
      --sample-name RUN \
      -o results/RUN \
      --emit-langur-quant results/RUN_langur
```
*(When `--emit-langur-quant` is set, 3'-UTR APA and 5'-hexamer/GC bias correction run ON by default with exact multi-wave SHA-256 parity across all 6 Langur outputs including `.map.gz` and `-t 1 == -t 4 == -t 8`, and duplicate `<out>.gene.tpm.tsv.gz` output is skipped automatically since Langur writes bias-corrected `<prefix>.gene.tpm.gz`; pass `--apa-bed <BED>` for curated PAS sites, `--no-apa` / `--no-biascorrect` to disable, or atlas-scale compaction flags `--gzip-level 6 --compact-psi --no-jnc --no-isoform-tpm --no-vcf --variants-filter somatic-pass`.)*

### 3. Build an Optional `.gann v1` DB or `.xeno v1` Filter
`build-db` compiles open-license plain or `.gz` tracks into a canonical `.gann v1` (`GENANN01`) database shared across `loris`, `spurfowl`, and `drongo` (legacy `.lann`/`.sann` DBs remain readable via `-d` and `inspect-db`):
```bash
loris build-db \
  -x grch38_v50_variant.lidx \
  --fasta GRCh38.primary_assembly.genome.fa.gz \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  --gnomad gnomad.exomes.v4.sites.tsv.gz \
  --rediportal REDIportal_GRCh38.tsv.gz \
  --clinvar clinvar_grch38.vcf.gz \
  --hotspots cancer_hotspots_open.tsv \
  --pon pon_artifacts.vcf.gz \
  --cell-lines-meta Model.csv \
  --cellosaurus-synonyms cellosaurus_synonyms.tsv \
  --cell-lines-gt ccle_genotypes.vcf.gz \
  --microbial-manifest microbial_manifest.tsv \
  -o genomics_grch38.gann

loris inspect-db -d genomics_grch38.gann -x grch38_v50_variant.lidx --verify-crc
```

Optional full-transcriptome xenograft/cross-species filter (`.xeno v1`):
```bash
loris build-xeno \
  --fasta GRCm39.transcripts.fa.gz \
  --human-fasta GRCh38.primary_assembly.genome.fa.gz \
  -x grch38_v50_variant.lidx \
  --label Mus_musculus \
  -o mus_musculus_grcm39.xeno
```

### 4. Instant Zero-Index Forensic QC (`qc`)
Screen raw FASTQ/FASTA/stdin streams with **no `.lidx` index** (~2.4 s / ~28 MB RSS on 5M PE pairs; uses built-in DepMap + *Mycoplasma*/viral/17-vector panels by default or optional `-d <.gann>`):
```bash
loris qc -t 4 \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  -o results/sample1_qc
```

### 5. Unified Cross-Assay Cohort QC (`cohort-qc`)
Merge distributed outputs (directories, prefixes, `.qc.tsv`, `.fp_sites.tsv.gz`, or manifests) across any mix of `loris`, `langur`, `spurfowl`, and `drongo`, or batch-profile a FASTQ sample sheet (`-s` + `-x`):
```bash
# Post-hoc cross-assay merge -> `<out>.cohort_{qc,kinship,swaps}.tsv` (+ optional median TPM baseline):
loris cohort-qc \
  -i results/samples_dir \
  -o results/cohort_merged

# Batch-profile a FASTQ sample sheet (`sample_name \t r1_path [\t r2_path]`):
loris cohort-qc -t 8 \
  -x grch38_v50_variant.lidx \
  -d genomics_grch38.gann \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  -s samples.tsv \
  -o results/cohort_out
```

### 6. Compare Case vs. Control (`compare`)
```bash
# Post-hoc multi-replicate comparison directly on existing `loris profile` outputs (zero re-alignment):
loris compare \
  --case-name Resistant --case-prefixes results/R1,results/R2,results/R3 \
  --control-name Parental --control-prefixes results/P1,results/P2,results/P3 \
  --gzip-level 6 \
  -o results/Res_vs_Par

# Or 1-vs-1 directly from FASTQs (exact raw-pileup control depth):
loris compare -t 8 \
  -x grch38_v50_variant.lidx \
  -d genomics_grch38.gann \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  --case-name HCC827_GR --case-r1 res_R1.fastq.gz --case-r2 res_R2.fastq.gz \
  --control-name HCC827_Par --control-r1 par_R1.fastq.gz --control-r2 par_R2.fastq.gz \
  -o results/HCC827_GR_vs_Par
```

---

## Primary Outputs

| File | Description |
| :--- | :--- |
| `<prefix>.variants.{tsv,vcf}.gz` | Annotated expressed SNVs, indels, and rescued long ITDs with Beta-Binomial `QUAL`, ORF/HGVS, NMD/`NMD_Escape`, and artifact filters (`.vcf.gz` omitted with `--no-vcf`) |
| `<prefix>.fusions.tsv` | Discordant spanning and split-junction gene fusions with reading frame and paralog/readthrough filters |
| `<prefix>.ase.{snps,genes}.tsv.gz` | Calibrated Beta-Binomial SNP-level and gene-level ASE calls |
| `<prefix>.cis_splice.tsv.gz` | Single-pass cis-phased splice-altering (`DeltaPsi_Cis`) ASTS calls |
| `<prefix>.cnv.{segments,arms,amplicons}.tsv` | 7-state joint Log2-TPM + BAF CNV/cnLOH segments, per-arm summaries, and focal amplicons |
| `<prefix>.gene.tpm.tsv.gz` | Single-pass VBEM gene counts and TPMs (skipped when `--emit-langur-quant` emits bias-corrected `.gene.tpm.gz`; `cohort-qc` reads both) |
| `<prefix>.qc.tsv` / `.fingerprint.tsv` / `.fp_sites.tsv.gz` / `.microbial.tsv` | Deterministic 2-line horizontal `.qc.tsv` (10 suite-wide leading columns + RNA-seq metrics), cell-line authentication, bare-chrom BGZF `.fp_sites.tsv.gz`, and microbial/viral/vector screening |
| `<out>.cohort_{qc,kinship,swaps,median_baseline}.tsv` | Unified cross-assay cohort QC table, pairwise kinship (`IBS_Rate`, `Kinship_Phi`), flagged swap alerts, and reusable RNA-seq median CNV baseline |
| `<prefix>.compare.*` | Case-vs-Control QC, all-pairs kinship & replicate-concordant variants/fusions/LOH/Welch `Delta_ASE` (post-hoc mode), or 1-vs-1 FASTQ variant classes (`.tsv.gz` & 2-sample `.vcf.gz`), acquired LOH arms, control-normalized CNV/amplicons, `Delta_ASE`, and `DEG` |

---

## Limitations & Scope

- **RNA expression dependence:** Variant calling, ASE, and BAF inference observe expressed exons and `±20 bp` splice flanks only; unexpressed loci, deep intronic/intergenic mutations, and strongly NMD-depleted alleles without coverage cannot be called from RNA-seq alone.
- **Tumor-only germline classification:** Without `--normal` or `loris compare`, gnomAD filtering (`--germline-gnomad-af`, default `0.001`) tags common polymorphisms as `Likely_Germline`, while private germline variants remain `Unclassified_Rare`.
- **CNV baseline & assembly defaults:** Tumor-only CNV calling downweights expression relative to BAF; supplying a library-matched `--cnv-baseline` provides full expression-ratio sensitivity. Built-in centromere and HLA/Ig/imprinted masks target GRCh38 (`--no-builtin-masks` disables them for other assemblies).
- **Short single-end reads & complex indels:** Short (`<= 75 bp`) 3'-biased single-end libraries lack spanning mate pairs and have reduced split-read fusion sensitivity, and single-pass RNA-seq recall on complex or low-VAF indels trails local-assembly BAM callers (`GATK HaplotypeCaller`).

---

## AI Agent Skill

Loris ships a portable Agent Skill at [`.agents/skills/loris/`](.agents/skills/loris/SKILL.md) (CLI workflows, `.gann v1` / built-in QC defaults, and output schemas) for Claude Code, Codex, Gemini CLI / Antigravity, and Cursor:

```bash
mkdir -p ~/.agents/skills ~/.claude/skills ~/.gemini/config/skills
ln -s "$(pwd)/.agents/skills/loris" ~/.agents/skills/loris
ln -s "$(pwd)/.agents/skills/loris" ~/.claude/skills/loris
ln -s "$(pwd)/.agents/skills/loris" ~/.gemini/config/skills/loris
```

---

## License

MIT License — see [LICENSE](https://github.com/rustgenomics/loris/blob/main/LICENSE). Built on [`langur-core`](https://github.com/rustgenomics/langur) and [`genomics-rs`](https://github.com/rustgenomics/genomics-rs) (MIT).
