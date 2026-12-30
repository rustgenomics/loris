# Changelog

All notable changes to **Loris** are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.5.5] - 2026-12-30

### Added
- **Post-hoc multi-replicate `loris compare` (`--case-prefixes` / `--control-prefixes`, `posthoc_compare.rs`):**
  - Runs directly on existing `loris profile` outputs in `< 1 s` with **zero FASTQ re-alignment** (compatible with `--no-vcf`, `--emit-langur-quant`, `--variants-filter`, and `--no-qc`; existing 1-vs-1 FASTQ mode stays 100% unchanged).
  - Performs **all-pairs same-donor identity & swap verification** across all `N + M` replicates via `.fp_sites.tsv.gz` (`.compare.kinship.tsv` + `.compare.qc.tsv`).
  - Emits **replicate-concordant variant diffs** (`.compare.variants.tsv.gz`: `Case_Reps_Pass/N`, `Control_Reps_Any/M`, mean VAF, pooled Fisher + BH FDR, and Control/Case gene TPM lookup supporting both `.gene.tpm.tsv.gz` and Langur `.gene.tpm.gz`, distinguishing `Putative_Acquired` from `Control_Gene_Unexpressed` and `SingleRep_Case`), **replicate-concordant fusions** (`.compare.fusions.tsv`), **Control-anchored arm CNV & `Delta_BAF` LOH** (`.compare.loh.arms.tsv`), and **replicate-aware `Delta_ASE`** (`.compare.ase.tsv.gz`: combined pooled Fisher + two-sided Welch t-test across biological replicates before BH FDR).
  - Optional tuning flags: `--min-case-reps`, `--min-control-reps` (default strict majority `(N/2 + 1).min(N)`), `--min-ctrl-gene-tpm` (default `1.0`), and `--gzip-level` (default `1`).

## [0.5.4] - 2026-12-30

### Added & Improved
- **Atlas-scale output compaction flags on `loris profile` (100% opt-in, defaults unchanged):**
  - `--gzip-level <0..=9>` (default `1` = fast, validated `<= 9`): applies `Compression::new(gzip_level)` across all 6 Loris-owned BGZF writers (`.variants.tsv.gz`, `.variants.vcf.gz`, `.ase.snps.tsv.gz`, `.ase.genes.tsv.gz`, `.cis_splice.tsv.gz`, `.gene.tpm.tsv.gz`, plus panel-free `.fp_sites.tsv.gz` fallback) and forwards `gzip_level` into `QuantConfig::gzip_level` when `--emit-langur-quant` is set.
  - `--compact-psi`, `--no-jnc`, and `--no-isoform-tpm` (require `--emit-langur-quant`): forwarded directly into `langur-core 1.8.10`'s `QuantConfig` to emit `.` placeholders for `.psi.gz` columns 12–14 (`Inc_Paths`, `Exc_Paths`, `Edges`) while keeping the exact 15-column lockstep schema, and optionally skip `.jnc.gz` and `.isoform.tpm.gz`.
  - `--variants-filter <all|pass|non-germline|somatic-pass>` (default `all`): typed serialization-time filter on `VariantCall::is_pass()` and `VariantStatus::{LikelyGermline, RnaEdit}` (`somatic-pass` retains `Somatic_Hotspot`, `Low_VAF_NMD_Rescue`, `Putative_Somatic_Truncating`, `Somatic_Matched`, and `Unclassified_Rare` PASS calls while preserving `.qc.tsv` summary counts identically across all modes).
- **Dependencies:** Upgraded `langur-core` to `1.8.10` (`default-features = false`) and switched `flate2` to pure-Rust SIMD `zlib-rs` (`features = ["zlib-rs", "runtime_detection"]`).

## [0.5.3] - 2026-12-27

### Added & Improved
- **Joint `--emit-langur-quant` TPM output deduplication & `cohort-qc` fallback (`loris-cli`):**
  - Skips writing duplicate `<out>.gene.tpm.tsv.gz` when `--emit-langur-quant` is passed (Langur already writes bias-corrected `<prefix>.gene.tpm.gz`), while keeping internal in-memory VBEM (`pending_vbem.solve_vbem`), CNV/focal amplicons, Sex QC, Peak #2 memory separation, and standalone `langur quant` SHA-256 parity 100% unchanged.
  - Upgraded `loris cohort-qc` baseline discovery and `read_gene_tpm_file` to fall back cleanly to Langur's `<prefix>.gene.tpm.gz` (`Gene\tTpM\t[Read_Counts]`) whenever `<prefix>.gene.tpm.tsv.gz` is absent when building `<out>.cohort_median_baseline.tsv`.
- **Opt-in `--no-vcf` flag on `loris profile` (default `false`):**
  - Skips writing `<out>.variants.vcf.gz` while preserving `<out>.variants.tsv.gz` identically, avoiding redundant VCF serialization and BGZF compression in large-cohort TSV pipelines (100% backward-compatible default).

## [0.5.2] - 2026-12-22

### Fixed & Docs
- **Symmetric exome-gnomAD LOH domain & diploid-arm `baf_rho` calibration (`cnv.rs`):**
  - Stored `in_hom_domain = !has_gnomad_db || is_confirmed_common_snp` alongside each het SNP so `sample_het_ratio`, `arm_het_ratio`, `p_hom_non_loh`, and Viterbi LOH het-depletion evaluate on the exact same common-SNP domain as `HomAlt` (eliminating 3'-UTR asymmetry when using exome-only gnomAD DBs).
  - Calibrated `baf_rho` directly from balanced diploid arms (`cnv_rho_est`, `>= 1` diploid arm, `>= 50` SNPs) rather than `ase.estimated_rho.max(cnv_rho_est)`, preventing tumor aneuploidy from widening BAF emissions or falsely triggering the FFPE dropout damper.
  - Restored LongBench Arm-LOH F1 from `86.1%` → **`93.4%`** (`71/76` recall, `71/76` precision) while maintaining **`41/43` (`95.3%`) Neutral, `0/43` false LOH** on diploid `GM12878`, with permanent regression coverage in `phase6_accuracy_sprint.rs`.
- **Benchmark & documentation refresh:** Refreshed `README.md` (`GM12878` 32.0M PE + 6 LongBench cancer lines, 386.5M PE) and `.agents/skills/loris/SKILL.md` to `v0.5.2`.

## [0.5.1] - 2026-12-22

### Improved & Docs
- **Layer 2 3rd-Gene Readthrough / Paralog Fusion Suppression (`fusion.rs`):** Removed the `ga`/`gb`-only restriction in `chimeric_probe_maps_to_single_gene` so **any** single annotated gene `C` in `.lidx` (such as an annotated readthrough gene or third paralog/processed pseudogene) explaining the full `~100 bp` synthesized chimeric junction probe (`soft_left <= 6`, `soft_right <= 6`, `>= 88%` coverage, `>= 85%` identity) suppresses the false `A::B` candidate as `HOMOLOGOUS_PARTNERS`, while preserving all 6 canonical oncogenic fusions (`RUNX1::RUNX1T1`, `BCR::ABL1`, `EML4::ALK`, `FGFR1OP::FGFR1`, `NUP98::NUP214`, `TMPRSS2::ERG`).
- **Documentation & Skill Sync:** Synced `README.md` and `.agents/skills/loris/SKILL.md` to `v0.5.1` (`genomics-qc 0.4.5`, multi-wave `--emit-langur-quant` parity, heterozygous splice-flank & left-normalized ITD calling, two-layer sequence-homology fusion paralog filter including 3rd-gene suppression, `build-db --gtf`, and `sracha --split interleaved -Z` pipe example).

## [0.5.0] - 2026-12-22

### Added & Improved
- **Two-Layer Sequence Homology Fusion Paralog Filter (`fusion.rs`, `< 0.4 ms` / 100 candidate pairs):**
  - **Layer 1 (Breakpoint-Window Seed-and-Extend Banded Local SW):** Single-pass canonical palindromic codon-wobble spaced-seed (`11011011011011`, span 14, weight 10) in an L1-resident flat linear-probing table probing both forward and reverse-complement orientations, paired with narrow banded affine-gap local Smith-Waterman (`HB = 12`, `aligned_len >= 45`, `identity >= 84%`) catching paralogs across coding wobble mismatches, indels, and inverted orientations (`ACTB::ACTG1`, `HBB::HBD`, `KRT6A::KRT6B`, `SMN1::SMN2`, `CYP2D6::CYP2D7`) in both split and spanning-only modes.
  - **Low-complexity, `N`-base, causal-flank, and bounds hardening:** `N`/`n` bases score `0` and never inflate aligned length/matches; zero-extra-pass `base_cnt` + 64-bit `trimer_mask` filtering rejects homopolymers and 2–6 bp microsatellites (`poly-A`, `(CA)_n`, `(CAG)_n`, `(GGC)_n`, `(TTAG)_n`); split-read Layer 1 compares only causally artifact-producing `±150 bp` breakpoint flanks (`A_left vs B_left` and `A_right vs B_right`) while spanning-only keeps symmetric `±250 bp`; clamped centers and saturating arithmetic prevent OOB panics.
  - **Layer 2 (Spliced CSG Chimeric Probe):** Synthesizes the `~100 bp` (`±50 bp`) 5'→3' chimeric junction probe on split candidates and scores it via `langur_core`'s spliced CSG aligner (`align_single_read`), catching single-gene alternative cassette-exon / spliced-paralog artifacts that defeat flat linear DP.
  - **Index-Verified Pseudogene Guard:** Replaced brittle symbol-prefix / stem heuristics with a compact `is_pseudogene_pair` guard that preserves 19 real HGNC protein-coding gene families (`DAP::DAPP1`, `ARHGAP1::ARHGAP26`, `AKAP1::AKAP9`, `PARP1::PARP14`, `CASP1::CASP3`, etc.) and clinical oncogenic fusions (`RUNX1::RUNX1T1`, `FGFR1OP::FGFR1`, `NUP98::NUP214`, `BCR::ABL1`, `EML4::ALK`, `TMPRSS2::ERG`) while filtering explicit pseudogenes (`PTEN::PTENP1`, `PTENP1::PTENP2`, `FTL::FTLP3`, `UBB::UBBP4`, `B2M::B2MP1`).
- **Dependencies:** Updated `genomics-core`, `genomics-anno`, and `genomics-qc` to `0.4.5` (`langur-core` `1.8.7`, `default-features = false`).

## [0.4.6] - 2026-12-22

### Fixed & Improved
- **Splice-flank & long-ITD rescue (`rescue.rs`):**
  - Replaced the 70% consensus cutoff with direct per-position `pos_votes_at(d)` verification, recovering heterozygous `30–70%` VAF canonical splice-flank mutations on both strands (`ov >= 12` with relative depth floor and single low-depth tail-anomaly tolerance).
  - Removed the `total_clips <= 64` cap and widened `FullClipCluster::pos_votes` to `u32` (preventing `u16` wraparound at ultra-deep `>65k`-clip loci).
  - Protected canonical `±1–2 bp` GT/AG driver mutations from non-canonical ADAR1 `A>G`/`T>C` editing-pair vetoes, single-SNP cis-phased germline vetoes, and `Hap20Sketch` overflow fail-closed drops, while continuing to veto non-canonical 2+ editing clusters, 2-mismatch non-canonical cis paralogs, and 3+ mismatch paralogs.
  - Fixed long-ITD non-templated spacer ordering on both `+` and `-` strands, left-normalized every `LongItdCall` via `indel::left_normalize_indel` before reciprocal deduplication, and added a `-`-strand exon-boundary anchor guard.
- **Single-pass `--emit-langur-quant` parity (`loris-cli`):**
  - Inherited `QuantConfig::default()` (`chunk_size = 16_384`, `chunks_per_wave = 32`), wired `record_{single,paired}_multi_with_apa`, and aligned `.map.gz` `index_label` with standalone `langur quant` for 100% SHA-256 parity across all 6 outputs (including `.map.gz`) and `-t 1/4/8` on multi-wave PE & SE inputs.
- **Gapped-segment pileup & speedup (`pileup.rs`):**
  - Extracted gap-margin-trimmed (`±2 bp`) `CigarOp::M` base coordinates whenever `seg.indels > 0`, recovering cis-linked SNVs and accurate depths/ASE around indels without admitting gap-adjacent artifacts.
  - Moved `align_gapped_seg_cigar` DP/trace scratch buffers into `WorkerState::gapped_scratch` with O(1) row-slice swaps and 4-bp-guarded prefix/suffix trimming (`2.3×` faster gapped-read pipeline).
- **Gene fusions (`fusion.rs`):**
  - Added `align_single_read` clipped-split fallback for unmapped multi-exon spliced-skipping fusion reads (with `other_clip <= 8` and `partner_outer_clip <= 8` guards rejecting 3-piece junk chimeras) and clamped microhomology slides strictly inside terminal `AlignSeg` CSG nodes.
  - Fixed spanning-only breakpoint `a_end.saturating_sub(1)` and `-`-strand fallback coordinates, and upgraded `is_paralog_family_pair` to `>= 3`-char pseudogene stems plus shorter-k multi-kmer homology (`shared_13 >= 10` for 3-char digit stems) — filtering 0/50 paralogues while preserving `RUNX1::RUNX1T1`, `FGFR1OP::FGFR1`, and `NUP98::NUP214`.
- **WASP, multiallelic `ref_cnt`, `compare`, and CNV (`ase.rs`, `variants.rs`, `compare.rs`, `cnv.rs`, `cis_splice.rs`):**
  - Scaled multi-SNP WASP flip triggers by `(n_flips as i32).max(1) * mm_drop` and added `window_has_multi_or_decoy_minimizer` checks to public `wasp_verify_single_flip` and `wasp_verify_paired_flips`.
  - Computed true multiallelic `ref_cnt = dp.saturating_sub(tot_alt)` consistently across `variants.rs`, `ase.rs`, `compare.rs` (`Delta_ASE`, Fisher 2×2, VCF `AD`), and `cnv.rs` (het BAF anchors and `hom_alt_snps`).
  - Symmetrized Case-vs-Control `compare_profiles` (including low-depth calls below `min_control_dp`), prioritized Lindeboom `nmd_escape` over `is_nmd_sensitive` in `compare` `NMD_Status`, reported `hom_both_count` in `compare.qc.tsv`, excluded `"MT"` contigs from autosomal CNV, and hardened deterministic sort tie-breakers.
- **Dependencies:** Upgraded to `genomics-core`, `genomics-anno`, `genomics-qc` `0.4.4` and `langur-core` `1.8.7` (`default-features = false`).

## [0.4.5] - 2026-12-21

### Performance & Changed
- Eliminated hidden CSG-WASP allele-flip re-alignment on built-in QC-only FP SNPs (`TrackedSiteIndex::build_from_owned_panel`), cutting `-d`-free streaming `+QC` overhead down to `~+2.3%` on 10M PE while preserving full CSG-WASP ASE under `-d <.gann>` and ensuring exact `--no-qc` parity on panel-free ASE/cis counts.
- Overlapped built-in DepMap panel decompression and microbial/viral/vector Bloom initialization directly with `MmapIndex::open` CRC32 verification during `loris profile` startup.
- Upgraded to `langur-core` `1.8.5` (`default-features = false`, `psi.rs` clamp fix) and `genomics-core` / `genomics-qc` / `genomics-anno` `0.4.2`.

## [0.4.4] - 2026-12-20

### Changed
- Upgraded to `genomics-core` / `genomics-qc` / `genomics-anno` `0.4.0` (expanded built-in GRCh38 DepMap/CCLE fingerprint panel to `8,000` SNPs × `1,069` cell lines adding canonical iPSC lines `WTC11` and `GM23338`/`PGP1`, accelerated HWE-marginalized 2-line mixture solver, lossless grey-zone `.fp_sites.tsv.gz`, unified `Contam_Status`, and fast streaming cohort kinship/clustering) and `langur-core` `1.8.4` (`default-features = false`).

## [0.4.3] - 2026-12-20

### Changed
- Upgraded to `genomics-core` / `genomics-qc` / `genomics-anno` `0.3.3` (two-stage aneuploidy-safe `Contam_Alpha` Beta-Binomial MLE eliminating `>25%` saturation/dip, near-50/50 2-line mixture rescue with `top_matches` deduplication, and trace-regime `<3%` minor-line Bonferroni specificity gate) and `langur-core` `1.8.3` (`default-features = false`).

## [0.4.2] - 2026-12-20

### Changed
- Upgraded to `genomics-core` / `genomics-qc` / `genomics-anno` `0.3.1` (expanded built-in GRCh38 DepMap/CCLE fingerprint panel to `4,000` SNPs × `1,067` cell lines, expanded built-in microbial/viral/cross-species screen to `35` taxa + `17` PerturbAtlas vector cassettes with `SV40`/`Ad5` reported under `Immortalization_Vector`, and hardened shallow-chromatin `cohort-qc` kinship) and `langur-core` `1.8.2` (`default-features = false`).

## [0.4.1] - 2026-12-19

### Changed
- Upgraded to `genomics-core` / `genomics-qc` / `genomics-anno` `0.2.1` (expanded built-in GRCh38 DepMap/CCLE fingerprint panel to `2,000` SNPs × `1,067` cell lines: 1,042 DepMap + 15 workhorse + 10 Ewing sarcoma lines) and `langur-core` `1.8.1` (`default-features = false`).

## [0.4.0] - 2026-12-18

### Added & Improved
- **Single-pass CSG-WASP flip verification, Simes gene-level ASE, and matched Beta-Binomial `cis_splice`:**
  - Wired zero-allocation single-pass CSG-WASP allele-flip verification directly into `pileup.rs` for common-BAF / fingerprint het SNPs, eliminating REF-mapping bias on diploid `GM12878` (`median Alt_Frac = 0.5000`) and cutting false ASE SNPs by `−52.9%` and false ASE genes by `−49.5%`.
  - Replaced correlated per-SNP LRT summation with Simes' method at gene level, calibrated `rho_hat` on untruncated `[0.05, 0.95]` autosomal het SNPs, tracked matched WASP-verified `cis_ref_jnc` alongside `cis_alt_jnc` under identical PCR-capping rules, and added Beta-Binomial overdispersion (`overdispersion_rho = 0.025`) to `cis-ASTS`.
- **Major RNA-seq Indel & SNV accuracy upgrades:**
  - Added `.lidx v2` internal splice-boundary `SPLICE_EDGE_INDEL` filtering (`dist <= 5 bp & VAF < 0.25` or `dist <= 2 bp & VAF < 0.45`), separated curated somatic cancer hotspots (`CancerHotspots`/`CIViC`) from Mendelian ClinVar entries so poly-A/T RT stutter no longer bypasses homopolymer/low-VAF gates, replaced coarse `HP >= 4` cutoffs with a length-calibrated Beta-Binomial stutter model, added `SPLICE_ARTIFACT` filtering for low-VAF `>= 10 bp` `GT..AG`/`CT..AC` deletions, broadened Gotoh realignment triggers (`soft_clip >= 5` / `mm >= 3`), and added tiered `< 20%` / `< 10%` indel escalation — boosting `GM12878 10M PE` GIAB all-VAF indel precision from `74.69% → 89.62%` (`−66.4%` FPs) and `VAF >= 20%` indel precision from `87.07% → 90.19%`.
  - Added VAF-tiered low-VAF SNV escalation (including `< 18%` cross-contamination gating at polymorphic gnomAD sites), clonal balanced-het `CLUSTERED_SNV` / coding `RNA_EDIT_CLUSTER` exemptions, and a zero-GTF `.lidx v2` 3'-terminal / single-exon fallback — boosting `GM12878 10M PE` SNV precision to `92.45%` without `--gtf` (`93.13%` with `--gtf`).
- **RNA-derived CNV, FFPE LOH calibration & sex-aware `chrX` (`AR` amplicon):**
  - Replaced the fixed `HomAlt` LOH bonus with depth- and dropout-damped empirical diploid calibration (fixing FFPE LOH specificity collapse), enabled sex-aware `chrX` (`Xp`/`Xq`) CNV + male `Xq12` `AR` focal amplicon calling, expanded housekeeping/immune exclusions, and vetoed balanced-diploid tumor-only clusters (`17 → 0` false diploid amplicons on `GM12878`).
- **`GnomadIndels` support (`genomics-anno 0.1.7`):**
  - Wired `MmapAnn::find_gnomad_variant_af` in `variants.rs` so germline indels and MNVs compiled into `.gann` are tagged with `gnomAD_AF` / `LikelyGermline` identically to SNVs (backwards-compatible with 13-section `.gann`/`.lann`/`.sann`), and printed `gnomad_indels={}` in `build-db` and `inspect-db`.
- Upgraded to `genomics-core` / `genomics-qc` / `genomics-anno` `0.1.7` and `langur-core` `1.8.0` (`default-features = false`).

## [0.3.7] - 2026-12-18

### Changed
- Upgraded to `genomics-core` / `genomics-qc` / `genomics-anno` `0.1.6` (expanded built-in GRCh38 DepMap/CCLE panel to `1,057` cell lines with `15` additional workhorse lines, human-readable `ACH` resolution, interleaved FASTQ resync, and `SV40` separation into `#Immortalization_Vector_Hits`) and `langur-core` `1.7.6` (`default-features = false`).

## [0.3.6] - 2026-12-18

### Added & Changed
- Added `--gtf <PATH>` to `loris build-db` (`BuildDbConfig::gtf_path`) paired with `--fasta` to subtract spliced human exon-exon junction, poly(A), and 1-bp Hamming exonic k-mers from the microbial/cross-species panel (`genomics-anno 0.1.5`).
- Upgraded to `genomics-core` / `genomics-qc` / `genomics-anno` `0.1.5` (tightened `CrossSpecies` genome-breadth tiers) and `langur-core` `1.7.5` (`default-features = false`).
- Updated `.agents/skills/loris/SKILL.md` for `v0.3.6` (`build-db --gtf` and `sracha --split interleaved -Z` piping guidance).

## [0.3.5] - 2026-12-18

### Changed
- Upgraded to `genomics-core` / `genomics-qc` / `genomics-anno` `0.1.4` and `langur-core` `1.7.4` (`default-features = false`).

## [0.3.4] - 2026-12-17

### Added
- **Zero-index, alignment-free forensic QC (`loris qc`):** Backed by `genomics-qc 0.1.3` (`scan_fastq_qc` / `write_fastq_qc_outputs`), runs DepMap/CCLE cell-line authentication, reference-free contamination estimation, sex QC, and *Mycoplasma*/viral/17-cassette PerturbAtlas vector screening directly on raw FASTQ/FASTA/stdin streams (`-1`/`-2`/`--interleaved`, optional `-d <.gann>`, `--max-reads`, `--assay`, `--min-bq`) in ~2.4 s / ~28 MB RSS on 5M PE reads while emitting cohort-compatible `.qc.tsv`, `.fp_sites.tsv.gz`, `.fingerprint.tsv`, and `.microbial.tsv`.
- **Novel splice-junction & PAS-bounded spliced-IPA supplementation in `loris index`:** Added `--sj` (repeatable/comma-separated), `--sj-min-reads`, `--sj-min-frac`, `--sj-both-novel`, `--sj-format`, `--pas`, and `--pas-min-score` (matching `langur index`) via `LorisIndexConfig` while preserving Loris's tightened variant-grade decoy defaults (`250 / 2 / 150 / 128 / 64`).

### Changed
- Upgraded to `genomics-core` / `genomics-qc` / `genomics-anno` `0.1.3` and `langur-core` `1.7.3` (`default-features = false`).

## [0.3.3] - 2026-12-17

### Changed & Fixed
- **Aligned `loris profile --emit-langur-quant` defaults with standalone `langur quant`:**
  - Enabled 3'-UTR APA quantification (`.apa.gz`, GTF-derived `.lidx` PAS sites by default; external `--apa-bed` / `--pas` override) and 5'-hexamer + GC bias correction ON by default whenever `--emit-langur-quant` is set.
  - Added `--no-apa` and `--no-biascorrect` (alias `--no-bias-correct`) opt-out flags, replacing `--bias-correct`, and fixed `joint.rs` so GTF-derived APA runs cleanly when `pas_bed` is omitted.
- **Fixed `sracha` pipe help text:** Removed stale `--no-gzip` alongside `-Z` in `loris profile --interleaved` help and docs (`sracha 0.12.0` rejects `--stdout`/`-Z` combined with `--no-gzip`).

## [0.3.2] - 2026-12-17

### Fixed & Changed
- Bumped `langur-core` to `1.7.2` (`default-features = false`) for joint `loris profile --emit-langur-quant` runs, picking up fixes for local splice-graph open-tail expansion and shared-trunk EM/Gibbs hijacking.

## [0.3.1] - 2026-12-17

### Added
- **Zero-setup built-in forensic QC by default in `loris profile` (`genomics-qc 0.1.2`):**
  - Automatically runs GRCh38 DepMap/CCLE cell-line authentication (`180` SNPs × `1,042` cell lines, 2-line mixture deconvolution, reference-free contamination estimation, SAMv1 BGZF `.fp_sites.tsv.gz`, `.fingerprint.tsv`) and unmapped-read screening for `8` lab *Mycoplasma* species + `6` oncogenic/lab viruses + `17` PerturbAtlas vector cassettes (`.microbial.tsv`) with zero external DB required (`--no-qc` opts out; `-d`/`--db <.gann>` overrides with full gnomAD/ClinVar/REDIportal/splice-flank/PDX tracks).
- **Canonical `.gann v1` (`GENANN01`) DBs & `genomics_anno::build`:**
  - `loris build-db` now emits canonical `.gann v1` databases shared across `loris`, `spurfowl`, and `drongo` (retaining transparent `.lann`/`.sann` backwards-compatibility in `--db` and `inspect-db`, adding `--pon` and `--force-db`, and removing ~1,480 LOC of duplicated DB parsers).
- **Unified suite CLI & cross-assay `cohort-qc` (`genomics_qc::cohort`):**
  - Added `loris inspect-index` (`--verify-crc`) and `loris inspect-db --verify-crc`.
  - Consolidated `cohort-qc` + `cohort-merge` into a single `loris cohort-qc` delegating post-hoc cross-assay merging to `genomics_qc::cohort::run_cohort_qc` (emitting `<out>.cohort_qc.tsv`, `<out>.cohort_kinship.tsv`, `<out>.cohort_swaps.tsv`, and optional `<out>.cohort_median_baseline.tsv` across `loris`, `spurfowl`, and `drongo`), while preserving `-s`/`--samples` + `-x`/`--index` batch mode.
  - Standardized `<prefix>.qc.tsv` to a deterministic 2-line horizontal TSV with the 10 suite-wide leading columns (omitting wall-clock `Elapsed_Secs`).

### Changed
- Upgraded to `genomics-core` / `genomics-qc` / `genomics-anno` `0.1.2` and `langur-core` `1.7.1` (`default-features = false`), completely eliminating `statrs`, `noodles`, and `needletail` from `Cargo.lock` (net **−1,500 LOC** across the workspace).

## [0.3.0] - 2026-12-17

### Added
- **Full-transcriptome `.xeno` cross-species filter (`loris build-xeno`, `--xeno-filter`)** and **17-cassette PerturbAtlas engineering/selection vector screen** (built-in 64 KiB L1/L2-resident GRCh38-subtracted 21-mer Bloom filter active even without `--db`).
- **Migrated shared infrastructure to `genomics-rs` `0.1.1` (`genomics-core`, `genomics-qc`, `genomics-anno`) and `langur-core` `1.7.0`:**
  - Enforced `#![forbid(unsafe_code)]` across `loris-core` and `loris` with zero direct `memmap2` dependencies.
  - Dropped direct `statrs` dependency (replaced with pure-Rust `genomics_core::stats::{chi2_sf, betabinom_variant_qual_with_params}`) and eliminated transitive `needletail` via `langur-core 1.7.0`.
  - Deduplicated mapped-read `--filter-xspecies` Bloom/bucket indexing by delegating to `genomics_qc::microbial::MicrobialScreenIndex::lookup_kmer` and switched `summarize_microbial` to zero-allocation metadata-only views (`kmers: &[]`).
  - Implemented zero-allocation `ExonSeqProvider::exon_covered` on `LidxExonSeqProvider` and removed the nested-Rayon deadlock workaround in `OrfAnnotator::from_gtf` / `from_gtf_for_loci`.

### Changed & Optimized
- **Hot-loop & end-to-end speedups (`1.79×` faster GM12878 profiling, `−116 MB` dirty RSS):**
  - 32.0M PE GIAB `GM12878` (`-t 12`, `--filter-xspecies --xeno-filter`): `35.47 s` profile (`36.90 s` total) vs `63.40 s` baseline (`−31.3%` CPU instructions, `1,652 MB` vs `1,768 MB` peak dirty footprint, `3,483 MB` vs `3,818 MB` Max RSS) with 100% exact GIAB NIST v4.2.1 SNV/Indel parity and exact `-t` bitwise determinism.
  - Anti-diagonal `i8` Suzuki-Kasahara / `i16` banded Gotoh indel realigner, parallel R1/R2 FASTQ queue, SWAR 8-byte pileup mismatch scans, fused `.lann` + `.xeno` 25-mer screening, and SAMv1 BGZF EOF markers across all Loris `.gz` outputs.

## [0.2.2] - 2026-12-14

### Fixed & Improved
- **Short-read (`<= 85 bp`), decoy-exon split-read, & spanning-only gene fusion sensitivity ([fusion.rs](crates/loris-core/src/fusion.rs)):**
  - Relaxed `detect_split_fusion_on_read` seed-hit threshold from `>= 2` to `>= 1` minimizer hit per partner gene on `<= 85 bp` unmapped reads (zero `.lidx` rebuild required; retains all downstream `MIN_SPLIT_ANCHOR = 20 bp`, end-to-end DP, `MIN_SPLIT_ADVANTAGE_OVER_PARENT = 6`, and exon-boundary specificity guards).
  - Replaced the blunt node-level `decoy_mask.node_has_decoy` hard veto on split-junction fusion reads (`screen_clipped_mapped_pair_for_fusion`, `detect_split_fusion_on_read`) with full decoy/paralog score-margin verification (`filter_single_for_variants`), unlocking exon-boundary split reads across canonical fusion exons carrying processed-pseudogene k-mers (e.g. `EWSR1` exon 7 in Type 1/2 `EWSR1::FLI1`) while rejecting Alu/LINE/lncRNA chimeras.
  - Added per-fragment paired-end split-fusion deduplication (preventing overlapping R1+R2 mates of a single RT-ligation chimera from double-counting as `2` split reads / `2` unique starts), breakpoint-adjacent clipped-tail alignment checks (`soft_left/right <= 4`), and stronger non-boundary split-only diversity (`>= 4` reads, `>= 3` starts), cutting false-positive PASS fusions by 85–99% while preserving 100% of High-confidence canonical fusions.
  - Aligned spanning-only candidate pre-filtering (`unique_starts >= min_span_only_pairs.clamp(2, 4)`) with the post-filter threshold (`>= 4`) and tightened 1-start non-boundary split+span gating so high-duplication clinical biopsies are rescued without PCR-stack artifacts.
- **LOH-proof donor identity in `loris compare` ([compare.rs](crates/loris-core/src/compare.rs)):**
  - Added `Same_Donor_High_LOH` (`opp_hom_rate <= 2.5%` and `concordance >= 50%`) so matched tumor/transformation pairs undergoing massive somatic LOH (which lowers AB genotype concordance without creating AA/BB opposite homozygotes) are distinguished cleanly from true swaps (`SAMPLE_SWAP_MISMATCH`, `opp_hom_rate >= 5%`).
- **Somatic ClinVar `ONC=` ingestion in `loris build-db` ([lann/build.rs](crates/loris-core/src/lann/build.rs)):**
  - Ingested ClinVar `ONC=Oncogenic` / `ONC=Likely_oncogenic` somatic hotspot records (e.g. `EGFR p.L858R`, `U2AF1 p.S34F`) alongside `CLNSIG=Pathogenic`/`Likely_pathogenic` with `HOTSPOT_FLAG_CANCER_HOTSPOT`.
- **Ribo-depleted rRNA genomic-breadth guard in `MicrobialScreen` ([microbial.rs](crates/loris-core/src/microbial.rs)):**
  - Required genuine species-level genomic breadth (`>= 0.15%` for `Contaminated`, `>= 0.05%` for `Low_Trace`) for *Mycoplasma* sample-level calls, preventing conserved 16S/23S rRNA pileups (`~0.01–0.03%` breadth) in ribo-depleted total-RNA clinical libraries from triggering false `Contaminated` flags while tagging isolated LCA hits transparently as `Low_Breadth_rRNA` in `.microbial.tsv`.

## [0.2.1] - 2026-12-13

### Fixed & Improved
- **Canonical `±20 bp` intronic splice-flank mutation rescue ([rescue.rs](crates/loris-core/src/rescue.rs), [pileup.rs](crates/loris-core/src/pileup.rs), [variants.rs](crates/loris-core/src/variants.rs)):**
  - Switched intronic splice-flank `DP` from mature spliced-exon depth (`near_exon_dp`) to true intronic clip coverage (`total_flank_clips`), with real `alt_fwd`/`alt_rev`/`mean_bq` and `min_dp = 5` strictly restricted to canonical `±1–2 bp` `GT/AG` sites (keeping `cfg.min_dp = 10` across `±3–20 bp`).
  - Added exon-boundary clip bleed snapping (`1..=6 bp` mapped / `1..=8 bp` unmapped) and single-mate unmapped re-seeding when the paired mate falls inside a retained intron, rescuing canonical DepMap `Splice_Site` mutations (`H69 EIF3J`, `SHP77 AARS1`) as `PASS`.
  - Added a per-site co-mismatch veto (`>= 2` other intronic positions in `12–20 bp` carrying comparable `>= 12%` non-ref support) that rejects mixed novel-splice-junction clip sub-populations sharing an exon boundary, eliminating `1,472` false-positive `Splice_Region` calls across the 6-line LongBench cohort while raising pooled `Ti/Tv` (`2.20 → 2.22`) and DepMap DNA SNV recall (`93.5% → 93.8%`).
- **Branding:** Added official Loris hex logo assets under `docs/figures/` and embedded the logo in `README.md`.

## [0.2.0] - 2026-12-13

### Added
- **Single-pass joint Loris + Langur `quant` + novel-SJ/PAS discovery (`loris profile`):**
  - `--emit-langur-quant <PREFIX>` piggybacks full Langur alternative splicing (`PSI`), gene/isoform `TPM`, splice junctions, library QC, and optional 3'-UTR APA (`--apa-bed`, `--bias-correct`, `--gibbs-samples`) onto Loris's single alignment pass with 100% byte-identical `.gz` outputs and cleanly separated post-pass memory peaks (`run_single_pass_joint_compact_deferred`).
  - `--emit-novel-sj <PATH>`, `--emit-novel-pas <PATH>`, `--genome-fasta <PATH>`, and `--discover-min-reads <N>` collect soft-clip and poly(A) evidence during the same pass and resolve canonical novel splice junctions and de novo poly(A) cleavage sites via Langur's `.fai` Pass-2 genomic resolver (`+0 MB` peak footprint overhead).
- **Zero-disk `stdin` & interleaved FASTQ streaming (`--interleaved -1 -`, `-1 -`, `--force-gz`, comma-separated multi-lane FASTQs):**
  - Enables direct zero-disk piping from `sracha fastq --split interleaved --qual-defline '+' -Z` (PE) or `--split split-spot -Z` (SE) into `loris profile` (`42.4 s` end-to-end on 32.75M PE `SRR8615581.sra` at `sracha -t 4 | loris -t 8 + quant`, `0 GB` temp FASTQs).
- **Compact `loris cohort-merge` subcommand** for merging independently profiled per-sample outputs into `cohort_summary.tsv`, `cohort_pairwise_kinship.tsv`, and `cohort_median_baseline.tsv`.

### Changed & Optimized
- **Upgraded to `langur-core = "1.6.1"`:** inherits Langur `v1.6.1`'s alignment speedups, `−47%` `quant` memory footprint, `−24%` post-alignment speedup, and zero-cost `SeedScratch` `pass1_gene_count`/`pass1_max_hits`/`decoy_mins_fresh` hooks.
- **Memory architecture (`−82%` peak footprint on 10M PE `H2228`, `~2.54 GB → ~465 MB` standalone / `~930 MB` joint):** compact sharded accumulators (`ShardedGlobalAccum`, `CompactAlleleObsMap`, `CompactCisAltMap`, `CompactJncReachMap`, `CompactAlleleStr`), deferred `PendingPostPass` phasing, and strict Peak #1 / Peak #2 separation.
- **Hot-loop speedups (0 bitwise output changes, `#![deny(unsafe_code)]`):**
  - `align_filter.rs`: 2-pass MLP batched `refresh_decoy_mins_pair`, reusing `align_paired_reads`/`align_single_read`'s already-collected `decoy_candidates`, lazy `canonical_pair_footprint`, zero-clone `swap_remove`, and exact `decoy_gapped` bound.
  - `fusion.rs`: safe `min_score_frac` bound pruning, pre-`filter_single` score gate, hoisted exclusion/strand checks, lower-hit-count mate first, and stack split DP buffers.
  - `joint.rs`: barrier-free persistent scoped worker threads for Waves 1..N (PE & SE) with a deterministic `BTreeMap` background `QuantShard` wave merger.
  - `indel.rs`: vectorized Kogge-Stone `i16` banded Gotoh DP.
  - `pileup.rs`: `pass1_gene_count`/`pass1_max_hits`-gated unmapped re-seeding and `langur-core 1.6.1` `pass1_gene_count == 0` discover fast-skip.

## [0.1.0] - 2026-12-12

### Added
- **Single-pass, zero-BAM bulk RNA-seq genomic profiler (`loris profile`, `loris cohort-qc`, `loris compare`, `loris index`, `loris build-db`, `loris inspect-db`)** built in safe pure Rust (`#![deny(unsafe_code)]` in `loris-core`) on `langur-core = "1.6.0"`.
- **Expressed SNVs, Indels & Long ITDs (`.variants.tsv.gz`, `.variants.vcf.gz`):**
  - Decoy-margin & paralog-margin gated pileup preserving sense/antisense overlapping genes.
  - Pure-Rust banded Gotoh indel realigner (`±40 bp`) with Tan et al. (2015) genomic left-normalization, `24–180 bp` soft-clip consensus ITD rescue (`FLT3-ITD`), and `±20 bp` canonical intronic splice-flank mutation rescue.
  - Standalone parallel byte-slice GTF + `.lidx` ORF / protein HGVS / 50-nt EJC NMD + Lindeboom `NMD_Escape` annotation and guarded `LOW_VAF_NMD_RESCUE`.
- **Zero-BAM Exon-Boundary Gene Fusions (`.fusions.tsv`):** discordant inter-genic spanning pairs + split-junction unmapped & `>= 20 bp` soft-clipped reads with 17-mer paralog homology, readthrough, pseudogene-root, immune/ribosomal, and promiscuous-partner guards plus ORF reading-frame annotation.
- **Single-Pass CSG-WASP ASE (`.ase.snps.tsv.gz`, `.ase.genes.tsv.gz`):** smart allele-flip verification and sample-calibrated Beta-Binomial SNP/gene ASE calling with monoallelic masking (`Imprinted`, `HLA`, `Ig_TCR`).
- **Arm-Level / Sub-Arm CNV, `cnLOH` & Focal Amplicons (`.cnv.{segments,arms,amplicons}.tsv`):** 7-state Joint Log2-TPM + Beta-Binomial BAF HMM with 3-tier baseline support (normal/panel, cohort median, or tumor-only) and multi-gene focal oncogene amplicon detection.
- **Cis-Linked Splice-Altering / ASTS Variants (`.cis_splice.tsv.gz`):** single-pass phased allele-to-splice-junction Fisher testing with BH FDR.
- **Paired Case-vs-Control Comparison (`loris compare`):** same-donor SNP verification, `Acquired`/`Clonal_Expansion`/`Lost_or_Depleted`/`Control_Unexpressed`/`Shared` variant classification, control-anchored CNV/amplicons + acquired LOH (`Delta_BAF`), `Delta_ASE`, and `DEG`.
- **Biosample Authentication, Swap/Sex QC & 19-Taxon Microbial/Viral/Cross-Species Screening (`.qc.tsv`, `.fingerprint.tsv`, `.microbial.tsv`, `cohort_pairwise_kinship.tsv`):** DepMap/CCLE + Cellosaurus `.lann v1` fingerprinting, BIC 2-line cross-contamination deconvolution, RNA-aware reference-free contamination MLE, non-PAR `chrX`/`chrY`/`XIST` genetic sex inference, and Bloom-accelerated canonical 25-mer unmapped-read screening for 11 *Mycoplasma*/*Acholeplasma* species, 6 viruses (`EBV`, `HPV16`, `HPV18`, `HBV`, `SV40`, `Sendai`), *Mus musculus*, and *Drosophila melanogaster*.

### Performance
- Zero-allocation parallel byte-slice GTF parser + parallel exon sequence extraction (`OrfAnnotator::from_gtf`).
- Persistent streaming worker-pool architecture eliminating inter-wave barriers in `run_single_pass_profile_with_screen`.
- Single-word 5-probe blocked Bloom filter with stride-shifted hashing in `MicrobialScreenIndex`.
- Profiles 6 deep human cancer cell-line RNA-seq libraries (`386.5M` PE pairs = `773M` reads) in `6.06 min` total wall time (`48.8–62.6 s`/sample at `-t 16`, `0 GB` BAMs).
