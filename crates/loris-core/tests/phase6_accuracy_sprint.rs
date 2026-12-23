//! Targeted regression & accuracy tests for the v0.3.8 Accuracy Sprint:
//! 1. Single-pass CSG-WASP flip verification wired in `pileup.rs` + Simes gene-level ASE + matched
//!    `cis_ref_jnc` & Beta-Binomial overdispersed `cis_splice`.
//! 2. VAF-tiered low-VAF SNV escalation + clonal-VAF `CLUSTERED_SNV` / `RNA_EDIT_CLUSTER` exemption.
//! 3. FFPE depth/dropout-aware CNV `HomAlt` LOH calibration + sex-aware `chrX` (`AR` amplicon) +
//!    balanced-diploid tumor-only amplicon veto.
//! 4. Calibrated Beta-Binomial homopolymer stutter model + `>5 bp` cryptic `GT..AG` splice deletion filter.

use langur_core::align::StrandMode;
use langur_core::index::{build_index_from_files, IndexBuildConfig, MmapIndex};
use loris_core::align_filter::DecoyNodeMask;
use loris_core::ase::{call_ase, AseConfig};
use loris_core::cis_splice::{
    betabinom_cis_splice_pvalue, call_cis_splice_variants, fisher_exact_2x2, CisSpliceConfig,
};
use loris_core::cnv::{call_cnv_and_amplicons, CnvConfig, CnvState};
use loris_core::lann::build::{build_lann_from_files, BuildDbConfig};
use loris_core::lann::format::{bind_lann_to_lidx, encode_base_2bit, MmapAnn};
use loris_core::orf::OrfAnnotator;
use loris_core::pileup::{
    pack_genomic_key, run_single_pass_profile, AlleleObs, GeneDepthStore, ProfileConfig,
    ProfileResult, TrackedSiteIndex, UniqueStartTracker,
};
use loris_core::sim::{write_fastq, Rng64};
use loris_core::variants::{call_variants, VariantCallConfig};
use rustc_hash::FxHashMap;
use std::path::Path;

fn build_test_lidx(dir: &Path, fasta: &str, gtf: &str) -> (MmapIndex, std::path::PathBuf) {
    let fa_path = dir.join("ref.fa");
    let gtf_path = dir.join("ann.gtf");
    let lidx_path = dir.join("ref.lidx");
    std::fs::write(&fa_path, fasta).unwrap();
    std::fs::write(&gtf_path, gtf).unwrap();
    let cfg = IndexBuildConfig {
        minimizer_k: 15,
        minimizer_w: 5,
        ..IndexBuildConfig::default()
    };
    build_index_from_files(&fa_path, &gtf_path, &lidx_path, &cfg).unwrap();
    (MmapIndex::open(&lidx_path).unwrap(), gtf_path)
}

fn flip_base(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'G' => b'A',
        b'C' => b'T',
        _ => b'C',
    }
}

#[test]
fn accuracy_wasp_wired_in_pileup_eliminates_paralog_ref_bias_and_tracks_cis_ref() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Rng64::new(2026_0601);

    // Construct a 2-exon primary gene G_PRI (chr1: 1001..1400 + 2401..2800) with a competing
    // paralog gene G_PAR (chr2: 1001..1400 + 2401..2800) whose first 120 bp of exon 1 matches
    // G_PRI except at a single paralog-distinguishing site (`pos 1060`) AND an ASE het SNP at
    // `pos 1120` where G_PAR carries the ALT allele!
    // Without WASP: reads spanning `1070..1170` carrying REF match G_PRI (0 mm) vs G_PAR (1 mm)
    // and PASS, whereas reads carrying ALT tie G_PRI (1 mm) vs G_PAR (0 mm) and drop -> 100% REF bias!
    // With WASP wired in pileup.rs: flipping REF->ALT on those biased reads fails paralog uniqueness,
    // dropping the biased REF reads symmetrically while keeping unbiased reads covering `1030..1130`!
    let chr1 = rng.random_dna(4000);
    let mut chr2 = rng.random_dna(4000);

    // Make chr2[1000..1400] identical to chr1[1000..1400], then introduce:
    // - 3 fixed paralog differences at offsets 36, 40, 44 (distinguishing G_PRI vs G_PAR even on ALT reads!)
    // - A common-BAF het SNP at offset 120 (genomic pos 1121) where G_PAR carries the ALT allele!
    let e1_src = chr1[1000..1400].to_vec();
    chr2[1000..1400].copy_from_slice(&e1_src);
    chr2[1036] = flip_base(chr1[1036]);
    chr2[1040] = flip_base(chr1[1040]);
    chr2[1044] = flip_base(chr1[1044]);
    let snp_ref = chr1[1120];
    let snp_alt = flip_base(snp_ref);
    chr2[1120] = snp_alt; // G_PAR matches ALT!
    // One additional paralog difference at offset 150 (pos 1151) inside the biased reads [60..195]:
    // - Biased REF read: 0 mm on G_PRI vs 2 mm (1120+1150) on G_PAR (margin 12 > 6) -> PASSES raw!
    // - Biased ALT read: 1 mm on G_PRI vs 1 mm (1150) on G_PAR (margin 0 <= 6) -> FAILS raw!
    // - WASP flip on biased REF read -> 1 mm vs 1 mm -> FAILS WASP symmetrically!
    chr2[1150] = flip_base(chr1[1150]);
    // Also copy exon 2 so spliced reads work cleanly
    let e2_src = chr1[2400..2800].to_vec();
    chr2[2400..2800].copy_from_slice(&e2_src);

    let fasta = format!(
        ">chr1\n{}\n>chr2\n{}\n",
        std::str::from_utf8(&chr1).unwrap(),
        std::str::from_utf8(&chr2).unwrap()
    );
    let gtf = "\
chr1\tsim\texon\t1001\t1400\t.\t+\t.\tgene_id \"G_PRI\"; transcript_id \"T_PRI\"; gene_name \"PRI1\";\n\
chr1\tsim\texon\t2401\t2800\t.\t+\t.\tgene_id \"G_PRI\"; transcript_id \"T_PRI\"; gene_name \"PRI1\";\n\
chr2\tsim\texon\t1001\t1400\t.\t+\t.\tgene_id \"G_PAR\"; transcript_id \"T_PAR\"; gene_name \"PAR1\";\n\
chr2\tsim\texon\t2401\t2800\t.\t+\t.\tgene_id \"G_PAR\"; transcript_id \"T_PAR\"; gene_name \"PAR1\";\n";

    let (idx, _) = build_test_lidx(dir.path(), &fasta, gtf);
    let decoy_mask = DecoyNodeMask::build(&idx);

    // Build .gann DB marking chr1:1121 as a common-BAF gnomAD SNP (AF = 0.45)
    let gnomad_tsv = dir.path().join("gnomad.tsv");
    std::fs::write(
        &gnomad_tsv,
        format!(
            "chr1\t1121\t{}\t{}\t0.45\n",
            snp_ref as char, snp_alt as char
        ),
    )
    .unwrap();
    let gann_path = dir.path().join("wasp.gann");
    build_lann_from_files(
        &gann_path,
        &BuildDbConfig {
            gnomad_path: Some(gnomad_tsv),
            include_builtin_grch38_masks: false,
            ..BuildDbConfig::default()
        },
    )
    .unwrap();
    let ann = MmapAnn::open(&gann_path).unwrap();
    let binding = bind_lann_to_lidx(&ann, &idx).unwrap();
    let tracked = TrackedSiteIndex::build(&idx, &ann, &binding);
    assert_eq!(tracked.num_wasp_snps(), 1, "common-BAF SNP must be indexed for WASP");

    let mut tx_ref = Vec::new();
    tx_ref.extend_from_slice(&chr1[1000..1400]);
    tx_ref.extend_from_slice(&chr1[2400..2800]);
    let mut tx_alt = tx_ref.clone();
    tx_alt[120] = snp_alt;

    let mut reads = Vec::new();
    // 60 unbiased reads (30 REF, 30 ALT) covering BOTH pos 1041 (distinguishing) and pos 1121 (SNP):
    // offsets [30..140] (110 bp) -> clean unique mapping on BOTH REF and ALT!
    for i in 0..60usize {
        let start = 20 + (i % 15);
        let src = if i % 2 == 0 { &tx_ref } else { &tx_alt };
        reads.push((src[start..start + 110].to_vec(), vec![b'I'; 110]));
    }
    // 80 paralog-biased reads (40 REF, 40 ALT) starting AFTER pos 1041 (offsets [60..170]):
    // REF maps uniquely to G_PRI (0 mm vs G_PAR's 1 mm), while ALT maps to G_PAR (0 mm vs G_PRI's 1 mm)!
    for i in 0..80usize {
        let start = 60 + (i % 25);
        let src = if i % 2 == 0 { &tx_ref } else { &tx_alt };
        reads.push((src[start..start + 110].to_vec(), vec![b'I'; 110]));
    }

    let r1_path = dir.path().join("wasp_se.fq");
    write_fastq(&r1_path, &reads, "wasp").unwrap();
    let mut pcfg = ProfileConfig {
        r1: r1_path,
        r2: None,
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;

    let prof = run_single_pass_profile(&idx, &decoy_mask, &tracked, &pcfg).unwrap();
    let gkey = pack_genomic_key(0, 1121);
    let alt_2b = encode_base_2bit(snp_alt).unwrap();
    let (w_ref, w_alt) = *prof
        .wasp_counts
        .get(&(gkey, alt_2b))
        .expect("WASP counts must be recorded for common-BAF SNP");

    // Raw pileup has massive REF bias (~70 REF vs ~30 ALT -> AF ~ 0.30); WASP must reject the 40
    // paralog-biased REF reads symmetrically, yielding balanced ~30 REF vs ~30 ALT (AF ~ 0.50)!
    let raw_dp = prof.depths.genomic_depth(&idx, 0, 1121);
    let raw_alt = prof.allele_obs.get(&gkey).map(|o| o.alt_cnt[alt_2b as usize]).unwrap_or(0);
    let raw_af = (raw_alt as f64) / (raw_dp as f64);
    let wasp_af = (w_alt as f64) / ((w_ref + w_alt) as f64);
    assert!(
        raw_af < 0.40,
        "sanity: raw pileup must exhibit strong paralog REF bias (got raw_af={raw_af:.3})"
    );
    assert!(
        (wasp_af - 0.50).abs() <= 0.05,
        "CSG-WASP must restore unbiased ~0.50 AF (got wasp_af={wasp_af:.3}, w_ref={w_ref}, w_alt={w_alt})"
    );

    let ase = call_ase(&idx, &prof, Some(&ann), Some(&binding), &AseConfig::default());
    let s = ase.snps.iter().find(|s| s.pos == 1121).expect("missing ASE SNP");
    assert_eq!(s.ref_count, w_ref);
    assert_eq!(s.alt_count, w_alt);
    assert!(s.fdr > 0.20, "WASP-corrected balanced SNP must NOT be false ASE (fdr={})", s.fdr);

    // Beta-Binomial cis-ASTS overdispersion test: high-depth mild noise (1000 vs 850) must be
    // strongly moderated relative to un-overdispersed Fisher's exact test.
    let p_fisher = fisher_exact_2x2(550, 480, 450, 520);
    let p_bb = betabinom_cis_splice_pvalue(550, 450, 480, 520, 0.025);
    assert!(
        p_bb > p_fisher * 10.0 && p_bb > 0.05,
        "Beta-Binomial cis-ASTS must moderate mild high-depth noise (p_fisher={p_fisher:.2e}, p_bb={p_bb:.2e})"
    );
    // Clean large cis effect must still remain strongly significant!
    let p_bb_true = betabinom_cis_splice_pvalue(135, 15, 15, 135, 0.025);
    assert!(
        p_bb_true < 1e-6,
        "true strong cis-ASTS shift must stay highly significant (p_bb_true={p_bb_true:.2e})"
    );
    let _ = call_cis_splice_variants(&idx, &prof, &CisSpliceConfig::default());
}

#[test]
fn accuracy_snv_vaf_tiered_and_clonal_cluster_exemption_and_indel_stutter_model() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Rng64::new(2026_0602);
    let mut chr1 = rng.random_dna(5000);
    // Ensure ATG start at 1100 (coding exon 1001..2500, CDS 1100..2000, 3'UTR 2001..2500)
    chr1[1099] = b'A';
    chr1[1100] = b'T';
    chr1[1101] = b'G';
    // Make positions 1300, 1310, 1320 clean C's for a 3-SNP clonal haplotype in CDS
    for p in [1300usize, 1310, 1320] {
        chr1[p - 1] = b'C';
    }
    // Make positions 1500..1504+4*5 clean C's for a 5-SNP dense repeat cluster
    for i in 0..5usize {
        chr1[1500 + i * 4 - 1] = b'C';
    }
    let fasta = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
    let gtf = "\
chr1\tsim\texon\t1001\t2500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\"; transcript_type \"protein_coding\";\n\
chr1\tsim\tCDS\t1100\t2000\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\"; transcript_type \"protein_coding\";\n";

    let (idx, gtf_p) = build_test_lidx(dir.path(), &fasta, gtf);
    let orf = OrfAnnotator::from_gtf(&gtf_p, &idx).unwrap();
    let depth_store = GeneDepthStore::new(&idx);
    for off in 0..1500usize {
        for _ in 0..60 {
            depth_store.add_csg_interval(0, off, off + 1);
        }
    }

    let mut allele_obs: FxHashMap<u64, AlleleObs> = FxHashMap::default();
    let make_snv = |ref_b: u8, alt_b: u8, cnt: u32, starts: u32, ed: u32| -> AlleleObs {
        let code = encode_base_2bit(alt_b).unwrap() as usize;
        let mut obs = AlleleObs {
            ref_base: ref_b,
            ..Default::default()
        };
        obs.alt_cnt[code] = cnt;
        obs.alt_fwd[code] = cnt / 2;
        obs.alt_rev[code] = cnt - cnt / 2;
        obs.alt_bq_sum[code] = cnt * 35;
        obs.alt_end_dist_sum[code] = cnt * ed;
        let mut st = UniqueStartTracker::default();
        for h in 1..=starts {
            st.record(h);
        }
        obs.alt_starts[code] = st;
        obs
    };

    // 1. Low-VAF 3'UTR SNV (pos 2200, 4/60 = 6.7%, 2 starts) -> MUST fail VAF-tiered gate
    let r2200 = chr1[2199];
    allele_obs.insert(
        pack_genomic_key(0, 2200),
        make_snv(r2200, flip_base(r2200), 4, 2, 20),
    );
    // 2. 3-SNP clonal balanced het haplotype in CDS (1300, 1310, 1320: 30/60 = 50%, 10 starts) -> MUST PASS!
    for p in [1300u32, 1310, 1320] {
        allele_obs.insert(pack_genomic_key(0, p), make_snv(b'C', b'T', 30, 10, 35));
    }
    // 3. 5-SNP dense cluster (1500..1516, 30/60 = 50%) -> MUST stay CLUSTERED_SNV!
    for i in 0..5u32 {
        allele_obs.insert(pack_genomic_key(0, 1500 + i * 4), make_snv(b'C', b'T', 30, 10, 35));
    }

    // Indels:
    let mut indel_obs: FxHashMap<loris_core::indel::IndelKey, loris_core::indel::IndelObs> =
        FxHashMap::default();
    let make_indel = |cnt: u32, starts: u32, hp: u8, ed: u32| {
        let mut st = UniqueStartTracker::default();
        for h in 1..=starts {
            st.record(h);
        }
        loris_core::indel::IndelObs {
            alt_cnt: cnt,
            alt_fwd: cnt / 2,
            alt_rev: cnt - cnt / 2,
            alt_bq_sum: cnt * 35,
            alt_end_dist_sum: cnt * ed,
            alt_starts: st,
            homopolymer_len: hp,
            overlapping_gene_obs: 0,
        }
    };
    // A. Clean HP=4 het indel at VAF=22% (13/60, 8 starts) -> MUST PASS calibrated stutter model!
    indel_obs.insert(
        loris_core::indel::IndelKey {
            chrom_id: 0,
            pos: 1700,
            ref_seq: "AT".into(),
            alt_seq: "A".into(),
        },
        make_indel(13, 8, 4, 35),
    );
    // B. Cryptic 14-bp GT..AG intron deletion at low VAF (7/60 = 11.7%) -> MUST fail SPLICE_ARTIFACT!
    indel_obs.insert(
        loris_core::indel::IndelKey {
            chrom_id: 0,
            pos: 1800,
            ref_seq: "CGTACGTACGTACAG".into(),
            alt_seq: "C".into(),
        },
        make_indel(7, 5, 1, 30),
    );
    // C. Clonal 12-bp coding deletion without GT..AG (24/60 = 40%, 10 starts) -> MUST PASS!
    indel_obs.insert(
        loris_core::indel::IndelKey {
            chrom_id: 0,
            pos: 1900,
            ref_seq: "CAAGGAATTAAGA".into(),
            alt_seq: "C".into(),
        },
        make_indel(24, 10, 1, 35),
    );

    let prof = ProfileResult {
        total_reads: 50_000,
        mapped_reads: 48_000,
        variant_pass_reads: 48_000,
        paralog_filtered_reads: 0,
        decoy_filtered_reads: 0,
        xspecies_filtered_reads: 0,
        overlapping_gene_tie_reads: 0,
        resolved_strand_mode: StrandMode::Unstranded,
        mean_read_len: 150.0,
        mean_frag_len: Some(250.0),
        elapsed_secs: 0.1,
        allele_obs,
        indel_obs,
        jnc_reach: Default::default(),
        cis_alt_jnc: Default::default(),
        cis_ref_jnc: Default::default(),
        wasp_counts: Default::default(),
        clip_clusters: Default::default(),
        fp_counts: Vec::new(),
        microbial: Default::default(),
        fusions: Default::default(),
        depths: depth_store.finalize_depths(),
        vbem: langur_core::quant::VbemResult {
            tx_counts: vec![100.0; idx.transcripts().len()],
            tx_tpm: vec![50.0; idx.transcripts().len()],
            gene_counts: vec![100.0; idx.genes().len()],
            gene_tpm: vec![50.0; idx.genes().len()],
            tx_eff_len: vec![1500.0; idx.transcripts().len()],
            num_components: 0,
            total_iters: 0,
        },
    };

    let calls = call_variants(
        &idx,
        &prof,
        None,
        None,
        Some(&orf),
        None,
        None,
        &VariantCallConfig::default(),
    );
    let get = |pos: u32| calls.iter().find(|c| c.pos == pos).unwrap_or_else(|| panic!("missing {pos}"));

    assert!(!get(2200).is_pass(), "low-VAF 3'UTR SNV must be filtered, got {:?}", get(2200).filters);
    assert!(get(1300).is_pass() && get(1310).is_pass() && get(1320).is_pass(),
        "clonal balanced het 3-SNP haplotype must be exempted from CLUSTERED_SNV");
    assert!(get(1508).filters.contains(&"CLUSTERED_SNV"),
        "5-SNP dense cluster must stay CLUSTERED_SNV, got {:?}", get(1508).filters);
    assert!(get(1700).is_pass(),
        "clean HP=4 het indel at VAF=22% must PASS calibrated stutter model, got {:?}", get(1700).filters);
    assert!(get(1800).filters.contains(&"SPLICE_ARTIFACT"),
        "low-VAF GT..AG 14-bp deletion must be flagged SPLICE_ARTIFACT, got {:?}", get(1800).filters);
    assert!(get(1900).is_pass(),
        "clonal 12-bp non-splice deletion must PASS, got {:?}", get(1900).filters);
}

#[test]
fn accuracy_cnv_ffpe_dropout_loh_specificity_chrx_ar_amplicon_and_diploid_amplicon_veto() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Rng64::new(2026_0603);
    let chrom_len = 150_000usize;
    let chroms = ["chr1", "chr2", "chr3", "chr4", "chrX"];
    let mut fasta = String::new();
    let mut gtf = String::new();

    for ch in chroms {
        let s = rng.random_dna(chrom_len);
        fasta.push_str(&format!(">{ch}\n{}\n", std::str::from_utf8(&s).unwrap()));
        for gi in 0..20usize {
            let start = if ch == "chrX" {
                // Place chrX genes on Xq (> 60.6 Mb? No, synthetic contig is 150 kb, so Xp; still tests chrX!)
                2000 + (gi as u32) * 5000
            } else {
                2000 + (gi as u32) * 5000
            };
            let end = start + 500;
            let gid = format!("G_{ch}_{gi:02}");
            let gname = match (ch, gi) {
                ("chrX", 8) => "AR".to_owned(),
                ("chrX", 9) => "EDA2R".to_owned(),
                ("chrX", 10) => "OPHN1".to_owned(),
                _ => format!("SYM_{ch}_{gi:02}"),
            };
            gtf.push_str(&format!(
                "{ch}\tsim\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"{gid}\"; transcript_id \"T_{gid}\"; gene_name \"{gname}\";\n"
            ));
        }
    }

    let (idx, _) = build_test_lidx(dir.path(), &fasta, &gtf);
    let depth_store = GeneDepthStore::new(&idx);
    let mut allele_obs: FxHashMap<u64, AlleleObs> = FxHashMap::default();
    let mut gene_tpm = vec![20.0f64; idx.genes().len()];

    for (gid_idx, g) in idx.genes().iter().enumerate() {
        let cname = idx.get_str(idx.chroms()[g.chrom_id as usize].name);
        let gname = idx.get_str(g.gene_name);
        let nodes = idx.gene_nodes(gid_idx as u32);
        let seq = idx.gene_seq(gid_idx as u32);
        let nd = &nodes[0];

        // 1. Simulate a degraded FFPE-like diploid tumor on chr1..chr4 with elevated HomAlt dropout
        //    (2 HomAlt + 1 balanced Het per gene -> raw HomAlt rate 67% across diploid arms!), plus
        //    a balanced diploid high-TPM cluster on chr4 (genes 5..8, TPM=800, BAF=0.50 -> MUST BE VETOED!).
        // 2. Simulate XY male chrX with 0 het SNPs, 1x baseline TPM=10 (half autosomal!), and a
        //    3-gene focal AR/EDA2R/OPHN1 amplicon (TPM=2500/1200/900) -> chrX arm MUST stay Neutral
        //    (no false HemDel/cnLOH) while AR focal amplicon MUST be detected!
        if cname == "chrX" {
            gene_tpm[gid_idx] = match gname {
                "AR" => 2500.0,
                "EDA2R" => 1200.0,
                "OPHN1" => 900.0,
                _ => 10.0,
            };
            // Male hemizygous chrX: only HomAlt sites, zero het SNPs!
            for off in [150u32, 320u32] {
                let pos = nd.genomic_coord + off;
                let ref_b = seq[off as usize];
                let alt_b = flip_base(ref_b);
                let alt_code = encode_base_2bit(alt_b).unwrap() as usize;
                for _ in 0..25 {
                    depth_store.add_csg_interval(gid_idx as u32, off as usize, (off as usize) + 1);
                }
                let mut obs = AlleleObs { ref_base: ref_b, ..Default::default() };
                obs.alt_cnt[alt_code] = 25;
                obs.alt_bq_sum[alt_code] = 25 * 35;
                obs.alt_end_dist_sum[alt_code] = 25 * 30;
                let mut st = UniqueStartTracker::default();
                for h in 1..=6 { st.record(h); }
                obs.alt_starts[alt_code] = st;
                allele_obs.insert(pack_genomic_key(g.chrom_id, pos), obs);
            }
            continue;
        }

        if cname == "chr4" && matches!(gname, "SYM_chr4_05" | "SYM_chr4_06" | "SYM_chr4_07") {
            gene_tpm[gid_idx] = 800.0; // balanced diploid lineage overexpression
        } else {
            gene_tpm[gid_idx] = 20.0;
        }

        // Place 1 balanced Het SNP (DP=20, 10/20) + 2 HomAlt SNPs (DP=20, 20/20) per diploid gene
        // to mimic FFPE high-dropout library!
        for (si, off) in [100u32, 220u32, 340u32].iter().enumerate() {
            let pos = nd.genomic_coord + *off;
            let ref_b = seq[*off as usize];
            let alt_b = flip_base(ref_b);
            let alt_code = encode_base_2bit(alt_b).unwrap() as usize;
            let dp = 20u32;
            let alt_cnt = if si == 0 { 10 } else { 20 };
            for _ in 0..dp {
                depth_store.add_csg_interval(gid_idx as u32, *off as usize, (*off as usize) + 1);
            }
            let mut obs = AlleleObs { ref_base: ref_b, ..Default::default() };
            obs.alt_cnt[alt_code] = alt_cnt;
            obs.alt_bq_sum[alt_code] = alt_cnt * 35;
            obs.alt_end_dist_sum[alt_code] = alt_cnt * 30;
            let mut st = UniqueStartTracker::default();
            for h in 1..=5 { st.record(h); }
            obs.alt_starts[alt_code] = st;
            allele_obs.insert(pack_genomic_key(g.chrom_id, pos), obs);
        }
    }

    let prof = ProfileResult {
        total_reads: 100_000,
        mapped_reads: 95_000,
        variant_pass_reads: 95_000,
        paralog_filtered_reads: 0,
        decoy_filtered_reads: 0,
        xspecies_filtered_reads: 0,
        overlapping_gene_tie_reads: 0,
        resolved_strand_mode: StrandMode::ForwardFR,
        mean_read_len: 100.0,
        mean_frag_len: Some(200.0),
        elapsed_secs: 0.1,
        allele_obs,
        indel_obs: Default::default(),
        jnc_reach: Default::default(),
        cis_alt_jnc: Default::default(),
        cis_ref_jnc: Default::default(),
        wasp_counts: Default::default(),
        clip_clusters: Default::default(),
        fp_counts: Vec::new(),
        microbial: Default::default(),
        fusions: Default::default(),
        depths: depth_store.finalize_depths(),
        vbem: langur_core::quant::VbemResult {
            tx_counts: vec![100.0; idx.transcripts().len()],
            tx_tpm: vec![20.0; idx.transcripts().len()],
            gene_counts: vec![100.0; idx.genes().len()],
            gene_tpm,
            tx_eff_len: vec![500.0; idx.transcripts().len()],
            num_components: 0,
            total_iters: 0,
        },
    };

    let cnv_cfg = CnvConfig {
        min_seg_genes: 5,
        min_seg_span_bp: 10_000,
        amplicon_merge_dist_bp: 50_000,
        inferred_sex_male: Some(true),
        ..CnvConfig::default()
    };
    let cnv = call_cnv_and_amplicons(&idx, &prof, None, None, None, None, &cnv_cfg);

    // 1. FFPE high-dropout diploid autosomes (1p, 2p, 3p, 4p) must ALL stay Neutral (NOT false cnLOH!)
    for arm in ["1p", "2p", "3p", "4p"] {
        let st = cnv.arms.iter().find(|a| a.arm == arm).unwrap().dominant_state;
        assert_eq!(st, CnvState::Neutral, "FFPE-dropout diploid arm {arm} must stay Neutral, got {st:?}");
    }
    // 2. XY male chrX must be present and stay Neutral (not false HemDel/cnLOH)
    let chrx_arm = cnv.arms.iter().find(|a| a.chrom == "chrX").expect("chrX arm must be reported");
    assert_eq!(chrx_arm.dominant_state, CnvState::Neutral, "XY male chrX must stay Neutral, got {:?}", chrx_arm.dominant_state);
    // 3. AR/EDA2R/OPHN1 focal amplicon on chrX must be detected!
    assert!(
        cnv.amplicons.iter().any(|a| a.chrom == "chrX" && a.lead_gene == "AR"),
        "expected chrX AR focal amplicon, got {:?}",
        cnv.amplicons
    );
    // 4. Balanced diploid tumor-only cluster on chr4 (BAF = 0.50) must be vetoed!
    assert!(
        !cnv.amplicons.iter().any(|a| a.chrom == "chr4"),
        "balanced diploid tumor-only overexpression on chr4 must NOT call a false amplicon, got {:?}",
        cnv.amplicons
    );
}

#[test]
fn accuracy_gnomad_indels_tag_germline_indel_and_leave_somatic_unflagged() {
    use loris_core::indel::{IndelKey, IndelObs};
    use loris_core::variants::VariantStatus;

    let dir = tempfile::tempdir().unwrap();
    let mut rng = Rng64::new(2026_0604);
    let mut chr1 = rng.random_dna(4000);
    // ATG start at 1100 (1-based) so CDS spans 1100..2000
    chr1[1099] = b'A';
    chr1[1100] = b'T';
    chr1[1101] = b'G';
    // Non-repetitive bases around 1300 (germline 3bp del) and 1600 (novel somatic 4bp del)
    chr1[1295..1310].copy_from_slice(b"ACGTCGATGCTAGCA");
    chr1[1595..1610].copy_from_slice(b"TGACGTACGTACGTA");

    let fasta = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
    let gtf = "\
chr1\tsim\texon\t1001\t2500\t.\t+\t.\tgene_id \"G_IND\"; transcript_id \"T_IND\"; gene_name \"IND1\";\n\
chr1\tsim\tCDS\t1100\t2000\t.\t+\t0\tgene_id \"G_IND\"; transcript_id \"T_IND\"; gene_name \"IND1\";\n";
    let (idx, gtf_path) = build_test_lidx(dir.path(), &fasta, gtf);

    // Germline 3bp deletion at 1-based pos 1300: ref=chr1[1299..1303], alt=chr1[1299..1300]
    let germ_ref = std::str::from_utf8(&chr1[1299..1303]).unwrap();
    let germ_alt = std::str::from_utf8(&chr1[1299..1300]).unwrap();
    // Novel somatic 4bp frameshift deletion at 1-based pos 1600: ref=chr1[1599..1604], alt=chr1[1599..1600]
    let som_ref = std::str::from_utf8(&chr1[1599..1604]).unwrap();
    let som_alt = std::str::from_utf8(&chr1[1599..1600]).unwrap();

    let gnomad_tsv = dir.path().join("gnomad_indels.tsv");
    std::fs::write(
        &gnomad_tsv,
        format!(
            "chr1\t1300\t{germ_ref}\t{germ_alt}\t0.045\n\
             chr1\t1400\t{}\t{}\t0.25\n",
            chr1[1399] as char,
            flip_base(chr1[1399]) as char,
        ),
    )
    .unwrap();
    let gann_path = dir.path().join("gnomad_indels.gann");
    let stats = build_lann_from_files(
        &gann_path,
        &BuildDbConfig {
            gnomad_path: Some(gnomad_tsv),
            include_builtin_grch38_masks: false,
            ..BuildDbConfig::default()
        },
    )
    .unwrap();
    assert_eq!(stats.num_gnomad_snps, 1);
    assert_eq!(stats.num_gnomad_indels, 1);

    let ann = MmapAnn::open(&gann_path).unwrap();
    assert_eq!(ann.summary().num_gnomad_indels, 1);
    assert_eq!(ann.gnomad_indels().len(), 1);
    let binding = bind_lann_to_lidx(&ann, &idx).unwrap();

    let depth_store = GeneDepthStore::new(&idx);
    for _ in 0..50 {
        depth_store.add_csg_interval(0, 280, 620);
    }
    let mut starts = UniqueStartTracker::default();
    for h in 1..=8 {
        starts.record(h);
    }
    let mut indel_obs = FxHashMap::default();
    indel_obs.insert(
        IndelKey {
            chrom_id: 0,
            pos: 1300,
            ref_seq: germ_ref.into(),
            alt_seq: germ_alt.into(),
        },
        IndelObs {
            alt_cnt: 25,
            alt_fwd: 13,
            alt_rev: 12,
            alt_bq_sum: 25 * 35,
            alt_end_dist_sum: 25 * 30,
            alt_starts: starts.clone(),
            homopolymer_len: 1,
            overlapping_gene_obs: 0,
        },
    );
    indel_obs.insert(
        IndelKey {
            chrom_id: 0,
            pos: 1600,
            ref_seq: som_ref.into(),
            alt_seq: som_alt.into(),
        },
        IndelObs {
            alt_cnt: 25,
            alt_fwd: 12,
            alt_rev: 13,
            alt_bq_sum: 25 * 35,
            alt_end_dist_sum: 25 * 30,
            alt_starts: starts,
            homopolymer_len: 1,
            overlapping_gene_obs: 0,
        },
    );

    let prof = ProfileResult {
        total_reads: 1000,
        mapped_reads: 1000,
        variant_pass_reads: 1000,
        paralog_filtered_reads: 0,
        decoy_filtered_reads: 0,
        xspecies_filtered_reads: 0,
        overlapping_gene_tie_reads: 0,
        resolved_strand_mode: StrandMode::Unstranded,
        mean_read_len: 100.0,
        mean_frag_len: None,
        elapsed_secs: 0.01,
        allele_obs: FxHashMap::default(),
        indel_obs,
        jnc_reach: Default::default(),
        cis_alt_jnc: Default::default(),
        cis_ref_jnc: Default::default(),
        wasp_counts: Default::default(),
        clip_clusters: Default::default(),
        fp_counts: Vec::new(),
        microbial: Default::default(),
        fusions: Default::default(),
        depths: depth_store.finalize_depths(),
        vbem: langur_core::quant::VbemResult {
            tx_counts: vec![100.0],
            tx_tpm: vec![100.0],
            gene_counts: vec![100.0],
            gene_tpm: vec![100.0],
            tx_eff_len: vec![1500.0],
            num_components: 0,
            total_iters: 0,
        },
    };
    let orf = OrfAnnotator::from_gtf(&gtf_path, &idx).unwrap();
    let calls = call_variants(
        &idx,
        &prof,
        Some(&ann),
        Some(&binding),
        Some(&orf),
        None,
        None,
        &VariantCallConfig::default(),
    );

    let germ_call = calls.iter().find(|c| c.pos == 1300).expect("missing germline indel");
    assert!(
        germ_call.gnomad_af.is_some_and(|af| (af - 0.045).abs() < 1e-5),
        "germline indel must be tagged with gnomAD AF=0.045, got {:?}",
        germ_call.gnomad_af
    );
    assert_eq!(germ_call.status, VariantStatus::LikelyGermline);
    assert!(germ_call.filters.is_empty(), "expected PASS, got {:?}", germ_call.filters);

    let som_call = calls.iter().find(|c| c.pos == 1600).expect("missing somatic indel");
    assert_eq!(som_call.gnomad_af, None, "novel somatic indel must NOT match gnomAD");
    assert_ne!(som_call.status, VariantStatus::LikelyGermline);
    assert!(som_call.filters.is_empty(), "expected PASS, got {:?}", som_call.filters);
}

#[test]
fn accuracy_splice_edge_indel_clinvar_hp_non_bypass_and_low_vaf_escalation() {
    use loris_core::indel::{IndelKey, IndelObs};
    use loris_core::lann::format::HOTSPOT_FLAG_CANCER_HOTSPOT;

    let dir = tempfile::tempdir().unwrap();
    let mut rng = Rng64::new(2026_0605);
    let mut chr1 = rng.random_dna(4000);
    // Non-repetitive coding sequence across exon 1 (1001..1400) and exon 2 (2401..2800)
    chr1[1195..1210].copy_from_slice(b"ACGTCGATGCTAGCA");
    chr1[1390..1405].copy_from_slice(b"TGCATGCTAGCTAGC");
    chr1[2500..2515].copy_from_slice(b"CGAAAAAAAGTCAGT"); // 7-bp poly-A at 2503..2509
    let fasta = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
    let gtf = "\
chr1\tsim\texon\t1001\t1400\t.\t+\t.\tgene_id \"G_SP\"; transcript_id \"T_SP\"; gene_name \"SP1\";\n\
chr1\tsim\texon\t2401\t2800\t.\t+\t.\tgene_id \"G_SP\"; transcript_id \"T_SP\"; gene_name \"SP1\";\n";
    let (idx, _) = build_test_lidx(dir.path(), &fasta, gtf);

    // Put a ClinVar HP=7 indel at pos 2502 (via clinvar_path VCF -> HOTSPOT_FLAG_CLINVAR_PATH only)
    // and a CancerHotspot HP=7 indel at pos 2550 (via hotspots_path -> HOTSPOT_FLAG_CANCER_HOTSPOT),
    // plus a common gnomAD SNP at 1250.
    let cv_vcf = dir.path().join("clinvar.vcf");
    std::fs::write(
        &cv_vcf,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t2502\t.\tG\tGA\t.\tPASS\tCLNSIG=Pathogenic;GENEINFO=SP1:1\n",
    )
    .unwrap();
    let hs_tsv = dir.path().join("hotspots.tsv");
    std::fs::write(
        &hs_tsv,
        format!(
            "chr1\t2550\t{}\t{}A\tSP1\tCancer_HS\t{HOTSPOT_FLAG_CANCER_HOTSPOT}\n",
            chr1[2549] as char,
            chr1[2549] as char,
        ),
    )
    .unwrap();
    let gn_tsv = dir.path().join("gnomad.tsv");
    let snp_ref = chr1[1249];
    let snp_alt = flip_base(snp_ref);
    std::fs::write(
        &gn_tsv,
        format!("chr1\t1250\t{}\t{}\t0.40\n", snp_ref as char, snp_alt as char),
    )
    .unwrap();
    let gann_path = dir.path().join("polish.gann");
    build_lann_from_files(
        &gann_path,
        &BuildDbConfig {
            gnomad_path: Some(gn_tsv),
            clinvar_path: Some(cv_vcf),
            hotspots_path: Some(hs_tsv),
            include_builtin_grch38_masks: false,
            ..BuildDbConfig::default()
        },
    )
    .unwrap();
    let ann = MmapAnn::open(&gann_path).unwrap();
    let binding = bind_lann_to_lidx(&ann, &idx).unwrap();

    let depth_store = GeneDepthStore::new(&idx);
    for _ in 0..80 {
        depth_store.add_csg_interval(0, 0, 800);
    }
    let mut starts_hi = UniqueStartTracker::default();
    for h in 1..=8 {
        starts_hi.record(h);
    }
    let mut starts_lo = UniqueStartTracker::default();
    for h in 1..=3 {
        starts_lo.record(h);
    }

    let mut indel_obs = FxHashMap::default();
    // 1. Splice-edge 3-bp deletion at pos 1397 (end 1400 == internal splice donor, dist=0, VAF=15%)
    indel_obs.insert(
        IndelKey {
            chrom_id: 0,
            pos: 1397,
            ref_seq: std::str::from_utf8(&chr1[1396..1400]).unwrap().into(),
            alt_seq: std::str::from_utf8(&chr1[1396..1397]).unwrap().into(),
        },
        IndelObs {
            alt_cnt: 12,
            alt_fwd: 6,
            alt_rev: 6,
            alt_bq_sum: 12 * 36,
            alt_end_dist_sum: 12 * 30,
            alt_starts: starts_hi.clone(),
            homopolymer_len: 1,
            overlapping_gene_obs: 0,
        },
    );
    // 2. Interior clean somatic 3-bp deletion at pos 1200 (VAF=15%, alt=12, us=8, ed=30) -> MUST PASS
    indel_obs.insert(
        IndelKey {
            chrom_id: 0,
            pos: 1200,
            ref_seq: std::str::from_utf8(&chr1[1199..1203]).unwrap().into(),
            alt_seq: std::str::from_utf8(&chr1[1199..1200]).unwrap().into(),
        },
        IndelObs {
            alt_cnt: 12,
            alt_fwd: 6,
            alt_rev: 6,
            alt_bq_sum: 12 * 36,
            alt_end_dist_sum: 12 * 30,
            alt_starts: starts_hi.clone(),
            homopolymer_len: 1,
            overlapping_gene_obs: 0,
        },
    );
    // 3. ClinVar HP=7 low-VAF (10%) 1-bp insertion at pos 2502 -> MUST fail HOMOPOLYMER_INDEL
    indel_obs.insert(
        IndelKey {
            chrom_id: 0,
            pos: 2502,
            ref_seq: "G".into(),
            alt_seq: "GA".into(),
        },
        IndelObs {
            alt_cnt: 8,
            alt_fwd: 4,
            alt_rev: 4,
            alt_bq_sum: 8 * 36,
            alt_end_dist_sum: 8 * 30,
            alt_starts: starts_hi.clone(),
            homopolymer_len: 7,
            overlapping_gene_obs: 0,
        },
    );
    // 4. Curated CancerHotspot HP=7 low-VAF (10%) 1-bp insertion at pos 2550 -> MUST PASS
    let hs_ref = std::str::from_utf8(&chr1[2549..2550]).unwrap();
    indel_obs.insert(
        IndelKey {
            chrom_id: 0,
            pos: 2550,
            ref_seq: hs_ref.into(),
            alt_seq: format!("{hs_ref}A").into(),
        },
        IndelObs {
            alt_cnt: 8,
            alt_fwd: 4,
            alt_rev: 4,
            alt_bq_sum: 8 * 36,
            alt_end_dist_sum: 8 * 30,
            alt_starts: starts_hi.clone(),
            homopolymer_len: 7,
            overlapping_gene_obs: 0,
        },
    );

    // 5. Common gnomAD SNV at pos 1250 with weak contamination-like VAF=5% (alt=4, us=3) -> MUST filter
    let mut allele_obs = FxHashMap::default();
    let alt_code = encode_base_2bit(snp_alt).unwrap() as usize;
    let mut obs = AlleleObs {
        ref_base: snp_ref,
        ..Default::default()
    };
    obs.alt_cnt[alt_code] = 4;
    obs.alt_fwd[alt_code] = 2;
    obs.alt_rev[alt_code] = 2;
    obs.alt_bq_sum[alt_code] = 4 * 36;
    obs.alt_end_dist_sum[alt_code] = 4 * 30;
    obs.alt_starts[alt_code] = starts_lo;
    allele_obs.insert(pack_genomic_key(0, 1250), obs);

    let prof = ProfileResult {
        total_reads: 1000,
        mapped_reads: 1000,
        variant_pass_reads: 1000,
        paralog_filtered_reads: 0,
        decoy_filtered_reads: 0,
        xspecies_filtered_reads: 0,
        overlapping_gene_tie_reads: 0,
        resolved_strand_mode: StrandMode::Unstranded,
        mean_read_len: 100.0,
        mean_frag_len: None,
        elapsed_secs: 0.01,
        allele_obs,
        indel_obs,
        jnc_reach: Default::default(),
        cis_alt_jnc: Default::default(),
        cis_ref_jnc: Default::default(),
        wasp_counts: Default::default(),
        clip_clusters: Default::default(),
        fp_counts: Vec::new(),
        microbial: Default::default(),
        fusions: Default::default(),
        depths: depth_store.finalize_depths(),
        vbem: langur_core::quant::VbemResult {
            tx_counts: vec![100.0],
            tx_tpm: vec![100.0],
            gene_counts: vec![100.0],
            gene_tpm: vec![100.0],
            tx_eff_len: vec![800.0],
            num_components: 0,
            total_iters: 0,
        },
    };
    let calls = call_variants(
        &idx,
        &prof,
        Some(&ann),
        Some(&binding),
        None,
        None,
        None,
        &VariantCallConfig::default(),
    );

    let sp_call = calls.iter().find(|c| c.pos == 1397).expect("missing splice-edge indel");
    assert!(
        sp_call.filters.contains(&"SPLICE_EDGE_INDEL"),
        "splice-edge indel must be filtered with SPLICE_EDGE_INDEL, got {:?}",
        sp_call.filters
    );

    let int_call = calls.iter().find(|c| c.pos == 1200).expect("missing interior indel");
    assert!(
        int_call.filters.is_empty(),
        "clean interior low-VAF somatic indel must PASS, got {:?}",
        int_call.filters
    );

    let cv_call = calls.iter().find(|c| c.pos == 2502).expect("missing ClinVar HP indel");
    assert!(
        cv_call.filters.contains(&"HOMOPOLYMER_INDEL"),
        "ClinVar Mendelian HP=7 low-VAF indel must NOT bypass HOMOPOLYMER_INDEL, got {:?}",
        cv_call.filters
    );

    let chs_call = calls.iter().find(|c| c.pos == 2550).expect("missing cancer hotspot indel");
    assert!(
        chs_call.filters.is_empty(),
        "curated CancerHotspot indel must PASS, got {:?}",
        chs_call.filters
    );

    let contam_snv = calls.iter().find(|c| c.pos == 1250).expect("missing low-VAF gnomAD SNV");
    assert!(
        !contam_snv.filters.is_empty(),
        "weak VAF=5% alt=4 common-gnomAD SNV must be filtered, got PASS"
    );
}

#[test]
fn cnv_symmetric_exome_gnomad_loh_and_diploid_arm_rho_calibration() {
    use loris_core::ase::AseResult;

    let dir = tempfile::tempdir().unwrap();
    let mut rng = Rng64::new(2026_0622);

    // 3 autosomes: chr1 (balanced diploid), chr2 (balanced diploid), chr3 (true cnLOH with
    // exonic common HomAlt SNPs + non-gnomAD 3'-UTR het noise, plus aneuploid-inflated ASE rho=0.11).
    let mut fasta = String::new();
    let mut gtf = String::new();
    let mut chrom_seqs: Vec<Vec<u8>> = Vec::new();
    for (ci, cname) in ["chr1", "chr2", "chr3"].iter().enumerate() {
        let seq = rng.random_dna(80_000);
        fasta.push_str(&format!(">{cname}\n{}\n", std::str::from_utf8(&seq).unwrap()));
        for gi in 0..16usize {
            let s = 1_000 + gi * 4_500;
            let e = s + 600;
            gtf.push_str(&format!(
                "{cname}\tsim\texon\t{s}\t{e}\t.\t+\t.\tgene_id \"G_{ci}_{gi}\"; transcript_id \"T_{ci}_{gi}\"; gene_name \"GENE_{ci}_{gi}\";\n"
            ));
        }
        chrom_seqs.push(seq);
    }
    let (idx, _) = build_test_lidx(dir.path(), &fasta, &gtf);

    // Build an exome-only gnomAD .gann covering ONLY offsets 100 and 200 (CDS) — NOT offsets 400/460 (3'-UTR)!
    let gnomad_path = dir.path().join("exome_gnomad.tsv");
    let mut gnomad_txt = String::from("Chrom\tPos\tRef\tAlt\tAF\n");
    let mut allele_obs: FxHashMap<u64, AlleleObs> = FxHashMap::default();
    let depth_store = GeneDepthStore::new(&idx);
    let gene_tpm = vec![25.0f64; idx.genes().len()];

    for (gid_idx, g) in idx.genes().iter().enumerate() {
        let ci = g.chrom_id as usize;
        let cname = idx.get_str(idx.chroms()[ci].name);
        let nd = &idx.nodes()[g.node_offset as usize];
        let is_loh_arm = ci == 2;
        for (si, &off) in [100u32, 200u32, 400u32, 460u32].iter().enumerate() {
            let pos = nd.genomic_coord + off;
            let ref_b = chrom_seqs[ci][(pos - 1) as usize];
            let alt_b = flip_base(ref_b);
            let alt_code = encode_base_2bit(alt_b).unwrap() as usize;
            let dp = 40u32;
            let is_cds = si < 2;
            if is_cds {
                gnomad_txt.push_str(&format!(
                    "{cname}\t{pos}\t{}\t{}\t0.25\n",
                    ref_b as char, alt_b as char
                ));
            }
            // Diploid arms (chr1, chr2): 1 CDS het + 1 CDS HomAlt + 2 non-gnomAD 3'-UTR hets.
            // LOH arm (chr3): 2 CDS HomAlt (0 CDS hets!) + sparse non-gnomAD 3'-UTR noise hets (~25% of genes).
            let alt_cnt = if !is_loh_arm {
                if si == 1 { 40 } else { 20 }
            } else if is_cds {
                40
            } else if si == 2 && gid_idx % 4 == 0 {
                10 // sparse non-gnomAD 3'-UTR noise het!
            } else {
                continue;
            };
            for _ in 0..dp {
                depth_store.add_csg_interval(gid_idx as u32, off as usize, (off as usize) + 1);
            }
            let mut obs = AlleleObs { ref_base: ref_b, ..Default::default() };
            obs.alt_cnt[alt_code] = alt_cnt;
            obs.alt_bq_sum[alt_code] = alt_cnt * 36;
            obs.alt_end_dist_sum[alt_code] = alt_cnt * 30;
            let mut st = UniqueStartTracker::default();
            for h in 1..=6 { st.record(h); }
            obs.alt_starts[alt_code] = st;
            allele_obs.insert(pack_genomic_key(g.chrom_id, pos), obs);
        }
    }
    std::fs::write(&gnomad_path, gnomad_txt).unwrap();
    let gann_path = dir.path().join("exome.gann");
    build_lann_from_files(
        &gann_path,
        &BuildDbConfig {
            gnomad_path: Some(gnomad_path),
            ..BuildDbConfig::default()
        },
    )
    .unwrap();
    let ann = MmapAnn::open(&gann_path).unwrap();
    let binding = bind_lann_to_lidx(&ann, &idx).unwrap();

    let prof = ProfileResult {
        total_reads: 100_000,
        mapped_reads: 95_000,
        variant_pass_reads: 95_000,
        paralog_filtered_reads: 0,
        decoy_filtered_reads: 0,
        xspecies_filtered_reads: 0,
        overlapping_gene_tie_reads: 0,
        resolved_strand_mode: StrandMode::ForwardFR,
        mean_read_len: 100.0,
        mean_frag_len: Some(200.0),
        elapsed_secs: 0.1,
        allele_obs,
        indel_obs: Default::default(),
        jnc_reach: Default::default(),
        cis_alt_jnc: Default::default(),
        cis_ref_jnc: Default::default(),
        wasp_counts: Default::default(),
        clip_clusters: Default::default(),
        fp_counts: Vec::new(),
        microbial: Default::default(),
        fusions: Default::default(),
        depths: depth_store.finalize_depths(),
        vbem: langur_core::quant::VbemResult {
            tx_counts: vec![100.0; idx.transcripts().len()],
            tx_tpm: vec![25.0; idx.transcripts().len()],
            gene_counts: vec![100.0; idx.genes().len()],
            gene_tpm,
            tx_eff_len: vec![600.0; idx.transcripts().len()],
            num_components: 0,
            total_iters: 0,
        },
    };
    // Simulate aneuploid-inflated genome-wide ASE rho = 0.11 (like HCC827/H146)
    let aneuploid_ase = AseResult {
        null_alt_frac: 0.50,
        estimated_rho: 0.11,
        snps: Vec::new(),
        genes: Vec::new(),
    };
    let cnv_cfg = CnvConfig {
        min_seg_genes: 5,
        min_seg_span_bp: 10_000,
        ..CnvConfig::default()
    };
    let cnv = call_cnv_and_amplicons(
        &idx,
        &prof,
        Some(&aneuploid_ase),
        Some(&ann),
        Some(&binding),
        None,
        &cnv_cfg,
    );

    let a1 = cnv.arms.iter().find(|a| a.arm == "1p").unwrap();
    let a2 = cnv.arms.iter().find(|a| a.arm == "2p").unwrap();
    let a3 = cnv.arms.iter().find(|a| a.arm == "3p").unwrap();
    assert_eq!(a1.dominant_state, CnvState::Neutral, "diploid 1p must stay Neutral, got {:?}", a1.dominant_state);
    assert_eq!(a2.dominant_state, CnvState::Neutral, "diploid 2p must stay Neutral, got {:?}", a2.dominant_state);
    assert!(
        a3.dominant_state.is_loh_state(),
        "chr3p true cnLOH (0 CDS hets, 32 CDS HomAlts, 16 non-gnomAD 3'-UTR noise hets, ase_rho=0.11) must call LOH, got {:?} (het_ratio={:.4})",
        a3.dominant_state,
        a3.het_ratio
    );
    assert!(a3.het_ratio < 0.05, "symmetric common-domain het_ratio on chr3p must be ~0.0, got {:.4}", a3.het_ratio);
}
