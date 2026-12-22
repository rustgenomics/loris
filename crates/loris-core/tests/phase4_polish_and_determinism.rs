//! Phase 4 polish, rescue & determinism regression tests:
//! 1. Strict `-t 1` vs `-t 4` thread-determinism across variants, ASE, cis-splicing, and CNV.
//! 2. Long `66 bp` `FLT3-ITD`-style tandem duplication rescue via soft-clip consensus clustering
//!    (well beyond the `±40 bp` Gotoh indel band) + `±20 bp` canonical splice-donor (`GT->AT`)
//!    intronic mutation genotyping from exon-boundary soft-clips.
//! 3. Phase 4 FP filter guards: `CLUSTERED_INDEL`, `RNA_EDIT_CLUSTER`, and `orf.rs` `NonCoding`
//!    vs `SpliceRegion` accuracy.

use langur_core::align::StrandMode;
use langur_core::index::MmapIndex;
use loris_core::align_filter::DecoyNodeMask;
use loris_core::ase::{call_ase, AseConfig};
use loris_core::cis_splice::{call_cis_splice_variants, CisSpliceConfig};
use loris_core::cnv::{call_cnv_and_amplicons, CnvConfig};
use loris_core::fingerprint::SampleGenotypeVectorExt;
use loris_core::indel::{IndelKey, IndelObs};
use loris_core::index_preset::{build_variant_index, variant_grade_index_config};
use loris_core::lann::format::encode_base_2bit;
use loris_core::orf::{CodingConsequence, OrfAnnotator};
use loris_core::pileup::{
    pack_genomic_key, run_single_pass_profile, AlleleObs, GeneDepthStore, ProfileConfig,
    ProfileResult, TrackedSiteIndex, UniqueStartTracker,
};
use loris_core::rescue::{call_splice_flank_mutations, SpliceFlankSite};
use loris_core::sim::{apply_deletion, apply_snv, revcomp, simulate_pe_reads, write_fastq, Rng64};
use loris_core::variants::{call_variants, VariantCallConfig};
use rustc_hash::FxHashMap;
use tempfile::tempdir;

fn build_lidx(dir: &std::path::Path, fa: &str, gtf: &str) -> (MmapIndex, std::path::PathBuf) {
    let fa_p = dir.join("ref.fa");
    let gtf_p = dir.join("ref.gtf");
    let lidx_p = dir.join("ref.lidx");
    std::fs::write(&fa_p, fa).unwrap();
    std::fs::write(&gtf_p, gtf).unwrap();
    let mut icfg = variant_grade_index_config();
    icfg.minimizer_k = 13;
    icfg.minimizer_w = 5;
    build_variant_index(&fa_p, &gtf_p, &lidx_p, &icfg).unwrap();
    (MmapIndex::open(&lidx_p).unwrap(), gtf_p)
}

#[test]
fn phase4_thread_determinism_1_vs_4_threads() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_0401);
    let chr1 = rng.random_dna(8000);
    let fa = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
    let gtf = "\
chr1\tsim\texon\t501\t1000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"DET1\";\n\
chr1\tsim\texon\t2001\t2500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"DET1\";\n\
chr1\tsim\texon\t3501\t4000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"DET1\";\n\
chr1\tsim\texon\t501\t1000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\"; gene_name \"DET1\";\n\
chr1\tsim\texon\t3501\t4000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\"; gene_name \"DET1\";\n";

    let (idx, gtf_p) = build_lidx(dir.path(), &fa, gtf);
    let decoy_mask = DecoyNodeMask::build(&idx);
    let orf = OrfAnnotator::from_gtf(&gtf_p, &idx).unwrap();

    let mut tx_inc = Vec::new();
    tx_inc.extend_from_slice(&chr1[500..1000]);
    tx_inc.extend_from_slice(&chr1[2000..2500]);
    tx_inc.extend_from_slice(&chr1[3500..4000]);

    let mut tx_skip = Vec::new();
    tx_skip.extend_from_slice(&chr1[500..1000]);
    tx_skip.extend_from_slice(&chr1[3500..4000]);

    let alt_b = if tx_inc[470] == b'A' { b'G' } else { b'A' };
    let tx_alt_skip = apply_snv(&tx_skip, 470, alt_b);
    let tx_del12 = apply_deletion(&tx_inc, 200, 12);

    let (mut r1, mut r2) = simulate_pe_reads(&mut rng, &tx_inc, 800, 100, 180, 220, true, 0.0, b'I');
    for tx in [&tx_alt_skip, &tx_del12] {
        let (a1, a2) = simulate_pe_reads(&mut rng, tx, 400, 100, 180, 220, true, 0.0, b'I');
        r1.extend(a1);
        r2.extend(a2);
    }

    let r1_p = dir.path().join("r1.fq");
    let r2_p = dir.path().join("r2.fq");
    write_fastq(&r1_p, &r1, "det").unwrap();
    write_fastq(&r2_p, &r2, "det").unwrap();

    let run_in_pool = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| {
            let mut pcfg = ProfileConfig {
                r1: r1_p.clone(),
                r2: Some(r2_p.clone()),
                chunk_size: 256, // force multiple parallel chunks across threads!
                ..ProfileConfig::default()
            };
            pcfg.align.strand_mode = StrandMode::ReverseRF;
            let prof = run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg)
                .unwrap();
            let vars = call_variants(
                &idx,
                &prof,
                None,
                None,
                Some(&orf),
                None,
                None,
                &VariantCallConfig::default(),
            );
            let ase = call_ase(&idx, &prof, None, None, &AseConfig::default());
            let cis = call_cis_splice_variants(&idx, &prof, &CisSpliceConfig::default());
            let cnv = call_cnv_and_amplicons(
                &idx,
                &prof,
                Some(&ase),
                None,
                None,
                None,
                &CnvConfig::default(),
            );
            (prof, vars, ase, cis, cnv)
        })
    };

    let (p1, v1, a1, c1, n1) = run_in_pool(1);
    let (p4, v4, a4, c4, n4) = run_in_pool(4);

    assert_eq!(p1.total_reads, p4.total_reads);
    assert_eq!(p1.mapped_reads, p4.mapped_reads);
    assert_eq!(p1.variant_pass_reads, p4.variant_pass_reads);
    assert_eq!(v1.len(), v4.len(), "variant count must match identically between -t 1 and -t 4");
    for (x, y) in v1.iter().zip(v4.iter()) {
        assert_eq!((x.chrom_id, x.pos, &x.ref_seq, &x.alt_seq), (y.chrom_id, y.pos, &y.ref_seq, &y.alt_seq));
        assert_eq!((x.dp, x.alt_count, &x.filters), (y.dp, y.alt_count, &y.filters));
        assert_eq!(x.qual.to_bits(), y.qual.to_bits());
    }
    assert_eq!(a1.snps.len(), a4.snps.len());
    for (x, y) in a1.snps.iter().zip(a4.snps.iter()) {
        assert_eq!((x.pos, x.ref_count, x.alt_count), (y.pos, y.ref_count, y.alt_count));
        assert_eq!(x.pvalue.to_bits(), y.pvalue.to_bits());
    }
    assert_eq!(c1.len(), c4.len());
    for (x, y) in c1.iter().zip(c4.iter()) {
        assert_eq!((x.pos, x.ref_j1, x.alt_j1, x.ref_j2, x.alt_j2), (y.pos, y.ref_j1, y.alt_j1, y.ref_j2, y.alt_j2));
    }
    assert_eq!(n1.segments.len(), n4.segments.len());
}

#[test]
fn phase4_long_flt3_itd_clip_consensus_and_splice_flank_rescue() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_0402);
    let mut chr1 = rng.random_dna(5000);
    // Ensure canonical `GT` donor immediately after Exon 1 (1-based 1501..1502 -> 0-based 1500..1502)
    chr1[1500] = b'G';
    chr1[1501] = b'T';
    let fa = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
    let gtf = "\
chr1\tsim\texon\t501\t1500\t.\t+\t.\tgene_id \"G_FLT3\"; transcript_id \"T_FLT3\"; gene_name \"FLT3\";\n\
chr1\tsim\texon\t2501\t3200\t.\t+\t.\tgene_id \"G_FLT3\"; transcript_id \"T_FLT3\"; gene_name \"FLT3\";\n";

    let (idx, _) = build_lidx(dir.path(), &fa, gtf);
    let decoy_mask = DecoyNodeMask::build(&idx);

    let wt_e1 = &chr1[500..1500]; // 1000 bp exon 1
    // 1. Construct a 66 bp FLT3-ITD tandem duplication of wt_e1[434..500] inserted right at offset 500!
    // (66 bp far exceeds the +-40 bp Gotoh indel band -> MUST be caught by clip-consensus rescue!)
    let mut itd_e1 = Vec::with_capacity(wt_e1.len() + 66);
    itd_e1.extend_from_slice(&wt_e1[..500]);
    itd_e1.extend_from_slice(&wt_e1[434..500]); // 66 bp tandem duplication!
    itd_e1.extend_from_slice(&wt_e1[500..]);

    // 2. Construct retained-intron / read-through sequence past Exon 1 donor (offset 1000 -> genomic 1501)
    // carrying a canonical `+1 G>A` splice-donor mutation (`GT -> AT`)!
    let mut ri_mut = chr1[500..1535].to_vec(); // 1000 bp exon 1 + 35 bp intron
    ri_mut[1000] = b'A'; // canonical donor +1 G -> A!

    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    let q = vec![b'I'; 100];

    // Background WT reads across exon 1
    let (w1, w2) = simulate_pe_reads(&mut rng, wt_e1, 300, 100, 180, 220, false, 0.0, b'I');
    r1.extend(w1);
    r2.extend(w2);

    // Reads spanning the 66 bp ITD breakpoint (right-clipped at CSG 500 with 25-35 bp of duplicated tail!)
    for i in 0..40usize {
        let start = 425 + (i % 12); // aligned 63..75 bp in [425..500], then 25..37 bp right-clip into ITD copy!
        let s1 = itd_e1[start..start + 100].to_vec();
        let m2_end = (start + 220).min(itd_e1.len());
        let s2 = revcomp(&itd_e1[m2_end - 100..m2_end]);
        r1.push((s1, q.clone()));
        r2.push((s2, q.clone()));
    }

    // Reads crossing Exon 1 boundary into the mutated `+1 G>A` intron (right-clipped at CSG 1000!)
    // On ForwardFR library, R1 is upstream 5' mate (sense) and R2 is downstream 3' mate (revcomp) crossing the donor!
    for i in 0..25usize {
        let start = 920 + (i % 10); // R2 aligns 71..80 bp in exon 1, then 20..29 bp right-clip into intron!
        let s1 = ri_mut[start - 80..start + 20].to_vec();
        let s2 = revcomp(&ri_mut[start..start + 100]);
        r1.push((s1, q.clone()));
        r2.push((s2, q.clone()));
    }

    let r1_p = dir.path().join("itd_r1.fq");
    let r2_p = dir.path().join("itd_r2.fq");
    write_fastq(&r1_p, &r1, "itd").unwrap();
    write_fastq(&r2_p, &r2, "itd").unwrap();

    let mut pcfg = ProfileConfig {
        r1: r1_p,
        r2: Some(r2_p),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;
    let prof = run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg).unwrap();

    // Verify 66 bp FLT3-ITD is automatically rescued and emitted as PASS by `call_variants`!
    let calls = call_variants(&idx, &prof, None, None, None, None, None, &VariantCallConfig::default());
    let itd_hit = calls
        .iter()
        .find(|c| c.is_indel && c.is_pass() && c.alt_seq.len() == 67 && c.ref_seq.len() == 1)
        .unwrap_or_else(|| {
            panic!(
                "expected 66 bp FLT3-ITD PASS insertion! Got indels: {:#?}",
                calls.iter().filter(|c| c.is_indel).collect::<Vec<_>>()
            )
        });
    assert!(itd_hit.alt_count >= 10, "expected >= 10 clipped reads supporting 66 bp ITD");

    // Verify `±20 bp` canonical splice-donor `+1 G>A` mutation recovery via `call_splice_flank_mutations`!
    let flank_site = SpliceFlankSite {
        gene_id: 0,
        chrom_id: 0,
        boundary_csg_pos: 1000,
        is_donor: true,
        intron_base1_gpos: 1501,
        is_pos_strand: true,
        outward_intron_ref: chr1[1500..1520].to_vec(),
    };
    let sf_calls = call_splice_flank_mutations(&prof.clip_clusters, &[flank_site], 4, 3);
    let donor_mut = sf_calls
        .iter()
        .find(|c| c.pos == 1501 && c.ref_base == b'G' && c.alt_base == b'A')
        .unwrap_or_else(|| panic!("expected canonical +1 G>A donor mutation, got {sf_calls:#?}"));
    assert_eq!(donor_mut.intron_offset, 1);
    assert!(donor_mut.is_canonical_gt_ag);
}

#[test]
fn phase4_fp_filters_clustered_indel_adar_and_noncoding_orf() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_0403);
    let mut chr1 = rng.random_dna(5000);
    // Ensure A at 1200 and 1260 (60 bp apart) for ADAR1 A>G editing cluster test
    chr1[1199] = b'A';
    chr1[1259] = b'A';
    // Ensure clean ATG start codon at 2100 (exon 1 of coding gene: 2001..2400)
    chr1[2099] = b'A';
    chr1[2100] = b'T';
    chr1[2101] = b'G';
    let fa = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
    let gtf = "\
chr1\tsim\texon\t1001\t1500\t.\t+\t.\tgene_id \"G_NC\"; transcript_id \"T_NC\"; gene_name \"LINC1\"; transcript_type \"lncRNA\";\n\
chr1\tsim\texon\t2001\t2400\t.\t+\t.\tgene_id \"G_COD\"; transcript_id \"T_COD\"; gene_name \"COD1\"; transcript_type \"protein_coding\";\n\
chr1\tsim\tCDS\t2100\t2400\t.\t+\t0\tgene_id \"G_COD\"; transcript_id \"T_COD\"; gene_name \"COD1\"; transcript_type \"protein_coding\";\n\
chr1\tsim\texon\t3001\t3400\t.\t+\t.\tgene_id \"G_COD\"; transcript_id \"T_COD\"; gene_name \"COD1\"; transcript_type \"protein_coding\";\n\
chr1\tsim\tCDS\t3001\t3300\t.\t+\t0\tgene_id \"G_COD\"; transcript_id \"T_COD\"; gene_name \"COD1\"; transcript_type \"protein_coding\";\n";

    let (idx, gtf_p) = build_lidx(dir.path(), &fa, gtf);
    let orf = OrfAnnotator::from_gtf(&gtf_p, &idx).unwrap();

    // 1. ORF NonCoding vs SpliceRegion check:
    // - Inside lncRNA intron/exon -> MUST be NonCoding (never SpliceRegion!)
    let nc_ann = orf.annotate_variant(0, 1200, b"A", b"G");
    assert_eq!(nc_ann.consequence, CodingConsequence::NonCoding);
    // - Coding intron 2 bp past exon 1 end (pos 2402) -> MUST be SpliceSiteCanonical!
    let sp_ann = orf.annotate_variant(0, 2402, b"G", b"A");
    assert_eq!(sp_ann.consequence, CodingConsequence::SpliceSiteCanonical);
    // - Coding deep intron 200 bp past exon 1 end (pos 2600) -> MUST be Intronic (NOT SpliceRegion!)
    let deep_intron_ann = orf.annotate_variant(0, 2600, b"G", b"A");
    assert_eq!(deep_intron_ann.consequence, CodingConsequence::Intronic);

    // 2. Construct synthetic ProfileResult with:
    //    - 2 clustered ADAR1 A>G editing sites 60 bp apart (1200 & 1260) -> MUST get `RNA_EDIT_CLUSTER`!
    //    - 2 clustered indels 4 bp apart with equal 6-read support (2150 & 2154) -> MUST get `CLUSTERED_INDEL`!
    //    - 1 isolated clean indel (2250, 20/40 reads) -> MUST remain `PASS`!
    let depth_store = GeneDepthStore::new(&idx);
    for off in 0..500usize {
        for _ in 0..40 {
            depth_store.add_csg_interval(0, off, off + 1);
            depth_store.add_csg_interval(1, off, off + 1);
        }
    }

    let mut allele_obs: FxHashMap<u64, AlleleObs> = FxHashMap::default();
    let g_code = encode_base_2bit(b'G').unwrap() as usize;
    for pos in [1200u32, 1260u32] {
        let mut obs = AlleleObs {
            ref_base: b'A',
            ..Default::default()
        };
        obs.alt_cnt[g_code] = 12;
        obs.alt_fwd[g_code] = 6;
        obs.alt_rev[g_code] = 6;
        obs.alt_bq_sum[g_code] = 12 * 35;
        obs.alt_end_dist_sum[g_code] = 12 * 30;
        let mut st = UniqueStartTracker::default();
        for h in 1..=8 {
            st.record(h);
        }
        obs.alt_starts[g_code] = st;
        allele_obs.insert(pack_genomic_key(0, pos), obs);
    }

    let make_indel_obs = |cnt: u32| {
        let mut st = UniqueStartTracker::default();
        for h in 1..=cnt.min(10) {
            st.record(h);
        }
        IndelObs {
            alt_cnt: cnt,
            alt_fwd: cnt / 2,
            alt_rev: cnt - cnt / 2,
            alt_bq_sum: cnt * 35,
            alt_end_dist_sum: cnt * 25,
            alt_starts: st,
            homopolymer_len: 1,
            overlapping_gene_obs: 0,
        }
    };
    let mut indel_obs: FxHashMap<IndelKey, IndelObs> = FxHashMap::default();
    indel_obs.insert(
        IndelKey { chrom_id: 0, pos: 2150, ref_seq: "CA".into(), alt_seq: "C".into() },
        make_indel_obs(6),
    );
    indel_obs.insert(
        IndelKey { chrom_id: 0, pos: 2154, ref_seq: "G".into(), alt_seq: "GT".into() },
        make_indel_obs(6),
    );
    indel_obs.insert(
        IndelKey { chrom_id: 0, pos: 2250, ref_seq: "CGTA".into(), alt_seq: "C".into() },
        make_indel_obs(20),
    );

    let prof = ProfileResult {
        total_reads: 1000,
        mapped_reads: 1000,
        variant_pass_reads: 1000,
        paralog_filtered_reads: 0,
        decoy_filtered_reads: 0,
        xspecies_filtered_reads: 0,
        overlapping_gene_tie_reads: 0,
        resolved_strand_mode: StrandMode::ForwardFR,
        mean_read_len: 100.0,
        mean_frag_len: Some(200.0),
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
            tx_counts: vec![100.0; idx.transcripts().len()],
            tx_tpm: vec![50.0; idx.transcripts().len()],
            gene_counts: vec![100.0; idx.genes().len()],
            gene_tpm: vec![50.0; idx.genes().len()],
            tx_eff_len: vec![400.0; idx.transcripts().len()],
            num_components: 0,
            total_iters: 0,
        },
    };

    let calls = call_variants(&idx, &prof, None, None, Some(&orf), None, None, &VariantCallConfig::default());
    let adar1 = calls.iter().find(|c| c.pos == 1200).expect("missing 1200");
    assert!(adar1.filters.contains(&"RNA_EDIT_CLUSTER"), "ADAR1 A>G cluster must be flagged: {:?}", adar1.filters);

    let ci1 = calls.iter().find(|c| c.pos == 2150).expect("missing 2150");
    let ci2 = calls.iter().find(|c| c.pos == 2154).expect("missing 2154");
    assert!(ci1.filters.contains(&"CLUSTERED_INDEL"), "2150 must get CLUSTERED_INDEL");
    assert!(ci2.filters.contains(&"CLUSTERED_INDEL"), "2154 must get CLUSTERED_INDEL");

    let clean = calls.iter().find(|c| c.pos == 2250).expect("missing 2250");
    assert!(clean.is_pass(), "isolated 20/40 indel must remain PASS, got {:?}", clean.filters);
}

#[test]
fn phase4_flt3_itd_with_non_templated_spacer_and_lann_splice_flanks_e2e() {
    use loris_core::lann::{bind_lann_to_lidx, build_lann_from_files, BuildDbConfig, MmapAnn};

    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_0404);
    let mut chr1 = rng.random_dna(5000);
    // Exon 1: 501..1500, Intron 1: 1501..2500 (`GT` at 1501..1502, `AG` at 2499..2500), Exon 2: 2501..3500
    chr1[1500] = b'G';
    chr1[1501] = b'T';
    chr1[2498] = b'A';
    chr1[2499] = b'G';

    let fa_str = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
    let gtf_str = "\
chr1\tsim\texon\t501\t1500\t.\t+\t.\tgene_id \"G_FLT3\"; transcript_id \"T_FLT3\"; gene_name \"FLT3\";\n\
chr1\tsim\texon\t2501\t3500\t.\t+\t.\tgene_id \"G_FLT3\"; transcript_id \"T_FLT3\"; gene_name \"FLT3\";\n";

    let fa_p = dir.path().join("ref.fa");
    let gtf_p = dir.path().join("ref.gtf");
    let lidx_p = dir.path().join("ref.lidx");
    std::fs::write(&fa_p, &fa_str).unwrap();
    std::fs::write(&gtf_p, gtf_str).unwrap();
    let mut icfg = variant_grade_index_config();
    icfg.minimizer_k = 13;
    icfg.minimizer_w = 5;
    build_variant_index(&fa_p, &gtf_p, &lidx_p, &icfg).unwrap();

    // Build `.lann v1` with `--index` + `--fasta` -> automatically populates `SpliceFlanks`!
    let lann_p = dir.path().join("flanks.lann");
    let stats = build_lann_from_files(
        &lann_p,
        &BuildDbConfig {
            lidx_path: Some(lidx_p.clone()),
            fasta_path: Some(fa_p),
            include_builtin_grch38_masks: false,
            ..BuildDbConfig::default()
        },
    )
    .unwrap();
    assert!(
        stats.num_splice_flanks >= 2,
        "expected >= 2 extracted splice flanks (donor + acceptor), got {}",
        stats.num_splice_flanks
    );

    let idx = MmapIndex::open(&lidx_p).unwrap();
    let decoy_mask = DecoyNodeMask::build(&idx);
    let ann = MmapAnn::open(&lann_p).unwrap();
    let binding = bind_lann_to_lidx(&ann, &idx).unwrap();
    let orf = OrfAnnotator::from_gtf(&gtf_p, &idx).unwrap();

    let wt_e1 = &chr1[500..1500];
    let wt_e2 = &chr1[2500..3500];
    let mut wt_tx = Vec::new();
    wt_tx.extend_from_slice(wt_e1);
    wt_tx.extend_from_slice(wt_e2);

    // 1. Clinical FLT3-ITD with a 6 bp non-templated spacer (`CGTACG`) + 60 bp tandem duplication = 66 bp insertion!
    let spacer = b"CGTACG";
    let mut itd_e1 = Vec::new();
    itd_e1.extend_from_slice(&wt_e1[..500]);
    itd_e1.extend_from_slice(spacer);
    itd_e1.extend_from_slice(&wt_e1[440..500]); // 60 bp tandem copy after 6 bp spacer!
    itd_e1.extend_from_slice(&wt_e1[500..]);

    // 2. Retained-intron donor (+1 G>A) & acceptor (-2 A>G) mutated sequences
    let mut ri_donor = chr1[500..1535].to_vec();
    ri_donor[1000] = b'A'; // genomic 1501 G -> A (+1 donor)
    let mut ri_acc = chr1[2465..3500].to_vec();
    ri_acc[33] = b'G'; // genomic 2499 A -> G (-2 acceptor)

    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    let q = vec![b'I'; 100];

    let (w1, w2) = simulate_pe_reads(&mut rng, &wt_tx, 350, 100, 180, 220, false, 0.0, b'I');
    r1.extend(w1);
    r2.extend(w2);

    // Mid-read 50/50 split ITD reads (start in 446..456 -> ~45..54 bp WT + 46..55 bp spacer+ITD -> forces Unmapped clip rescue!)
    for i in 0..35usize {
        let start = 446 + (i % 10);
        let s1 = itd_e1[start..start + 100].to_vec();
        let s2_end = (start + 220).min(itd_e1.len());
        let s2 = revcomp(&itd_e1[s2_end - 100..s2_end]);
        r1.push((s1, q.clone()));
        r2.push((s2, q.clone()));
    }

    // Donor +1 G>A soft-clipped reads (R2 extends into intron 1)
    for i in 0..25usize {
        let start = 920 + (i % 8);
        r1.push((ri_donor[start - 80..start + 20].to_vec(), q.clone()));
        r2.push((revcomp(&ri_donor[start..start + 100]), q.clone()));
    }

    // Acceptor -2 A>G soft-clipped reads (R1 starts 20..27 bp upstream of exon 2 inside intron 1!)
    for i in 0..25usize {
        let off = 8 + (i % 8); // 27..20 bp of intron before exon 2 at index 35!
        r1.push((ri_acc[off..off + 100].to_vec(), q.clone()));
        r2.push((revcomp(&ri_acc[off + 80..off + 180]), q.clone()));
    }

    let r1_p = dir.path().join("r1.fq");
    let r2_p = dir.path().join("r2.fq");
    write_fastq(&r1_p, &r1, "e2e").unwrap();
    write_fastq(&r2_p, &r2, "e2e").unwrap();

    let mut pcfg = ProfileConfig {
        r1: r1_p,
        r2: Some(r2_p),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;
    let prof = run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg).unwrap();

    // Run full `call_variants` with `.lann` `SpliceFlanks` -> MUST recover ALL THREE automatically as PASS!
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

    // 1. 66 bp spacer+duplication FLT3-ITD
    let itd = calls
        .iter()
        .find(|c| c.is_indel && c.is_pass() && c.alt_seq.len() == 67 && c.ref_seq.len() == 1)
        .unwrap_or_else(|| {
            panic!(
                "expected 66 bp spacer+ITD PASS call via mid-read unmapped clip rescue! Indels: {:#?}",
                calls.iter().filter(|c| c.is_indel).collect::<Vec<_>>()
            )
        });
    // Verify applying the left-normalized VCF call to `wt_e1` reproduces `itd_e1` byte-for-byte
    // (preserving the exact 6 bp non-templated spacer between the two tandem copies!).
    let rel_pos = (itd.pos as usize) - 501; // 0-based offset inside `wt_e1 = chr1[500..1500]`
    assert_eq!(
        &wt_e1[rel_pos..rel_pos + itd.ref_seq.len()],
        itd.ref_seq.as_bytes()
    );
    let mut reconstructed = Vec::with_capacity(itd_e1.len());
    reconstructed.extend_from_slice(&wt_e1[..rel_pos]);
    reconstructed.extend_from_slice(itd.alt_seq.as_bytes());
    reconstructed.extend_from_slice(&wt_e1[rel_pos + itd.ref_seq.len()..]);
    assert_eq!(
        reconstructed, itd_e1,
        "applying left-normalized ITD call ({}:{} {}->{}) to wt_e1 must reproduce itd_e1 with 6 bp spacer between tandem copies",
        itd.chrom, itd.pos, itd.ref_seq, itd.alt_seq
    );

    // 2. Canonical +1 G>A splice-donor mutation (pos 1501)
    let donor = calls
        .iter()
        .find(|c| c.pos == 1501 && c.ref_seq == "G" && c.alt_seq == "A" && c.is_pass())
        .unwrap_or_else(|| panic!("expected PASS canonical +1 donor G>A at 1501! Calls: {calls:#?}"));
    assert_eq!(donor.orf.consequence, CodingConsequence::SpliceRegion);

    // 3. Canonical -2 A>G splice-acceptor mutation (pos 2499)
    let acc = calls
        .iter()
        .find(|c| c.pos == 2499 && c.ref_seq == "A" && c.alt_seq == "G" && c.is_pass())
        .unwrap_or_else(|| panic!("expected PASS canonical -2 acceptor A>G at 2499! Calls: {calls:#?}"));
    assert_eq!(acc.orf.consequence, CodingConsequence::SpliceRegion);
}

#[test]
fn phase4_sex_qc_falls_back_to_non_par_chrx_when_db_has_no_chrx_fp_snps() {
    use loris_core::fingerprint::infer_genetic_sex;
    use loris_core::lann::{build_lann_from_files, BuildDbConfig, MmapAnn};

    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_0406);
    // Build a small chrX `.lidx` with a single exon placed inside non-PAR chrX coordinates:
    // Note: `.lidx` indexes sequence from 1..N, so create a 4 Mb chrX? Even simpler: verify
    // `chrX` coordinates in `3_000_000..3_005_000` by writing a 3.005 Mb chrX FASTA (takes ~20 ms!).
    let mut chrx = vec![b'A'; 3_010_000];
    let ex_dna = rng.random_dna(5_000);
    chrx[3_000_000..3_005_000].copy_from_slice(&ex_dna);
    let fa_str = format!(">chrX\n{}\n", std::str::from_utf8(&chrx).unwrap());
    let gtf_str = "chrX\tsim\texon\t3000001\t3005000\t.\t+\t.\tgene_id \"GX\"; transcript_id \"TX\"; gene_name \"ATRX\";\n";
    let (idx, _) = build_lidx(dir.path(), &fa_str, gtf_str);

    // Build an autosome-only `.lann` (0 chrX FP SNPs!)
    let gt_p = dir.path().join("auto_only.tsv");
    std::fs::write(&gt_p, "chrom\tpos\tref\talt\tACH-1\nchr1\t1000\tA\tG\t1\n").unwrap();
    let lann_p = dir.path().join("auto_only.lann");
    build_lann_from_files(
        &lann_p,
        &BuildDbConfig {
            cell_lines_gt_path: Some(gt_p),
            include_builtin_grch38_masks: false,
            ..BuildDbConfig::default()
        },
    )
    .unwrap();
    let ann = MmapAnn::open(&lann_p).unwrap();

    let build_prof = |is_female_het: bool| -> ProfileResult {
        let depth_store = GeneDepthStore::new(&idx);
        let mut allele_obs: FxHashMap<u64, AlleleObs> = FxHashMap::default();
        let seq = idx.gene_seq(0);
        // 30 well-spaced non-PAR chrX sites (150 bp apart -> zero clustering!)
        for i in 0..30usize {
            let off = 100 + i * 150;
            let pos = 3_000_001 + (off as u32);
            let ref_b = seq[off];
            let alt_b = match ref_b {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
            let alt_code = encode_base_2bit(alt_b).unwrap() as usize;
            let dp = 40u32;
            for _ in 0..dp {
                depth_store.add_csg_interval(0, off, off + 1);
            }
            let alt_cnt = if is_female_het && i % 2 == 0 { 20 } else { 40 };
            let mut obs = AlleleObs {
                ref_base: ref_b,
                ..Default::default()
            };
            obs.alt_cnt[alt_code] = alt_cnt;
            obs.alt_fwd[alt_code] = alt_cnt / 2;
            obs.alt_rev[alt_code] = alt_cnt - alt_cnt / 2;
            obs.alt_bq_sum[alt_code] = alt_cnt * 35;
            obs.alt_end_dist_sum[alt_code] = alt_cnt * 30;
            let mut st = UniqueStartTracker::default();
            for h in 1..=8 {
                st.record(h);
            }
            obs.alt_starts[alt_code] = st;
            allele_obs.insert(pack_genomic_key(0, pos), obs);
        }
        ProfileResult {
            total_reads: 1000,
            mapped_reads: 1000,
            variant_pass_reads: 1000,
            paralog_filtered_reads: 0,
            decoy_filtered_reads: 0,
            xspecies_filtered_reads: 0,
            overlapping_gene_tie_reads: 0,
            resolved_strand_mode: StrandMode::ForwardFR,
            mean_read_len: 100.0,
            mean_frag_len: Some(200.0),
            elapsed_secs: 0.01,
            allele_obs,
            indel_obs: Default::default(),
            jnc_reach: Default::default(),
            cis_alt_jnc: Default::default(),
            cis_ref_jnc: Default::default(),
            wasp_counts: Default::default(),
            clip_clusters: Default::default(),
            fp_counts: vec![Default::default(); ann.fp_snps().len()],
            microbial: Default::default(),
            fusions: Default::default(),
            depths: depth_store.finalize_depths(),
            vbem: langur_core::quant::VbemResult {
                tx_counts: vec![100.0; idx.transcripts().len()],
                tx_tpm: vec![50.0; idx.transcripts().len()],
                gene_counts: vec![100.0; idx.genes().len()],
                gene_tpm: vec![50.0; idx.genes().len()],
                tx_eff_len: vec![500.0; idx.transcripts().len()],
                num_components: 0,
                total_iters: 0,
            },
        }
    };

    // Case 1: XIST-silenced XX female with autosome-only `.lann` -> MUST fall back and call `XX_Female`!
    let sex_f = infer_genetic_sex(&idx, &build_prof(true), Some(&ann));
    assert_eq!(sex_f.inferred_sex, "XX_Female", "expected XX_Female fallback, got {sex_f:?}");
    assert_eq!(sex_f.chrx_covered_snps, 30);
    assert_eq!(sex_f.chrx_het_snps, 15);

    // Case 2: Male LOY / XO (0% non-PAR chrX het) with autosome-only `.lann` -> MUST call `XO_or_LOY`!
    let sex_loy = infer_genetic_sex(&idx, &build_prof(false), Some(&ann));
    assert_eq!(sex_loy.inferred_sex, "XO_or_LOY", "expected XO_or_LOY fallback, got {sex_loy:?}");
    assert_eq!(sex_loy.chrx_covered_snps, 30);
    assert_eq!(sex_loy.chrx_het_snps, 0);
}

#[test]
fn phase4_microbial_mycoplasma_viral_and_cross_species_detection() {
    use loris_core::lann::{build_lann_from_files, BuildDbConfig, MmapAnn};
    use loris_core::microbial::{summarize_microbial, MicrobialScreenIndex};
    use loris_core::pileup::run_single_pass_profile_with_screen;

    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_0511);

    // 1. Synthetic human genome + 1 expressed gene
    let human_chr = rng.random_dna(4000);
    let human_fa_path = dir.path().join("human.fa");
    let fa_str = format!(">chr1\n{}\n", std::str::from_utf8(&human_chr).unwrap());
    std::fs::write(&human_fa_path, &fa_str).unwrap();
    let gtf_str = "chr1\tsim\texon\t501\t2500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"ACTB\";\n";
    let (idx, _gtf_p) = build_lidx(dir.path(), &fa_str, gtf_str);
    let lidx_path = dir.path().join("ref.lidx");
    let decoy_mask = DecoyNodeMask::build(&idx);

    // 2. Synthetic contaminant genomes:
    //    - Mycoplasma_hyorhinis (includes a 250 bp human homologous stretch to verify human subtraction + 10 kb unique + 2 kb conserved)
    //    - Mycoplasma_arginini (shares the 2 kb conserved region -> tests intra-category LCA!)
    //    - HPV18 (Virus, 6 kb)
    //    - Mus_musculus (CrossSpecies, 65 kb -> >= 5,000 unique k-mers for broad cross-species call)
    //    - Drosophila_melanogaster (CrossSpecies, 65 kb)
    let shared_myco = rng.random_dna(2000);
    let mut hyo_seq = rng.random_dna(10_000);
    hyo_seq.extend_from_slice(&shared_myco);
    // Embed an exact 250 bp slice of human exon inside M. hyorhinis to verify human subtraction!
    hyo_seq.extend_from_slice(&human_chr[800..1050]);
    let mut arg_seq = rng.random_dna(8_000);
    arg_seq.extend_from_slice(&shared_myco);
    let hpv18_seq = rng.random_dna(6_000);
    let mouse_seq = rng.random_dna(65_000);
    let dros_seq = rng.random_dna(65_000);

    let write_fa = |name: &str, seq: &[u8]| {
        let p = dir.path().join(name);
        std::fs::write(&p, format!(">{name}\n{}\n", std::str::from_utf8(seq).unwrap())).unwrap();
        p
    };
    let p_hyo = write_fa("m_hyorhinis.fa", &hyo_seq);
    let p_arg = write_fa("m_arginini.fa", &arg_seq);
    let p_hpv = write_fa("hpv18.fa", &hpv18_seq);
    let p_mus = write_fa("mus.fa", &mouse_seq);
    let p_dros = write_fa("dros.fa", &dros_seq);

    let manifest_p = dir.path().join("microbial_manifest.tsv");
    std::fs::write(
        &manifest_p,
        format!(
            "Name\tCategory\tAccession\tFasta_Path\n\
             Mycoplasma_hyorhinis\tMycoplasma\tGCF_HYO\t{}\n\
             Mycoplasma_arginini\tMycoplasma\tGCF_ARG\t{}\n\
             HPV18\tVirus\tNC_001357\t{}\n\
             Mus_musculus\tCrossSpecies\tGRCm39\t{}\n\
             Drosophila_melanogaster\tCrossSpecies\tBDGP6\t{}\n",
            p_hyo.display(),
            p_arg.display(),
            p_hpv.display(),
            p_mus.display(),
            p_dros.display(),
        ),
    )
    .unwrap();

    let lann_p = dir.path().join("micro.lann");
    let stats = build_lann_from_files(
        &lann_p,
        &BuildDbConfig {
            lidx_path: Some(lidx_path),
            fasta_path: Some(human_fa_path),
            microbial_manifest_path: Some(manifest_p),
            include_builtin_grch38_masks: false,
            ..BuildDbConfig::default()
        },
    )
    .unwrap();
    assert_eq!(stats.num_microbial_taxa, 5);
    assert!(stats.num_microbial_kmers > 2_000, "expected thousands of indexed k-mers");
    assert!(
        stats.num_microbial_kmers_subtracted_human >= 10,
        "embedded human exon must be subtracted during build-db! got {}",
        stats.num_microbial_kmers_subtracted_human
    );

    let ann = MmapAnn::open(&lann_p).unwrap();
    let screen = MicrobialScreenIndex::from_ann(Some(&ann));
    assert!(!screen.is_empty());
    assert_eq!(screen.num_taxa(), 5);

    let mut make_pe_reads = |src: &[u8], n: usize, out_r1: &mut Vec<Vec<u8>>, out_r2: &mut Vec<Vec<u8>>| {
        let max_s = src.len().saturating_sub(240).max(1);
        for _ in 0..n {
            let s = (rng.next_u64() as usize) % max_s;
            out_r1.push(src[s..s + 100].to_vec());
            out_r2.push(revcomp(&src[s + 120..s + 220]));
        }
    };

    // Case A: Clean human library (+ unmapped poly-A/low-complexity junk reads)
    let mut clean_r1 = Vec::new();
    let mut clean_r2 = Vec::new();
    make_pe_reads(&human_chr[500..2500], 600, &mut clean_r1, &mut clean_r2);
    // Add unmapped human intronic & poly-A reads (must NOT trigger any contaminant!)
    make_pe_reads(&human_chr[2600..3900], 200, &mut clean_r1, &mut clean_r2);
    for _ in 0..100 {
        clean_r1.push(vec![b'A'; 100]);
        clean_r2.push(vec![b'T'; 100]);
    }
    let cr1 = dir.path().join("clean_r1.fq");
    let cr2 = dir.path().join("clean_r2.fq");
    let write_pe = |p1: &std::path::Path, p2: &std::path::Path, r1: &[Vec<u8>], r2: &[Vec<u8>]| {
        let q1: Vec<(Vec<u8>, Vec<u8>)> = r1.iter().map(|s| (s.clone(), vec![b'I'; s.len()])).collect();
        let q2: Vec<(Vec<u8>, Vec<u8>)> = r2.iter().map(|s| (s.clone(), vec![b'I'; s.len()])).collect();
        write_fastq(p1, &q1, "r").unwrap();
        write_fastq(p2, &q2, "r").unwrap();
    };
    write_pe(&cr1, &cr2, &clean_r1, &clean_r2);

    let mut pcfg_clean = ProfileConfig {
        r1: cr1,
        r2: Some(cr2),
        ..ProfileConfig::default()
    };
    pcfg_clean.align.strand_mode = StrandMode::ForwardFR;
    let prof_clean = run_single_pass_profile_with_screen(
        &idx,
        &decoy_mask,
        &TrackedSiteIndex::empty(),
        Some(&screen),
        &pcfg_clean,
    )
    .unwrap();
    let rep_clean = summarize_microbial(&ann, &prof_clean.microbial, prof_clean.total_reads);
    assert_eq!(rep_clean.mycoplasma_status, "Clean");
    assert_eq!(rep_clean.mycoplasma_reads, 0);
    assert_eq!(rep_clean.viral_hits_summary, "None");
    assert_eq!(rep_clean.cross_species_hits_summary, "None");

    // Case B: Spiked contaminated library (M. hyorhinis + conserved myco + HPV18 + Mouse + Drosophila)
    let mut contam_r1 = clean_r1;
    let mut contam_r2 = clean_r2;
    make_pe_reads(&hyo_seq[0..9500], 180, &mut contam_r1, &mut contam_r2);
    make_pe_reads(&shared_myco, 40, &mut contam_r1, &mut contam_r2);
    make_pe_reads(&hpv18_seq, 60, &mut contam_r1, &mut contam_r2);
    make_pe_reads(&mouse_seq, 700, &mut contam_r1, &mut contam_r2);
    make_pe_reads(&dros_seq, 700, &mut contam_r1, &mut contam_r2);

    let xr1 = dir.path().join("contam_r1.fq");
    let xr2 = dir.path().join("contam_r2.fq");
    write_pe(&xr1, &xr2, &contam_r1, &contam_r2);

    let mut pcfg_contam = ProfileConfig {
        r1: xr1,
        r2: Some(xr2),
        ..ProfileConfig::default()
    };
    pcfg_contam.align.strand_mode = StrandMode::ForwardFR;
    let prof_contam = run_single_pass_profile_with_screen(
        &idx,
        &decoy_mask,
        &TrackedSiteIndex::empty(),
        Some(&screen),
        &pcfg_contam,
    )
    .unwrap();
    let rep_contam = summarize_microbial(&ann, &prof_contam.microbial, prof_contam.total_reads);
    assert_eq!(
        rep_contam.mycoplasma_status, "Contaminated",
        "expected Contaminated, got {rep_contam:?}"
    );
    assert_eq!(rep_contam.top_mycoplasma_species, "Mycoplasma_hyorhinis");
    assert!(
        rep_contam.mycoplasma_reads >= 200 && rep_contam.mycoplasma_unique_kmers >= 300,
        "expected strong Mycoplasma read & breadth support, got {rep_contam:?}"
    );
    assert!(
        rep_contam.viral_hits_summary.contains("HPV18("),
        "expected HPV18 detection, got {}",
        rep_contam.viral_hits_summary
    );
    assert!(
        rep_contam.cross_species_hits_summary.contains("Mus_musculus:")
            && rep_contam
                .cross_species_hits_summary
                .contains("Drosophila_melanogaster:"),
        "expected both Mouse & Drosophila detection, got {}",
        rep_contam.cross_species_hits_summary
    );
}

#[test]
fn phase4_compare_resistant_vs_parental_acquired_expanded_lost_and_diff_ase() {
    use loris_core::compare::{compare_profiles, CompareConfig, CompareVariantClass};

    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_0519);

    // Build two genes on chr1:
    //  G1 (pos 501..2500): expressed in BOTH parental & resistant
    //    - pos 800:  Shared baseline germline het SNP (VAF ~0.50 in both)
    //    - pos 1050: Acquired resistance SNV (0% in parental -> 50% in resistant!)
    //    - pos 1300: Clonal expansion SNV (10% in parental -> 55% in resistant!)
    //    - pos 1550: Lost variant (50% in parental -> 0% in resistant!)
    //    - pos 1800: Differential ASE SNP (50% in parental -> 90% in resistant!)
    //  G2 (pos 3001..4500): silent in parental (0 reads), turned ON in resistant with a germline SNP at pos 3500
    //    -> MUST be classified `Control_Unexpressed` (NOT `Acquired`!)
    let chr1 = rng.random_dna(5000);
    let fa_str = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
    let gtf_str = "\
chr1\tsim\texon\t501\t2500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"EGFR\";\n\
chr1\tsim\texon\t3001\t4500\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"MET\";\n";
    let (idx, _gtf_p) = build_lidx(dir.path(), &fa_str, gtf_str);
    let decoy_mask = DecoyNodeMask::build(&idx);

    let alt_base = |b: u8| match b {
        b'A' => b'G',
        b'C' => b'T',
        b'G' => b'A',
        _ => b'C',
    };

    let g1_ref = chr1[500..2500].to_vec();
    let g2_ref = chr1[3000..4500].to_vec();

    // Mutate offsets inside G1 (1-based genomic pos = 501 + off)
    let make_g1 = |muts: &[(usize, u8)]| -> Vec<u8> {
        let mut s = g1_ref.clone();
        for &(pos1, b) in muts {
            s[pos1 - 501] = b;
        }
        s
    };
    let b800 = alt_base(chr1[799]);
    let b1050 = alt_base(chr1[1049]);
    let b1300 = alt_base(chr1[1299]);
    let b1550 = alt_base(chr1[1549]);
    let b1800 = alt_base(chr1[1799]);
    let b3500 = alt_base(chr1[3499]);

    let mut g2_alt = g2_ref.clone();
    g2_alt[3500 - 3001] = b3500;

    let mut sim_pe = |hap_weights: &[(&[u8], usize)], p1: &std::path::Path, p2: &std::path::Path| {
        let mut r1 = Vec::new();
        let mut r2 = Vec::new();
        for &(seq, n) in hap_weights {
            let max_s = seq.len().saturating_sub(240).max(1);
            for _ in 0..n {
                let s = (rng.next_u64() as usize) % max_s;
                r1.push((seq[s..s + 100].to_vec(), vec![b'I'; 100]));
                r2.push((revcomp(&seq[s + 120..s + 220]), vec![b'I'; 100]));
            }
        }
        write_fastq(p1, &r1, "r").unwrap();
        write_fastq(p2, &r2, "r").unwrap();
    };

    // Parental haplotypes:
    //  hapA (45%): ref + 800 + 1550 + 1800
    //  hapB (45%): ref
    //  hapC (10%): ref + 1300 (pre-existing minor subclone!)
    let par_a = make_g1(&[(800, b800), (1550, b1550), (1800, b1800)]);
    let par_b = g1_ref.clone();
    let par_c = make_g1(&[(1300, b1300)]);

    // Resistant haplotypes:
    //  hapA (50%): ref + 800 + 1050 (ACQUIRED!) + 1300 (EXPANDED!) + 1800 (ASE 90%!)
    //  hapB (40%): ref + 1800 (ASE 90%!)
    //  hapC (10%): ref + 1300 (total 1300 = 60%!)
    //  plus G2 expressed strongly (with SNP at 3500 -> Control_Unexpressed!)
    let res_a = make_g1(&[(800, b800), (1050, b1050), (1300, b1300), (1800, b1800)]);
    let res_b = make_g1(&[(1800, b1800)]);
    let res_c = make_g1(&[(1300, b1300)]);

    let par_r1 = dir.path().join("par_r1.fq");
    let par_r2 = dir.path().join("par_r2.fq");
    let res_r1 = dir.path().join("res_r1.fq");
    let res_r2 = dir.path().join("res_r2.fq");
    sim_pe(&[(&par_a, 450), (&par_b, 450), (&par_c, 100)], &par_r1, &par_r2);
    sim_pe(
        &[(&res_a, 500), (&res_b, 400), (&res_c, 100), (&g2_ref, 300), (&g2_alt, 300)],
        &res_r1,
        &res_r2,
    );

    let run_one = |r1: std::path::PathBuf, r2: std::path::PathBuf| {
        let mut pcfg = ProfileConfig {
            r1,
            r2: Some(r2),
            ..ProfileConfig::default()
        };
        pcfg.align.strand_mode = StrandMode::ForwardFR;
        run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg).unwrap()
    };

    let ctrl_prof = run_one(par_r1, par_r2);
    let case_prof = run_one(res_r1, res_r2);

    let cmp = compare_profiles(
        &idx,
        "EGFR_Res",
        "EGFR_Par",
        &case_prof,
        &ctrl_prof,
        None,
        None,
        None,
        None,
        &CompareConfig::default(),
    );

    let find_cls = |pos: u32| -> Option<CompareVariantClass> {
        cmp.variants
            .iter()
            .find(|v| v.call.pos == pos)
            .map(|v| v.class)
    };

    assert_eq!(find_cls(800), Some(CompareVariantClass::Shared), "800 should be Shared");
    assert_eq!(find_cls(1050), Some(CompareVariantClass::Acquired), "1050 should be Acquired");
    assert_eq!(
        find_cls(1300),
        Some(CompareVariantClass::ClonalExpansion),
        "1300 should be Clonal_Expansion"
    );
    assert_eq!(
        find_cls(1550),
        Some(CompareVariantClass::LostOrDepleted),
        "1550 should be Lost_or_Depleted"
    );
    assert_eq!(
        find_cls(3500),
        Some(CompareVariantClass::ControlUnexpressed),
        "3500 (G2 unexpressed in control) MUST be Control_Unexpressed, not Acquired!"
    );

    // Verify Differential ASE detects pos 1800 (45% -> 90% alt shift!)
    let ase1800 = cmp
        .diff_ase
        .iter()
        .find(|s| s.pos == 1800)
        .expect("expected diff ASE record at pos 1800");
    assert!(
        ase1800.significant && ase1800.delta_alt_frac > 0.25,
        "expected significant positive Delta_ASE at pos 1800, got {ase1800:?}"
    );

    // Verify DEG reports MET (G2) strongly upregulated in Resistant vs Parental
    let met_deg = cmp
        .deg
        .iter()
        .find(|d| d.gene_name == "MET")
        .expect("expected MET in DEG output");
    assert!(met_deg.log2_fc > 5.0, "expected strong MET upregulation, got {met_deg:?}");
}

#[test]
fn phase4_zero_bam_fusion_eml4_alk_inframe_and_paralog_readthrough_guards() {
    use loris_core::fusion::{call_fusions, FusionConfig};

    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_0522);

    // Build 2 chromosomes:
    //  chr2:
    //    - EML4 (+ strand, exon1 501..800 [300 bp CDS, phase 0], exon2 1201..1500 [300 bp CDS])
    //    - NEIGHBOR_RT (+ strand, 2001..2600, only 500 bp downstream of EML4 -> READTHROUGH guard!)
    //  chr3:
    //    - ALK (+ strand, exon1 501..800 [300 bp CDS, phase 0], exon2 1201..1500 [300 bp CDS])
    //    - PARALOG_A (+ strand, 2501..3100) & PARALOG_B (chr2 3501..4100, 96% identical to PARALOG_A -> HOMOLOGOUS_PARTNERS guard!)
    let mut chr2 = rng.random_dna(5000);
    let mut chr3 = rng.random_dna(4000);
    // Avoid in-frame stop codons in synthetic CDS exons (`ATG` + `GCT` repeats mixed with safe codons)
    let safe_codons: [&[u8; 3]; 8] = [b"GCT", b"GAC", b"CAG", b"GAG", b"TTC", b"GGC", b"CTG", b"ACC"];
    let mut make_cds = |len: usize| -> Vec<u8> {
        let mut s = Vec::with_capacity(len);
        s.extend_from_slice(b"ATG");
        while s.len() + 3 <= len {
            let c = safe_codons[(rng.next_u64() as usize) % safe_codons.len()];
            s.extend_from_slice(c);
        }
        s.resize(len, b'G');
        s
    };
    let eml4_e1 = make_cds(300);
    let eml4_e2 = make_cds(300);
    let alk_e1 = make_cds(300);
    let alk_e2 = make_cds(300);
    chr2[500..800].copy_from_slice(&eml4_e1);
    chr2[1200..1500].copy_from_slice(&eml4_e2);
    chr3[500..800].copy_from_slice(&alk_e1);
    chr3[1200..1500].copy_from_slice(&alk_e2);

    // Homologous paralog pair (96% identical -> should be blocked or tagged HOMOLOGOUS_PARTNERS)
    let para_seq = rng.random_dna(600);
    let mut para_b = para_seq.clone();
    for i in (10..590).step_by(25) {
        para_b[i] = match para_b[i] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
    }
    chr3[2500..3100].copy_from_slice(&para_seq);
    chr2[3500..4100].copy_from_slice(&para_b);

    let fa_str = format!(
        ">chr2\n{}\n>chr3\n{}\n",
        std::str::from_utf8(&chr2).unwrap(),
        std::str::from_utf8(&chr3).unwrap(),
    );
    let gtf_str = "\
chr2\tsim\texon\t501\t800\t.\t+\t.\tgene_id \"GE\"; transcript_id \"TE\"; gene_name \"EML4\";\n\
chr2\tsim\tCDS\t501\t800\t.\t+\t0\tgene_id \"GE\"; transcript_id \"TE\"; gene_name \"EML4\";\n\
chr2\tsim\texon\t1201\t1500\t.\t+\t.\tgene_id \"GE\"; transcript_id \"TE\"; gene_name \"EML4\";\n\
chr2\tsim\tCDS\t1201\t1500\t.\t+\t0\tgene_id \"GE\"; transcript_id \"TE\"; gene_name \"EML4\";\n\
chr2\tsim\texon\t2001\t2600\t.\t+\t.\tgene_id \"GRT\"; transcript_id \"TRT\"; gene_name \"NEIGHBOR\";\n\
chr2\tsim\texon\t3501\t4100\t.\t+\t.\tgene_id \"GPB\"; transcript_id \"TPB\"; gene_name \"PARAB\";\n\
chr3\tsim\texon\t501\t800\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA\"; gene_name \"ALK\";\n\
chr3\tsim\tCDS\t501\t800\t.\t+\t0\tgene_id \"GA\"; transcript_id \"TA\"; gene_name \"ALK\";\n\
chr3\tsim\texon\t1201\t1500\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA\"; gene_name \"ALK\";\n\
chr3\tsim\tCDS\t1201\t1500\t.\t+\t0\tgene_id \"GA\"; transcript_id \"TA\"; gene_name \"ALK\";\n\
chr3\tsim\texon\t2501\t3100\t.\t+\t.\tgene_id \"GPA\"; transcript_id \"TPA\"; gene_name \"PARAA\";\n";

    let (idx, gtf_p) = build_lidx(dir.path(), &fa_str, gtf_str);
    let decoy_mask = DecoyNodeMask::build(&idx);
    let orf = OrfAnnotator::from_gtf(&gtf_p, &idx).unwrap();

    // True in-frame fusion transcript: EML4 exon1 (300 bp, ends pos 800) + ALK exon2 (300 bp, starts pos 1201)
    let mut eml4_alk = Vec::new();
    eml4_alk.extend_from_slice(&eml4_e1);
    eml4_alk.extend_from_slice(&alk_e2);

    // Cis-readthrough transcript: EML4 exon2 (300 bp) + NEIGHBOR (600 bp)
    let mut readthrough = Vec::new();
    readthrough.extend_from_slice(&eml4_e2);
    readthrough.extend_from_slice(&chr2[2000..2600]);

    // Homologous paralog chimera: PARAA[0..300] + PARAB[300..600]
    let mut para_chimera = Vec::new();
    para_chimera.extend_from_slice(&para_seq[0..300]);
    para_chimera.extend_from_slice(&para_b[300..600]);

    // Wild-type EML4 + ALK background reads
    let mut wt_eml4 = Vec::new();
    wt_eml4.extend_from_slice(&eml4_e1);
    wt_eml4.extend_from_slice(&eml4_e2);

    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    let mut add_pe_from = |tx: &[u8], n: usize| {
        let max_s = tx.len().saturating_sub(240).max(1);
        for _ in 0..n {
            let s = (rng.next_u64() as usize) % max_s;
            r1.push((tx[s..s + 100].to_vec(), vec![b'I'; 100]));
            r2.push((revcomp(&tx[s + 130..s + 230]), vec![b'I'; 100]));
        }
    };
    // Add explicit junction-spanning & split-junction PE reads across EML4-ALK (breakpoint at tx offset 300)
    add_pe_from(&wt_eml4, 200);
    add_pe_from(&eml4_alk, 120);
    add_pe_from(&readthrough, 100);
    add_pe_from(&para_chimera, 100);
    // Explicitly tile 20 distinct split reads crossing offset 300 with both anchors >= 25 bp
    for cut in (25..75).step_by(3) {
        let s = 300 - cut;
        r1.push((eml4_alk[s..s + 100].to_vec(), vec![b'I'; 100]));
        r2.push((revcomp(&eml4_alk[s + 120..s + 220]), vec![b'I'; 100]));
    }

    let p1 = dir.path().join("fus_r1.fq");
    let p2 = dir.path().join("fus_r2.fq");
    write_fastq(&p1, &r1, "r").unwrap();
    write_fastq(&p2, &r2, "r").unwrap();

    let mut pcfg = ProfileConfig {
        r1: p1,
        r2: Some(p2),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;
    let prof = run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg).unwrap();
    let calls = call_fusions(&idx, &prof.fusions, Some(&orf), &FusionConfig::default());

    let ea = calls
        .iter()
        .find(|f| f.gene_5p == "EML4" && f.gene_3p == "ALK")
        .unwrap_or_else(|| panic!("expected EML4-ALK fusion call! Calls: {calls:#?}"));
    assert!(ea.is_pass(), "EML4-ALK should be PASS, got {ea:#?}");
    assert_eq!(ea.breakpoint_5p, 800, "exact 5' EML4 exon1 end bp");
    assert_eq!(ea.breakpoint_3p, 1201, "exact 3' ALK exon2 start bp");
    assert!(ea.exon_boundary, "expected exact exon-boundary fusion");
    assert_eq!(ea.reading_frame, "In_Frame", "expected In_Frame fusion");
    assert_eq!(ea.confidence, "High", "expected High confidence (split + spanning + exon boundary)");
    assert!(ea.split_reads >= 5 && ea.spanning_pairs >= 5);

    // Paralog chimera MUST NOT be PASS (either rejected during alignment/split or tagged HOMOLOGOUS_PARTNERS)
    assert!(
        !calls
            .iter()
            .any(|f| f.is_pass() && (f.gene_5p == "PARAA" || f.gene_3p == "PARAB")),
        "homologous paralog chimera MUST NOT be PASS! Calls: {calls:#?}"
    );

    // Cis-readthrough neighbor MUST NOT be PASS (must be tagged READTHROUGH if emitted)
    if let Some(rt) = calls
        .iter()
        .find(|f| f.gene_5p == "EML4" && f.gene_3p == "NEIGHBOR")
    {
        assert!(
            rt.filters.contains(&"READTHROUGH"),
            "cis-neighbor must be tagged READTHROUGH, got {rt:#?}"
        );
    }
}

#[test]
fn phase4_splice_flank_co_mismatch_veto_and_true_intron_dp() {
    use loris_core::lann::{bind_lann_to_lidx, build_lann_from_files, BuildDbConfig, MmapAnn};
    use loris_core::rescue::{ClipBreakKey, ClipCluster};

    // 1. Unit check on `call_splice_flank_mutations`: mixed novel-splice-junction clips (70% WT intron
    //    + 30% divergent novel exon) MUST emit 0 SNVs, while a genuine clonal +1 G>A splice mutation
    //    (even with minor 12% novel-splice noise) MUST be called cleanly.
    let intron_ref = b"GTAAGTCCATGCTTAGCTGA".to_vec();
    let mut novel_exon = b"CCCGGATTGGCTAATTCGAC".to_vec();
    // Ensure novel_exon differs at many positions from intron_ref
    novel_exon[0] = b'C';

    let mut mut_intron = intron_ref.clone();
    mut_intron[0] = b'A'; // +1 G>A canonical donor mutation

    let site_mixed = SpliceFlankSite {
        gene_id: 0,
        chrom_id: 0,
        boundary_csg_pos: 100,
        is_donor: true,
        intron_base1_gpos: 1501,
        is_pos_strand: true,
        outward_intron_ref: intron_ref.clone(),
    };
    let site_clean = SpliceFlankSite {
        gene_id: 1,
        chrom_id: 0,
        boundary_csg_pos: 200,
        is_donor: true,
        intron_base1_gpos: 2501,
        is_pos_strand: true,
        outward_intron_ref: intron_ref.clone(),
    };

    let mut clusters: FxHashMap<ClipBreakKey, ClipCluster> = FxHashMap::default();
    let mixed_cl = clusters
        .entry(ClipBreakKey {
            gene_id: 0,
            csg_pos: 100,
            is_right_clip: true,
        })
        .or_default();
    for i in 0..10u32 {
        mixed_cl.record_outward_clip(&intron_ref, 35, true, 100 + i);
    }
    for i in 0..4u32 {
        mixed_cl.record_outward_clip(&novel_exon, 35, false, 200 + i);
    }

    let clean_cl = clusters
        .entry(ClipBreakKey {
            gene_id: 1,
            csg_pos: 200,
            is_right_clip: true,
        })
        .or_default();
    for i in 0..7u32 {
        clean_cl.record_outward_clip(&mut_intron, 35, i % 2 == 0, 300 + i);
    }
    // Single unrelated divergent clip (~12.5%) must NOT veto the 7/8 clonal splice mutation
    clean_cl.record_outward_clip(&novel_exon, 35, true, 400);

    let sf_calls = call_splice_flank_mutations(&clusters, &[site_mixed, site_clean], 3, 2);
    assert!(
        !sf_calls.iter().any(|c| c.gene_id == 0),
        "mixed novel-splice-junction cluster MUST emit 0 SNVs, got {sf_calls:#?}"
    );
    let clean_hit = sf_calls
        .iter()
        .find(|c| c.gene_id == 1 && c.pos == 2501 && c.ref_base == b'G' && c.alt_base == b'A')
        .unwrap_or_else(|| panic!("expected clean +1 G>A call on gene 1, got {sf_calls:#?}"));
    assert!(clean_hit.is_canonical_gt_ag);
    assert_eq!(clean_hit.alt_count, 7);
    assert_eq!(clean_hit.total_flank_clips, 8);

    // 2. End-to-end check through `call_variants`:
    //    - High mature-exon depth (1000x) MUST NOT dilute a 7/7 clonal +1 G>A canonical splice site
    //      (which passes with `min_dp = 5` at ±1..2 bp),
    //    - While a +6 intronic SNV at DP=7 MUST be filtered `LOW_DEPTH` (keeps `cfg.min_dp = 10`).
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_0409);
    let mut chr1 = rng.random_dna(5000);
    chr1[1500..1520].copy_from_slice(&intron_ref);
    chr1[2498] = b'A';
    chr1[2499] = b'G';

    let fa_p = dir.path().join("ref.fa");
    let gtf_p = dir.path().join("genes.gtf");
    let lidx_p = dir.path().join("idx.lidx");
    let lann_p = dir.path().join("db.lann");
    std::fs::write(&fa_p, format!(">chr1\n{}\n", String::from_utf8_lossy(&chr1))).unwrap();
    let gtf = concat!(
        "chr1\ttest\tgene\t501\t3500\t.\t+\t.\tgene_id \"G1\"; gene_name \"AARS1_SIM\";\n",
        "chr1\ttest\ttranscript\t501\t3500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        "chr1\ttest\texon\t501\t1500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        "chr1\ttest\texon\t2501\t3500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        "chr1\ttest\tCDS\t601\t1500\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\";\n",
        "chr1\ttest\tCDS\t2501\t3200\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\";\n",
    );
    std::fs::write(&gtf_p, gtf).unwrap();
    let mut icfg = variant_grade_index_config();
    icfg.minimizer_k = 13;
    icfg.minimizer_w = 5;
    build_variant_index(&fa_p, &gtf_p, &lidx_p, &icfg).unwrap();
    build_lann_from_files(
        &lann_p,
        &BuildDbConfig {
            lidx_path: Some(lidx_p.clone()),
            fasta_path: Some(fa_p),
            include_builtin_grch38_masks: false,
            ..BuildDbConfig::default()
        },
    )
    .unwrap();

    let idx = MmapIndex::open(&lidx_p).unwrap();
    let ann = MmapAnn::open(&lann_p).unwrap();
    let binding = bind_lann_to_lidx(&ann, &idx).unwrap();
    let orf = OrfAnnotator::from_gtf(&gtf_p, &idx).unwrap();

    // Build synthetic ProfileResult with 1000x mature exon depth AND a 7-clip donor cluster
    // carrying both a canonical +1 G>A (pos 1501) and a +6 T>C (pos 1506) substitution.
    let depth_store = GeneDepthStore::new(&idx);
    depth_store.add_csg_interval(0, 0, 1000);
    for _ in 0..999 {
        depth_store.add_csg_interval(0, 950, 1000);
    }
    let mut clip_clusters: FxHashMap<ClipBreakKey, ClipCluster> = FxHashMap::default();
    let mut dual_mut = intron_ref.clone();
    dual_mut[0] = b'A'; // +1 G>A (canonical GT/AG -> min_dp = 5 -> PASS)
    dual_mut[5] = b'C'; // +6 T>C (non-canonical ±3..20 -> min_dp = 10 -> LOW_DEPTH)
    let cl = clip_clusters
        .entry(ClipBreakKey {
            gene_id: 0,
            csg_pos: 1000,
            is_right_clip: true,
        })
        .or_default();
    for i in 0..7u32 {
        cl.record_outward_clip(&dual_mut, 35, i % 2 == 0, 500 + i);
    }

    let prof = ProfileResult {
        total_reads: 1000,
        mapped_reads: 1000,
        variant_pass_reads: 1000,
        paralog_filtered_reads: 0,
        decoy_filtered_reads: 0,
        xspecies_filtered_reads: 0,
        overlapping_gene_tie_reads: 0,
        resolved_strand_mode: StrandMode::ForwardFR,
        mean_read_len: 100.0,
        mean_frag_len: Some(200.0),
        elapsed_secs: 0.01,
        allele_obs: FxHashMap::<u64, AlleleObs>::default(),
        indel_obs: Default::default(),
        jnc_reach: Default::default(),
        cis_alt_jnc: Default::default(),
        cis_ref_jnc: Default::default(),
        wasp_counts: Default::default(),
        clip_clusters,
        fp_counts: Vec::new(),
        microbial: Default::default(),
        fusions: Default::default(),
        depths: depth_store.finalize_depths(),
        vbem: langur_core::quant::VbemResult {
            tx_counts: vec![100.0; idx.transcripts().len()],
            tx_tpm: vec![50.0; idx.transcripts().len()],
            gene_counts: vec![100.0; idx.genes().len()],
            gene_tpm: vec![50.0; idx.genes().len()],
            tx_eff_len: vec![400.0; idx.transcripts().len()],
            num_components: 0,
            total_iters: 0,
        },
    };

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

    let canon = calls
        .iter()
        .find(|c| c.pos == 1501 && c.ref_seq.as_str() == "G" && c.alt_seq.as_str() == "A")
        .unwrap_or_else(|| panic!("expected +1 G>A call, got {calls:#?}"));
    assert!(
        canon.is_pass(),
        "clonal +1 G>A (DP=7, ALT=7) MUST remain PASS even at 1000x mature exon depth, got {:?}",
        canon.filters
    );
    assert_eq!(canon.dp, 7, "intronic DP must reflect true intronic clip coverage, not 1000x exon depth");
    assert_eq!(canon.orf.consequence, CodingConsequence::SpliceSiteCanonical);

    assert!(
        !calls.iter().any(|c| c.pos == 1506),
        "non-canonical +6 T>C at DP=7 MUST be suppressed (requires cfg.min_dp=10), got {calls:#?}"
    );
}

#[test]
fn phase4_short_read_75bp_se_split_fusion_and_microbial_rrna_breadth_guard() {
    use loris_core::fusion::{call_fusions, FusionConfig};
    use loris_core::lann::format::MicrobialCategory;
    use loris_core::lann::{build_lann_from_files, BuildDbConfig, MmapAnn};
    use loris_core::microbial::{summarize_microbial, MicrobialAccum};

    // 1. 75 bp single-end split-junction fusion recovery with real-world `k = 17, w = 8`
    //    (anchors of 24-34 bp frequently yield only 1 minimizer hit per gene).
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_0522);
    let chr_a = rng.random_dna(2500);
    let chr_b = rng.random_dna(2500);
    let fa_str = format!(
        ">chr22\n{}\n>chr11\n{}\n",
        std::str::from_utf8(&chr_a).unwrap(),
        std::str::from_utf8(&chr_b).unwrap(),
    );
    // In-frame fusion: EWSR1 exon1 (300 bp CDS) -> FLI1 exon2 (300 bp CDS)
    let gtf_str = concat!(
        "chr22\tsim\tgene\t501\t1500\t.\t+\t.\tgene_id \"G_EWS\"; gene_name \"EWSR1\";\n",
        "chr22\tsim\ttranscript\t501\t1500\t.\t+\t.\tgene_id \"G_EWS\"; transcript_id \"T_EWS\"; gene_name \"EWSR1\";\n",
        "chr22\tsim\texon\t501\t800\t.\t+\t.\tgene_id \"G_EWS\"; transcript_id \"T_EWS\"; gene_name \"EWSR1\";\n",
        "chr22\tsim\texon\t1201\t1500\t.\t+\t.\tgene_id \"G_EWS\"; transcript_id \"T_EWS\"; gene_name \"EWSR1\";\n",
        "chr22\tsim\tCDS\t501\t800\t.\t+\t0\tgene_id \"G_EWS\"; transcript_id \"T_EWS\"; gene_name \"EWSR1\";\n",
        "chr22\tsim\tCDS\t1201\t1500\t.\t+\t0\tgene_id \"G_EWS\"; transcript_id \"T_EWS\"; gene_name \"EWSR1\";\n",
        "chr11\tsim\tgene\t501\t1500\t.\t+\t.\tgene_id \"G_FLI\"; gene_name \"FLI1\";\n",
        "chr11\tsim\ttranscript\t501\t1500\t.\t+\t.\tgene_id \"G_FLI\"; transcript_id \"T_FLI\"; gene_name \"FLI1\";\n",
        "chr11\tsim\texon\t501\t800\t.\t+\t.\tgene_id \"G_FLI\"; transcript_id \"T_FLI\"; gene_name \"FLI1\";\n",
        "chr11\tsim\texon\t1201\t1500\t.\t+\t.\tgene_id \"G_FLI\"; transcript_id \"T_FLI\"; gene_name \"FLI1\";\n",
        "chr11\tsim\tCDS\t501\t800\t.\t+\t0\tgene_id \"G_FLI\"; transcript_id \"T_FLI\"; gene_name \"FLI1\";\n",
        "chr11\tsim\tCDS\t1201\t1500\t.\t+\t0\tgene_id \"G_FLI\"; transcript_id \"T_FLI\"; gene_name \"FLI1\";\n",
    );
    let fa_p = dir.path().join("fus.fa");
    let gtf_p = dir.path().join("fus.gtf");
    let lidx_p = dir.path().join("fus.lidx");
    std::fs::write(&fa_p, &fa_str).unwrap();
    std::fs::write(&gtf_p, gtf_str).unwrap();
    let icfg = variant_grade_index_config(); // real default k=17, w=8!
    build_variant_index(&fa_p, &gtf_p, &lidx_p, &icfg).unwrap();

    let idx = MmapIndex::open(&lidx_p).unwrap();
    let decoy_mask = DecoyNodeMask::build(&idx);
    let orf = OrfAnnotator::from_gtf(&gtf_p, &idx).unwrap();

    let mut fusion_tx = Vec::new();
    fusion_tx.extend_from_slice(&chr_a[500..800]);   // 300 bp EWSR1_SIM exon 1
    fusion_tx.extend_from_slice(&chr_b[1200..1500]); // 300 bp FLI1_SIM exon 2

    // Emit 75 bp single-end split reads spanning the breakpoint (left anchor 24..51 bp)
    let mut se_reads: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    let q75 = vec![b'I'; 75];
    for left_anchor in [24usize, 28, 32, 37, 42, 47, 51] {
        let start = 300 - left_anchor;
        se_reads.push((fusion_tx[start..start + 75].to_vec(), q75.clone()));
    }
    let r1_p = dir.path().join("se75.fq");
    write_fastq(&r1_p, &se_reads, "se75").unwrap();

    let mut pcfg = ProfileConfig {
        r1: r1_p,
        r2: None,
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;
    let prof = run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg).unwrap();
    let fcalls = call_fusions(&idx, &prof.fusions, Some(&orf), &FusionConfig::default());
    let ef = fcalls
        .iter()
        .find(|f| f.gene_5p == "EWSR1" && f.gene_3p == "FLI1")
        .unwrap_or_else(|| panic!("expected 75 bp SE EWSR1::FLI1 fusion, got {fcalls:#?}"));
    assert!(ef.is_pass(), "75 bp SE fusion must be PASS, got {ef:#?}");
    assert!(ef.exon_boundary, "expected exact exon-boundary breakpoint");
    assert_eq!(ef.reading_frame, "In_Frame");
    assert!(
        ef.split_reads >= 4,
        "expected >= 4 of 7 short-anchor 75 bp SE split reads recovered, got {}",
        ef.split_reads
    );

    // 2. Microbial rRNA low-breadth guard: conserved 16S/23S pileup (11,000 reads on 130 LCA
    //    k-mers + 45 species k-mers across a realistic ~100,000-kmer genome = 0.045% breadth)
    //    MUST report `Clean` (with `Low_Breadth_rRNA`), while a real broad infection (>= 0.15%
    //    breadth) MUST still report `Contaminated`.
    let myco_big = rng.random_dna(800_000); // ~100,000 indexed k-mers at stride=8
    let myco_fa = dir.path().join("myco_big.fa");
    std::fs::write(&myco_fa, format!(">myco\n{}\n", std::str::from_utf8(&myco_big).unwrap())).unwrap();
    let mf_p = dir.path().join("manifest.tsv");
    std::fs::write(
        &mf_p,
        format!(
            "Taxon\tCategory\tAccession\tFasta\nAcholeplasma_laidlawii\tMycoplasma\tNC_010163.1\t{}\n",
            myco_fa.display()
        ),
    )
    .unwrap();
    let lann_p = dir.path().join("micro_guard.lann");
    build_lann_from_files(
        &lann_p,
        &BuildDbConfig {
            lidx_path: Some(lidx_p),
            fasta_path: Some(fa_p),
            microbial_manifest_path: Some(mf_p),
            include_builtin_grch38_masks: false,
            ..BuildDbConfig::default()
        },
    )
    .unwrap();
    let ann = MmapAnn::open(&lann_p).unwrap();

    // Case A: Ribo-depleted rRNA pileup (high RPM, tiny 0.04% species breadth)
    let mut acc_rrna = MicrobialAccum::new(1);
    acc_rrna.shared_reads[MicrobialCategory::Mycoplasma as usize] = 11_000;
    for k in 0..130u32 {
        acc_rrna.shared_unique_kmers[MicrobialCategory::Mycoplasma as usize].insert(k);
    }
    acc_rrna.taxon_reads[0] = 2_000;
    for k in 0..40u32 {
        acc_rrna.taxon_unique_kmers[0].insert(k); // ~0.04% breadth (< 0.05%)
    }
    let rep_rrna = summarize_microbial(&ann, &acc_rrna, 45_000_000);
    assert_eq!(
        rep_rrna.mycoplasma_status, "Clean",
        "rRNA pileup at 0.04% species breadth MUST NOT be flagged Contaminated: {rep_rrna:#?}"
    );
    // Note: genomics-qc v0.1.0 suppresses low-breadth Mycoplasma rRNA pileups to Clean without
    // emitting a synthetic `Mycoplasma_spp_conserved` / `Low_Breadth_rRNA` LCA row.
    assert!(
        !rep_rrna
            .all_detected
            .iter()
            .any(|r| r.status == "Contaminated" || r.status == "Detected"),
        "low-breadth rRNA pileup must not emit Contaminated/Detected rows: {rep_rrna:#?}"
    );

    // Case B: True Mycoplasma infection (high RPM + 0.5% species breadth)
    let mut acc_real = MicrobialAccum::new(1);
    acc_real.taxon_reads[0] = 8_000;
    for k in 0..500u32 {
        acc_real.taxon_unique_kmers[0].insert(k); // ~0.5% breadth (>= 0.15%)
    }
    let rep_real = summarize_microbial(&ann, &acc_real, 45_000_000);
    assert_eq!(rep_real.mycoplasma_status, "Contaminated");
    assert_eq!(rep_real.top_mycoplasma_species, "Acholeplasma_laidlawii");
}

#[test]
fn phase4_loh_proof_compare_identity_and_fusion_decoy_exon_span_starts() {
    use loris_core::compare::{compare_profiles, CompareConfig};
    use loris_core::fusion::{call_fusions, FusionAccum, FusionConfig, FusionSpanObs};
    use loris_core::index_preset::{build_variant_index, variant_grade_index_config};
    use loris_core::orf::OrfAnnotator;
    use loris_core::pileup::UniqueStartTracker;

    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1215);

    // 1. Fusion: (a) spanning-only candidate with 12 pairs across 4 unique starts MUST pass
    //    (previously dropped by `>= min_span_only_pairs - 1 = 7`), AND (b) split-junction reads
    //    whose 5' exon has a processed-pseudogene genomic decoy (`node_has_decoy == true`, as on
    //    EWSR1 exon 7) MUST still recover exon-boundary split reads!
    let mut chr_a = rng.random_dna(5000);
    let chr_b = rng.random_dna(5000);
    // Inject a near-identical processed pseudogene decoy of EWSR1 exon 1 (chr_a[500..800]) into
    // intergenic chr_a[3000..3300] so `decoy_mask.node_has_decoy` is TRUE on EWSR1 exon 1!
    chr_a.copy_within(500..800, 3000);
    for off in (15..300).step_by(35) {
        chr_a[3000 + off] = match chr_a[3000 + off] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
    }
    let fa_str = format!(
        ">chr22\n{}\n>chr11\n{}\n",
        std::str::from_utf8(&chr_a).unwrap(),
        std::str::from_utf8(&chr_b).unwrap(),
    );
    let gtf_str = "\
chr22\tsim\texon\t501\t800\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"EWSR1\";\n\
chr22\tsim\tCDS\t501\t800\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"EWSR1\";\n\
chr22\tsim\texon\t1201\t1500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"EWSR1\";\n\
chr22\tsim\tCDS\t1201\t1500\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"EWSR1\";\n\
chr11\tsim\texon\t501\t800\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"FLI1\";\n\
chr11\tsim\tCDS\t501\t800\t.\t+\t0\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"FLI1\";\n\
chr11\tsim\texon\t1201\t1500\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"FLI1\";\n\
chr11\tsim\tCDS\t1201\t1500\t.\t+\t0\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"FLI1\";\n";
    let fa_p = dir.path().join("ewsr1_decoy.fa");
    let gtf_p = dir.path().join("ewsr1_decoy.gtf");
    let lidx_p = dir.path().join("ewsr1_decoy.lidx");
    std::fs::write(&fa_p, &fa_str).unwrap();
    std::fs::write(&gtf_p, gtf_str).unwrap();
    build_variant_index(&fa_p, &gtf_p, &lidx_p, &variant_grade_index_config()).unwrap();

    let idx = MmapIndex::open(&lidx_p).unwrap();
    let decoy_mask = DecoyNodeMask::build(&idx);
    let orf = OrfAnnotator::from_gtf(&gtf_p, &idx).unwrap();
    let ews_gid = (0..idx.genes().len())
        .find(|&g| idx.get_str(idx.genes()[g].gene_name) == "EWSR1")
        .unwrap() as u32;
    let fli_gid = (0..idx.genes().len())
        .find(|&g| idx.get_str(idx.genes()[g].gene_name) == "FLI1")
        .unwrap() as u32;
    assert!(
        decoy_mask.node_has_decoy[idx.genes()[ews_gid as usize].node_offset as usize],
        "test setup must mark EWSR1 exon 1 with a processed-pseudogene genomic decoy"
    );

    // (a) Spanning-only candidate with 12 pairs across exactly 4 unique start coordinates
    let mut acc_span = FusionAccum::default();
    let mut ust = UniqueStartTracker::default();
    for h in [11u32, 22, 33, 44] {
        ust.record(h);
    }
    acc_span.spanning.insert(
        (ews_gid, fli_gid),
        FusionSpanObs {
            spanning_pairs: 12,
            unique_starts: ust,
            a_max_csg_off: 299,
            b_min_csg_off: 300,
        },
    );
    let span_calls = call_fusions(&idx, &acc_span, Some(&orf), &FusionConfig::default());
    assert!(
        span_calls.iter().any(|c| c.gene_5p == "EWSR1" && c.gene_3p == "FLI1" && c.is_pass()),
        "spanning-only fusion with 12 pairs across 4 unique starts must PASS, got {span_calls:#?}"
    );

    // (b) Split-junction PE reads across decoy-flagged EWSR1 exon 1 :: FLI1 exon 2
    let mut fusion_tx = Vec::new();
    fusion_tx.extend_from_slice(&chr_a[500..800]);
    fusion_tx.extend_from_slice(&chr_b[1200..1500]);
    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    let q100 = vec![b'I'; 100];
    for left_anchor in [32usize, 40, 48, 56, 64] {
        let start = 300 - left_anchor;
        r1.push((fusion_tx[start..start + 100].to_vec(), q100.clone()));
        r2.push((revcomp(&fusion_tx[start + 140..start + 240]), q100.clone()));
    }
    let r1_p = dir.path().join("decoy_split_r1.fq");
    let r2_p = dir.path().join("decoy_split_r2.fq");
    write_fastq(&r1_p, &r1, "ds").unwrap();
    write_fastq(&r2_p, &r2, "ds").unwrap();
    let mut pcfg = ProfileConfig {
        r1: r1_p,
        r2: Some(r2_p),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;
    let prof = run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg).unwrap();
    let fcalls = call_fusions(&idx, &prof.fusions, Some(&orf), &FusionConfig::default());
    let ef = fcalls
        .iter()
        .find(|f| f.gene_5p == "EWSR1" && f.gene_3p == "FLI1")
        .unwrap_or_else(|| panic!("expected decoy-exon EWSR1::FLI1 split fusion, got {fcalls:#?}"));
    assert!(ef.is_pass(), "expected PASS, got {ef:#?}");
    assert!(ef.split_reads >= 3, "expected >=3 split reads across decoy-flagged exon, got {ef:#?}");
    assert!(ef.exon_boundary && ef.reading_frame == "In_Frame");

    // 2. Compare LOH-proof identity: 30 germline hets in control where case suffers massive LOH
    //    (12/30 hets flip AB -> AA or BB => concordance = 0.60, opp_hom_rate = 0.0000!) MUST
    //    classify as `Same_Donor_High_LOH`, whereas an unrelated swap (opp_hom >= 0.05) MUST
    //    remain `SAMPLE_SWAP_MISMATCH`.
    let chr_loh = rng.random_dna(9000);
    let fa_loh = format!(">chr1\n{}\n", std::str::from_utf8(&chr_loh).unwrap());
    let gtf_loh = "chr1\tsim\texon\t501\t8500\t.\t+\t.\tgene_id \"GL\"; transcript_id \"TL\"; gene_name \"LOHG\";\n";
    let (idx_loh, _) = build_lidx(dir.path(), &fa_loh, gtf_loh);
    let dm_loh = DecoyNodeMask::build(&idx_loh);
    let base_seq = chr_loh[500..8500].to_vec();
    let alt_of = |b: u8| match b {
        b'A' => b'G',
        b'C' => b'T',
        b'G' => b'A',
        _ => b'C',
    };
    // 30 evenly spaced polymorphic sites (offsets 200, 440, ..., 7160)
    let sites: Vec<usize> = (0..30).map(|i| 200 + i * 240).collect();
    let mut ctrl_hap1 = base_seq.clone();
    let mut ctrl_hap2 = base_seq.clone();
    let mut loh_hap1 = base_seq.clone();
    let mut loh_hap2 = base_seq.clone();
    let mut swap_hap1 = base_seq.clone();
    let mut swap_hap2 = base_seq.clone();
    for (i, &off) in sites.iter().enumerate() {
        let ab = alt_of(base_seq[off]);
        // Control: het (AB) at all 30 sites (0..24) and hom-alt (BB) at 25..29
        if i < 25 {
            ctrl_hap1[off] = ab;
            if i < 12 {
                // Severe LOH: 12 hets become hom-ref (AA) or hom-alt (BB) -> 0 opp_hom!
                if i % 2 == 0 {
                    loh_hap1[off] = ab;
                    loh_hap2[off] = ab;
                }
            } else {
                loh_hap1[off] = ab;
            }
        } else {
            ctrl_hap1[off] = ab;
            ctrl_hap2[off] = ab;
            loh_hap1[off] = ab;
            loh_hap2[off] = ab;
            // Unrelated donor swap: opposite homozygotes (AA where control is BB, and BB where swap flips)
        }
        // Unrelated donor has opposite homozygotes at sites 25..29 (AA vs BB) plus sites 0..4 (BB vs AB)
        if i < 5 {
            swap_hap1[off] = ab;
            swap_hap2[off] = ab;
        }
    }
    let sim_hap_pe = |h1: &[u8], h2: &[u8], name: &str, seed: u64| {
        let mut r = Rng64::new(seed);
        let mut o1 = Vec::new();
        let mut o2 = Vec::new();
        let q = vec![b'I'; 100];
        let max_s = h1.len() - 250;
        for h in [h1, h2] {
            for _ in 0..1600 {
                let s = (r.next_u64() as usize) % max_s;
                o1.push((h[s..s + 100].to_vec(), q.clone()));
                o2.push((revcomp(&h[s + 120..s + 220]), q.clone()));
            }
        }
        let p1 = dir.path().join(format!("{name}_1.fq"));
        let p2 = dir.path().join(format!("{name}_2.fq"));
        write_fastq(&p1, &o1, name).unwrap();
        write_fastq(&p2, &o2, name).unwrap();
        let mut pc = ProfileConfig {
            r1: p1,
            r2: Some(p2),
            ..ProfileConfig::default()
        };
        pc.align.strand_mode = StrandMode::ForwardFR;
        run_single_pass_profile(&idx_loh, &dm_loh, &TrackedSiteIndex::empty(), &pc).unwrap()
    };
    let p_ctrl = sim_hap_pe(&ctrl_hap1, &ctrl_hap2, "ctrl", 11);
    let p_loh = sim_hap_pe(&loh_hap1, &loh_hap2, "loh", 22);
    let p_swap = sim_hap_pe(&swap_hap1, &swap_hap2, "swap", 33);

    let cmp_loh = compare_profiles(
        &idx_loh,
        "Tumor_LOH",
        "Normal",
        &p_loh,
        &p_ctrl,
        None,
        None,
        None,
        None,
        &CompareConfig::default(),
    );
    assert_eq!(
        cmp_loh.qc.identity_status, "Same_Donor_High_LOH",
        "severe LOH with 0 opp_hom must classify Same_Donor_High_LOH, got {:?}",
        cmp_loh.qc
    );

    let cmp_swap = compare_profiles(
        &idx_loh,
        "WrongDonor",
        "Normal",
        &p_swap,
        &p_ctrl,
        None,
        None,
        None,
        None,
        &CompareConfig::default(),
    );
    assert_eq!(
        cmp_swap.qc.identity_status, "SAMPLE_SWAP_MISMATCH",
        "unrelated swap with >=5% opp_hom must remain SAMPLE_SWAP_MISMATCH, got {:?}",
        cmp_swap.qc
    );

    // 3. Single overlapping PE chimeric molecule MUST deduplicate R1+R2 into 1 split fragment
    //    with 1 unique start (never double-counted as 2s(2) PASS).
    let c_a = rng.random_dna(4000);
    let c_b = rng.random_dna(4000);
    let gtf_dd = "\
chr1\tsim\texon\t501\t1000\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA\"; gene_name \"GENEA\";\n\
chr2\tsim\texon\t501\t1000\t.\t+\t.\tgene_id \"GB\"; transcript_id \"TB\"; gene_name \"GENEB\";\n";
    let fa_dd = format!(
        ">chr1\n{}\n>chr2\n{}\n",
        std::str::from_utf8(&c_a).unwrap(),
        std::str::from_utf8(&c_b).unwrap()
    );
    let (idx_dd, _) = build_lidx(dir.path(), &fa_dd, gtf_dd);
    let dm_dd = DecoyNodeMask::build(&idx_dd);
    // One single chimeric molecule joining GENEA exon1 end + GENEB exon1 start (offset 500)
    let mut chim = Vec::new();
    chim.extend_from_slice(&c_a[500..1000]);
    chim.extend_from_slice(&c_b[500..1000]);
    // Both R1 and R2 overlap the breakpoint at offset 500 with different cuts (cut=55 vs cut=45)
    // and repeat 3x as PCR duplicates of the SAME molecule!
    let mut r1_dd = Vec::new();
    let mut r2_dd = Vec::new();
    let q100 = vec![b'I'; 100];
    for _ in 0..3 {
        // R1: [445..545] (cut=55), R2 revcomp: [455..555] (cut=45) -> 1 fragment!
        r1_dd.push((chim[445..545].to_vec(), q100.clone()));
        r2_dd.push((revcomp(&chim[455..555]), q100.clone()));
    }
    let p1_dd = dir.path().join("dd_1.fq");
    let p2_dd = dir.path().join("dd_2.fq");
    write_fastq(&p1_dd, &r1_dd, "dd").unwrap();
    write_fastq(&p2_dd, &r2_dd, "dd").unwrap();
    let mut pc_dd = ProfileConfig {
        r1: p1_dd,
        r2: Some(p2_dd),
        ..ProfileConfig::default()
    };
    pc_dd.align.strand_mode = StrandMode::ForwardFR;
    let prof_dd = run_single_pass_profile(&idx_dd, &dm_dd, &TrackedSiteIndex::empty(), &pc_dd).unwrap();
    let calls_dd = call_fusions(&idx_dd, &prof_dd.fusions, None, &FusionConfig::default());
    // 3 identical PCR duplicates of 1 overlapping PE fragment must have at most 1 unique start -> 0 PASS calls!
    assert!(
        !calls_dd.iter().any(|c| c.is_pass()),
        "single-molecule PCR-duplicated overlapping PE chimera must NOT pass as 2 unique starts, got {calls_dd:#?}"
    );
}

#[test]
fn phase4_v023_review_fixes_multi_isoform_frame_fusion_pooling_and_kinship_guards() {
    use loris_core::fingerprint::{
        classify_cohort_relationship, classify_compare_identity, SampleGenotypeVector,
    };
    use loris_core::fusion::{
        call_fusions, FusionAccum, FusionConfig, FusionSpanObs, FusionSplitKey, FusionSplitObs,
    };
    use loris_core::lann::format::CellLineGenotype;
    use loris_core::pileup::pack_genomic_key;
    use tempfile::tempdir;

    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(0x0002_0023);

    // 1. Multi-isoform alternative-exon fusion frame (+ strand EML4 exon 6b -> - strand ALK exon 20)
    //    plus UTR edge-case checks (5UTR->5UTR and 5UTR->3UTR_first_base must be "UTR", not "5UTR_to_CDS").
    let chr2 = rng.random_dna(5000);
    let fa = format!(">chr2\n{}\n", std::str::from_utf8(&chr2).unwrap());
    // EML4 (+ strand):
    //   Canonical TX1 (MANE, longer CDS): exon1 501..800 (5UTR 501..530, CDS 531..800 = 270 bp = 0 mod 3) + exon2 1201..1500 (CDS 300 bp)
    //   Alt isoform TX2 (exon 6b extension 33 bp -> 501..833, CDS 531..833 = 303 bp = 0 mod 3!)
    // ALK (- strand):
    //   Canonical TX3: exon1 3501..3800 (5UTR 3771..3800, CDS 3501..3770 = 270 bp) + exon2 2501..2800 (CDS 2531..2800 = 270 bp, 3UTR 2501..2530)
    let gtf = "\
chr2\tsim\texon\t501\t800\t.\t+\t.\tgene_id \"G_EML4\"; transcript_id \"T_EML4_MANE\"; gene_name \"EML4\"; tag \"MANE_Select\";\n\
chr2\tsim\tCDS\t531\t800\t.\t+\t0\tgene_id \"G_EML4\"; transcript_id \"T_EML4_MANE\"; gene_name \"EML4\"; tag \"MANE_Select\";\n\
chr2\tsim\texon\t1201\t1500\t.\t+\t.\tgene_id \"G_EML4\"; transcript_id \"T_EML4_MANE\"; gene_name \"EML4\"; tag \"MANE_Select\";\n\
chr2\tsim\tCDS\t1201\t1500\t.\t+\t0\tgene_id \"G_EML4\"; transcript_id \"T_EML4_MANE\"; gene_name \"EML4\"; tag \"MANE_Select\";\n\
chr2\tsim\texon\t501\t833\t.\t+\t.\tgene_id \"G_EML4\"; transcript_id \"T_EML4_6B\"; gene_name \"EML4\";\n\
chr2\tsim\tCDS\t531\t833\t.\t+\t0\tgene_id \"G_EML4\"; transcript_id \"T_EML4_6B\"; gene_name \"EML4\";\n\
chr2\tsim\texon\t1201\t1440\t.\t+\t.\tgene_id \"G_EML4\"; transcript_id \"T_EML4_6B\"; gene_name \"EML4\";\n\
chr2\tsim\tCDS\t1201\t1440\t.\t+\t0\tgene_id \"G_EML4\"; transcript_id \"T_EML4_6B\"; gene_name \"EML4\";\n\
chr2\tsim\texon\t3501\t3800\t.\t-\t.\tgene_id \"G_ALK\"; transcript_id \"T_ALK\"; gene_name \"ALK\"; tag \"MANE_Select\";\n\
chr2\tsim\tCDS\t3501\t3770\t.\t-\t0\tgene_id \"G_ALK\"; transcript_id \"T_ALK\"; gene_name \"ALK\"; tag \"MANE_Select\";\n\
chr2\tsim\texon\t2501\t2800\t.\t-\t.\tgene_id \"G_ALK\"; transcript_id \"T_ALK\"; gene_name \"ALK\"; tag \"MANE_Select\";\n\
chr2\tsim\tCDS\t2531\t2800\t.\t-\t0\tgene_id \"G_ALK\"; transcript_id \"T_ALK\"; gene_name \"ALK\"; tag \"MANE_Select\";\n";
    let (idx, gtf_p) = build_lidx(dir.path(), &fa, gtf);
    let orf = OrfAnnotator::from_gtf(&gtf_p, &idx).unwrap();
    // Alternative exon 6b breakpoint (pos 833, absent from MANE exon 1 ending at 800) fused to - strand ALK exon 2 5' start (pos 2800) -> In_Frame!
    assert_eq!(orf.annotate_fusion_frame(0, "EML4", 833, 0, "ALK", 2800), "In_Frame");
    // Out-of-frame check (pos 832 -> 302 bp = 2 mod 3 vs phase 0)
    assert_eq!(orf.annotate_fusion_frame(0, "EML4", 832, 0, "ALK", 2800), "Out_of_Frame");
    // ±2 bp snap tolerance on exon boundaries (pos 835 snaps to 833 on + strand alt exon 6b, pos 2802 snaps to 2800 on - strand ALK!)
    assert_eq!(orf.annotate_fusion_frame(0, "EML4", 835, 0, "ALK", 2802), "In_Frame");
    // UTR edge cases: 5'UTR(EML4 510) -> 5'UTR(ALK 3785) must be "UTR", and 5'UTR(EML4 510) -> 3'UTR first base(ALK 2530) must be "UTR"!
    assert_eq!(orf.annotate_fusion_frame(0, "EML4", 510, 0, "ALK", 3785), "UTR");
    assert_eq!(orf.annotate_fusion_frame(0, "EML4", 510, 0, "ALK", 2530), "UTR");
    assert_eq!(orf.annotate_fusion_frame(0, "EML4", 510, 0, "ALK", 2800), "5UTR_to_CDS");

    // 2. Fusion ±5 bp microhomology pooling + deterministic tie-breaking + spanning-only "Unknown" frame
    let eml4_gid = idx.genes().iter().position(|g| idx.get_str(g.gene_name) == "EML4").unwrap() as u32;
    let alk_gid = idx.genes().iter().position(|g| idx.get_str(g.gene_name) == "ALK").unwrap() as u32;
    let mut acc = FusionAccum::default();
    // Two nearby keys 2 bp apart (e.g. clipped vs unmapped microhomology): each alone has 2 reads, pooled = 4!
    let mut obs1 = FusionSplitObs {
        split_reads: 2,
        max_min_anchor: 40,
        is_exon_boundary: false,
        a_csg_off: 300,
        b_csg_off: 300,
        ..FusionSplitObs::default()
    };
    obs1.unique_starts.record(11);
    obs1.unique_starts.record(12);
    let mut obs2 = FusionSplitObs {
        split_reads: 2,
        max_min_anchor: 42,
        is_exon_boundary: true,
        a_csg_off: 300,
        b_csg_off: 300,
        ..FusionSplitObs::default()
    };
    obs2.unique_starts.record(21);
    obs2.unique_starts.record(22);
    acc.splits.insert(
        FusionSplitKey { gene_a: eml4_gid, gene_b: alk_gid, bp_a: 831, bp_b: 2798 },
        obs1,
    );
    acc.splits.insert(
        FusionSplitKey { gene_a: eml4_gid, gene_b: alk_gid, bp_a: 833, bp_b: 2800 },
        obs2,
    );
    let calls = call_fusions(&idx, &acc, Some(&orf), &FusionConfig::default());
    let ef = calls.iter().find(|c| c.gene_5p == "EML4" && c.gene_3p == "ALK").unwrap();
    assert_eq!(ef.split_reads, 4, "nearby breakpoints within +-5 bp must pool split reads");
    assert_eq!(ef.split_unique_starts, 4);
    assert_eq!(ef.breakpoint_5p, 833);
    assert_eq!(ef.reading_frame, "In_Frame");

    // Spanning-only fusion must report Reading_Frame = "Unknown" (not bogus mate-end frame)
    let mut acc_span = FusionAccum::default();
    let mut sp = FusionSpanObs {
        spanning_pairs: 10,
        a_max_csg_off: 300,
        b_min_csg_off: 300,
        ..FusionSpanObs::default()
    };
    for h in 1..=6u32 {
        sp.unique_starts.record(h);
    }
    acc_span.spanning.insert((eml4_gid, alk_gid), sp);
    let calls_sp = call_fusions(&idx, &acc_span, Some(&orf), &FusionConfig::default());
    assert_eq!(calls_sp[0].reading_frame, "Unknown");

    // 3. Unified monotonic identity classifiers (`hom_both == 0`, 2.5-5% band, low-n 1-error guard)
    assert_eq!(classify_compare_identity(50, 0, 0.90, 0, 0.0), "Insufficient_Shared_Sites");
    assert_eq!(classify_cohort_relationship(50, 0, 0.90, 0, 0.0), "Insufficient_Overlap");
    assert_eq!(classify_compare_identity(100, 100, 0.90, 3, 0.03), "Related_or_Contaminated");
    assert_eq!(classify_compare_identity(100, 100, 0.70, 3, 0.03), "Related_or_Contaminated");
    assert_eq!(classify_compare_identity(30, 15, 0.80, 1, 1.0 / 15.0), "Related_or_Contaminated");
    assert_eq!(classify_compare_identity(30, 15, 0.80, 2, 2.0 / 15.0), "SAMPLE_SWAP_MISMATCH");

    // 4. Alt-safe `to_homref_eligible_mask` must NOT backfill a high-VAF uncalled site as HomRef!
    let mut tx_alt = chr2[500..800].to_vec();
    tx_alt[150] = match tx_alt[150] {
        b'A' => b'G',
        _ => b'A',
    };
    let mut r1_m = Vec::new();
    let q100 = vec![b'I'; 100];
    // 25 identical reads (unique_starts = 1 -> skipped by `from_profile_panel_free`, VAF = 1.00!)
    for _ in 0..25 {
        r1_m.push((tx_alt[100..200].to_vec(), q100.clone()));
    }
    let pm = dir.path().join("mask_alt.fq");
    write_fastq(&pm, &r1_m, "m").unwrap();
    let mut pcm = ProfileConfig { r1: pm, r2: None, ..ProfileConfig::default() };
    pcm.align.strand_mode = StrandMode::ForwardFR;
    let prof_m = run_single_pass_profile(&idx, &DecoyNodeMask::build(&idx), &TrackedSiteIndex::empty(), &pcm).unwrap();
    let mut gv = SampleGenotypeVector::from_profile_panel_free("M", &idx, &prof_m, 15);
    let alt_key = pack_genomic_key(0, 651);
    assert!(!gv.calls.contains_key(&alt_key), "unique_starts=1 site should be uncalled initially");
    let mask = prof_m.to_homref_eligible_mask(&idx, 15);
    gv.backfill_homref_from_mask(&idx, &mask, &[alt_key, pack_genomic_key(0, 630)]);
    assert!(
        !gv.calls.contains_key(&alt_key),
        "alt-safe mask must NOT backfill 100%-ALT site as HomRef!"
    );
    assert_eq!(
        gv.calls.get(&pack_genomic_key(0, 630)).map(|x| x.0),
        Some(CellLineGenotype::HomRef),
        "true 0%-ALT covered site must still backfill as HomRef"
    );
}

#[test]
fn phase4_v030_p0_cnv_homopolymer_gotoh_and_xeno_filter() {
    use flate2::read::GzDecoder;
    use loris_core::cnv::CnvState;
    use loris_core::variants::write_variants_vcf_gz;
    use loris_core::xeno::{build_xeno_file, XenoFilterIndex};
    use std::io::Read;
    use std::sync::Arc;

    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(0x0003_0000);

    // -------------------------------------------------------------------------
    // 1. Diploid CNV calibration with 10% biological cis-ASE outliers:
    //    All 6 chromosomes have Neutral log2R=0.0 and 90% BAF=0.50 + 10% extreme
    //    cis-ASE (0.08/0.92). Every arm MUST stay Neutral (never Gain_2_1 or LOH).
    // -------------------------------------------------------------------------
    {
        let cnv_dir = dir.path().join("cnv_diploid");
        std::fs::create_dir_all(&cnv_dir).unwrap();
        let chroms = ["chr1", "chr2", "chr3", "chr4", "chr5", "chr6"];
        let mut fa = String::new();
        let mut gtf = String::new();
        for ch in chroms {
            let s = rng.random_dna(120_000);
            fa.push_str(&format!(">{ch}\n{}\n", std::str::from_utf8(&s).unwrap()));
            for gi in 0..20usize {
                let start = 2000 + (gi as u32) * 5000;
                let end = start + 500;
                gtf.push_str(&format!(
                    "{ch}\tsim\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"G_{ch}_{gi:02}\"; transcript_id \"T_{ch}_{gi:02}\"; gene_name \"SYM_{ch}_{gi:02}\";\n"
                ));
            }
        }
        let (idx_c, _) = build_lidx(&cnv_dir, &fa, &gtf);
        let depth_store = GeneDepthStore::new(&idx_c);
        let mut allele_obs: FxHashMap<u64, AlleleObs> = FxHashMap::default();
        let n_genes = idx_c.genes().len();
        for (gid_idx, g) in idx_c.genes().iter().enumerate() {
            let nodes = idx_c.gene_nodes(gid_idx as u32);
            let seq = idx_c.gene_seq(gid_idx as u32);
            let nd = &nodes[0];
            // 10% of genes (gi % 10 == 0) have strong biological cis-ASE (BAF 0.90/0.10)
            let is_ase_outlier = (gid_idx % 10) == 0;
            for (si, off) in [150u32, 320u32].iter().enumerate() {
                let pos = nd.genomic_coord + *off;
                let ref_b = seq[*off as usize];
                let alt_b = if ref_b == b'A' { b'G' } else { b'A' };
                let alt_code = encode_base_2bit(alt_b).unwrap() as usize;
                let dp = 60u32;
                let p_eff = if is_ase_outlier {
                    if si % 2 == 0 { 0.90 } else { 0.10 }
                } else {
                    0.50
                };
                let alt_cnt = ((dp as f64) * p_eff).round() as u32;
                for _ in 0..dp {
                    depth_store.add_csg_interval(gid_idx as u32, *off as usize, (*off as usize) + 1);
                }
                let mut obs = AlleleObs {
                    ref_base: ref_b,
                    ..Default::default()
                };
                obs.alt_cnt[alt_code] = alt_cnt;
                obs.alt_fwd[alt_code] = alt_cnt / 2;
                obs.alt_rev[alt_code] = alt_cnt - alt_cnt / 2;
                obs.alt_bq_sum[alt_code] = alt_cnt * 35;
                obs.alt_end_dist_sum[alt_code] = alt_cnt * 30;
                let mut st = UniqueStartTracker::default();
                for h in 1..=alt_cnt.min(10) {
                    st.record(h);
                }
                obs.alt_starts[alt_code] = st;
                allele_obs.insert(pack_genomic_key(g.chrom_id, pos), obs);
            }
        }
        let prof_c = ProfileResult {
            total_reads: 100_000,
            mapped_reads: 100_000,
            variant_pass_reads: 100_000,
            paralog_filtered_reads: 0,
            decoy_filtered_reads: 0,
            xspecies_filtered_reads: 0,
            overlapping_gene_tie_reads: 0,
            resolved_strand_mode: StrandMode::ForwardFR,
            mean_read_len: 100.0,
            mean_frag_len: Some(200.0),
            elapsed_secs: 0.01,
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
                tx_counts: vec![200.0; idx_c.transcripts().len()],
                tx_tpm: vec![25.0; idx_c.transcripts().len()],
                gene_counts: vec![200.0; n_genes],
                gene_tpm: vec![25.0; n_genes],
                tx_eff_len: vec![400.0; idx_c.transcripts().len()],
                num_components: 0,
                total_iters: 0,
            },
        };
        let cnv_res = call_cnv_and_amplicons(
            &idx_c,
            &prof_c,
            None,
            None,
            None,
            None,
            &CnvConfig::default(),
        );
        assert_eq!(cnv_res.arms.len(), 6);
        for arm in &cnv_res.arms {
            assert_eq!(
                arm.dominant_state,
                CnvState::Neutral,
                "diploid arm {} with 10% cis-ASE outliers must stay Neutral, got {:?}",
                arm.arm,
                arm.dominant_state
            );
        }
    }

    // -------------------------------------------------------------------------
    // 2. Homopolymer 1-bp VAF>=0.40 filter, CLUSTERED_INDEL dominant rescue,
    //    and VCF 4.2 NMD_ESCAPE semicolon escaping.
    // -------------------------------------------------------------------------
    {
        let v_dir = dir.path().join("var_rules");
        std::fs::create_dir_all(&v_dir).unwrap();
        let chr1 = rng.random_dna(4000);
        let fa = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
        let gtf = "\
chr1\tsim\texon\t501\t2000\t.\t+\t.\tgene_id \"GV\"; transcript_id \"TV\"; gene_name \"VAR1\";\n";
        let (idx_v, _) = build_lidx(&v_dir, &fa, gtf);
        let depth_store = GeneDepthStore::new(&idx_v);
        for off in 0..1500usize {
            for _ in 0..50 {
                depth_store.add_csg_interval(0, off, off + 1);
            }
        }
        let make_iobs = |cnt: u32, hp: u8| {
            let mut st = UniqueStartTracker::default();
            for h in 1..=cnt.min(12) {
                st.record(h);
            }
            IndelObs {
                alt_cnt: cnt,
                alt_fwd: cnt / 2,
                alt_rev: cnt - cnt / 2,
                alt_bq_sum: cnt * 35,
                alt_end_dist_sum: cnt * 28,
                alt_starts: st,
                homopolymer_len: hp,
                overlapping_gene_obs: 0,
            }
        };
        let mut indel_obs: FxHashMap<IndelKey, IndelObs> = FxHashMap::default();
        // A) 1-bp HP=7 indel at VAF=0.30 (15/50) -> MUST be HOMOPOLYMER_INDEL
        indel_obs.insert(
            IndelKey { chrom_id: 0, pos: 700, ref_seq: "AA".into(), alt_seq: "A".into() },
            make_iobs(15, 7),
        );
        // B) 1-bp HP=7 indel at VAF=0.46 (23/50) -> MUST PASS
        indel_obs.insert(
            IndelKey { chrom_id: 0, pos: 800, ref_seq: "TT".into(), alt_seq: "T".into() },
            make_iobs(23, 7),
        );
        // C) 2-bp HP=7 indel at VAF=0.30 (15/50) -> MUST PASS (only 1-bp tightened to 0.40)
        indel_obs.insert(
            IndelKey { chrom_id: 0, pos: 900, ref_seq: "CAA".into(), alt_seq: "C".into() },
            make_iobs(15, 7),
        );
        // D) Clustered pair 5 bp apart: dominant high-conf call (22/50 = 44%, >= 4 starts) vs
        //    low-VAF companion (10/50 = 20%): dominant MUST PASS, companion MUST get CLUSTERED_INDEL!
        indel_obs.insert(
            IndelKey { chrom_id: 0, pos: 1100, ref_seq: "CGTA".into(), alt_seq: "C".into() },
            make_iobs(22, 1),
        );
        indel_obs.insert(
            IndelKey { chrom_id: 0, pos: 1105, ref_seq: "G".into(), alt_seq: "GT".into() },
            make_iobs(10, 1),
        );

        let prof_v = ProfileResult {
            total_reads: 1000,
            mapped_reads: 1000,
            variant_pass_reads: 1000,
            paralog_filtered_reads: 0,
            decoy_filtered_reads: 0,
            xspecies_filtered_reads: 0,
            overlapping_gene_tie_reads: 0,
            resolved_strand_mode: StrandMode::ForwardFR,
            mean_read_len: 100.0,
            mean_frag_len: Some(200.0),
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
                tx_counts: vec![100.0; idx_v.transcripts().len()],
                tx_tpm: vec![50.0; idx_v.transcripts().len()],
                gene_counts: vec![100.0; idx_v.genes().len()],
                gene_tpm: vec![50.0; idx_v.genes().len()],
                tx_eff_len: vec![1500.0; idx_v.transcripts().len()],
                num_components: 0,
                total_iters: 0,
            },
        };
        let mut calls = call_variants(
            &idx_v,
            &prof_v,
            None,
            None,
            None,
            None,
            None,
            &VariantCallConfig::default(),
        );
        let c700 = calls.iter().find(|c| c.pos == 700).expect("missing 700");
        assert!(
            c700.filters.contains(&"HOMOPOLYMER_INDEL"),
            "1-bp HP>=6 indel at VAF=0.30 must be filtered, got {:?}",
            c700.filters
        );
        let c800 = calls.iter().find(|c| c.pos == 800).expect("missing 800");
        assert!(c800.is_pass(), "1-bp HP>=6 indel at VAF=0.46 must PASS, got {:?}", c800.filters);
        let c900 = calls.iter().find(|c| c.pos == 900).expect("missing 900");
        assert!(c900.is_pass(), "2-bp HP>=6 indel at VAF=0.30 must PASS, got {:?}", c900.filters);
        let c1100 = calls.iter().find(|c| c.pos == 1100).expect("missing 1100");
        let c1105 = calls.iter().find(|c| c.pos == 1105).expect("missing 1105");
        assert!(
            c1100.is_pass(),
            "high-conf dominant indel at 1100 must be rescued from CLUSTERED_INDEL, got {:?}",
            c1100.filters
        );
        assert!(
            c1105.filters.contains(&"CLUSTERED_INDEL"),
            "low-VAF companion indel at 1105 must be flagged CLUSTERED_INDEL, got {:?}",
            c1105.filters
        );

        // VCF 4.2 NMD_ESCAPE semicolon escaping check
        calls[0].orf.nmd_escape = loris_core::orf::NmdEscape::StartProximalAndLongExon;
        let vcf_p = v_dir.join("out.vcf.gz");
        write_variants_vcf_gz(&vcf_p, "S1", &idx_v, &calls).unwrap();
        let mut raw_vcf = String::new();
        GzDecoder::new(std::fs::File::open(&vcf_p).unwrap())
            .read_to_string(&mut raw_vcf)
            .unwrap();
        assert!(
            raw_vcf.contains("NMD_ESCAPE=Start_Proximal,Long_Exon"),
            "VCF INFO must escape semicolons in NMD_ESCAPE to commas"
        );
        assert!(
            !raw_vcf.contains("NMD_ESCAPE=Start_Proximal;Long_Exon"),
            "VCF INFO must never contain raw unescaped semicolons in NMD_ESCAPE"
        );
    }

    // -------------------------------------------------------------------------
    // 3. Widened ±48 bp Gotoh realignment with right-anchored 28 bp deletion:
    //    Left side of read has only 20 bp before the 28 bp deletion; right side
    //    anchors with 80 bp -> anchor-side-aware win_start recovers it cleanly!
    // -------------------------------------------------------------------------
    {
        let g_dir = dir.path().join("gotoh_right_anchor");
        std::fs::create_dir_all(&g_dir).unwrap();
        let chr1 = rng.random_dna(4000);
        let fa = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
        let gtf = "\
chr1\tsim\texon\t501\t2000\t.\t+\t.\tgene_id \"GG\"; transcript_id \"TG\"; gene_name \"GOTOH1\";\n";
        let (idx_g, _) = build_lidx(&g_dir, &fa, gtf);
        let dm_g = DecoyNodeMask::build(&idx_g);

        let wt = &chr1[500..2000];
        let del28 = apply_deletion(wt, 600, 28);
        let mut r1 = Vec::new();
        let mut r2 = Vec::new();
        let q100 = vec![b'I'; 100];
        // Background WT reads
        let (w1, w2) = simulate_pe_reads(&mut rng, wt, 250, 100, 180, 220, false, 0.0, b'I');
        r1.extend(w1);
        r2.extend(w2);
        // Right-anchored reads crossing the 28 bp deletion (only 18..28 bp left of del, 72..82 bp right!)
        for i in 0..35usize {
            let s1_start = 572 + (i % 11);
            let s1 = del28[s1_start..s1_start + 100].to_vec();
            let s2_start = s1_start + 100;
            let s2 = revcomp(&del28[s2_start..s2_start + 100]);
            r1.push((s1, q100.clone()));
            r2.push((s2, q100.clone()));
        }
        let r1_p = g_dir.join("r1.fq");
        let r2_p = g_dir.join("r2.fq");
        write_fastq(&r1_p, &r1, "g").unwrap();
        write_fastq(&r2_p, &r2, "g").unwrap();
        let mut pc_g = ProfileConfig {
            r1: r1_p,
            r2: Some(r2_p),
            ..ProfileConfig::default()
        };
        pc_g.align.strand_mode = StrandMode::ForwardFR;
        let prof_g = run_single_pass_profile(&idx_g, &dm_g, &TrackedSiteIndex::empty(), &pc_g).unwrap();
        let calls_g = call_variants(&idx_g, &prof_g, None, None, None, None, None, &VariantCallConfig::default());
        assert!(
            calls_g.iter().any(|c| c.is_indel && c.is_pass() && c.ref_seq.len() == 29 && c.alt_seq.len() == 1),
            "widened +-48 bp right-anchored Gotoh must call 28 bp deletion as PASS, got {:?}",
            calls_g.iter().filter(|c| c.is_indel).collect::<Vec<_>>()
        );
    }

    // -------------------------------------------------------------------------
    // 4. Full-transcriptome `.xeno v1` build, human+spliced-junction subtraction,
    //    CRC32 corruption guard, 2-hit non-overlap single-SNP guard, and PE+SE
    //    end-to-end mapped read exclusion.
    // -------------------------------------------------------------------------
    {
        let x_dir = dir.path().join("xeno_e2e");
        std::fs::create_dir_all(&x_dir).unwrap();
        let chr1 = rng.random_dna(5000);
        let fa_h = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
        let gtf_h = "\
chr1\tsim\texon\t501\t1200\t.\t+\t.\tgene_id \"GH\"; transcript_id \"TH\"; gene_name \"HUM1\";\n\
chr1\tsim\texon\t2201\t2900\t.\t+\t.\tgene_id \"GH\"; transcript_id \"TH\"; gene_name \"HUM1\";\n";
        let (idx_h, _) = build_lidx(&x_dir, &fa_h, gtf_h);
        let dm_h = DecoyNodeMask::build(&idx_h);

        // Spliced human transcript (exon1 + exon2)
        let mut hum_tx = Vec::new();
        hum_tx.extend_from_slice(&chr1[500..1200]);
        hum_tx.extend_from_slice(&chr1[2200..2900]);

        // Mouse ortholog transcript: ~90% identical to human (1 SNP every 12 bp so it STILL maps
        // to human with ~8-12 mismatches, while generating dense mouse-specific 25-mers!).
        // Also include an exact copy of the human exon1-exon2 spliced junction window to verify
        // `.lidx` spliced-junction subtraction!
        let mut mouse_tx = hum_tx.clone();
        for pos in (15..660).step_by(12) {
            mouse_tx[pos] = match mouse_tx[pos] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        // Keep [670..730] identical to the human spliced exon1->exon2 junction!
        for pos in (740..1380).step_by(12) {
            mouse_tx[pos] = match mouse_tx[pos] {
                b'A' => b'G',
                b'G' => b'A',
                b'C' => b'T',
                _ => b'C',
            };
        }
        let mouse_fa = x_dir.join("mouse.fa");
        std::fs::write(
            &mouse_fa,
            format!(">ENSMUST_ORTHO\n{}\n", std::str::from_utf8(&mouse_tx).unwrap()),
        )
        .unwrap();
        let xeno_p = x_dir.join("mouse.xeno");
        let lidx_p = x_dir.join("ref.lidx");
        let ref_fa_p = x_dir.join("ref.fa");
        // stride_shift = 0 (100% density) for deterministic small-sequence unit test
        let summary = build_xeno_file(
            &[mouse_fa],
            Some(&ref_fa_p),
            Some(&lidx_p),
            "Mus_test",
            0,
            &xeno_p,
        )
        .unwrap();
        assert!(summary.human_subtracted > 0, "must subtract conserved human/junction k-mers");
        assert!(summary.retained_kmers > 0, "must retain divergent mouse k-mers");

        let xeno = Arc::new(XenoFilterIndex::open(&xeno_p).unwrap());
        assert_eq!(xeno.header().label, "Mus_test");
        // Exact human spliced junction read MUST NOT match xeno (subtracted via `.lidx`)
        assert!(
            !xeno.matches_single(&hum_tx[670..730]),
            "exact human spliced exon-exon junction must be subtracted via .lidx"
        );
        // Human read with ONE single isolated mouse-like SNP MUST NOT match xeno (2-hit >= 25 bp guard!)
        let mut single_snp_hum = hum_tx[100..250].to_vec();
        single_snp_hum[75] = mouse_tx[175];
        assert!(
            !xeno.matches_single(&single_snp_hum),
            "single human SNP overlapping mouse k-mer must NOT trigger >=2 non-overlapping hit drop"
        );
        // True mouse ortholog read MUST match xeno cleanly
        assert!(
            xeno.matches_single(&mouse_tx[100..250]),
            "divergent mouse ortholog read must match xeno index"
        );

        // CRC32 corruption guard
        let mut bad_bytes = std::fs::read(&xeno_p).unwrap();
        let last = bad_bytes.len() - 1;
        bad_bytes[last] ^= 0xFF;
        let bad_p = x_dir.join("bad.xeno");
        std::fs::write(&bad_p, &bad_bytes).unwrap();
        assert!(
            XenoFilterIndex::open(&bad_p).is_err(),
            "corrupted .xeno payload must fail CRC32 check"
        );

        // End-to-end PE + SE mapped read exclusion via ProfileConfig::xeno_filter
        let (mut r1_x, mut r2_x) =
            simulate_pe_reads(&mut rng, &hum_tx, 80, 120, 180, 220, false, 0.0, b'I');
        // Mix in 40 mouse ortholog pairs that have only 3 mismatches/mate so they map to human
        // with high confidence, PLUS dense mouse 25-mers caught by xeno!
        let mut mouse_close = hum_tx.clone();
        for pos in [130usize, 175, 220, 320, 365, 410] {
            mouse_close[pos] = match mouse_close[pos] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        let mouse_close_fa = x_dir.join("mouse_close.fa");
        std::fs::write(
            &mouse_close_fa,
            format!(">ENSMUST_CLOSE\n{}\n", std::str::from_utf8(&mouse_close).unwrap()),
        )
        .unwrap();
        let xeno_close_p = x_dir.join("mouse_close.xeno");
        build_xeno_file(
            &[mouse_close_fa],
            Some(&ref_fa_p),
            Some(&lidx_p),
            "Mus_close",
            0,
            &xeno_close_p,
        )
        .unwrap();
        let xeno_close = Arc::new(XenoFilterIndex::open(&xeno_close_p).unwrap());

        let q120 = vec![b'I'; 120];
        for i in 0..40usize {
            let s1_st = 115 + (i % 10);
            r1_x.push((mouse_close[s1_st..s1_st + 120].to_vec(), q120.clone()));
            let s2_st = 305 + (i % 10);
            r2_x.push((revcomp(&mouse_close[s2_st..s2_st + 120]), q120.clone()));
        }
        let p1_x = x_dir.join("x1.fq");
        let p2_x = x_dir.join("x2.fq");
        write_fastq(&p1_x, &r1_x, "x").unwrap();
        write_fastq(&p2_x, &r2_x, "x").unwrap();

        // PE mode
        let mut pc_pe = ProfileConfig {
            r1: p1_x.clone(),
            r2: Some(p2_x),
            xeno_filter: Some(Arc::clone(&xeno_close)),
            ..ProfileConfig::default()
        };
        pc_pe.align.strand_mode = StrandMode::ForwardFR;
        let prof_pe = run_single_pass_profile(&idx_h, &dm_h, &TrackedSiteIndex::empty(), &pc_pe).unwrap();
        assert_eq!(
            prof_pe.xspecies_filtered_reads, 40,
            "PE xeno_filter must drop all 40 mapped mouse pairs and 0 human pairs"
        );

        // SE mode
        let mut pc_se = ProfileConfig {
            r1: p1_x,
            r2: None,
            xeno_filter: Some(xeno_close),
            ..ProfileConfig::default()
        };
        pc_se.align.strand_mode = StrandMode::ForwardFR;
        let prof_se = run_single_pass_profile(&idx_h, &dm_h, &TrackedSiteIndex::empty(), &pc_se).unwrap();
        assert_eq!(
            prof_se.xspecies_filtered_reads, 40,
            "SE xeno_filter must drop all 40 mapped mouse reads and 0 human reads"
        );
    }
}

#[test]
fn phase4_builtin_vector_cassette_screen_and_rpm_floor() {
    use loris_core::lann::MicrobialCategory;
    use loris_core::microbial::{
        builtin_vector_indexed_kmers, summarize_microbial_with_optional_ann, MicrobialAccum,
        MicrobialScreenIndex, BUILTIN_VECTOR_CASSETTES,
    };
    use loris_core::pileup::run_single_pass_profile_with_screen;
    use loris_core::vector_cassettes::GRCH38_COLLIDING_VECTOR_K21;

    // 1. All 17 built-in engineering / selection / PerturbAtlas cassettes must have non-zero
    //    GRCh38-subtracted, uniquely-attributable canonical 21-mers.
    assert_eq!(BUILTIN_VECTOR_CASSETTES.len(), 17);
    let idx_counts = builtin_vector_indexed_kmers();
    assert_eq!(idx_counts.len(), 17);
    for ((name, _, seq), &kcnt) in BUILTIN_VECTOR_CASSETTES.iter().zip(idx_counts.iter()) {
        assert!(
            kcnt >= 35,
            "cassette {name} ({} bp) has unexpectedly few indexed 21-mers: {kcnt}",
            seq.len()
        );
    }

    // `MicrobialScreenIndex::empty()` must remain a true no-op; `from_ann(None)` enables vectors.
    assert!(MicrobialScreenIndex::empty().is_empty());
    let screen = MicrobialScreenIndex::from_ann(None);
    assert!(!screen.is_empty());

    let cassette_seq = |target: &str| -> &'static [u8] {
        BUILTIN_VECTOR_CASSETTES
            .iter()
            .find(|&&(n, _, _)| n == target)
            .unwrap_or_else(|| panic!("missing cassette {target}"))
            .2
    };

    // 2. Overlapping identical R1/R2 21-mer must deduplicate (1 distinct 21-mer != >=2 hits).
    //    Guarantee the flanking bases mismatch `puro[99]` and `puro[121]` so exactly ONE 21-mer matches.
    let mut rng = Rng64::new(2026_1216);
    let mut acc_dup = MicrobialAccum::default();
    let puro = cassette_seq("PuroR_pac");
    let mismatch_base = |b: u8| match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    let mut flank_l = rng.random_dna(30);
    flank_l[29] = mismatch_base(puro[99]);
    let mut flank_r = rng.random_dna(30);
    flank_r[0] = mismatch_base(puro[121]);
    let mut single_k21_read = flank_l;
    single_k21_read.extend_from_slice(&puro[100..121]);
    single_k21_read.extend_from_slice(&flank_r);
    let single_k21_rc = revcomp(&single_k21_read);
    screen.classify_pair(&single_k21_read, &single_k21_rc, &mut acc_dup);
    let rep_dup = summarize_microbial_with_optional_ann(None, &acc_dup, 1_000);
    assert!(
        rep_dup.all_detected.is_empty(),
        "overlapping single 21-mer on R1+R2 must not trigger >=2 distinct hits: {rep_dup:?}"
    );

    // 3. GRCh38-colliding 21-mers must be strictly excluded from BuiltinVectorIndex.
    assert!(!GRCH38_COLLIDING_VECTOR_K21.is_empty());
    let decode_k21 = |k: u64| -> Vec<u8> {
        let mut s = vec![0u8; 21];
        for (i, slot) in s.iter_mut().enumerate() {
            let b = ((k >> (2 * (20 - i))) & 3) as usize;
            *slot = b"ACGT"[b];
        }
        s
    };
    let mut grch_read = Vec::new();
    for &k in GRCH38_COLLIDING_VECTOR_K21.iter().take(4) {
        grch_read.extend_from_slice(&decode_k21(k));
        grch_read.extend_from_slice(b"NNNNN");
    }
    let mut acc_grch = MicrobialAccum::default();
    screen.classify_single(&grch_read, &mut acc_grch);
    let rep_grch = summarize_microbial_with_optional_ann(None, &acc_grch, 1_000);
    assert!(
        rep_grch.all_detected.is_empty(),
        "GRCh38-colliding 21-mers must be excluded: {rep_grch:?}"
    );

    // 4. Codon-disambiguated paralog pairs (`SpCas9_core` vs `dCas9_Gilbert`, `Cre_P1` vs `iCre`)
    //    must not cross-talk, and short tags (`3xHA_tag`, `3xFLAG_tag`) must be detected in SE mode.
    for target in [
        "SpCas9_core",
        "dCas9_Gilbert",
        "Cre_P1",
        "iCre",
        "Firefly_Luc2",
        "rtTA3",
        "mTagBFP2",
        "mAID_IAA17",
        "3xHA_tag",
        "3xFLAG_tag",
    ] {
        let seq = cassette_seq(target);
        let mut acc = MicrobialAccum::default();
        let n_reads = 15usize;
        let read_len = seq.len().min(60);
        let max_off = seq.len().saturating_sub(read_len);
        for i in 0..n_reads {
            let off = if max_off == 0 { 0 } else { (i * 19) % (max_off + 1) };
            let read = if i % 2 == 0 {
                seq[off..off + read_len].to_vec()
            } else {
                revcomp(&seq[off..off + read_len])
            };
            screen.classify_single(&read, &mut acc);
        }
        let rep = summarize_microbial_with_optional_ann(None, &acc, 100_000);
        let vector_hits: Vec<_> = rep
            .all_detected
            .iter()
            .filter(|r| {
                r.category == MicrobialCategory::VectorCassette.as_str() && r.status == "Detected"
            })
            .collect();
        assert_eq!(
            vector_hits.len(),
            1,
            "expected exclusive detection of {target}, got {:?}",
            vector_hits
        );
        assert_eq!(vector_hits[0].name, target);
        assert_eq!(
            vector_hits[0].category,
            MicrobialCategory::VectorCassette.as_str()
        );
        assert_eq!(vector_hits[0].status, "Detected");
        assert!(
            rep.vector_hits_summary.starts_with(&format!("{target}(")),
            "unexpected summary for {target}: {}",
            rep.vector_hits_summary
        );

        // 5. Verify NovaSeq index-hopping RPM floor (< 1.0 RPM -> Trace, NOT Detected).
        //    15 reads / 50,000,000 total reads = 0.30 RPM < 1.0 RPM.
        let rep_deep = summarize_microbial_with_optional_ann(None, &acc, 50_000_000);
        assert_eq!(
            rep_deep.vector_hits_summary, "None",
            "0.30 RPM for {target} must be downgraded to Trace by 1.0 RPM floor: {rep_deep:?}"
        );
        let trace_row = rep_deep
            .all_detected
            .iter()
            .find(|r| r.name == target)
            .expect("Trace row should still be emitted in all_detected");
        assert_eq!(trace_row.status, "Trace");
    }

    // 6. Full single-pass profile end-to-end test (no `.lann` required!) + thread determinism.
    let dir = tempdir().unwrap();
    let human_chr = rng.random_dna(4000);
    let fa_str = format!(">chr1\n{}\n", std::str::from_utf8(&human_chr).unwrap());
    let gtf_str = "chr1\tsim\texon\t501\t2500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"ACTB\";\n";
    let (idx, _gtf_p) = build_lidx(dir.path(), &fa_str, gtf_str);
    let decoy_mask = DecoyNodeMask::build(&idx);

    let mut r1s: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    let mut r2s: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    let q100 = vec![b'I'; 100];
    for i in 0..400usize {
        let s = 500 + (i * 13) % 1700;
        r1s.push((human_chr[s..s + 100].to_vec(), q100.clone()));
        r2s.push((revcomp(&human_chr[s + 120..s + 220]), q100.clone()));
    }
    // Spike 25 PE pairs each from PuroR_pac, dCas9_Gilbert, mAID_IAA17, and 12 from 3xFLAG_tag
    for &(name, count) in &[
        ("PuroR_pac", 25usize),
        ("dCas9_Gilbert", 25usize),
        ("mAID_IAA17", 25usize),
        ("3xFLAG_tag", 12usize),
    ] {
        let seq = cassette_seq(name);
        let rlen = seq.len().min(66);
        let max_s = seq.len().saturating_sub(rlen);
        for i in 0..count {
            let s1 = if max_s == 0 { 0 } else { (i * 23) % (max_s + 1) };
            let s2 = if max_s == 0 {
                0
            } else {
                (s1 + 17) % (max_s + 1)
            };
            let q = vec![b'I'; rlen];
            r1s.push((seq[s1..s1 + rlen].to_vec(), q.clone()));
            r2s.push((revcomp(&seq[s2..s2 + rlen]), q));
        }
    }

    let p1 = dir.path().join("vec_R1.fq");
    let p2 = dir.path().join("vec_R2.fq");
    write_fastq(&p1, &r1s, "v").unwrap();
    write_fastq(&p2, &r2s, "v").unwrap();

    let mut pcfg = ProfileConfig {
        r1: p1,
        r2: Some(p2),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;
    let prof = run_single_pass_profile_with_screen(
        &idx,
        &decoy_mask,
        &TrackedSiteIndex::empty(),
        Some(&screen),
        &pcfg,
    )
    .unwrap();
    let rep = summarize_microbial_with_optional_ann(None, &prof.microbial, prof.total_reads);
    let det_names: Vec<&str> = rep
        .all_detected
        .iter()
        .filter(|r| {
            r.category == MicrobialCategory::VectorCassette.as_str() && r.status == "Detected"
        })
        .map(|r| r.name.as_str())
        .collect();
    for expected in ["PuroR_pac", "dCas9_Gilbert", "mAID_IAA17", "3xFLAG_tag"] {
        assert!(
            det_names.contains(&expected),
            "expected {expected} in detected vectors, got {det_names:?} (summary={})",
            rep.vector_hits_summary
        );
    }
    assert_eq!(
        det_names.len(),
        4,
        "unexpected extra vector detections: {det_names:?}"
    );
}
