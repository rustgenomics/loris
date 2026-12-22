//! Comprehensive regression suite for Wave 3 audit fixes (`LO-P0-1..5`, `LO-P1-1..6`, `LO-P2-1..5`).
//!
//! Covers every P0, P1, and P2 finding plus mandatory guardrails:
//! - `LO-P0-1` & `LO-P0-5`: Heterozygous `27%–100%` splice-flank VAF recovery on `+`/`-` strands,
//!   mandatory noisy intron-retention / divergent / 3-allele / co-mismatch negative controls (0 FPs),
//!   and uncapped `ClipCluster` `pos_votes` (`120` clips 1-chunk == 2-chunk parity).
//! - `LO-P0-2`: Multi-wave (`70,000` PE pairs > `4 * 16,384`) single-pass joint `--emit-langur-quant`
//!   exact byte-for-byte parity with standalone `langur quant` across `-t 1` and `-t 4` (incl. APA).
//! - `LO-P0-3` & `LO-P2-2`: Long-ITD spacer orientation (`+` and `-` strands), left-normalization
//!   before reciprocal dedup, and `-`-strand exon-boundary anchor guard (never reading across intron).
//! - `LO-P0-4`: Gapped-segment (`seg.indels > 0`) CIGAR-`M` base extraction recovering cis-linked SNV
//!   `25 bp` from a 1-bp deletion while masking `±2 bp` gap-adjacent errors.
//! - `LO-P1-1` & `LO-P1-2`: `RUNX1::RUNX1T1` / `FGFR1OP::FGFR1` PASS (`shared_17 == 0`), explicit
//!   pseudogene (`PTEN::PTENP1`) and true paralog (`shared_17 >= 1`) filtering, and spanning-only
//!   `-`-strand fusion exact `a_end.saturating_sub(1)` breakpoint (no intron jump).
//! - `LO-P1-3`: Multi-SNP WASP `wasp_needs_flip_check_n` & `wasp_verify_paired_flips` (`n_flips * mm_drop`).
//! - `LO-P1-4`: Multiallelic SNP (`40 ALT1 + 40 ALT2 + 8 REF`) true `ref_count == 8` in ASE, VCF `AD`,
//!   and `compare` `Delta_ASE`.
//! - `LO-P1-5`, `LO-P1-6`, `LO-P2-1`, `LO-P2-5`: Exact `compare_profiles(A, B)` vs `(B, A)` symmetry,
//!   Lindeboom `nmd_escape` priority over `is_nmd_sensitive`, `hom_both_count` denominator in
//!   `compare.qc.tsv`, and deterministic sort tie-breaking.
//! - `LO-P2-3` & `LO-P2-4`: `MT` mitochondrial exclusion from autosomal CNV, and Wave 1
//!   `genomics-anno` `pure_ins_after_cds` (`c.90_*1insGGG`).

use flate2::read::MultiGzDecoder;
use langur_core::align::{align_single_read, AlignConfig, AlignScratch, StrandMode};
use langur_core::annotation::{load_gtf_reader, GtfOptions};
use langur_core::index::{build_index_from_memory, DecoyMode, IndexBuildConfig, MmapIndex};
use langur_core::io::{quantify_sample_with_apa, QuantConfig};
use langur_core::quant::{build_apa_index, ApaConfig, VbemResult};
use langur_core::seq::revcomp;
use loris_core::align_filter::{filter_single_for_variants, DecoyNodeMask, VariantFilterOutcome};
use loris_core::ase::{
    call_ase, wasp_needs_flip_check_n, wasp_verify_paired_flips, wasp_verify_single_flip, AseConfig,
};
use loris_core::cis_splice::{CompactCisAltMap, JncReachHist, SpliceJncKey};
use loris_core::cnv::{call_cnv_and_amplicons, CnvConfig};
use loris_core::compare::{
    compare_profiles, write_compare_qc_tsv, write_compare_variants_tsv_gz,
    write_compare_variants_vcf_gz, CompareConfig, CompareVariantClass,
};
use loris_core::fusion::{call_fusions, FusionAccum, FusionConfig};
use loris_core::indel::IndelObs;
use loris_core::joint::{run_single_pass_joint_compact_deferred, JointOptions};
use loris_core::microbial::MicrobialAccum;
use loris_core::orf::{NmdEscape, OrfAnnotator};
use loris_core::pileup::{
    pack_genomic_key, run_single_pass_profile, AlleleObs, GeneDepthStore, ProfileConfig,
    ProfileResult, TrackedSiteIndex, UniqueStartTracker,
};
use loris_core::rescue::{
    call_splice_flank_mutations, detect_long_itds_from_clips, ClipBreakKey, ClipCluster,
    SpliceFlankSite,
};
use loris_core::variants::{
    call_variants, write_variants_vcf_gz, VariantCallConfig,
};
use rustc_hash::FxHashMap;
use std::io::{BufReader, Cursor, Read, Write};
use tempfile::tempdir;

fn clean_dna(seed: u64, len: usize) -> Vec<u8> {
    let mut s = seed;
    let bases = *b"ACGT";
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        let mut c;
        loop {
            s ^= s >> 12;
            s ^= s << 25;
            s ^= s >> 27;
            c = bases[((s.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 62) & 3) as usize];
            let n = out.len();
            if !(n >= 2 && out[n - 1] == c && out[n - 2] == c) {
                break;
            }
        }
        out.push(c);
    }
    out
}

fn diff_base(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

fn write_pe_fastq(
    r1_path: &std::path::Path,
    r2_path: &std::path::Path,
    pairs: &[(Vec<u8>, Vec<u8>)],
) {
    let mut f1 = std::io::BufWriter::new(std::fs::File::create(r1_path).unwrap());
    let mut f2 = std::io::BufWriter::new(std::fs::File::create(r2_path).unwrap());
    for (i, (s1, s2)) in pairs.iter().enumerate() {
        let q1 = vec![b'I'; s1.len()];
        let q2 = vec![b'I'; s2.len()];
        writeln!(f1, "@r{i}/1").unwrap();
        f1.write_all(s1).unwrap();
        writeln!(f1, "\n+").unwrap();
        f1.write_all(&q1).unwrap();
        writeln!(f1).unwrap();

        writeln!(f2, "@r{i}/2").unwrap();
        f2.write_all(s2).unwrap();
        writeln!(f2, "\n+").unwrap();
        f2.write_all(&q2).unwrap();
        writeln!(f2).unwrap();
    }
}

fn read_gz_text(path: &std::path::Path) -> String {
    let mut out = String::new();
    MultiGzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut out)
        .unwrap();
    out
}

fn read_gz_bytes(path: &std::path::Path) -> Vec<u8> {
    let mut out = Vec::new();
    MultiGzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_end(&mut out)
        .unwrap();
    out
}

fn make_profile_with_sites(
    idx: &MmapIndex,
    sites: &[(u32, u32, u8, u8, u32, u32)], // (cid, pos, ref_b, alt_b, dp, alt_cnt)
) -> ProfileResult<FxHashMap<u64, AlleleObs>> {
    let dstore = GeneDepthStore::new(idx);
    let mut allele_obs: FxHashMap<u64, AlleleObs> = FxHashMap::default();
    let genes = idx.genes();
    for &(cid, pos, ref_b, alt_b, dp, alt_cnt) in sites {
        for (gid, g) in genes.iter().enumerate() {
            if g.chrom_id != cid || pos < g.genomic_start || pos > g.genomic_end {
                continue;
            }
            for nd in idx.gene_nodes(gid as u32) {
                if nd.len > 0 && pos >= nd.genomic_coord && pos < nd.genomic_coord + nd.len {
                    let off = if g.is_pos_strand() {
                        (nd.gene_seq_offset + (pos - nd.genomic_coord)) as usize
                    } else {
                        (nd.gene_seq_offset + (nd.genomic_coord + nd.len - 1 - pos)) as usize
                    };
                    for _ in 0..dp {
                        dstore.add_csg_interval(gid as u32, off, off + 1);
                    }
                    break;
                }
            }
        }
        if alt_cnt > 0 {
            let key = pack_genomic_key(cid, pos);
            let bi = match alt_b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                _ => 3,
            };
            let obs = allele_obs.entry(key).or_insert_with(|| AlleleObs {
                ref_base: ref_b,
                ..AlleleObs::default()
            });
            obs.alt_cnt[bi] = alt_cnt;
            obs.alt_bq_sum[bi] = alt_cnt * 37;
            obs.alt_end_dist_sum[bi] = alt_cnt * 35;
            obs.alt_fwd[bi] = alt_cnt / 2;
            obs.alt_rev[bi] = alt_cnt - alt_cnt / 2;
            let mut st = UniqueStartTracker::default();
            for s in 0..alt_cnt.min(32) {
                st.record(1000 + s * 7);
            }
            obs.alt_starts[bi] = st;
        }
    }
    let n_genes = genes.len();
    ProfileResult {
        total_reads: 10_000,
        mapped_reads: 9_500,
        variant_pass_reads: 9_500,
        paralog_filtered_reads: 0,
        decoy_filtered_reads: 0,
        xspecies_filtered_reads: 0,
        overlapping_gene_tie_reads: 0,
        mean_read_len: 100.0,
        mean_frag_len: Some(200.0),
        resolved_strand_mode: StrandMode::ForwardFR,
        depths: dstore.finalize_depths(),
        allele_obs,
        indel_obs: FxHashMap::<_, IndelObs>::default(),
        clip_clusters: FxHashMap::default(),
        fp_counts: Vec::new(),
        wasp_counts: FxHashMap::default(),
        jnc_reach: FxHashMap::<SpliceJncKey, JncReachHist>::default(),
        cis_alt_jnc: CompactCisAltMap::default(),
        cis_ref_jnc: CompactCisAltMap::default(),
        fusions: FusionAccum::default(),
        microbial: MicrobialAccum::new(0),
        vbem: VbemResult {
            tx_counts: Vec::new(),
            tx_tpm: Vec::new(),
            tx_eff_len: Vec::new(),
            gene_counts: vec![50.0; n_genes],
            gene_tpm: vec![50.0; n_genes],
            num_components: 0,
            total_iters: 0,
        },
        elapsed_secs: 0.01,
    }
}

#[test]
fn wave3_lo_p0_1_and_p0_5_splice_flank_het_vaf_negative_controls_and_uncapped_clips() {
    // 1. Positive controls across 27%, 35%, 50%, 65%, 75%, 100% VAF on BOTH + and - strands
    let intron_ref = b"GTACGTAGTCATGCTAGCTA".to_vec();
    let mut intron_mut = intron_ref.clone();
    intron_mut[0] = b'A'; // canonical donor +1 G>A

    for &is_pos_strand in &[true, false] {
        let key = ClipBreakKey {
            gene_id: 0,
            csg_pos: 300,
            is_right_clip: true,
        };
        let site = SpliceFlankSite {
            gene_id: 0,
            chrom_id: 0,
            boundary_csg_pos: 300,
            is_donor: true,
            intron_base1_gpos: if is_pos_strand { 2002 } else { 2000 },
            is_pos_strand,
            outward_intron_ref: intron_ref.clone(),
        };
        for &(n_wt, n_mut) in &[
            (44u32, 16u32), // 27%
            (39, 21),       // 35%
            (30, 30),       // 50% (formerly dead zone!)
            (21, 39),       // 65% (formerly dead zone!)
            (15, 45),       // 75%
            (0, 60),        // 100%
        ] {
            let mut cl = ClipCluster::default();
            for i in 0..n_wt {
                cl.record_outward_clip(&intron_ref, 37, true, i);
            }
            for i in 0..n_mut {
                cl.record_outward_clip(&intron_mut, 37, true, 10_000 + i);
            }
            let mut map = FxHashMap::default();
            map.insert(key, cl);
            let calls = call_splice_flank_mutations(&map, std::slice::from_ref(&site), 4, 3);
            assert_eq!(
                calls.len(),
                1,
                "strand={} n_wt={} n_mut={} must recover exact canonical splice-flank mutation",
                if is_pos_strand { "+" } else { "-" },
                n_wt,
                n_mut
            );
            assert_eq!(calls[0].alt_count, n_mut);
            assert_eq!(calls[0].total_flank_clips, n_wt + n_mut);
            assert!(calls[0].is_canonical_gt_ag);
            if is_pos_strand {
                assert_eq!(calls[0].pos, 2002);
                assert_eq!(calls[0].ref_base, b'G');
                assert_eq!(calls[0].alt_base, b'A');
            } else {
                assert_eq!(calls[0].pos, 2000);
                assert_eq!(calls[0].ref_base, b'C');
                assert_eq!(calls[0].alt_base, b'T');
            }
        }
    }

    // 2. Mandatory negative controls: noisy intron retention, novel-exon divergence, 3-allele noise,
    //    2-base co-mismatch artifact, and pure WT intron retention must emit ZERO false positives.
    let key = ClipBreakKey {
        gene_id: 0,
        csg_pos: 300,
        is_right_clip: true,
    };
    let site = SpliceFlankSite {
        gene_id: 0,
        chrom_id: 0,
        boundary_csg_pos: 300,
        is_donor: true,
        intron_base1_gpos: 2002,
        is_pos_strand: true,
        outward_intron_ref: intron_ref.clone(),
    };

    // 2a. Pure WT intron retention (60 WT clips) -> 0 calls
    {
        let mut cl = ClipCluster::default();
        for i in 0..60u32 {
            cl.record_outward_clip(&intron_ref, 37, true, i);
        }
        let mut map = FxHashMap::default();
        map.insert(key, cl);
        assert!(call_splice_flank_mutations(&map, std::slice::from_ref(&site), 4, 3).is_empty());
    }

    // 2b. Divergent novel-exon / misaligned clip (5 mismatches across 20 bp flank) -> 0 calls
    {
        let mut divergent = intron_ref.clone();
        for &idx in &[0usize, 4, 8, 12, 16] {
            divergent[idx] = diff_base(divergent[idx]);
        }
        let mut cl = ClipCluster::default();
        for i in 0..30u32 {
            cl.record_outward_clip(&intron_ref, 37, true, i);
            cl.record_outward_clip(&divergent, 37, true, 1000 + i);
        }
        let mut map = FxHashMap::default();
        map.insert(key, cl);
        assert!(
            call_splice_flank_mutations(&map, std::slice::from_ref(&site), 4, 3).is_empty(),
            "divergent novel-exon/misaligned clip must emit 0 splice-flank calls"
        );
    }

    // 2c. Noisy 3-allele misalignment at d=0 (20 G, 20 A, 20 C => ref+alt = 66.7% < 85%) -> 0 calls
    {
        let mut alt_c = intron_ref.clone();
        alt_c[0] = b'C';
        let mut cl = ClipCluster::default();
        for i in 0..20u32 {
            cl.record_outward_clip(&intron_ref, 37, true, i);
            cl.record_outward_clip(&intron_mut, 37, true, 1000 + i);
            cl.record_outward_clip(&alt_c, 37, true, 2000 + i);
        }
        let mut map = FxHashMap::default();
        map.insert(key, cl);
        assert!(
            call_splice_flank_mutations(&map, std::slice::from_ref(&site), 4, 3).is_empty(),
            "noisy triallelic misalignment at d=0 must emit 0 splice-flank calls"
        );
    }

    // 2d. 3-base co-mismatch artifact (d=0, d=1, d=5 all mutated at 50%: >= 2 OTHER co-mismatches)
    //     -> co-mismatch veto (`co_mismatch_pos >= 2`) must reject all calls!
    {
        let mut triple_mut = intron_ref.clone();
        triple_mut[0] = b'A';
        triple_mut[1] = b'C';
        triple_mut[5] = diff_base(triple_mut[5]);
        let mut cl = ClipCluster::default();
        for i in 0..30u32 {
            cl.record_outward_clip(&intron_ref, 37, true, i);
            cl.record_outward_clip(&triple_mut, 37, true, 1000 + i);
        }
        let mut map = FxHashMap::default();
        map.insert(key, cl);
        assert!(
            call_splice_flank_mutations(&map, std::slice::from_ref(&site), 4, 3).is_empty(),
            "3-base co-mismatch artifact must be vetoed"
        );
    }

    // 2e. Noisy retained-intron / misalignment cluster (20% noise at 4 positions => discordant_pos=4 > 2)
    {
        let mut noisy = intron_ref.clone();
        for &p in &[0usize, 3, 7, 11] {
            noisy[p] = diff_base(noisy[p]);
        }
        let mut cl = ClipCluster::default();
        for i in 0..40u32 {
            cl.record_outward_clip(&intron_ref, 37, true, i);
        }
        for i in 0..10u32 {
            cl.record_outward_clip(&noisy, 37, true, 1000 + i);
        }
        let mut map = FxHashMap::default();
        map.insert(key, cl);
        assert!(
            call_splice_flank_mutations(&map, std::slice::from_ref(&site), 4, 3).is_empty(),
            "noisy intron-retention cluster with >2 discordant positions must emit 0 calls"
        );
    }

    // 3. LO-P0-5: >64 clips single-chunk vs 2-chunk merged parity (70 WT + 50 MUT = 120 clips)
    let mut c_one = ClipCluster::default();
    let mut c_two_a = ClipCluster::default();
    let mut c_two_b = ClipCluster::default();
    for i in 0..70u32 {
        c_one.record_outward_clip(&intron_ref, 37, true, i);
        c_two_a.record_outward_clip(&intron_ref, 37, true, i);
    }
    for i in 0..50u32 {
        c_one.record_outward_clip(&intron_mut, 37, true, 10_000 + i);
        c_two_b.record_outward_clip(&intron_mut, 37, true, 10_000 + i);
    }
    c_two_a.merge_from(&c_two_b);
    assert_eq!(c_one.total_clips(), 120);
    assert_eq!(c_two_a.total_clips(), 120);
    assert_eq!(c_one.pos_votes_at(0), c_two_a.pos_votes_at(0));
    assert_eq!(c_one.pos_votes_at(0), [50, 0, 70, 0]);

    let mut m1 = FxHashMap::default();
    m1.insert(key, c_one);
    let mut m2 = FxHashMap::default();
    m2.insert(key, c_two_a);
    let r1 = call_splice_flank_mutations(&m1, std::slice::from_ref(&site), 4, 3);
    let r2 = call_splice_flank_mutations(&m2, &[site], 4, 3);
    assert_eq!(r1.len(), 1);
    assert_eq!(r2.len(), 1);
    assert_eq!(r1[0].alt_count, 50);
    assert_eq!(r2[0].alt_count, 50);
    assert_eq!(r1[0].total_flank_clips, 120);
    assert_eq!(r2[0].total_flank_clips, 120);
}

#[test]
fn wave3_lo_p0_2_emit_langur_quant_multiwave_gt65k_exact_parity() {
    // Verify QuantConfig::default() fixed wave geometry (chunk_size=16_384, chunks_per_wave=32)
    let def = QuantConfig::default();
    assert_eq!(def.chunk_size, 16_384);
    assert_eq!(def.chunks_per_wave, 32);

    // Build synthetic 1-gene alternative-splicing + APA index and simulate 70,000 PE pairs (> 65,536!)
    let mut chr = clean_dna(2026_0202, 5000);
    chr[400..402].copy_from_slice(b"GT");
    chr[798..800].copy_from_slice(b"AG");
    chr[950..952].copy_from_slice(b"GT");
    chr[1398..1400].copy_from_slice(b"AG");

    let gtf = "\
chr1\tT\texon\t201\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_INC\";
chr1\tT\texon\t801\t950\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_INC\";
chr1\tT\texon\t1401\t2200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_INC\";
chr1\tT\texon\t201\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_EXC\";
chr1\tT\texon\t1401\t2200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_EXC\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("mw.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();
    let decoy_mask = DecoyNodeMask::build(&idx);

    let pas_bed = dir.path().join("pas.bed");
    std::fs::write(
        &pas_bed,
        "chr1\t1740\t1760\tPAS1\t10\t+\nchr1\t2170\t2190\tPAS2\t10\t+\n",
    )
    .unwrap();
    let apa_cfg = ApaConfig {
        enabled: true,
        pas_bed: Some(pas_bed),
        ..Default::default()
    };
    let apa_idx = build_apa_index(&idx, &apa_cfg).unwrap();

    let inc_seq: Vec<u8> = [&chr[200..400], &chr[800..950], &chr[1400..2200]].concat();
    let exc_seq: Vec<u8> = [&chr[200..400], &chr[1400..2200]].concat();

    // 70,000 PE pairs (> 65,536 = > 4 chunks!) with deterministic pseudo-random positions
    let mut pairs = Vec::with_capacity(70_000);
    let mut state = 987_654_321u64;
    for i in 0..70_000usize {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        let tx = if i % 5 < 3 { &inc_seq } else { &exc_seq };
        let max_s = tx.len() - 200;
        let s = ((state >> 32) as usize) % (max_s + 1);
        let r1 = tx[s..s + 100].to_vec();
        let r2 = revcomp(&tx[s + 100..s + 200]);
        pairs.push((r1, r2));
    }
    let r1_p = dir.path().join("mw_R1.fq");
    let r2_p = dir.path().join("mw_R2.fq");
    write_pe_fastq(&r1_p, &r2_p, &pairs);

    // 1. Standalone langur quant
    let standalone_pref = dir.path().join("standalone");
    let mut qcfg_s = QuantConfig {
        r1: r1_p.clone(),
        r2: Some(r2_p.clone()),
        out_prefix: standalone_pref.clone(),
        bias_correct: true,
        apa: apa_cfg.clone(),
        ..QuantConfig::default()
    };
    qcfg_s.align.strand_mode = StrandMode::ForwardFR;
    quantify_sample_with_apa(&idx, &qcfg_s, Some(&apa_idx)).unwrap();

    // 2. Joint Loris --emit-langur-quant at -t 1 and -t 4 using QuantConfig::default() wave sizes
    for &threads in &[1usize, 4usize] {
        let j_pref = dir.path().join(format!("joint_t{threads}"));
        let mut pcfg = ProfileConfig {
            r1: r1_p.clone(),
            r2: Some(r2_p.clone()),
            ..ProfileConfig::default()
        };
        pcfg.align.strand_mode = StrandMode::ForwardFR;

        let mut qcfg_j = QuantConfig {
            r1: r1_p.clone(),
            r2: Some(r2_p.clone()),
            out_prefix: j_pref.clone(),
            bias_correct: true,
            apa: apa_cfg.clone(),
            ..QuantConfig::default()
        };
        qcfg_j.align.strand_mode = StrandMode::ForwardFR;

        let jopt = JointOptions {
            quant: Some(qcfg_j),
            discover: None,
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let (mut prof_j, pending_loris, mut pending_joint) = pool.install(|| {
            run_single_pass_joint_compact_deferred(
                &idx,
                &decoy_mask,
                &TrackedSiteIndex::empty(),
                None,
                &pcfg,
                &jopt,
            )
            .unwrap()
        });
        pending_loris.finish_all(&idx, &mut prof_j);
        drop(prof_j);
        pending_joint.finish_quant(&idx).unwrap().unwrap();

        for ext in [".psi.gz", ".gene.tpm.gz", ".isoform.tpm.gz", ".jnc.gz", ".apa.gz"] {
            let s_bytes = read_gz_bytes(&dir.path().join(format!("standalone{ext}")));
            let j_bytes = read_gz_bytes(&dir.path().join(format!("joint_t{threads}{ext}")));
            assert_eq!(
                j_bytes, s_bytes,
                "70k-pair multi-wave mismatch on {ext} at -t {threads} vs standalone langur quant!"
            );
        }
    }
}

#[test]
fn wave3_lo_p0_3_and_p2_2_long_itd_spacer_orientation_left_norm_and_minus_boundary() {
    let mut chr5 = clean_dna(555_001, 5000);
    let mut chr13 = clean_dna(131_301, 5000);
    // Ensure chr13:1600 (0-based 1599, Exon 2 first base on - strand) differs from chr13:3001 (0-based 3000)
    chr13[1599] = diff_base(chr13[3000]);
    chr5[1600..1602].copy_from_slice(b"GT");
    chr5[2998..3000].copy_from_slice(b"AG");
    chr13[1600..1602].copy_from_slice(b"CT");
    chr13[2998..3000].copy_from_slice(b"AC");

    let gtf = "\
chr5\tSIM\texon\t1001\t1600\t.\t+\t.\tgene_id \"GP\"; gene_name \"POSITD\"; transcript_id \"TP1\";
chr5\tSIM\texon\t3001\t3600\t.\t+\t.\tgene_id \"GP\"; gene_name \"POSITD\"; transcript_id \"TP1\";
chr13\tSIM\texon\t3001\t3600\t.\t-\t.\tgene_id \"GM\"; gene_name \"FLT3\"; transcript_id \"TM1\";
chr13\tSIM\texon\t1001\t1600\t.\t-\t.\tgene_id \"GM\"; gene_name \"FLT3\"; transcript_id \"TM1\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("itd.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(
        &[("chr5", &chr5), ("chr13", &chr13)],
        &refset,
        &idx_path,
        &icfg,
    )
    .unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    // 1. + strand spacer ITD (dup = csg[200..266], spacer = "ACGTCA") with BOTH right-clip & left-clip!
    let pos_gid = idx
        .genes()
        .iter()
        .position(|g| idx.get_str(g.gene_name) == "POSITD")
        .unwrap() as u32;
    let pos_seq = idx.gene_seq(pos_gid);
    let spacer = b"ACGTCA";
    let mut rc_cl = ClipCluster::default();
    let mut out_r = spacer.to_vec();
    out_r.extend_from_slice(&pos_seq[200..248]);
    let mut lc_cl = ClipCluster::default();
    let mut out_l = Vec::new();
    for &b in spacer.iter().rev() {
        out_l.push(b);
    }
    for &b in pos_seq[218..266].iter().rev() {
        out_l.push(b);
    }
    for i in 0..10u32 {
        rc_cl.record_outward_clip(&out_r, 37, true, 100 + i);
        lc_cl.record_outward_clip(&out_l, 37, true, 200 + i);
    }
    let mut cl_pos = FxHashMap::default();
    cl_pos.insert(
        ClipBreakKey {
            gene_id: pos_gid,
            csg_pos: 266,
            is_right_clip: true,
        },
        rc_cl,
    );
    cl_pos.insert(
        ClipBreakKey {
            gene_id: pos_gid,
            csg_pos: 200,
            is_right_clip: false,
        },
        lc_cl,
    );
    let pos_calls = detect_long_itds_from_clips(&idx, &cl_pos, 4, 3);
    assert_eq!(pos_calls.len(), 1, "left+right clips must merge into 1 call");
    assert_eq!(pos_calls[0].alt_count, 20);
    // Applying the VCF call to chr5[1000..1600] must reproduce exact biological mutant sequence!
    let mut expected_pos = Vec::new();
    expected_pos.extend_from_slice(&pos_seq[..266]);
    expected_pos.extend_from_slice(spacer);
    expected_pos.extend_from_slice(&pos_seq[200..266]);
    expected_pos.extend_from_slice(&pos_seq[266..600]);
    let rel_p = (pos_calls[0].key.pos as usize) - 1001;
    let mut recon_pos = Vec::new();
    recon_pos.extend_from_slice(&chr5[1000..1000 + rel_p]);
    recon_pos.extend_from_slice(pos_calls[0].key.alt_seq.as_bytes());
    recon_pos.extend_from_slice(&chr5[1000 + rel_p + pos_calls[0].key.ref_seq.len()..1600]);
    assert_eq!(
        recon_pos, expected_pos,
        "+ strand spacer ITD call must reproduce exact mutant exon sequence"
    );

    // 2. - strand spacer ITD (FLT3, dup = csg[200..266], spacer = "ACGTCA") with BOTH clips!
    let flt3_gid = idx
        .genes()
        .iter()
        .position(|g| idx.get_str(g.gene_name) == "FLT3")
        .unwrap() as u32;
    let flt3_seq = idx.gene_seq(flt3_gid);
    let mut rc_neg = ClipCluster::default();
    let mut out_rn = spacer.to_vec();
    out_rn.extend_from_slice(&flt3_seq[200..248]);
    let mut lc_neg = ClipCluster::default();
    let mut out_ln = Vec::new();
    for &b in spacer.iter().rev() {
        out_ln.push(b);
    }
    for &b in flt3_seq[218..266].iter().rev() {
        out_ln.push(b);
    }
    for i in 0..10u32 {
        rc_neg.record_outward_clip(&out_rn, 37, false, 300 + i);
        lc_neg.record_outward_clip(&out_ln, 37, false, 400 + i);
    }
    let mut cl_neg = FxHashMap::default();
    cl_neg.insert(
        ClipBreakKey {
            gene_id: flt3_gid,
            csg_pos: 266,
            is_right_clip: true,
        },
        rc_neg,
    );
    cl_neg.insert(
        ClipBreakKey {
            gene_id: flt3_gid,
            csg_pos: 200,
            is_right_clip: false,
        },
        lc_neg,
    );
    let neg_calls = detect_long_itds_from_clips(&idx, &cl_neg, 4, 3);
    assert_eq!(neg_calls.len(), 1, "- strand left+right clips must merge into 1 call");
    assert_eq!(neg_calls[0].alt_count, 20);
    // Applying VCF call to genomic chr13[3000..3600] and taking revcomp must match mutant transcript!
    let mut expected_neg_tx = Vec::new();
    expected_neg_tx.extend_from_slice(&flt3_seq[..266]);
    expected_neg_tx.extend_from_slice(spacer);
    expected_neg_tx.extend_from_slice(&flt3_seq[200..266]);
    expected_neg_tx.extend_from_slice(&flt3_seq[266..600]);
    let rel_n = (neg_calls[0].key.pos as usize) - 3001;
    let mut recon_neg_g = Vec::new();
    recon_neg_g.extend_from_slice(&chr13[3000..3000 + rel_n]);
    recon_neg_g.extend_from_slice(neg_calls[0].key.alt_seq.as_bytes());
    recon_neg_g.extend_from_slice(&chr13[3000 + rel_n + neg_calls[0].key.ref_seq.len()..3600]);
    assert_eq!(
        revcomp(&recon_neg_g),
        expected_neg_tx,
        "- strand spacer ITD call must reproduce exact mutant transcript sequence"
    );

    // 3. LO-P2-2: - strand ITD ending at exact exon 1 boundary (dup_end_csg = 600, genomic 3001)
    let mut cl_bnd = FxHashMap::default();
    let mut lc_bnd = ClipCluster::default();
    let out_bnd: Vec<u8> = flt3_seq[552..600].iter().rev().copied().collect();
    for i in 0..10u32 {
        lc_bnd.record_outward_clip(&out_bnd, 37, false, 500 + i);
    }
    cl_bnd.insert(
        ClipBreakKey {
            gene_id: flt3_gid,
            csg_pos: 540,
            is_right_clip: false,
        },
        lc_bnd,
    );
    let bnd_calls = detect_long_itds_from_clips(&idx, &cl_bnd, 4, 3);
    assert_eq!(bnd_calls.len(), 1);
    // Must stay inside Exon 1 (`pos >= 3001`) and NEVER read Exon 2's genomic base across the intron!
    assert!(
        bnd_calls[0].key.pos >= 3001,
        "expected anchor inside Exon 1 (>= 3001), got {}",
        bnd_calls[0].key.pos
    );
    let rel_b = (bnd_calls[0].key.pos as usize) - 3001;
    assert_eq!(
        bnd_calls[0].key.ref_seq.as_bytes(),
        &chr13[3000 + rel_b..3000 + rel_b + bnd_calls[0].key.ref_seq.len()],
        "anchor ref_seq must match actual Exon 1 genomic reference, NOT Exon 2 across the intron"
    );
}

#[test]
fn wave3_lo_p0_4_pileup_gapped_seg_recovers_cis_snv_and_masks_gap_margin() {
    let mut chr7 = clean_dna(777_001, 5000);
    chr7[1600..1602].copy_from_slice(b"GT");
    chr7[2998..3000].copy_from_slice(b"AG");
    let gtf = "\
chr7\tSIM\texon\t1001\t1600\t.\t+\t.\tgene_id \"GC\"; gene_name \"CISIND\"; transcript_id \"TC1\";
chr7\tSIM\texon\t3001\t3300\t.\t+\t.\tgene_id \"GC\"; gene_name \"CISIND\"; transcript_id \"TC1\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("cisind.lidx");
    build_index_from_memory(
        &[("chr7", &chr7)],
        &refset,
        &idx_path,
        &IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();
    let decoy_mask = DecoyNodeMask::build(&idx);

    let tx_wt: Vec<u8> = [&chr7[1000..1600], &chr7[3000..3300]].concat();
    let snv_alt = diff_base(tx_wt[249]);
    let gap_adj_alt = diff_base(tx_wt[274]); // 1 bp immediately before 1-bp deletion at offset 275!
    // Haplotype 2: SNV at offset 249 (genomic 1250), gap-adjacent error at offset 274 (genomic 1275),
    // and 1-bp deletion at offset 275 (genomic 1276).
    let mut tx_hap2 = Vec::with_capacity(tx_wt.len() - 1);
    tx_hap2.extend_from_slice(&tx_wt[..249]);
    tx_hap2.push(snv_alt);
    tx_hap2.extend_from_slice(&tx_wt[250..274]);
    tx_hap2.push(gap_adj_alt);
    tx_hap2.extend_from_slice(&tx_wt[276..]);

    let mut pairs = Vec::new();
    for k in 0..60usize {
        let s = 200 + (k % 35);
        pairs.push((tx_wt[s..s + 100].to_vec(), revcomp(&tx_wt[s + 100..s + 200])));
        pairs.push((
            tx_hap2[s..s + 100].to_vec(),
            revcomp(&tx_hap2[s + 100..s + 200]),
        ));
    }
    let r1_p = dir.path().join("r1.fq");
    let r2_p = dir.path().join("r2.fq");
    write_pe_fastq(&r1_p, &r2_p, &pairs);

    let mut pcfg = ProfileConfig {
        r1: r1_p,
        r2: Some(r2_p),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;
    let prof = run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg).unwrap();
    let calls = call_variants(
        &idx,
        &prof,
        None,
        None,
        None,
        None,
        None,
        &VariantCallConfig::default(),
    );

    // Cis-linked SNV at genomic 1250 (25 bp away from the 1-bp deletion) must be recovered as PASS!
    let cis_snv = calls
        .iter()
        .find(|c| !c.is_indel && c.pos == 1250 && c.alt_seq.as_bytes() == [snv_alt])
        .unwrap_or_else(|| panic!("expected cis-linked SNV at chr7:1250! Calls: {calls:#?}"));
    assert!(cis_snv.is_pass());
    assert_eq!(cis_snv.alt_count, 60);

    // Gap-adjacent mismatch 1 bp from the deletion (genomic 1275) must remain masked (not called as PASS SNV)!
    let gap_fp = calls
        .iter()
        .find(|c| !c.is_indel && c.pos == 1275 && c.is_pass());
    assert!(
        gap_fp.is_none(),
        "gap-adjacent mismatch within ±2 bp of indel must be masked, got: {gap_fp:?}"
    );
}

#[test]
fn wave3_lo_p1_1_and_p1_2_fusion_runx1_runx1t1_and_span_only_breakpoint() {
    let mut chr21 = clean_dna(21_001, 4000);
    let mut chr8 = clean_dna(8_001, 4000);
    let mut chr10 = clean_dna(10_001, 4000);
    let mut chr11 = clean_dna(11_001, 4000);
    let mut chr12 = clean_dna(12_001, 4000);
    let mut chr14 = clean_dna(14_001, 4000);
    // True paralog pair ZNF33A (chr12) & ZNF33B (chr14) sharing a 60-bp homologous paralog stretch
    // inside the causal breakpoint flank (`[1180..1240]`, 60–120 bp upstream of the exon-1 junction at 1300).
    chr14[1180..1240].copy_from_slice(&chr12[1180..1240]);

    for c in [&mut chr21, &mut chr8, &mut chr10] {
        c[1300..1302].copy_from_slice(b"CT");
        c[1998..2000].copy_from_slice(b"AC");
    }
    for c in [&mut chr11, &mut chr12, &mut chr14] {
        c[1300..1302].copy_from_slice(b"GT");
        c[1998..2000].copy_from_slice(b"AG");
    }
    let chr15 = clean_dna(15_001, 4000);
    let chr16 = clean_dna(16_001, 4000);

    let gtf = "\
chr21\tSIM\texon\t2001\t2300\t.\t-\t.\tgene_id \"GR1\"; gene_name \"RUNX1\"; transcript_id \"TR1\";
chr21\tSIM\texon\t1001\t1300\t.\t-\t.\tgene_id \"GR1\"; gene_name \"RUNX1\"; transcript_id \"TR1\";
chr8\tSIM\texon\t2001\t2300\t.\t-\t.\tgene_id \"GR2\"; gene_name \"RUNX1T1\"; transcript_id \"TR2\";
chr8\tSIM\texon\t1001\t1300\t.\t-\t.\tgene_id \"GR2\"; gene_name \"RUNX1T1\"; transcript_id \"TR2\";
chr10\tSIM\texon\t2001\t2300\t.\t-\t.\tgene_id \"GSA\"; gene_name \"SPANA\"; transcript_id \"TSA\";
chr10\tSIM\texon\t1001\t1300\t.\t-\t.\tgene_id \"GSA\"; gene_name \"SPANA\"; transcript_id \"TSA\";
chr11\tSIM\texon\t1001\t1300\t.\t+\t.\tgene_id \"GSB\"; gene_name \"SPANB\"; transcript_id \"TSB\";
chr11\tSIM\texon\t2001\t2300\t.\t+\t.\tgene_id \"GSB\"; gene_name \"SPANB\"; transcript_id \"TSB\";
chr12\tSIM\texon\t1001\t1300\t.\t+\t.\tgene_id \"GZA\"; gene_name \"ZNF33A\"; transcript_id \"TZA\";
chr12\tSIM\texon\t2001\t2300\t.\t+\t.\tgene_id \"GZA\"; gene_name \"ZNF33A\"; transcript_id \"TZA\";
chr14\tSIM\texon\t1001\t1300\t.\t+\t.\tgene_id \"GZB\"; gene_name \"ZNF33B\"; transcript_id \"TZB\";
chr14\tSIM\texon\t2001\t2300\t.\t+\t.\tgene_id \"GZB\"; gene_name \"ZNF33B\"; transcript_id \"TZB\";
chr15\tSIM\texon\t1001\t1600\t.\t+\t.\tgene_id \"GPT\"; gene_name \"PTEN\"; transcript_id \"TPT\";
chr16\tSIM\texon\t1001\t1600\t.\t+\t.\tgene_id \"GPP\"; gene_name \"PTENP1\"; transcript_id \"TPP\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("fus.lidx");
    build_index_from_memory(
        &[
            ("chr21", &chr21),
            ("chr8", &chr8),
            ("chr10", &chr10),
            ("chr11", &chr11),
            ("chr12", &chr12),
            ("chr14", &chr14),
            ("chr15", &chr15),
            ("chr16", &chr16),
        ],
        &refset,
        &idx_path,
        &IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();
    let decoy_mask = DecoyNodeMask::build(&idx);

    let gene_seq = |name: &str| -> Vec<u8> {
        let gid = idx
            .genes()
            .iter()
            .position(|g| idx.get_str(g.gene_name) == name)
            .unwrap() as u32;
        idx.gene_seq(gid).to_vec()
    };

    let mut pairs = Vec::new();
    // 1. RUNX1::RUNX1T1 (0 shared 17-mers -> MUST PASS!)
    let runx1 = gene_seq("RUNX1");
    let runx1t1 = gene_seq("RUNX1T1");
    let chim_aml: Vec<u8> = [&runx1[..300], &runx1t1[300..]].concat();
    for k in 0..12usize {
        let left_a = 30 + k * 3;
        let s = 300 - left_a;
        pairs.push((
            chim_aml[s..s + 100].to_vec(),
            revcomp(&chim_aml[s + 100..s + 200]),
        ));
    }

    // 2. SPANA(-)::SPANB(+) spanning-only with R1 ending at exact end of Exon 1 (csg_off=300 -> last base genomic 2001!)
    let spana = gene_seq("SPANA");
    let spanb = gene_seq("SPANB");
    for k in 0..12usize {
        let off_end = if k < 5 { 300 } else { 290 - k * 3 };
        let s_b = 300 + k * 7;
        pairs.push((
            spana[off_end - 100..off_end].to_vec(),
            revcomp(&spanb[s_b..s_b + 100]),
        ));
    }

    // 3. ZNF33A::ZNF33B (true paralogs sharing >=1 17-mer -> MUST be HOMOLOGOUS_PARTNERS!)
    let znfa = gene_seq("ZNF33A");
    let znfb = gene_seq("ZNF33B");
    let chim_znf: Vec<u8> = [&znfa[..300], &znfb[300..]].concat();
    for k in 0..12usize {
        let s = 265 - k * 3;
        pairs.push((
            chim_znf[s..s + 100].to_vec(),
            revcomp(&chim_znf[s + 100..s + 200]),
        ));
    }

    // 4. PTEN::PTENP1 (explicit pseudogene P1 suffix -> MUST be HOMOLOGOUS_PARTNERS even at 0 shared 17-mers!)
    let pten = gene_seq("PTEN");
    let ptenp1 = gene_seq("PTENP1");
    let chim_pten: Vec<u8> = [&pten[..300], &ptenp1[300..]].concat();
    for k in 0..12usize {
        let s = 265 - k * 3;
        pairs.push((
            chim_pten[s..s + 100].to_vec(),
            revcomp(&chim_pten[s + 100..s + 200]),
        ));
    }

    let r1_p = dir.path().join("f1.fq");
    let r2_p = dir.path().join("f2.fq");
    write_pe_fastq(&r1_p, &r2_p, &pairs);
    let mut pcfg = ProfileConfig {
        r1: r1_p,
        r2: Some(r2_p),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;
    let prof = run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg).unwrap();
    let fusions = call_fusions(&idx, &prof.fusions, None, &FusionConfig::default());

    let aml = fusions
        .iter()
        .find(|f| f.gene_5p == "RUNX1" && f.gene_3p == "RUNX1T1")
        .unwrap_or_else(|| panic!("expected RUNX1::RUNX1T1 call! Fusions: {fusions:#?}"));
    assert!(
        aml.filters.is_empty(),
        "RUNX1::RUNX1T1 with 0 shared 17-mers must PASS, got filters {:?}",
        aml.filters
    );

    let span = fusions
        .iter()
        .find(|f| f.gene_5p == "SPANA" && f.gene_3p == "SPANB")
        .unwrap_or_else(|| panic!("expected SPANA::SPANB call! Fusions: {fusions:#?}"));
    assert_eq!(
        span.breakpoint_5p, 2001,
        "SPANA(-) span-only breakpoint must be exact Exon 1 3' end (2001), NOT 1300 across intron"
    );

    let znf = fusions
        .iter()
        .find(|f| f.gene_5p == "ZNF33A" && f.gene_3p == "ZNF33B")
        .unwrap_or_else(|| panic!("expected ZNF33A::ZNF33B candidate! Fusions: {fusions:#?}"));
    assert!(znf.filters.contains(&"HOMOLOGOUS_PARTNERS"));

    let pten_f = fusions
        .iter()
        .find(|f| f.gene_5p == "PTEN" && f.gene_3p == "PTENP1")
        .unwrap_or_else(|| panic!("expected PTEN::PTENP1 candidate! Fusions: {fusions:#?}"));
    assert!(pten_f.filters.contains(&"HOMOLOGOUS_PARTNERS"));
}

#[test]
fn wave3_lo_p1_3_wasp_multi_snp_mm_drop_check() {
    let chr1 = clean_dna(13_131, 4000);
    let gtf = "chr1\tSIM\texon\t1001\t1600\t.\t+\t.\tgene_id \"G1\"; gene_name \"G1\"; transcript_id \"T1\";\n";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("wasp.lidx");
    build_index_from_memory(
        &[("chr1", &chr1)],
        &refset,
        &idx_path,
        &IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();
    let decoy_mask = DecoyNodeMask::build(&idx);
    let gseq = idx.gene_seq(0);

    let mut cfg = AlignConfig {
        strand_mode: StrandMode::ForwardFR,
        adapter_rescue: false,
        ..AlignConfig::default()
    };
    let mut scratch = AlignScratch::new(&cfg);

    // 100 bp read with 10 background mismatches => score = 90*2 - 10*4 = 140 (> 130 + 6 = 136,
    // <= 130 + 2*6 = 142!). Flipping 2 SNPs at pos 45 & 55 drops score to 128 < 130 (unmapped).
    let mut raw = gseq[100..200].to_vec();
    for &p in &[20usize, 22, 24, 26, 28, 72, 74, 76, 78, 80] {
        raw[p] = diff_base(raw[p]);
    }
    let out = align_single_read(&idx, &raw, &cfg, &mut scratch);
    let aln = match filter_single_for_variants(&idx, &decoy_mask, out, &raw, &cfg, 4, 4, &mut scratch)
    {
        VariantFilterOutcome::Pass { primary, .. } => primary,
        other => panic!("expected Pass alignment, got {other:?}"),
    };
    assert_eq!(aln.score, 140);
    assert!(
        wasp_needs_flip_check_n(&idx, &aln, 45, raw.len(), 2, &cfg, &decoy_mask),
        "2-SNP flip check must trigger when score=140 <= min_sc(130) + 2*mm_drop(12)"
    );

    // Verify paired wrapper catches the 2-SNP unmapped drop and returns false!
    let r2_raw = revcomp(&gseq[200..300]);
    let mut pa_scratch = AlignScratch::new(&cfg);
    let paired_out = langur_core::align::align_paired_reads(&idx, &raw, &r2_raw, &cfg, &mut pa_scratch);
    let pa = match paired_out {
        langur_core::align::PairedAlignOutcome::Mapped(mut v) => v.remove(0),
        other => panic!("expected paired Mapped, got {other:?}"),
    };
    let flips = [(45usize, diff_base(raw[45])), (55usize, diff_base(raw[55]))];
    cfg.adapter_rescue = false;
    let wasp_ok = wasp_verify_paired_flips(
        &idx,
        &decoy_mask,
        &pa,
        &raw,
        &r2_raw,
        &flips,
        &[],
        &cfg,
        &mut scratch,
    );
    assert!(
        !wasp_ok,
        "wasp_verify_paired_flips must reject 2-SNP flip that causes R1 to drop below min_valid_score"
    );
}

#[test]
fn wave3_lo_p1_4_multiallelic_ref_count_in_ase_vcf_and_compare() {
    let chr1 = clean_dna(14_141, 4000);
    let gtf = "chr1\tSIM\texon\t1001\t1600\t.\t+\t.\tgene_id \"GM\"; gene_name \"MULTI\"; transcript_id \"TM1\";\n";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("multi.lidx");
    build_index_from_memory(
        &[("chr1", &chr1)],
        &refset,
        &idx_path,
        &IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    let pos = 1120u32;
    let ref_b = chr1[pos as usize - 1];
    let alt1 = diff_base(ref_b);
    let alt2 = diff_base(alt1);
    assert_ne!(alt2, ref_b);

    // Site with DP=88: 40 ALT1 + 40 ALT2 + 8 REF!
    let mut prof = make_profile_with_sites(&idx, &[(0, pos, ref_b, alt1, 88, 40)]);
    let key = pack_genomic_key(0, pos);
    let bi2 = match alt2 {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        _ => 3,
    };
    let obs = prof.allele_obs.get_mut(&key).unwrap();
    obs.alt_cnt[bi2] = 40;
    obs.alt_bq_sum[bi2] = 40 * 37;
    obs.alt_end_dist_sum[bi2] = 40 * 35;
    obs.alt_fwd[bi2] = 20;
    obs.alt_rev[bi2] = 20;

    // 1. VCF AD must emit 8,40 (NOT 48,40!)
    let calls = call_variants(&idx, &prof, None, None, None, None, None, &VariantCallConfig::default());
    let snv = calls.iter().find(|c| c.pos == pos).unwrap();
    assert_eq!(snv.ref_count, 8);
    assert_eq!(snv.alt_count, 40);
    let vcf_p = dir.path().join("multi.vcf.gz");
    write_variants_vcf_gz(&vcf_p, "SAMPLE", &idx, &calls).unwrap();
    let vcf = read_gz_text(&vcf_p);
    assert!(
        vcf.contains(":88:8,40:"),
        "VCF AD must report true ref_count=8 (8,40), got:\n{vcf}"
    );

    // 2. ASE must report Ref_Count=8, Alt_Count=40, DP=48 (NOT Ref_Count=48, DP=88!)
    let ase = call_ase(&idx, &prof, None, None, &AseConfig::default());
    let asnp = ase.snps.iter().find(|s| s.pos == pos).unwrap();
    assert_eq!(asnp.ref_count, 8);
    assert_eq!(asnp.alt_count, 40);
    assert_eq!(asnp.dp, 48);

    // 3. Compare Delta_ASE must also report ctrl_ref=8 (not 48!)
    let ctrl_balanced = make_profile_with_sites(&idx, &[(0, pos, ref_b, alt1, 80, 40)]);
    let cmp = compare_profiles(
        &idx,
        "Case",
        "Ctrl",
        &prof,
        &ctrl_balanced,
        None,
        None,
        None,
        None,
        &CompareConfig::default(),
    );
    let da = cmp.diff_ase.iter().find(|s| s.pos == pos).unwrap();
    assert_eq!(da.case_ref, 8);
    assert_eq!(da.case_alt, 40);
}

#[test]
fn wave3_lo_p1_5_p1_6_p2_1_p2_5_compare_symmetry_nmd_escape_and_hom_both() {
    let chr1 = clean_dna(15_001, 4000);
    let chr2 = clean_dna(15_002, 4000);
    let chr3 = clean_dna(15_003, 4000);
    let mut c1 = chr1;
    // Plant clean coding exon on chr1 (1001..1300) with ATG at 1001 and CAG at 1031 (c.31 -> p.Q11* Start_Proximal!)
    c1[1000..1003].copy_from_slice(b"ATG");
    for off in (1003..1297).step_by(3) {
        c1[off..off + 3].copy_from_slice(b"GCT");
    }
    c1[1030..1033].copy_from_slice(b"CAG"); // c.31C>T -> p.Q11* (Start_Proximal escape!)
    c1[1297..1300].copy_from_slice(b"GCT");
    c1[1300..1302].copy_from_slice(b"GT");
    c1[1998..2000].copy_from_slice(b"AG");
    for off in (2000..2297).step_by(3) {
        c1[off..off + 3].copy_from_slice(b"GCT");
    }
    c1[2297..2300].copy_from_slice(b"TAA");

    let gtf = "\
chr1\tSIM\tgene\t1001\t2300\t.\t+\t.\tgene_id \"G1\"; gene_name \"G1\"; gene_type \"protein_coding\";
chr1\tSIM\ttranscript\t1001\t2300\t.\t+\t.\tgene_id \"G1\"; gene_name \"G1\"; transcript_id \"T1\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chr1\tSIM\texon\t1001\t1300\t.\t+\t.\tgene_id \"G1\"; gene_name \"G1\"; transcript_id \"T1\";
chr1\tSIM\tCDS\t1001\t1300\t.\t+\t0\tgene_id \"G1\"; gene_name \"G1\"; transcript_id \"T1\";
chr1\tSIM\texon\t2001\t2300\t.\t+\t.\tgene_id \"G1\"; gene_name \"G1\"; transcript_id \"T1\";
chr1\tSIM\tCDS\t2001\t2297\t.\t+\t0\tgene_id \"G1\"; gene_name \"G1\"; transcript_id \"T1\";
chr1\tSIM\tstop_codon\t2298\t2300\t.\t+\t0\tgene_id \"G1\"; gene_name \"G1\"; transcript_id \"T1\";
chr2\tSIM\texon\t1001\t2500\t.\t+\t.\tgene_id \"G2\"; gene_name \"G2\"; transcript_id \"T2\";
chr3\tSIM\texon\t1001\t2500\t.\t+\t.\tgene_id \"G3\"; gene_name \"G3\"; transcript_id \"T3\";
";
    let dir = tempdir().unwrap();
    let gtf_p = dir.path().join("cmp.gtf");
    std::fs::write(&gtf_p, gtf).unwrap();
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let idx_path = dir.path().join("cmp.lidx");
    build_index_from_memory(
        &[("chr1", &c1), ("chr2", &chr2), ("chr3", &chr3)],
        &refset,
        &idx_path,
        &IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();
    let orf = OrfAnnotator::from_gtf(&gtf_p, &idx).unwrap();

    let mut sites_a = Vec::new();
    let mut sites_b = Vec::new();
    // 20 shared HomAlt + 10 shared Het + 1 opposite homozygote on chr2/chr3 (spaced >= 50 bp apart)
    for k in 0..20u32 {
        let pos = 1050 + k * 50;
        let rb = chr2[pos as usize - 1];
        let ab = diff_base(rb);
        sites_a.push((1, pos, rb, ab, 40, 40));
        sites_b.push((1, pos, rb, ab, 40, 40));
    }
    for k in 0..10u32 {
        let pos = 1050 + k * 50;
        let rb = chr3[pos as usize - 1];
        let ab = diff_base(rb);
        sites_a.push((2, pos, rb, ab, 40, 20));
        sites_b.push((2, pos, rb, ab, 40, 20));
    }
    // 1 opposite-homozygote site on chr3 -> hom_both_count=21, opp_hom_count=1, shared_kinship_snps=31+
    let opp_pos = 1650u32;
    let opp_rb = chr3[opp_pos as usize - 1];
    sites_a.push((2, opp_pos, opp_rb, diff_base(opp_rb), 40, 40));
    sites_b.push((2, opp_pos, opp_rb, diff_base(opp_rb), 40, 0));

    // Adversarial symmetry sites on chr1 (spaced >= 40 bp apart)
    // Site 0 (1031): Start-proximal nonsense C>T (c.31C>T -> p.Q11* Start_Proximal) acquired in A
    sites_a.push((0, 1031, b'C', b'T', 100, 40));
    sites_b.push((0, 1031, b'C', b'T', 100, 0));
    // Site 1 (1080): B=50/100 PASS, A=4/100 LOW_VAF -> LostOrDepleted in (A,B), ClonalExpansion in (B,A)
    let rb1 = c1[1079];
    sites_a.push((0, 1080, rb1, diff_base(rb1), 100, 4));
    sites_b.push((0, 1080, rb1, diff_base(rb1), 100, 50));
    // Site 2 (1130): A=8/100 PASS, B=0/100 -> Acquired in (A,B), LostOrDepleted in (B,A)
    let rb2 = c1[1129];
    sites_a.push((0, 1130, rb2, diff_base(rb2), 100, 8));
    sites_b.push((0, 1130, rb2, diff_base(rb2), 100, 0));
    // Site 3 (1180): Delta_ASE symmetry (A=25/100, B=90/100)
    let rb3 = c1[1179];
    sites_a.push((0, 1180, rb3, diff_base(rb3), 100, 25));
    sites_b.push((0, 1180, rb3, diff_base(rb3), 100, 90));

    let prof_a = make_profile_with_sites(&idx, &sites_a);
    let prof_b = make_profile_with_sites(&idx, &sites_b);
    let cfg = CompareConfig::default();

    let ab = compare_profiles(&idx, "CaseA", "CtrlB", &prof_a, &prof_b, None, None, Some(&orf), None, &cfg);
    let ba = compare_profiles(&idx, "CtrlB", "CaseA", &prof_b, &prof_a, None, None, Some(&orf), None, &cfg);

    // LO-P1-5 Site 1 symmetry
    let s1_ab = ab.variants.iter().find(|v| v.call.chrom == "chr1" && v.call.pos == 1080).unwrap();
    let s1_ba = ba.variants.iter().find(|v| v.call.chrom == "chr1" && v.call.pos == 1080).unwrap();
    assert_eq!(s1_ab.class, CompareVariantClass::LostOrDepleted);
    assert!(s1_ab.call.is_pass());
    assert_eq!(s1_ba.class, CompareVariantClass::ClonalExpansion);

    // LO-P1-5 Site 2 symmetry
    let s2_ab = ab.variants.iter().find(|v| v.call.chrom == "chr1" && v.call.pos == 1130).unwrap();
    let s2_ba = ba.variants.iter().find(|v| v.call.chrom == "chr1" && v.call.pos == 1130).unwrap();
    assert_eq!(s2_ab.class, CompareVariantClass::Acquired);
    assert_eq!(s2_ba.class, CompareVariantClass::LostOrDepleted);

    // LO-P1-5 Site 3 Delta_ASE symmetry
    let d3_ab = ab.diff_ase.iter().find(|s| s.chrom == "chr1" && s.pos == 1180).unwrap();
    let d3_ba = ba.diff_ase.iter().find(|s| s.chrom == "chr1" && s.pos == 1180).unwrap();
    assert!((d3_ab.fisher_p - d3_ba.fisher_p).abs() < 1e-12);
    assert!((d3_ab.delta_alt_frac + d3_ba.delta_alt_frac).abs() < 1e-9);

    // LO-P1-6: NMD_Status must emit Start_Proximal (not NMD_Sensitive!)
    let s0_ab = ab.variants.iter().find(|v| v.call.chrom == "chr1" && v.call.pos == 1031).unwrap();
    assert_eq!(s0_ab.call.orf.nmd_escape, NmdEscape::StartProximal);
    let var_tsv = dir.path().join("cmp.variants.tsv.gz");
    write_compare_variants_tsv_gz(&var_tsv, &ab.variants).unwrap();
    let vtxt = read_gz_text(&var_tsv);
    let row_1031 = vtxt.lines().find(|l| l.starts_with("chr1\t1031\t")).unwrap();
    assert!(
        row_1031.contains("\tStart_Proximal\t"),
        "Start_Proximal NMD escape must not be masked as NMD_Sensitive! Row: {row_1031}"
    );

    // LO-P2-1: compare.qc.tsv must display hom_both_count (NOT shared_kinship_snps) for Opp_Hom_Rate
    let qc_tsv = dir.path().join("cmp.qc.tsv");
    write_compare_qc_tsv(&qc_tsv, &ab).unwrap();
    let qtxt = std::fs::read_to_string(&qc_tsv).unwrap();
    let opp_line = qtxt.lines().find(|l| l.starts_with("Opp_Hom_Rate\t")).unwrap();
    let expected_denom = format!("({}/{})", ab.qc.opp_hom_count, ab.qc.hom_both_count);
    assert!(
        opp_line.contains(&expected_denom) && ab.qc.hom_both_count < ab.qc.shared_kinship_snps,
        "Opp_Hom_Rate line must use hom_both_count denominator {expected_denom}, got: {opp_line}"
    );
}

#[test]
fn wave3_lo_p2_3_and_p2_4_cnv_excludes_mt_and_pure_ins_after_cds() {
    // LO-P2-3: non-human index with chrM -> canonical_chrom("chrM") == "MT" must be excluded from CNV!
    let chr_a = clean_dna(23_001, 4000);
    let chr_m = clean_dna(23_002, 4000);
    // LO-P2-4: + strand coding gene with 3' UTR for pure_ins_after_cds (c.90_*1insGGG)
    let mut chr_u = clean_dna(23_003, 4000);
    chr_u[1000..1003].copy_from_slice(b"ATG");
    for off in (1003..1087).step_by(3) {
        chr_u[off..off + 3].copy_from_slice(b"GCT");
    }
    chr_u[1087..1090].copy_from_slice(b"TAA"); // stop codon = 1088..=1090 (CDS len = 90)
    // 3' UTR 1091..=1200

    let gtf = "\
chrA\tSIM\texon\t1001\t1600\t.\t+\t.\tgene_id \"GA\"; gene_name \"GA\"; transcript_id \"TA\";
chrM\tSIM\texon\t1001\t1600\t.\t+\t.\tgene_id \"GM\"; gene_name \"MTGENE\"; transcript_id \"TM\";
chrU\tSIM\tgene\t1001\t1200\t.\t+\t.\tgene_id \"GU\"; gene_name \"POS_UTR3\"; gene_type \"protein_coding\";
chrU\tSIM\ttranscript\t1001\t1200\t.\t+\t.\tgene_id \"GU\"; gene_name \"POS_UTR3\"; transcript_id \"TU\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chrU\tSIM\texon\t1001\t1200\t.\t+\t.\tgene_id \"GU\"; gene_name \"POS_UTR3\"; transcript_id \"TU\";
chrU\tSIM\tCDS\t1001\t1087\t.\t+\t0\tgene_id \"GU\"; gene_name \"POS_UTR3\"; transcript_id \"TU\";
chrU\tSIM\tstop_codon\t1088\t1090\t.\t+\t0\tgene_id \"GU\"; gene_name \"POS_UTR3\"; transcript_id \"TU\";
";
    let dir = tempdir().unwrap();
    let gtf_p = dir.path().join("p2.gtf");
    std::fs::write(&gtf_p, gtf).unwrap();
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let idx_path = dir.path().join("p2.lidx");
    build_index_from_memory(
        &[("chrA", &chr_a), ("chrM", &chr_m), ("chrU", &chr_u)],
        &refset,
        &idx_path,
        &IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    // LO-P2-3: chrM must NOT appear in CNV arms!
    let prof = make_profile_with_sites(&idx, &[]);
    let cnv = call_cnv_and_amplicons(&idx, &prof, None, None, None, None, &CnvConfig::default());
    assert!(
        cnv.arms.iter().all(|a| a.chrom != "chrM" && a.chrom != "MT"),
        "mitochondrial contig chrM/MT must be excluded from autosomal CNV: {:#?}",
        cnv.arms
    );

    // LO-P2-4 (via Wave 1 genomics-anno): pure insertion immediately after stop codon (anchor = 1090, last base of TAA)
    let orf = OrfAnnotator::from_gtf(&gtf_p, &idx).unwrap();
    let chru_cid = idx
        .chroms()
        .iter()
        .position(|c| idx.get_str(c.name) == "chrU")
        .unwrap() as u32;
    let ann = orf.annotate_variant(chru_cid, 1090, b"A", b"AGGG");
    assert_eq!(
        ann.hgvsc, "c.90_*1insGGG",
        "Wave 1 genomics-anno pure_ins_after_cds must emit c.90_*1insGGG (not c.*1_*2insGGG)"
    );
}

#[test]
fn round3_lo2_p1_2_and_p2_1_compare_triallelic_cnv_and_low_dp_symmetry() {
    let chr1 = clean_dna(31_001, 5000);
    let gtf = "\
chr1\tSIM\texon\t1001\t3500\t.\t+\t.\tgene_id \"G1\"; gene_name \"G1\"; transcript_id \"T1\";
";
    let dir = tempdir().unwrap();
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let idx_path = dir.path().join("r3_cmp.lidx");
    build_index_from_memory(
        &[("chr1", &chr1)],
        &refset,
        &idx_path,
        &IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    // Build held-out triallelic site (pos=1500): ref=b0, alt1=b1, alt2=b2
    // Case: 0 REF / 42 ALT1 / 42 ALT2 (dp=84); Ctrl: 42 REF / 42 ALT1 / 0 ALT2 (dp=84).
    let pos_tri = 1500u32;
    let b0 = chr1[pos_tri as usize - 1];
    let b1 = diff_base(b0);
    let b2 = diff_base(b1);
    let b2 = if b2 == b0 { diff_base(b2) } else { b2 };
    let bidx = |b: u8| match b {
        b'A' => 0usize,
        b'C' => 1,
        b'G' => 2,
        _ => 3,
    };
    let add_second_alt = |prof: &mut ProfileResult<FxHashMap<u64, AlleleObs>>,
                          pos: u32,
                          alt2: u8,
                          cnt: u32| {
        let key = pack_genomic_key(0, pos);
        let bi2 = bidx(alt2);
        let obs = prof.allele_obs.get_mut(&key).unwrap();
        obs.alt_cnt[bi2] = cnt;
        obs.alt_bq_sum[bi2] = cnt * 37;
        obs.alt_end_dist_sum[bi2] = cnt * 35;
        obs.alt_fwd[bi2] = cnt / 2;
        obs.alt_rev[bi2] = cnt - cnt / 2;
        for s in 0..cnt.min(12) {
            obs.alt_starts[bi2].record(s * 7 + 3);
        }
    };

    // LO2-P1-2 compare: Case (0 REF, 42 ALT1, 42 ALT2) vs Ctrl (42 REF, 42 ALT1, 0 ALT2)
    let mut prof_case = make_profile_with_sites(&idx, &[(0, pos_tri, b0, b1, 84, 42)]);
    add_second_alt(&mut prof_case, pos_tri, b2, 42);
    let prof_ctrl = make_profile_with_sites(&idx, &[(0, pos_tri, b0, b1, 84, 42)]);
    let cmp = compare_profiles(
        &idx,
        "CaseTri",
        "CtrlTri",
        &prof_case,
        &prof_ctrl,
        None,
        None,
        None,
        None,
        &CompareConfig::default(),
    );
    let v_b1 = cmp
        .variants
        .iter()
        .find(|v| v.call.pos == pos_tri && v.call.alt_seq.as_bytes() == [b1])
        .expect("alt1 must be present");
    assert_eq!(v_b1.case_ref, 0, "true Case REF count must be 0 (not 42)");
    assert_eq!(v_b1.ctrl_ref, 42, "true Ctrl REF count must be 42");
    assert_eq!(
        v_b1.class,
        CompareVariantClass::ClonalExpansion,
        "0 REF vs 42 REF must be differential ClonalExpansion, not Shared"
    );
    assert!(v_b1.fisher_p < 1e-6);

    let vcf_p = dir.path().join("tri_cmp.vcf.gz");
    write_compare_variants_vcf_gz(&vcf_p, "CaseTri", "CtrlTri", &idx, &cmp.variants).unwrap();
    let vcf_txt = read_gz_text(&vcf_p);
    let row_b1 = vcf_txt
        .lines()
        .find(|l| {
            l.starts_with("chr1\t1500\t")
                && l.split('\t').nth(4) == Some(std::str::from_utf8(&[b1]).unwrap())
        })
        .expect("VCF row for alt1");
    assert!(
        row_b1.contains(":0,42:") && row_b1.contains(":42,42:"),
        "Compare VCF AD must emit true ref=dp-tot_alt (0,42 and 42,42), got: {row_b1}"
    );

    // LO2-P1-2 CNV: 12 held-out triallelic sites (0 REF / 35 ALT1 / 35 ALT2, dp=70) must admit 0 het BAF anchors
    let mut base_tri = Vec::new();
    let mut second_alts = Vec::new();
    for k in 0..12u32 {
        let p = 1100 + k * 80;
        let rb = chr1[p as usize - 1];
        let a1 = diff_base(rb);
        let a2 = diff_base(a1);
        let a2 = if a2 == rb { diff_base(a2) } else { a2 };
        base_tri.push((0u32, p, rb, a1, 70u32, 35u32));
        second_alts.push((p, a2, 35u32));
    }
    let mut prof_cnv = make_profile_with_sites(&idx, &base_tri);
    for (p, a2, c) in second_alts {
        add_second_alt(&mut prof_cnv, p, a2, c);
    }
    let cnv = call_cnv_and_amplicons(&idx, &prof_cnv, None, None, None, None, &CnvConfig::default());
    let total_het: usize = cnv.arms.iter().map(|a| a.num_het_snps).sum();
    assert_eq!(
        total_het, 0,
        "triallelic 0-REF sites must never be admitted as diploid het BAF anchors"
    );

    // LO2-P2-1: held-out low-depth compare symmetry (A: 7/8 PASS < min_control_dp=10 vs B: 0/40)
    let pos_low = 2100u32;
    let r_low = chr1[pos_low as usize - 1];
    let a_low = diff_base(r_low);
    let prof_a = make_profile_with_sites(&idx, &[(0, pos_low, r_low, a_low, 8, 7)]);
    let prof_b = make_profile_with_sites(&idx, &[(0, pos_low, r_low, a_low, 40, 0)]);
    let mut low_cfg = CompareConfig::default();
    low_cfg.var_cfg.min_dp = 6; // mirrors canonical splice-flank min_dp=5 < min_control_dp=10
    let ab = compare_profiles(
        &idx,
        "A",
        "B",
        &prof_a,
        &prof_b,
        None,
        None,
        None,
        None,
        &low_cfg,
    );
    let ba = compare_profiles(
        &idx,
        "B",
        "A",
        &prof_b,
        &prof_a,
        None,
        None,
        None,
        None,
        &low_cfg,
    );
    let v_ab = ab.variants.iter().find(|v| v.call.pos == pos_low).unwrap();
    let v_ba = ba.variants.iter().find(|v| v.call.pos == pos_low).unwrap();
    assert_eq!(v_ab.class, CompareVariantClass::Acquired);
    assert_eq!(v_ba.class, CompareVariantClass::LostOrDepleted);
}

#[test]
fn round3_lo2_p1_3_and_p1_4_splice_flank_heldout_and_u32_deep_clips() {
    let intron_ref = b"GTAAGTCCAGTCAGCTTGAC".to_vec(); // 20 bp
    let key = ClipBreakKey {
        gene_id: 0,
        csg_pos: 400,
        is_right_clip: true,
    };
    let site_pos = SpliceFlankSite {
        gene_id: 0,
        chrom_id: 0,
        boundary_csg_pos: 400,
        is_donor: true,
        intron_base1_gpos: 3001,
        is_pos_strand: true,
        outward_intron_ref: intron_ref.clone(),
    };

    // 1. LO2-P1-4: 90,000 WT + 22,500 MUT = 112,500 clips (true VAF 20.0% < 25%) must be REJECTED (u32 no wrap)
    {
        let mut mut1 = intron_ref.clone();
        mut1[0] = b'A';
        let mut cl = ClipCluster::default();
        for i in 0..90_000u32 {
            cl.record_outward_clip(&intron_ref, 37, true, i);
        }
        for i in 0..22_500u32 {
            cl.record_outward_clip(&mut1, 37, true, 100_000 + i);
        }
        let mut map = FxHashMap::default();
        map.insert(key, cl);
        let calls = call_splice_flank_mutations(&map, std::slice::from_ref(&site_pos), 4, 3);
        assert!(
            calls.is_empty(),
            "LO2-P1-4: 20% VAF at 112,500 clips must be rejected without u16 wraparound, got: {calls:?}"
        );
    }

    // 2. LO2-P1-3: held-out ov=12 with canonical splice mutation (+1) + trans germline het SNP (+8) -> 2 calls
    {
        let mut h1 = intron_ref[..12].to_vec();
        h1[0] = b'A'; // +1 G>A
        let mut h2 = intron_ref[..12].to_vec();
        h2[7] = b'G'; // +8 C>G (trans het SNP)
        let mut cl = ClipCluster::default();
        for i in 0..20u32 {
            cl.record_outward_clip(&h1, 37, true, i);
            cl.record_outward_clip(&h2, 37, true, 1000 + i);
        }
        let mut map = FxHashMap::default();
        map.insert(key, cl);
        let calls = call_splice_flank_mutations(&map, std::slice::from_ref(&site_pos), 4, 3);
        assert_eq!(
            calls.len(),
            2,
            "LO2-P1-3: ov=12 with splice mut + trans germline het SNP must recover both, got: {calls:?}"
        );
    }

    // 3. LO2-P1-3: held-out low-depth tail anomaly (30 clips ov=15 + 8 clips ov=12, tail pos 14 noisy) -> 1 call
    {
        let mut mut_long = intron_ref[..15].to_vec();
        mut_long[1] = b'C'; // +2 T>C
        let mut noisy_long = mut_long.clone();
        noisy_long[14] = b'A'; // noisy tail base at d=14 (ref='C')
        let short_mut = mut_long[..12].to_vec();
        let mut cl = ClipCluster::default();
        for i in 0..26u32 {
            cl.record_outward_clip(&mut_long, 37, true, i);
        }
        for i in 0..4u32 {
            cl.record_outward_clip(&noisy_long, 37, true, 100 + i);
        }
        for i in 0..8u32 {
            cl.record_outward_clip(&short_mut, 37, true, 200 + i);
        }
        // Add 6 more noisy tail clips at pos 14 with a third base so pos 14 has 10/36 (<85% ref+alt)
        let mut noisy_long2 = mut_long.clone();
        noisy_long2[14] = b'T';
        for i in 0..4u32 {
            cl.record_outward_clip(&noisy_long2, 37, true, 300 + i);
        }
        let mut map = FxHashMap::default();
        map.insert(key, cl);
        let calls = call_splice_flank_mutations(&map, std::slice::from_ref(&site_pos), 4, 3);
        assert_eq!(
            calls.len(),
            1,
            "LO2-P1-3: 1 noisy tail position must be tolerated, got: {calls:?}"
        );
        assert_eq!(calls[0].pos, 3002);
    }

    // 4. LO2-P1-3: held-out -strand T>C ADAR editing cluster (2 T>C sites at +2 & +9) -> 0 calls
    {
        let site_neg = SpliceFlankSite {
            gene_id: 0,
            chrom_id: 0,
            boundary_csg_pos: 400,
            is_donor: true,
            intron_base1_gpos: 3000,
            is_pos_strand: false,
            outward_intron_ref: intron_ref.clone(),
        };
        // On -strand, sense A>G corresponds to genomic T>C; outward_intron_ref has 'A' at d=2 and d=3!
        let mut ed1 = intron_ref.clone();
        ed1[2] = b'G'; // sense A>G -> genomic T>C
        let mut ed2 = intron_ref.clone();
        ed2[3] = b'G'; // sense A>G -> genomic T>C
        let mut cl = ClipCluster::default();
        for i in 0..10u32 {
            cl.record_outward_clip(&intron_ref, 37, false, i);
            cl.record_outward_clip(&ed1, 37, false, 100 + i);
            cl.record_outward_clip(&ed2, 37, false, 200 + i);
        }
        let mut map = FxHashMap::default();
        map.insert(key, cl);
        let calls = call_splice_flank_mutations(&map, std::slice::from_ref(&site_neg), 4, 3);
        assert!(
            calls.is_empty(),
            "LO2-P1-3: >=2 same-direction T>C editing sites on -strand must be vetoed, got: {calls:?}"
        );
    }

    // 5. LO2-P1-3 / LO4-P1-2: non-canonical 2-mismatch paralog (d=3, d=9) and 3-mismatch paralog
    //    (d=0, d=6, d=11) are BOTH vetoed at 30% & 70% VAF, while canonical +1 (d=0) phased in CIS
    //    with a single germline het SNP (d=10) recovers canonical +1!
    for &(n_wt, n_para) in &[(70u32, 30u32), (30, 70)] {
        let mut para_nc = intron_ref.clone();
        para_nc[3] = b'C'; // non-canonical cis mismatch 1 (+4 A>C)
        para_nc[9] = b'A'; // non-canonical cis mismatch 2 (+10 G>A)
        let mut cl = ClipCluster::default();
        for i in 0..n_wt {
            cl.record_outward_clip(&intron_ref, 37, true, i);
        }
        for i in 0..n_para {
            cl.record_outward_clip(&para_nc, 37, true, 1000 + i);
        }
        let mut map = FxHashMap::default();
        map.insert(key, cl);
        let calls = call_splice_flank_mutations(&map, std::slice::from_ref(&site_pos), 4, 3);
        assert!(
            calls.is_empty(),
            "LO2-P1-3: non-canonical 2-mismatch paralog ({n_wt} WT / {n_para} paralog) must be vetoed, got: {calls:?}"
        );

        let mut para_3mm = intron_ref.clone();
        para_3mm[0] = b'A'; // +1 G>A
        para_3mm[6] = b'T'; // +7 C>T
        para_3mm[11] = b'A'; // +12 C>A
        let mut cl3 = ClipCluster::default();
        for i in 0..n_wt {
            cl3.record_outward_clip(&intron_ref, 37, true, i);
        }
        for i in 0..n_para {
            cl3.record_outward_clip(&para_3mm, 37, true, 2000 + i);
        }
        let mut map3 = FxHashMap::default();
        map3.insert(key, cl3);
        let calls3 = call_splice_flank_mutations(&map3, std::slice::from_ref(&site_pos), 4, 3);
        assert!(
            calls3.is_empty(),
            "LO4-P1-2: 3-mismatch paralog ({n_wt} WT / {n_para} paralog) must be vetoed, got: {calls3:?}"
        );
    }
}

#[test]
fn round3_lo2_p1_1_and_p1_6_spliced_skipping_fusion_and_paralog_filter() {
    // Held-out LO2-P1-6 paralogs (93.3% id on conserved exon 1, shared_17 == 0, distinct exon 2 so
    // chimeric reads split unambiguously) + RUNX1::RUNX1T1 (1 accidental 17-mer -> PASS)
    // Held-out LO2-P1-1: -strand multi-exon SKIPNEG(-)::PARTNER(+) where 140bp read spans exon1+exon2 of SKIPNEG + exon of PARTNER
    let base_hba = clean_dna(41_001, 2000);
    let base_krt = clean_dna(41_009, 2000);
    let make_conserved_ex1_93pct = |base: &[u8], seed: u64, offset: usize| -> Vec<u8> {
        let mut s = clean_dna(seed, 2000);
        // Copy exon 1 region [1000..1400] at 93.3% identity (1 mismatch every 15 bp => shared_17 == 0!)
        s[1000..1400].copy_from_slice(&base[1000..1400]);
        for i in (1000 + offset..1400).step_by(15) {
            s[i] = diff_base(s[i]);
        }
        s
    };
    let chr_hba1 = base_hba.clone();
    let chr_hba2 = make_conserved_ex1_93pct(&base_hba, 41_101, 3);
    let chr_ubb = clean_dna(41_002, 2000);
    let chr_ubbp4 = clean_dna(41_003, 2000);
    let chr_krt6a = base_krt.clone();
    let chr_krt6b = make_conserved_ex1_93pct(&base_krt, 41_102, 7);
    let chr_runx1 = clean_dna(41_004, 2000);
    let mut chr_runx1t1 = clean_dna(41_005, 2000);
    // Inject 1 accidental shared 17-mer (shared_13 = 5 < 10 -> RUNX1::RUNX1T1 MUST STILL PASS!)
    chr_runx1t1[1120..1137].copy_from_slice(&chr_runx1[1120..1137]);

    // SKIPNEG (- strand, 2 exons: 2501..2600 [len 100] and 1501..1600 [len 100]; intron 1601..2500)
    // Exon1 (5' on -strand) = 2501..2600, Exon2 = 1501..1600 -> 3' end of Exon2 is genomic 1501!
    let mut chr_skip = clean_dna(41_006, 3500);
    chr_skip[1600..1602].copy_from_slice(b"CT");
    chr_skip[2498..2500].copy_from_slice(b"AC");
    let chr_part = clean_dna(41_007, 3000);

    let gtf = "\
chr1\tSIM\texon\t1001\t1800\t.\t+\t.\tgene_id \"GH1\"; gene_name \"HBA1\"; transcript_id \"TH1\";
chr2\tSIM\texon\t1001\t1800\t.\t+\t.\tgene_id \"GH2\"; gene_name \"HBA2\"; transcript_id \"TH2\";
chr3\tSIM\texon\t1001\t1800\t.\t+\t.\tgene_id \"GU1\"; gene_name \"UBB\"; transcript_id \"TU1\";
chr4\tSIM\texon\t1001\t1800\t.\t+\t.\tgene_id \"GU2\"; gene_name \"UBBP4\"; transcript_id \"TU2\";
chr5\tSIM\texon\t1001\t1800\t.\t+\t.\tgene_id \"GK1\"; gene_name \"KRT6A\"; transcript_id \"TK1\";
chr6\tSIM\texon\t1001\t1800\t.\t+\t.\tgene_id \"GK2\"; gene_name \"KRT6B\"; transcript_id \"TK2\";
chr7\tSIM\texon\t1001\t1800\t.\t+\t.\tgene_id \"GR1\"; gene_name \"RUNX1\"; transcript_id \"TR1\";
chr8\tSIM\texon\t1001\t1800\t.\t+\t.\tgene_id \"GR2\"; gene_name \"RUNX1T1\"; transcript_id \"TR2\";
chr9\tSIM\texon\t2501\t2600\t.\t-\t.\tgene_id \"GSN\"; gene_name \"SKIPNEG\"; transcript_id \"TSN\";
chr9\tSIM\texon\t1501\t1600\t.\t-\t.\tgene_id \"GSN\"; gene_name \"SKIPNEG\"; transcript_id \"TSN\";
chr9\tSIM\texon\t501\t800\t.\t-\t.\tgene_id \"GSN\"; gene_name \"SKIPNEG\"; transcript_id \"TSN\";
chr10\tSIM\texon\t1001\t1600\t.\t+\t.\tgene_id \"GPA\"; gene_name \"PARTNER\"; transcript_id \"TPA\";
";
    let dir = tempdir().unwrap();
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let idx_path = dir.path().join("r3_fus.lidx");
    build_index_from_memory(
        &[
            ("chr1", &chr_hba1),
            ("chr2", &chr_hba2),
            ("chr3", &chr_ubb),
            ("chr4", &chr_ubbp4),
            ("chr5", &chr_krt6a),
            ("chr6", &chr_krt6b),
            ("chr7", &chr_runx1),
            ("chr8", &chr_runx1t1),
            ("chr9", &chr_skip),
            ("chr10", &chr_part),
        ],
        &refset,
        &idx_path,
        &IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();
    let decoy = DecoyNodeMask::build(&idx);

    let gseq = |name: &str| -> Vec<u8> {
        let gid = idx
            .genes()
            .iter()
            .position(|g| idx.get_str(g.gene_name) == name)
            .unwrap() as u32;
        idx.gene_seq(gid).to_vec()
    };

    let mut pairs = Vec::new();
    // 1. Paralog/pseudogene negative controls + RUNX1::RUNX1T1 positive control
    for &(ga, gb) in &[
        ("HBA1", "HBA2"),
        ("UBB", "UBBP4"),
        ("KRT6A", "KRT6B"),
        ("RUNX1", "RUNX1T1"),
    ] {
        let sa = gseq(ga);
        let sb = gseq(gb);
        let chim: Vec<u8> = [&sa[..500], &sb[500..]].concat();
        for k in 0..12usize {
            let st = 440 + (k % 25);
            pairs.push((
                chim[st..st + 100].to_vec(),
                revcomp(&chim[st + 100..st + 200]),
            ));
        }
    }

    // 2. LO2-P1-1: -strand spliced-skipping fusion SKIPNEG(exon1+exon2 = csg 0..200) :: PARTNER(csg 0..600)
    //    R1 = 140 bp: 95 bp of SKIPNEG spanning Exon1(45bp)+Exon2(50bp) + 45 bp of PARTNER(0..45)
    //    (skipping Exon3 of SKIPNEG, so primary read is unmapped split across spliced exon1-exon2 + PARTNER!)
    let s_skip = gseq("SKIPNEG");
    let s_part = gseq("PARTNER");
    let chim_skip: Vec<u8> = [&s_skip[..200], &s_part[..]].concat();
    for k in 0..15usize {
        let left_a = 80 + (k % 25); // spans across exon1/exon2 junction at csg_off=100!
        let st = 200 - left_a;
        let r1 = chim_skip[st..st + 140].to_vec();
        let r2 = revcomp(&chim_skip[st + 140..st + 280]);
        pairs.push((r1, r2));
    }

    let r1_p = dir.path().join("r1.fq");
    let r2_p = dir.path().join("r2.fq");
    write_pe_fastq(&r1_p, &r2_p, &pairs);
    let mut pcfg = ProfileConfig {
        r1: r1_p,
        r2: Some(r2_p),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;
    let prof = run_single_pass_profile(&idx, &decoy, &TrackedSiteIndex::empty(), &pcfg).unwrap();
    let calls = call_fusions(&idx, &prof.fusions, None, &FusionConfig::default());

    for &(ga, gb) in &[("HBA1", "HBA2"), ("UBB", "UBBP4"), ("KRT6A", "KRT6B")] {
        let c = calls
            .iter()
            .find(|c| c.gene_5p == ga && c.gene_3p == gb)
            .unwrap_or_else(|| panic!("expected fusion record for {ga}::{gb}"));
        assert!(
            !c.is_pass() && c.filters.contains(&"HOMOLOGOUS_PARTNERS"),
            "{ga}::{gb} must be filtered as HOMOLOGOUS_PARTNERS, got: {c:?}"
        );
    }

    let runx = calls
        .iter()
        .find(|c| c.gene_5p == "RUNX1" && c.gene_3p == "RUNX1T1")
        .expect("RUNX1::RUNX1T1 must be called");
    assert!(
        runx.is_pass(),
        "RUNX1::RUNX1T1 with 1 accidental 17-mer must PASS, got: {runx:?}"
    );

    let skip_fus = calls
        .iter()
        .find(|c| c.gene_5p == "SKIPNEG" && c.gene_3p == "PARTNER")
        .unwrap_or_else(|| panic!("LO2-P1-1: SKIPNEG::PARTNER must be recovered! Calls: {calls:#?}"));
    assert!(skip_fus.is_pass(), "SKIPNEG::PARTNER must PASS: {skip_fus:?}");
    assert_eq!(skip_fus.breakpoint_5p, 1501, "SKIPNEG(-) exon2 3' boundary is 1501");
    assert_eq!(skip_fus.breakpoint_3p, 1001, "PARTNER(+) exon1 5' boundary is 1001");
    assert!(skip_fus.exon_boundary);
}

#[test]
fn round3_lo2_p1_5_and_p2_2_public_wasp_decoy_and_utr_boundary_ins() {
    // LO2-P1-5: public wasp_verify_paired_flips & wasp_verify_single_flip must reject flips that
    // remap to a paralog gene (even when score is high enough to skip the score-only threshold!).
    let chr1 = clean_dna(51_001, 3000);
    let mut chr2 = clean_dna(51_002, 3000);
    let mut chr5 = clean_dna(51_005, 3000);
    // Gene B (chr2): matches Gene A across the read span [1159..1259] differing ONLY at 1200 (1-SNP paralog)
    let alt1 = diff_base(chr1[1199]);
    let alt2 = diff_base(chr1[1209]);
    chr2[1159..1259].copy_from_slice(&chr1[1159..1259]);
    chr2[1199] = alt1;
    // Gene C (chr5): matches Gene A across the read span [1159..1259] differing at 1200 & 1210 (2-SNP paralog)
    // and shares R2 mate region [1300..1400] so paired flip maps cleanly onto Gene C!
    chr5[1159..1259].copy_from_slice(&chr1[1159..1259]);
    chr5[1199] = alt1;
    chr5[1209] = alt2;
    chr5[1300..1400].copy_from_slice(&chr1[1300..1400]);

    // LO2-P2-2: + and - strand coding genes with both 5'-UTR and 3'-UTR for all 4 UTR-boundary pure insertions
    let mut chr3 = clean_dna(51_003, 3000);
    // POS_BOTH (+): exon 1001..1500, 5'UTR=1001..1100, CDS=1101..1397, stop=1398..1400 (len=300), 3'UTR=1401..1500
    chr3[1100..1103].copy_from_slice(b"ATG");
    for off in (1103..1397).step_by(3) {
        chr3[off..off + 3].copy_from_slice(b"GCT");
    }
    chr3[1397..1400].copy_from_slice(b"TAA");

    let mut chr4 = clean_dna(51_004, 3000);
    // NEG_BOTH (-): exon 1001..1500, 5'UTR=1401..1500, CDS=1104..1400 (len=300 w/ stop 1101..1103), 3'UTR=1001..1100
    let mut neg_cds = Vec::with_capacity(300);
    neg_cds.extend_from_slice(b"ATG");
    for _ in 0..98 {
        neg_cds.extend_from_slice(b"GCT");
    }
    neg_cds.extend_from_slice(b"TAA");
    let neg_cds_rc = revcomp(&neg_cds);
    chr4[1100..1400].copy_from_slice(&neg_cds_rc);

    let gtf = "\
chr1\tSIM\texon\t1001\t2000\t.\t+\t.\tgene_id \"GA\"; gene_name \"GA\"; transcript_id \"TA\";
chr2\tSIM\texon\t1001\t2000\t.\t+\t.\tgene_id \"GB\"; gene_name \"GB\"; transcript_id \"TB\";
chr5\tSIM\texon\t1001\t2000\t.\t+\t.\tgene_id \"GC\"; gene_name \"GC\"; transcript_id \"TC\";
chr3\tSIM\tgene\t1001\t1500\t.\t+\t.\tgene_id \"GP\"; gene_name \"POS_BOTH\"; gene_type \"protein_coding\";
chr3\tSIM\ttranscript\t1001\t1500\t.\t+\t.\tgene_id \"GP\"; gene_name \"POS_BOTH\"; transcript_id \"TP\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chr3\tSIM\texon\t1001\t1500\t.\t+\t.\tgene_id \"GP\"; gene_name \"POS_BOTH\"; transcript_id \"TP\";
chr3\tSIM\tCDS\t1101\t1397\t.\t+\t0\tgene_id \"GP\"; gene_name \"POS_BOTH\"; transcript_id \"TP\";
chr3\tSIM\tstop_codon\t1398\t1400\t.\t+\t0\tgene_id \"GP\"; gene_name \"POS_BOTH\"; transcript_id \"TP\";
chr4\tSIM\tgene\t1001\t1500\t.\t-\t.\tgene_id \"GN\"; gene_name \"NEG_BOTH\"; gene_type \"protein_coding\";
chr4\tSIM\ttranscript\t1001\t1500\t.\t-\t.\tgene_id \"GN\"; gene_name \"NEG_BOTH\"; transcript_id \"TN\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chr4\tSIM\texon\t1001\t1500\t.\t-\t.\tgene_id \"GN\"; gene_name \"NEG_BOTH\"; transcript_id \"TN\";
chr4\tSIM\tCDS\t1104\t1400\t.\t-\t0\tgene_id \"GN\"; gene_name \"NEG_BOTH\"; transcript_id \"TN\";
chr4\tSIM\tstop_codon\t1101\t1103\t.\t-\t0\tgene_id \"GN\"; gene_name \"NEG_BOTH\"; transcript_id \"TN\";
";
    let dir = tempdir().unwrap();
    let gtf_p = dir.path().join("r3_wasp_orf.gtf");
    std::fs::write(&gtf_p, gtf).unwrap();
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let idx_path = dir.path().join("r3_wasp_orf.lidx");
    build_index_from_memory(
        &[
            ("chr1", &chr1),
            ("chr2", &chr2),
            ("chr3", &chr3),
            ("chr4", &chr4),
            ("chr5", &chr5),
        ],
        &refset,
        &idx_path,
        &IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..Default::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();
    let decoy = DecoyNodeMask::build(&idx);
    let cfg = AlignConfig {
        strand_mode: StrandMode::ForwardFR,
        ..AlignConfig::default()
    };
    let mut sc1 = AlignScratch::new(&cfg);
    let mut sc2 = AlignScratch::new(&cfg);

    // R1 covers chr1:1160..1260 (unique on GA, but flipping 1200->alt1 & 1210->alt2 matches GB!)
    let r1 = chr1[1159..1259].to_vec();
    let r2 = revcomp(&chr1[1300..1400]);
    let aln1 = match align_single_read(&idx, &r1, &cfg, &mut sc1) {
        langur_core::align::SingleAlignOutcome::Mapped(mut v) => v.remove(0),
        other => panic!("expected r1 mapped, got {other:?}"),
    };
    let pa = match langur_core::align::align_paired_reads(&idx, &r1, &r2, &cfg, &mut sc2) {
        langur_core::align::PairedAlignOutcome::Mapped(mut v) => v.remove(0),
        other => panic!("expected paired mapped, got {other:?}"),
    };
    assert_eq!(aln1.gene_id, 0);
    let flips_r1 = [(40usize, alt1), (50usize, alt2)];
    assert!(
        !wasp_verify_single_flip(&idx, &decoy, &aln1, &r1, 40, alt1, &cfg, &mut sc1),
        "LO2-P1-5: public wasp_verify_single_flip must reject paralog flip"
    );
    assert!(
        !wasp_verify_paired_flips(
            &idx,
            &decoy,
            &pa,
            &r1,
            &r2,
            &flips_r1,
            &[],
            &cfg,
            &mut sc1,
        ),
        "LO2-P1-5: public wasp_verify_paired_flips must reject paralog flip"
    );

    // LO2-P2-2: all 4 UTR-boundary pure insertions via local genomics-anno
    let orf = OrfAnnotator::from_gtf(&gtf_p, &idx).unwrap();
    let cid3 = idx.chroms().iter().position(|c| idx.get_str(c.name) == "chr3").unwrap() as u32;
    let cid4 = idx.chroms().iter().position(|c| idx.get_str(c.name) == "chr4").unwrap() as u32;
    let b3_5 = chr3[1099];
    let b3_3 = chr3[1399];
    let b4_5 = chr4[1399];
    let b4_3 = chr4[1099];
    assert_eq!(
        orf.annotate_variant(cid3, 1100, &[b3_5], &[b3_5, b'G', b'G', b'G']).hgvsc,
        "c.-1_1insGGG"
    );
    assert_eq!(
        orf.annotate_variant(cid3, 1400, &[b3_3], &[b3_3, b'G', b'G', b'G']).hgvsc,
        "c.300_*1insGGG"
    );
    assert_eq!(
        orf.annotate_variant(cid4, 1400, &[b4_5], &[b4_5, b'G', b'G', b'G']).hgvsc,
        "c.-1_1insCCC"
    );
    assert_eq!(
        orf.annotate_variant(cid4, 1100, &[b4_3], &[b4_3, b'G', b'G', b'G']).hgvsc,
        "c.300_*1insCCC"
    );
    // GR4-P2-2: minus-strand 5'-end insertion at transcript ins_pos == 0 (genomic 1500 = 5' end of 100bp 5'UTR)
    let b4_tx5 = chr4[1499];
    let gr4 = orf.annotate_variant(cid4, 1500, &[b4_tx5], &[b4_tx5, b'A', b'A']);
    assert_eq!(
        gr4.hgvsc, "c.-101_-100insTT",
        "GR4-P2-2: -strand 5'-end ins_pos==0 must emit range c.-101_-100insTT, got: {}",
        gr4.hgvsc
    );
}

#[test]
fn polish_lo4_p1_1_and_p1_2_splice_flank_overflow_editing_and_cis_canon() {
    let donor_ref = b"GTAAGTCCATGCTAGCATCG".to_vec(); // 20 bp (+1=G, +2=T, +10=G, +11=C)
    let key = ClipBreakKey {
        gene_id: 0,
        csg_pos: 100,
        is_right_clip: true,
    };
    let donor_site = SpliceFlankSite {
        gene_id: 0,
        chrom_id: 0,
        boundary_csg_pos: 100,
        is_donor: true,
        intron_base1_gpos: 2000,
        is_pos_strand: true,
        outward_intron_ref: donor_ref.clone(),
    };

    let rand_err = |b: u8, r: u64| -> u8 {
        let alts: [u8; 3] = match b {
            b'A' => *b"CGT",
            b'C' => *b"AGT",
            b'G' => *b"ACT",
            _ => *b"ACG",
        };
        alts[(r % 3) as usize]
    };

    // 1. LO4-P1-1: Hap20Sketch 512-cap OVERFLOW @ 5,000 clips + 1.17% Q20 3-base noise
    //    (a) TRANS het SNP (+11 C>G) + canonical +1 G>A -> must recover canonical +1 (and +11)!
    //    (b) HOM-ALT germline SNP (+11 C>G) + canonical +1 G>A -> must recover canonical +1!
    for &is_hom_alt in &[false, true] {
        let mut h1 = donor_ref.clone();
        h1[0] = b'A';
        if is_hom_alt {
            h1[10] = b'G';
        }
        let mut h2 = donor_ref.clone();
        h2[10] = b'G';
        let mut cl = ClipCluster::default();
        let mut rng = 0x5120_ABCDu64;
        for i in 0..5_000u32 {
            let base = if i % 2 == 0 { &h1 } else { &h2 };
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
            let clen = 12 + ((rng >> 40) as usize % 9);
            let mut s = base[..clen].to_vec();
            for b in &mut s {
                rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                if (rng >> 56) < 3 {
                    *b = rand_err(*b, rng >> 48);
                }
            }
            cl.record_outward_clip(&s, 30, i % 2 == 0, i);
        }
        let mut map = FxHashMap::default();
        map.insert(key, cl);
        let calls = call_splice_flank_mutations(&map, std::slice::from_ref(&donor_site), 4, 3);
        assert!(
            calls.iter().any(|c| c.intron_offset == 1),
            "LO4-P1-1 (hom_alt={is_hom_alt}): canonical +1 must survive Hap20Sketch overflow @ 5k clips, got: {calls:?}"
        );
    }

    // 2. LO4-P1-2: Canonical +1 G>A phased in CIS with a single germline het SNP (+11 C>G) -> recovers +1!
    {
        let mut h_cis = donor_ref.clone();
        h_cis[0] = b'A';
        h_cis[10] = b'G';
        let mut cl = ClipCluster::default();
        for i in 0..30u32 {
            cl.record_outward_clip(&donor_ref, 35, i % 2 == 0, i);
            cl.record_outward_clip(&h_cis, 35, i % 2 == 0, 1000 + i);
        }
        let mut map = FxHashMap::default();
        map.insert(key, cl);
        let calls = call_splice_flank_mutations(&map, std::slice::from_ref(&donor_site), 4, 3);
        assert!(
            calls.iter().any(|c| c.intron_offset == 1),
            "LO4-P1-2: canonical +1 phased in CIS with single germline SNP must be recovered, got: {calls:?}"
        );
    }

    // 3. LO4-P1-2: Canonical -2 A>G acceptor + single -15 A>G SNP (or 18% editing) & +2 T>C donor + single +10 T>C SNP
    let acc_ref = b"GACTCTCGCTGCTCAACTGC".to_vec(); // outward from acceptor: d=0 is -1 'G', d=1 is -2 'A', d=14 is -15 'A'
    let acc_site = SpliceFlankSite {
        gene_id: 0,
        chrom_id: 0,
        boundary_csg_pos: 100,
        is_donor: false,
        intron_base1_gpos: 1999,
        is_pos_strand: true,
        outward_intron_ref: acc_ref.clone(),
    };
    let acc_key = ClipBreakKey {
        gene_id: 0,
        csg_pos: 100,
        is_right_clip: false,
    };
    // 3a: -2 A>G + trans -15 A>G germline SNP (50%/50%)
    {
        let mut m1 = acc_ref.clone();
        m1[1] = b'G';
        let mut m2 = acc_ref.clone();
        m2[14] = b'G';
        let mut cl = ClipCluster::default();
        for i in 0..25u32 {
            cl.record_outward_clip(&m1, 35, i % 2 == 0, i);
            cl.record_outward_clip(&m2, 35, i % 2 == 0, 500 + i);
        }
        let mut map = FxHashMap::default();
        map.insert(acc_key, cl);
        let calls = call_splice_flank_mutations(&map, std::slice::from_ref(&acc_site), 4, 3);
        assert!(
            calls.iter().any(|c| c.intron_offset == -2),
            "LO4-P1-2: canonical -2 A>G + trans -15 A>G SNP must recover -2, got: {calls:?}"
        );
    }
    // 3b: -2 A>G (50%) + 18% editing at -15
    {
        let mut m1 = acc_ref.clone();
        m1[1] = b'G';
        let mut ed = acc_ref.clone();
        ed[14] = b'G';
        let mut cl = ClipCluster::default();
        for i in 0..25u32 {
            cl.record_outward_clip(&m1, 35, i % 2 == 0, i);
        }
        for i in 0..16u32 {
            cl.record_outward_clip(&acc_ref, 35, i % 2 == 0, 200 + i);
        }
        for i in 0..9u32 {
            cl.record_outward_clip(&ed, 35, i % 2 == 0, 400 + i);
        }
        let mut map = FxHashMap::default();
        map.insert(acc_key, cl);
        let calls = call_splice_flank_mutations(&map, std::slice::from_ref(&acc_site), 4, 3);
        assert!(
            calls.iter().any(|c| c.intron_offset == -2),
            "LO4-P1-2: canonical -2 A>G + 18% intronic editing must recover -2, got: {calls:?}"
        );
    }
    // 3c: +2 T>C donor + trans +10 T>C germline SNP
    {
        let mut m1 = donor_ref.clone();
        m1[1] = b'C'; // +2 T>C
        let mut m2 = donor_ref.clone();
        m2[8] = b'C'; // +9 T>C (donor_ref[8] == 'T')
        let mut cl = ClipCluster::default();
        for i in 0..25u32 {
            cl.record_outward_clip(&m1, 35, i % 2 == 0, i);
            cl.record_outward_clip(&m2, 35, i % 2 == 0, 500 + i);
        }
        let mut map = FxHashMap::default();
        map.insert(key, cl);
        let calls = call_splice_flank_mutations(&map, std::slice::from_ref(&donor_site), 4, 3);
        assert!(
            calls.iter().any(|c| c.intron_offset == 2),
            "LO4-P1-2: canonical +2 T>C + trans T>C SNP must recover +2, got: {calls:?}"
        );
    }
}

#[test]
fn polish_lo4_p1_3_and_p2_1_fusion_junk_chimera_and_nup98_nup214() {
    let dir = tempdir().unwrap();

    // 1. LO4-P2-1: NUP98::NUP214 with 28 shared FG-repeat 11-mers (0 13-mers, 0 17-mers) -> PASS!
    //    vs SMN1::SMN2 at 85% random identity (shared_13 >= 10) -> HOMOLOGOUS_PARTNERS!
    let mut seq_nup98 = Vec::with_capacity(2000);
    let mut seq_nup214 = Vec::with_capacity(2000);
    let mut s1 = 0x1111_2222u64;
    let mut s2 = 0x9999_8888u64;
    let bases = *b"ACGT";
    let rand_sp = |st: &mut u64, n: usize| -> Vec<u8> {
        let mut v = Vec::with_capacity(n);
        for _ in 0..n {
            *st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            v.push(bases[((*st >> 60) & 3) as usize]);
        }
        v
    };
    seq_nup98.extend(rand_sp(&mut s1, 600));
    seq_nup214.extend(rand_sp(&mut s2, 1205));
    for m in 0..28u64 {
        let mut motif = Vec::with_capacity(11);
        let mut ms = 0xF6F6_0000 + m * 1337;
        for _ in 0..11 {
            ms = ms.wrapping_mul(6364136223846793005).wrapping_add(1);
            motif.push(bases[((ms >> 60) & 3) as usize]);
        }
        seq_nup98.push(b'A');
        seq_nup98.extend_from_slice(&motif);
        seq_nup98.push(b'A');
        seq_nup98.push(b'C');

        seq_nup214.push(b'T');
        seq_nup214.extend_from_slice(&motif);
        seq_nup214.push(b'T');
        seq_nup214.push(b'G');
    }
    seq_nup98.extend(rand_sp(&mut s1, 2000 - seq_nup98.len()));
    seq_nup214.extend(rand_sp(&mut s2, 2000 - seq_nup214.len()));

    let seq_smn1 = clean_dna(0x5A01, 2000);
    let mut seq_smn2 = seq_smn1.clone();
    let mut rs = 0x5A02u64;
    for b in &mut seq_smn2 {
        rs = rs.wrapping_mul(6364136223846793005).wrapping_add(1);
        if (rs >> 56) < 38 {
            // ~85% random identity => >10 shared 13-mers
            *b = diff_base(*b);
        }
    }

    // 2. LO4-P1-3: 3-piece junk chimeras (25bp_junk + 75bp_GENE_A + 50bp_GENE_B AND
    //    75bp_GENE_A + 50bp_GENE_B + 25bp_junk) must emit 0 PASS FPs!
    let seq_ga = clean_dna(0x6001, 2000);
    let seq_gb = clean_dna(0x6002, 2000);
    let junk_25 = clean_dna(0x6003, 25);

    let gtf = "\
c1\tsim\texon\t201\t1000\t.\t+\t.\tgene_id \"G0\"; transcript_id \"T0\"; gene_name \"NUP98\";
c1\tsim\texon\t1201\t1800\t.\t+\t.\tgene_id \"G0\"; transcript_id \"T0\"; gene_name \"NUP98\";
c2\tsim\texon\t201\t1000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"NUP214\";
c2\tsim\texon\t1201\t1800\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"NUP214\";
c3\tsim\texon\t201\t1000\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"SMN1\";
c3\tsim\texon\t1201\t1800\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"SMN1\";
c4\tsim\texon\t201\t1000\t.\t+\t.\tgene_id \"G3\"; transcript_id \"T3\"; gene_name \"SMN2\";
c4\tsim\texon\t1201\t1800\t.\t+\t.\tgene_id \"G3\"; transcript_id \"T3\"; gene_name \"SMN2\";
c5\tsim\texon\t201\t1000\t.\t+\t.\tgene_id \"G4\"; transcript_id \"T4\"; gene_name \"JUNKA\";
c6\tsim\texon\t201\t1000\t.\t+\t.\tgene_id \"G5\"; transcript_id \"T5\"; gene_name \"JUNKB\";
";
    let ann = load_gtf_reader(BufReader::new(Cursor::new(gtf.as_bytes())), &GtfOptions::default()).unwrap();
    let idx_path = dir.path().join("polish_fus.lidx");
    build_index_from_memory(
        &[
            ("c1", &seq_nup98),
            ("c2", &seq_nup214),
            ("c3", &seq_smn1),
            ("c4", &seq_smn2),
            ("c5", &seq_ga),
            ("c6", &seq_gb),
        ],
        &ann,
        &idx_path,
        &IndexBuildConfig {
            minimizer_k: 13,
            minimizer_w: 5,
            decoy_mode: DecoyMode::None,
            ..IndexBuildConfig::default()
        },
    )
    .unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();
    let decoy = DecoyNodeMask::build(&idx);

    // Check LO4-P2-1 via direct split accumulation for NUP98::NUP214 and SMN1::SMN2
    let mut facc = FusionAccum::default();
    for &(ga, gb) in &[(0u32, 1u32), (2u32, 3u32)] {
        let mut st = UniqueStartTracker::default();
        for s in 0..10u32 {
            st.record(100 + s * 7);
        }
        facc.splits.insert(
            loris_core::fusion::FusionSplitKey {
                gene_a: ga,
                gene_b: gb,
                bp_a: 1000,
                bp_b: 1201,
            },
            loris_core::fusion::FusionSplitObs {
                split_reads: 10,
                unique_starts: st,
                max_min_anchor: 45,
                a_csg_off: 799,
                b_csg_off: 800,
                is_exon_boundary: true,
            },
        );
    }
    let fcalls = call_fusions(&idx, &facc, None, &FusionConfig::default());
    let nup = fcalls
        .iter()
        .find(|c| c.gene_5p == "NUP98" && c.gene_3p == "NUP214")
        .expect("NUP98::NUP214 present");
    assert!(
        nup.is_pass(),
        "LO4-P2-1: NUP98::NUP214 with 28 shared FG 11-mers (0 13-mers) must PASS, got: {nup:?}"
    );
    let smn = fcalls
        .iter()
        .find(|c| c.gene_5p == "SMN1" && c.gene_3p == "SMN2")
        .expect("SMN1::SMN2 present");
    assert!(
        !smn.is_pass() && smn.filters.contains(&"HOMOLOGOUS_PARTNERS"),
        "LO4-P2-1: SMN1::SMN2 (85% id, >=10 13-mers) must remain HOMOLOGOUS_PARTNERS, got: {smn:?}"
    );

    // Check LO4-P1-3: 3-piece junk chimeras (leading 25bp junk OR trailing 25bp junk) -> 0 PASS fusions!
    let ga_seq = idx.gene_seq(4).to_vec();
    let gb_seq = idx.gene_seq(5).to_vec();
    let mut pairs = Vec::new();
    for k in 0..20usize {
        let off = k % 10;
        // 3-piece Type A: 25bp junk + 75bp JUNKA + 50bp JUNKB (triggers other_clip=25 > 8)
        let mut r1_a = Vec::with_capacity(150);
        r1_a.extend_from_slice(&junk_25);
        r1_a.extend_from_slice(&ga_seq[200 + off..275 + off]);
        r1_a.extend_from_slice(&gb_seq[300..350]);
        let r2_a = revcomp(&gb_seq[450 + off..550 + off]);
        pairs.push((r1_a, r2_a));

        // 3-piece Type B: 75bp JUNKA + 50bp JUNKB + 25bp junk (triggers partner_outer_clip=25 > 8)
        let mut r1_b = Vec::with_capacity(150);
        r1_b.extend_from_slice(&ga_seq[200 + off..275 + off]);
        r1_b.extend_from_slice(&gb_seq[300..350]);
        r1_b.extend_from_slice(&junk_25);
        let r2_b = revcomp(&gb_seq[450 + off..550 + off]);
        pairs.push((r1_b, r2_b));
    }
    let r1_p = dir.path().join("junk_r1.fq");
    let r2_p = dir.path().join("junk_r2.fq");
    write_pe_fastq(&r1_p, &r2_p, &pairs);
    let mut pcfg = ProfileConfig {
        r1: r1_p,
        r2: Some(r2_p),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;
    let prof = run_single_pass_profile(&idx, &decoy, &TrackedSiteIndex::empty(), &pcfg).unwrap();
    let junk_calls = call_fusions(&idx, &prof.fusions, None, &FusionConfig::default());
    let pass_junk: Vec<_> = junk_calls.iter().filter(|c| c.is_pass()).collect();
    assert!(
        pass_junk.is_empty(),
        "LO4-P1-3: 3-piece junk chimeras must emit 0 PASS fusions, got: {pass_junk:?}"
    );
}
