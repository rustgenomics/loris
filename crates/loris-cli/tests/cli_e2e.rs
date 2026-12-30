//! End-to-end CLI smoke test exercising all 5 `loris` subcommands:
//! `index`, `build-db` (with `--fasta` splice flanks + DepMap cell lines), `inspect-db`, `profile`,
//! and `cohort-qc` (`cohort_summary.tsv`, `cohort_pairwise_kinship.tsv`, `cohort_median_baseline.tsv`).

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use loris_core::sim::{apply_snv, simulate_pe_reads, write_fastq, Rng64};
use std::io::{Read, Write};
use std::process::{Command, Stdio};
use tempfile::tempdir;

#[test]
fn cli_end_to_end_index_build_db_inspect_profile_and_cohort_qc() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_0405);
    let mut chr1 = rng.random_dna(4000);
    chr1[1000] = b'G';
    chr1[1001] = b'T';
    chr1[1998] = b'A';
    chr1[1999] = b'G';
    // Known SNP locus at genomic 700 (offset 199 inside exon 1 [501..1000])
    chr1[699] = b'A';

    let fa_p = dir.path().join("ref.fa");
    let gtf_p = dir.path().join("ref.gtf");
    std::fs::write(&fa_p, format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap())).unwrap();
    std::fs::write(
        &gtf_p,
        "chr1\tsim\texon\t501\t1000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t2001\t2500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_loris");
    let lidx_p = dir.path().join("test.lidx");

    // 1. `loris index`
    let st = Command::new(bin)
        .args([
            "index",
            "--fasta",
            fa_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "--k",
            "13",
            "--w",
            "5",
            "-o",
            lidx_p.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success(), "loris index failed");

    // 1b. `loris inspect-index` (with `--verify-crc`)
    let inspect_idx = Command::new(bin)
        .args(["inspect-index", "-x", lidx_p.to_str().unwrap(), "--verify-crc"])
        .output()
        .unwrap();
    assert!(inspect_idx.status.success(), "loris inspect-index failed");
    let inspect_idx_out = String::from_utf8_lossy(&inspect_idx.stdout);
    assert!(
        inspect_idx_out.contains("chroms=1") && inspect_idx_out.contains("crc32=OK"),
        "unexpected inspect-index output: {inspect_idx_out}"
    );

    // 2. `loris build-db` (emits canonical `.gann v1` with `--fasta` splice flanks + DepMap cell lines)
    let gt_p = dir.path().join("gt.tsv");
    std::fs::write(&gt_p, "chrom\tpos\tref\talt\tACH-0001\tACH-0002\nchr1\t700\tA\tG\t2\t0\n").unwrap();
    let meta_p = dir.path().join("Model.csv");
    std::fs::write(
        &meta_p,
        "ModelID,PatientID,CellLineName,OncotreeLineage,Sex\nACH-0001,PT-1,LINE_A,Lung,Female\nACH-0002,PT-2,LINE_B,Lung,Male\n",
    )
    .unwrap();
    let gann_p = dir.path().join("test.gann");
    let st = Command::new(bin)
        .args([
            "build-db",
            "-x",
            lidx_p.to_str().unwrap(),
            "--fasta",
            fa_p.to_str().unwrap(),
            "--cell-lines-meta",
            meta_p.to_str().unwrap(),
            "--cell-lines-gt",
            gt_p.to_str().unwrap(),
            "--no-builtin-masks",
            "-o",
            gann_p.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success(), "loris build-db failed");

    // 3. `loris inspect-db --verify-crc`
    let inspect_db = Command::new(bin)
        .args([
            "inspect-db",
            "-d",
            gann_p.to_str().unwrap(),
            "-x",
            lidx_p.to_str().unwrap(),
            "--verify-crc",
        ])
        .output()
        .unwrap();
    assert!(inspect_db.status.success(), "loris inspect-db failed");
    let inspect_db_out = String::from_utf8_lossy(&inspect_db.stdout);
    assert!(
        inspect_db_out.contains("genomics-rs .gann v1") && inspect_db_out.contains("CRC32 OK"),
        "expected canonical .gann v1 format label + CRC32 OK, got: {inspect_db_out}"
    );

    // Generate 3 synthetic samples for `profile` + `cohort-qc`
    let mut tx_ref = Vec::new();
    tx_ref.extend_from_slice(&chr1[500..1000]);
    tx_ref.extend_from_slice(&chr1[2000..2500]);
    let tx_alt = apply_snv(&tx_ref, 199, b'G');

    let mut sheet = String::from("sample\tr1\tr2\n");
    let mut s1_r1 = std::path::PathBuf::new();
    let mut s1_r2 = std::path::PathBuf::new();
    for (si, tx) in [(&tx_alt), (&tx_ref), (&tx_alt)].iter().enumerate() {
        let (r1, r2) = simulate_pe_reads(&mut rng, tx, 250, 90, 160, 200, true, 0.0, b'I');
        let p1 = dir.path().join(format!("s{si}_R1.fq"));
        let p2 = dir.path().join(format!("s{si}_R2.fq"));
        write_fastq(&p1, &r1, "cli").unwrap();
        write_fastq(&p2, &r2, "cli").unwrap();
        if si == 0 {
            s1_r1 = p1.clone();
            s1_r2 = p2.clone();
        }
        sheet.push_str(&format!("S{si}\t{}\t{}\n", p1.display(), p2.display()));
    }
    let sheet_p = dir.path().join("samples.tsv");
    std::fs::write(&sheet_p, &sheet).unwrap();

    // 4. `loris profile`
    let prof_prefix = dir.path().join("single_s0");
    let st = Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "-d",
            gann_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "--stranded",
            "rf",
            "-1",
            s1_r1.to_str().unwrap(),
            "-2",
            s1_r2.to_str().unwrap(),
            "-o",
            prof_prefix.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success(), "loris profile failed");
    for ext in [
        "qc.tsv",
        "fingerprint.tsv",
        "fp_sites.tsv.gz",
        "gene.tpm.tsv.gz",
        "variants.tsv.gz",
        "variants.vcf.gz",
        "ase.snps.tsv.gz",
        "ase.genes.tsv.gz",
        "cis_splice.tsv.gz",
        "cnv.segments.tsv",
        "cnv.arms.tsv",
        "cnv.amplicons.tsv",
    ] {
        let f = dir.path().join(format!("single_s0.{ext}"));
        assert!(f.exists(), "missing expected profile output: {}", f.display());
    }

    // Verify unified 2-line horizontal `.qc.tsv` schema with exact 10 leading columns & zero Elapsed_Secs
    let qc_txt = std::fs::read_to_string(dir.path().join("single_s0.qc.tsv")).unwrap();
    let qc_lines: Vec<&str> = qc_txt.lines().collect();
    assert_eq!(qc_lines.len(), 2, "expected 2-line horizontal .qc.tsv, got:\n{qc_txt}");
    assert!(
        qc_lines[0].starts_with(
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\t"
        ),
        "unexpected .qc.tsv leading columns: {}",
        qc_lines[0]
    );
    assert!(!qc_txt.contains("Elapsed_Secs"), ".qc.tsv must omit wall-clock Elapsed_Secs");
    let qc_cols: Vec<&str> = qc_lines[1].split('\t').collect();
    assert_eq!(qc_cols[0], "single_s0");
    assert_eq!(qc_cols[3], "NA"); // Duplicate_Pct = NA for RNA-seq

    // Verify `.fp_sites.tsv.gz` uses bare canonical chrom names
    let mut fp_dec = MultiGzDecoder::new(std::fs::File::open(dir.path().join("single_s0.fp_sites.tsv.gz")).unwrap());
    let mut fp_txt = String::new();
    fp_dec.read_to_string(&mut fp_txt).unwrap();
    assert!(fp_txt.contains("\n1\t700\t2\t"), "expected bare chrom '1' in fp_sites.tsv.gz, got:\n{fp_txt}");

    // 5. `loris cohort-qc` (batch FASTQ sample-sheet mode)
    let cohort_dir = dir.path().join("cohort");
    let st = Command::new(bin)
        .args([
            "-t",
            "2",
            "cohort-qc",
            "-x",
            lidx_p.to_str().unwrap(),
            "-d",
            gann_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "--stranded",
            "rf",
            "-s",
            sheet_p.to_str().unwrap(),
            "-o",
            cohort_dir.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success(), "loris cohort-qc failed");
    assert!(cohort_dir.join("cohort_summary.tsv").exists());
    assert!(cohort_dir.join("cohort_pairwise_kinship.tsv").exists());
    assert!(cohort_dir.join("cohort_median_baseline.tsv").exists());

    let summary_txt = std::fs::read_to_string(cohort_dir.join("cohort_summary.tsv")).unwrap();
    assert_eq!(summary_txt.lines().count(), 4, "header + 3 samples in cohort_summary.tsv");
}

#[test]
fn cli_profile_interleaved_stdin_matches_paired_files() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1212);
    let mut chr1 = rng.random_dna(4000);
    chr1[1000] = b'G';
    chr1[1001] = b'T';
    chr1[1998] = b'A';
    chr1[1999] = b'G';
    chr1[699] = b'A';

    let fa_p = dir.path().join("ref.fa");
    let gtf_p = dir.path().join("ref.gtf");
    std::fs::write(&fa_p, format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap())).unwrap();
    std::fs::write(
        &gtf_p,
        "chr1\tsim\texon\t501\t1000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t2001\t2500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_loris");
    let lidx_p = dir.path().join("test.lidx");
    let st = Command::new(bin)
        .args([
            "index",
            "--fasta",
            fa_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "--k",
            "13",
            "--w",
            "5",
            "-o",
            lidx_p.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success(), "loris index failed");

    let mut tx_ref = Vec::new();
    tx_ref.extend_from_slice(&chr1[500..1000]);
    tx_ref.extend_from_slice(&chr1[2000..2500]);
    let tx_alt = apply_snv(&tx_ref, 199, b'G');
    let (r1, r2) = simulate_pe_reads(&mut rng, &tx_alt, 300, 90, 160, 200, true, 0.0, b'I');

    let p1 = dir.path().join("sample_R1.fq");
    let p2 = dir.path().join("sample_R2.fq");
    write_fastq(&p1, &r1, "pipe").unwrap();
    write_fastq(&p2, &r2, "pipe").unwrap();

    // Build interleaved plain + gzipped FASTQ streams matching sracha `--split interleaved -Z`
    let mut inter_plain = Vec::new();
    for (i, ((s1, q1), (s2, q2))) in r1.iter().zip(r2.iter()).enumerate() {
        inter_plain.extend_from_slice(format!("@pipe_{i}/1\n").as_bytes());
        inter_plain.extend_from_slice(s1);
        inter_plain.extend_from_slice(b"\n+\n");
        inter_plain.extend_from_slice(q1);
        inter_plain.push(b'\n');
        inter_plain.extend_from_slice(format!("@pipe_{i}/2\n").as_bytes());
        inter_plain.extend_from_slice(s2);
        inter_plain.extend_from_slice(b"\n+\n");
        inter_plain.extend_from_slice(q2);
        inter_plain.push(b'\n');
    }
    let mut inter_gz = Vec::new();
    {
        let mut enc = GzEncoder::new(&mut inter_gz, Compression::fast());
        enc.write_all(&inter_plain).unwrap();
        enc.finish().unwrap();
    }

    // 1. Baseline separate R1/R2 with `--stranded auto`
    let sep_out = dir.path().join("sep");
    let st = Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "--stranded",
            "auto",
            "-1",
            p1.to_str().unwrap(),
            "-2",
            p2.to_str().unwrap(),
            "-o",
            sep_out.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success(), "separate paired profile failed");

    // 2. Piped plain interleaved stdin (`--interleaved -1 -`)
    let pipe_plain_out = dir.path().join("pipe_plain");
    let mut child = Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "--stranded",
            "auto",
            "--interleaved",
            "-1",
            "-",
            "-o",
            pipe_plain_out.to_str().unwrap(),
        ])
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&inter_plain).unwrap();
    assert!(child.wait().unwrap().success(), "piped plain interleaved profile failed");

    // 3. Piped gzipped interleaved stdin (`--interleaved -1 -`)
    let pipe_gz_out = dir.path().join("pipe_gz");
    let mut child = Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "--stranded",
            "auto",
            "--interleaved",
            "-1",
            "-",
            "-o",
            pipe_gz_out.to_str().unwrap(),
        ])
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&inter_gz).unwrap();
    assert!(child.wait().unwrap().success(), "piped gz interleaved profile failed");

    // 4. Verify CLI rejects combining `--interleaved` with `-2`
    let bad = Command::new(bin)
        .args([
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "--interleaved",
            "-1",
            p1.to_str().unwrap(),
            "-2",
            p2.to_str().unwrap(),
            "-o",
            dir.path().join("bad").to_str().unwrap(),
        ])
        .stderr(Stdio::null())
        .status()
        .unwrap();
    assert!(!bad.success(), "--interleaved with -2 should be rejected");

    let read_gz = |p: std::path::PathBuf| {
        let mut dec = MultiGzDecoder::new(std::fs::File::open(p).unwrap());
        let mut s = String::new();
        dec.read_to_string(&mut s).unwrap();
        s
    };
    for ext in ["variants.tsv.gz", "gene.tpm.tsv.gz"] {
        let a = read_gz(dir.path().join(format!("sep.{ext}")));
        let b = read_gz(dir.path().join(format!("pipe_plain.{ext}")));
        let c = read_gz(dir.path().join(format!("pipe_gz.{ext}")));
        assert_eq!(a, b, "mismatch between separate and plain interleaved stdin for {ext}");
        assert_eq!(a, c, "mismatch between separate and gz interleaved stdin for {ext}");
    }
    assert!(
        read_gz(dir.path().join("pipe_plain.variants.tsv.gz")).contains("700\tA\tG"),
        "expected synthetic SNV chr1:700 A>G in interleaved stdin output"
    );
}

#[test]
fn cli_multi_lane_sample_name_bq_floor_and_cohort_merge() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1213);
    let mut chr1 = rng.random_dna(4000);
    chr1[1000] = b'G';
    chr1[1001] = b'T';
    chr1[1998] = b'A';
    chr1[1999] = b'G';
    chr1[699] = b'A';

    let fa_p = dir.path().join("ref.fa");
    let gtf_p = dir.path().join("ref.gtf");
    std::fs::write(&fa_p, format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap())).unwrap();
    std::fs::write(
        &gtf_p,
        "chr1\tsim\texon\t501\t1000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t2001\t2500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_loris");
    let lidx_p = dir.path().join("test.lidx");
    assert!(Command::new(bin)
        .args([
            "index",
            "--fasta",
            fa_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "--k",
            "13",
            "--w",
            "5",
            "-o",
            lidx_p.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    let gt_p = dir.path().join("gt.tsv");
    std::fs::write(&gt_p, "chrom\tpos\tref\talt\tACH-0001\tACH-0002\nchr1\t700\tA\tG\t2\t0\n").unwrap();
    let meta_p = dir.path().join("Model.csv");
    std::fs::write(
        &meta_p,
        "ModelID,PatientID,CellLineName,OncotreeLineage,Sex\nACH-0001,PT-1,LINE_A,Lung,Female\nACH-0002,PT-2,LINE_B,Lung,Male\n",
    )
    .unwrap();
    let lann_p = dir.path().join("test.lann");
    assert!(Command::new(bin)
        .args([
            "build-db",
            "--index",
            lidx_p.to_str().unwrap(),
            "--fasta",
            fa_p.to_str().unwrap(),
            "--cell-lines-meta",
            meta_p.to_str().unwrap(),
            "--cell-lines-gt",
            gt_p.to_str().unwrap(),
            "--no-builtin-masks",
            "-o",
            lann_p.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    let mut tx_ref = Vec::new();
    tx_ref.extend_from_slice(&chr1[500..1000]);
    tx_ref.extend_from_slice(&chr1[2000..2500]);
    let tx_alt = apply_snv(&tx_ref, 199, b'G');

    // Scatter 3 profiles into `scattered/`, using comma-separated multi-lane FASTQs + `--sample-name`
    // for the first sample, and also compare QUAL on Q40 vs Q21 bases for the BQ error floor.
    let scattered_dir = dir.path().join("scattered");
    std::fs::create_dir_all(&scattered_dir).unwrap();

    let (r1_a, r2_a) = simulate_pe_reads(&mut rng, &tx_alt, 200, 90, 160, 200, true, 0.0, b'I');
    let l1_r1 = dir.path().join("s0_L1_R1.fq");
    let l1_r2 = dir.path().join("s0_L1_R2.fq");
    let l2_r1_raw = dir.path().join("s0_L2_R1.fq");
    let l2_r2_raw = dir.path().join("s0_L2_R2.fq");
    let l2_r1_gz = dir.path().join("s0_L2_R1.fq.gz");
    let l2_r2_gz = dir.path().join("s0_L2_R2.fq.gz");
    let all_r1 = dir.path().join("s0_ALL_R1.fq");
    let all_r2 = dir.path().join("s0_ALL_R2.fq");
    write_fastq(&l1_r1, &r1_a[..80], "l1").unwrap();
    write_fastq(&l1_r2, &r2_a[..80], "l1").unwrap();
    write_fastq(&l2_r1_raw, &r1_a[80..], "l2").unwrap();
    write_fastq(&l2_r2_raw, &r2_a[80..], "l2").unwrap();
    for (src, dst) in [(&l2_r1_raw, &l2_r1_gz), (&l2_r2_raw, &l2_r2_gz)] {
        let mut enc = GzEncoder::new(std::fs::File::create(dst).unwrap(), Compression::fast());
        enc.write_all(&std::fs::read(src).unwrap()).unwrap();
        enc.finish().unwrap();
    }
    write_fastq(&all_r1, &r1_a, "all").unwrap();
    write_fastq(&all_r2, &r2_a, "all").unwrap();

    let multi_r1 = format!("{},{}", l1_r1.display(), l2_r1_gz.display());
    let multi_r2 = format!("{},{}", l1_r2.display(), l2_r2_gz.display());

    // Sample 0 via multi-lane + explicit `--sample-name`
    let s0_out = scattered_dir.join("run0_out");
    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "-d",
            lann_p.to_str().unwrap(),
            "--stranded",
            "rf",
            "--sample-name",
            "CCLE_ALT_1",
            "-1",
            &multi_r1,
            "-2",
            &multi_r2,
            "-o",
            s0_out.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    // Reference single-file run for Sample 0 -> must match multi-lane bitwise on variants & TPM!
    let s0_ref_out = dir.path().join("s0_ref");
    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "-d",
            lann_p.to_str().unwrap(),
            "--stranded",
            "rf",
            "--sample-name",
            "CCLE_ALT_1",
            "-1",
            all_r1.to_str().unwrap(),
            "-2",
            all_r2.to_str().unwrap(),
            "-o",
            s0_ref_out.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    let read_gz = |p: std::path::PathBuf| {
        let mut dec = MultiGzDecoder::new(std::fs::File::open(p).unwrap());
        let mut s = String::new();
        dec.read_to_string(&mut s).unwrap();
        s
    };
    assert_eq!(
        read_gz(scattered_dir.join("run0_out.variants.tsv.gz")),
        read_gz(dir.path().join("s0_ref.variants.tsv.gz")),
        "multi-lane variants.tsv.gz must match single concatenated run"
    );
    assert_eq!(
        read_gz(scattered_dir.join("run0_out.gene.tpm.tsv.gz")),
        read_gz(dir.path().join("s0_ref.gene.tpm.tsv.gz")),
        "multi-lane gene.tpm.tsv.gz must match single concatenated run"
    );
    let vcf_txt = read_gz(scattered_dir.join("run0_out.variants.vcf.gz"));
    assert!(
        vcf_txt.contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCCLE_ALT_1"),
        "expected --sample-name in VCF header, got:\n{vcf_txt}"
    );
    assert!(scattered_dir.join("run0_out.fp_sites.tsv.gz").exists());

    // Low-BQ (Phred Q20 = '5') check: QUAL must be strictly lower than Q40 ('I') due to BQ error floor!
    let (r1_lowq, r2_lowq) = simulate_pe_reads(&mut rng, &tx_alt, 200, 90, 160, 200, true, 0.0, b'5');
    let lq_r1 = dir.path().join("lq_R1.fq");
    let lq_r2 = dir.path().join("lq_R2.fq");
    write_fastq(&lq_r1, &r1_lowq, "lq").unwrap();
    write_fastq(&lq_r2, &r2_lowq, "lq").unwrap();
    let lq_out = dir.path().join("lq_out");
    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "--stranded",
            "rf",
            "-1",
            lq_r1.to_str().unwrap(),
            "-2",
            lq_r2.to_str().unwrap(),
            "-o",
            lq_out.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());
    let extract_snv_qual = |tsv: &str| -> f64 {
        tsv.lines()
            .find(|l| l.contains("700\tA\tG"))
            .expect("missing chr1:700 A>G")
            .split('\t')
            .nth(8)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    let q_hi = extract_snv_qual(&read_gz(dir.path().join("s0_ref.variants.tsv.gz")));
    let q_lo = extract_snv_qual(&read_gz(dir.path().join("lq_out.variants.tsv.gz")));
    assert!(
        q_lo < q_hi,
        "expected Q20 QUAL ({q_lo}) < Q40 QUAL ({q_hi}) via mean_bq error floor"
    );

    // Profile 2 more scattered samples (one REF, one ALT) into `scattered/`
    for (idx_s, (sname, tx)) in [("CCLE_REF_1", &tx_ref), ("CCLE_ALT_2", &tx_alt)]
        .iter()
        .enumerate()
    {
        let (r1, r2) = simulate_pe_reads(&mut rng, tx, 200, 90, 160, 200, true, 0.0, b'I');
        let p1 = dir.path().join(format!("m{idx_s}_R1.fq"));
        let p2 = dir.path().join(format!("m{idx_s}_R2.fq"));
        write_fastq(&p1, &r1, "sc").unwrap();
        write_fastq(&p2, &r2, "sc").unwrap();
        let out_p = scattered_dir.join(format!("run{}_out", idx_s + 1));
        assert!(Command::new(bin)
            .args([
                "-t",
                "2",
                "profile",
                "-x",
                lidx_p.to_str().unwrap(),
                "-d",
                lann_p.to_str().unwrap(),
                "--stranded",
                "rf",
                "--sample-name",
                sname,
                "-1",
                p1.to_str().unwrap(),
                "-2",
                p2.to_str().unwrap(),
                "-o",
                out_p.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success());
    }

    // Add a synthetic cross-assay (Spurfowl/Drongo-style horizontal `.qc.tsv` + `.fp_sites.tsv.gz`)
    // AND a legacy vertical `Metric\tValue` `.qc.tsv` to confirm unified 3-way `cohort-qc` merging!
    std::fs::write(
        scattered_dir.join("drongo_atac.qc.tsv"),
        "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tTSS_Enrichment\n\
         DRONGO_ATAC_1\t50000\t98.50\t4.20\tXX\t0.0010\tClean\tConfirmed_Match\tLINE_A\tClean\t12.4\n",
    )
    .unwrap();
    {
        let mut enc = GzEncoder::new(
            std::fs::File::create(scattered_dir.join("drongo_atac.fp_sites.tsv.gz")).unwrap(),
            Compression::fast(),
        );
        enc.write_all(b"Chrom\tPos\tGT\tVAF\tDP\nchr1\t700\t2\t0.9900\t40\n")
            .unwrap();
        enc.finish().unwrap();
    }
    std::fs::write(
        scattered_dir.join("legacy_rna.qc.tsv"),
        "Metric\tValue\nSample_Name\tLEGACY_RNA_1\nTotal_Reads\t1000\nMapped_Pct\t95.00\nInferred_Sex\tXX_Female\nFP_Status\tConfirmed_Match\nFP_Top_Match\tLINE_A\nRefFree_Contam_Alpha\t0.0020\nMycoplasma_Status\tClean\nResolved_Strand\tRF\n",
    )
    .unwrap();

    // Run unified `loris cohort-qc` directly on `scattered/` (delegated to `genomics_qc::cohort::run_cohort_qc`)
    let merged_prefix = dir.path().join("merged");
    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "cohort-qc",
            "-i",
            scattered_dir.to_str().unwrap(),
            "-o",
            merged_prefix.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    let qc_txt =
        std::fs::read_to_string(dir.path().join("merged.cohort_qc.tsv")).unwrap();
    assert_eq!(
        qc_txt.lines().count(),
        6,
        "header + 5 merged samples (3 loris + 1 drongo + 1 legacy)"
    );
    assert!(
        qc_txt.starts_with(
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tAssay\tFP_Sites_Loaded\n"
        ),
        "unexpected merged.cohort_qc.tsv header:\n{qc_txt}"
    );
    assert!(qc_txt.contains("CCLE_ALT_1\t"));
    assert!(qc_txt.contains("CCLE_REF_1\t"));
    assert!(qc_txt.contains("CCLE_ALT_2\t"));
    assert!(
        qc_txt.contains(
            "DRONGO_ATAC_1\t50000\t98.50\t4.20\tXX\t0.0010\tClean\tConfirmed_Match\tLINE_A\tClean\tChromatin\t1"
        ),
        "expected DRONGO_ATAC_1 row in merged.cohort_qc.tsv:\n{qc_txt}"
    );
    assert!(
        qc_txt.contains(
            "LEGACY_RNA_1\t1000\t95.00\tNA\tXX_Female\t0.0020\tNA\tConfirmed_Match\tLINE_A\tClean\tRNA-seq\t0"
        ),
        "expected LEGACY_RNA_1 row in merged.cohort_qc.tsv:\n{qc_txt}"
    );

    let base_txt =
        std::fs::read_to_string(dir.path().join("merged.cohort_median_baseline.tsv")).unwrap();
    assert!(
        base_txt.contains("G1\t"),
        "expected G1 in merged.cohort_median_baseline.tsv"
    );

    let kin_txt =
        std::fs::read_to_string(dir.path().join("merged.cohort_kinship.tsv")).unwrap();
    assert_eq!(
        kin_txt.lines().count(),
        7,
        "header + 6 pairs (4 samples with fp_sites)"
    );
    assert!(
        kin_txt.starts_with(
            "Sample_A\tSample_B\tShared_Sites\tDiscordant_Hom\tConcordant_Sites\tIBS_Rate\tKinship_Phi\tRelationship\n"
        ),
        "unexpected merged.cohort_kinship.tsv header:\n{kin_txt}"
    );
    assert!(
        kin_txt.contains("CCLE_ALT_1\tCCLE_REF_1\t1\t1\t0\t0.0000\t-0.5000")
            || kin_txt.contains("CCLE_REF_1\tCCLE_ALT_1\t1\t1\t0\t0.0000\t-0.5000"),
        "expected HomAlt vs HomRef discordant_hom=1, IBS=0.0, got:\n{kin_txt}"
    );
    assert!(
        kin_txt.contains("CCLE_ALT_1\tCCLE_ALT_2\t1\t0\t1\t1.0000\t0.5000")
            || kin_txt.contains("CCLE_ALT_2\tCCLE_ALT_1\t1\t0\t1\t1.0000\t0.5000"),
        "expected HomAlt vs HomAlt concordant=1, IBS=1.0, got:\n{kin_txt}"
    );
    assert!(
        kin_txt.contains("DRONGO_ATAC_1\tCCLE_ALT_1\t1\t0\t1\t1.0000\t0.5000")
            || kin_txt.contains("CCLE_ALT_1\tDRONGO_ATAC_1\t1\t0\t1\t1.0000\t0.5000"),
        "expected cross-assay DRONGO_ATAC_1 (chr1) vs CCLE_ALT_1 (bare 1) concordant=1, got:\n{kin_txt}"
    );

    let swaps_txt =
        std::fs::read_to_string(dir.path().join("merged.cohort_swaps.tsv")).unwrap();
    assert!(
        swaps_txt.starts_with(
            "Sample_A\tSample_B\tShared_Sites\tDiscordant_Hom\tConcordant_Sites\tIBS_Rate\tKinship_Phi\tRelationship\tFlag_Reason\n"
        ),
        "unexpected merged.cohort_swaps.tsv header:\n{swaps_txt}"
    );
}

#[test]
fn cli_joint_emit_langur_quant_and_novel_sj_pe_and_se_stdin() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1214);
    let mut chr1 = rng.random_dna(4000);
    // Annotated E1 201..400, E2 1401..2200; cryptic exon 801..880; canonical AATAAA near 1920
    chr1[400..402].copy_from_slice(b"GT");
    chr1[798..800].copy_from_slice(b"AG");
    chr1[880..882].copy_from_slice(b"GT");
    chr1[1398..1400].copy_from_slice(b"AG");
    chr1[1894..1900].copy_from_slice(b"AATAAA");
    chr1[1920..1936].copy_from_slice(b"CGTGCGTGCGTGCGTG");

    let fa_p = dir.path().join("ref.fa");
    let gtf_p = dir.path().join("ref.gtf");
    std::fs::write(
        &fa_p,
        format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap()),
    )
    .unwrap();
    std::fs::write(
        &gtf_p,
        "chr1\tsim\texon\t201\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t1401\t2200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();
    let pas_bed = dir.path().join("pas.bed");
    std::fs::write(
        &pas_bed,
        "chr1\t1740\t1760\tPAS1\t10\t+\nchr1\t2170\t2190\tPAS2\t10\t+\n",
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_loris");
    let lidx_p = dir.path().join("joint.lidx");
    assert!(Command::new(bin)
        .args([
            "index",
            "--fasta",
            fa_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "--k",
            "13",
            "--w",
            "5",
            "-o",
            lidx_p.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    let tx: Vec<u8> = [&chr1[200..400], &chr1[1400..2200]].concat();
    let mut inter_pe = Vec::new();
    let mut se_stream = Vec::new();
    for i in 0..80usize {
        let s = (i * 7) % (tx.len() - 220);
        let r1 = &tx[s..s + 80];
        let r2 = langur_core::seq::revcomp(&tx[s + 140..s + 220]);
        let q = "I".repeat(80);
        writeln!(inter_pe, "@p{i}/1\n{}\n+\n{q}", std::str::from_utf8(r1).unwrap()).unwrap();
        writeln!(inter_pe, "@p{i}/2\n{}\n+\n{q}", std::str::from_utf8(&r2).unwrap()).unwrap();
        let se_len = if i % 2 == 0 { 50 } else { 80 };
        let se = &tx[s..s + se_len];
        let qs = "I".repeat(se_len);
        writeln!(se_stream, "@s{i}\n{}\n+\n{qs}", std::str::from_utf8(se).unwrap()).unwrap();
    }
    // Add 5 cryptic donor + 5 poly(A) pairs to the interleaved stream
    let mate_e2 = langur_core::seq::revcomp(&chr1[1500..1580]);
    for i in 0..5usize {
        let mut r1 = Vec::new();
        r1.extend_from_slice(&chr1[335 - i..400]);
        r1.extend_from_slice(&chr1[800..835 - i]);
        let q1 = "I".repeat(r1.len());
        let q2 = "I".repeat(mate_e2.len());
        writeln!(inter_pe, "@c{i}/1\n{}\n+\n{q1}", std::str::from_utf8(&r1).unwrap()).unwrap();
        writeln!(inter_pe, "@c{i}/2\n{}\n+\n{q2}", std::str::from_utf8(&mate_e2).unwrap()).unwrap();

        let mut pa = Vec::new();
        pa.extend_from_slice(&chr1[1845 - i..1920]);
        pa.extend_from_slice(&[b'A'; 20]);
        let qp = "I".repeat(pa.len());
        writeln!(inter_pe, "@pa{i}/1\n{}\n+\n{qp}", std::str::from_utf8(&pa).unwrap()).unwrap();
        writeln!(inter_pe, "@pa{i}/2\n{}\n+\n{q2}", std::str::from_utf8(&mate_e2).unwrap()).unwrap();
    }

    // 1. PE interleaved stdin (`sracha` style) -> Loris + Langur quant + APA + novel SJ/PAS
    let pe_loris = dir.path().join("pe_loris");
    let pe_quant = dir.path().join("pe_quant/sample");
    let pe_sj = dir.path().join("pe_disc/novel_sj.tsv");
    let pe_pas = dir.path().join("pe_disc/novel_pas.bed");
    let mut child = Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "--interleaved",
            "-1",
            "-",
            "--sample-name",
            "SRA_PE",
            "-o",
            pe_loris.to_str().unwrap(),
            "--emit-langur-quant",
            pe_quant.to_str().unwrap(),
            "--apa-bed",
            pas_bed.to_str().unwrap(),
            "--emit-novel-sj",
            pe_sj.to_str().unwrap(),
            "--emit-novel-pas",
            pe_pas.to_str().unwrap(),
            "--genome-fasta",
            fa_p.to_str().unwrap(),
        ])
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&inter_pe).unwrap();
    assert!(child.wait().unwrap().success(), "PE joint stdin profile failed");

    for suf in [".psi.gz", ".apa.gz", ".gene.tpm.gz", ".isoform.tpm.gz", ".jnc.gz", ".map.gz"] {
        let p = std::path::PathBuf::from(format!("{}{suf}", pe_quant.display()));
        assert!(p.exists(), "missing joint PE quant output {p:?}");
    }
    assert!(
        !std::path::PathBuf::from(format!("{}.gene.tpm.tsv.gz", pe_loris.display())).exists(),
        "duplicate Loris .gene.tpm.tsv.gz must be omitted when --emit-langur-quant is set"
    );
    let sj_txt = std::fs::read_to_string(&pe_sj).unwrap();
    assert!(sj_txt.contains("401\t800"), "expected cryptic junction 401..800 in {sj_txt}");
    let pas_txt = std::fs::read_to_string(&pe_pas).unwrap();
    assert!(pas_txt.contains("chr1\t"), "expected de novo PAS in {pas_txt}");

    // 2. SE stdin (`sracha --split split-spot` style) with default `--emit-langur-quant`
    //    (NO `--apa-bed`, APA + 5'-hexamer/GC bias correction ON by default, matching `langur quant`!)
    let se_loris = dir.path().join("se_loris");
    let se_quant = dir.path().join("se_quant/sample");
    let mut child_se = Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "-1",
            "-",
            "--sample-name",
            "SRA_SE",
            "-o",
            se_loris.to_str().unwrap(),
            "--emit-langur-quant",
            se_quant.to_str().unwrap(),
        ])
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    child_se.stdin.take().unwrap().write_all(&se_stream).unwrap();
    assert!(child_se.wait().unwrap().success(), "SE joint stdin profile failed");

    for suf in [".psi.gz", ".apa.gz", ".gene.tpm.gz", ".isoform.tpm.gz", ".jnc.gz", ".map.gz"] {
        let p = std::path::PathBuf::from(format!("{}{suf}", se_quant.display()));
        assert!(p.exists(), "missing default joint SE quant output {p:?}");
    }
    assert!(dir.path().join("se_loris.qc.tsv").exists());
    assert!(
        !dir.path().join("se_loris.gene.tpm.tsv.gz").exists(),
        "duplicate Loris .gene.tpm.tsv.gz must be omitted on SE --emit-langur-quant"
    );

    // 3. `--no-apa --no-biascorrect` suppresses `.apa.gz` and disables bias correction cleanly
    let se_noapa_loris = dir.path().join("se_noapa_loris");
    let se_noapa_quant = dir.path().join("se_noapa_quant/sample");
    let mut child_noapa = Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "-1",
            "-",
            "--sample-name",
            "SRA_SE_NOAPA",
            "-o",
            se_noapa_loris.to_str().unwrap(),
            "--emit-langur-quant",
            se_noapa_quant.to_str().unwrap(),
            "--no-apa",
            "--no-biascorrect",
        ])
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    child_noapa.stdin.take().unwrap().write_all(&se_stream).unwrap();
    assert!(
        child_noapa.wait().unwrap().success(),
        "SE joint stdin profile with --no-apa --no-biascorrect failed"
    );
    assert!(
        !std::path::PathBuf::from(format!("{}.apa.gz", se_noapa_quant.display())).exists(),
        "--no-apa must suppress .apa.gz"
    );
    for suf in [".psi.gz", ".gene.tpm.gz", ".isoform.tpm.gz", ".jnc.gz", ".map.gz"] {
        let p = std::path::PathBuf::from(format!("{}{suf}", se_noapa_quant.display()));
        assert!(p.exists(), "missing joint SE --no-apa output {p:?}");
    }
}

#[test]
fn cli_profile_builtin_qc_default_determinism_and_no_qc_opt_out() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1217);
    let chrom = rng.random_dna(4000);

    let fa_p = dir.path().join("ref.fa");
    let gtf_p = dir.path().join("ref.gtf");
    std::fs::write(
        &fa_p,
        format!(">chr1\n{}\n", std::str::from_utf8(&chrom).unwrap()),
    )
    .unwrap();
    std::fs::write(
        &gtf_p,
        "chr1\tsim\texon\t501\t900\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t1401\t1800\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_loris");
    let lidx_p = dir.path().join("test.lidx");
    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "index",
            "--fasta",
            fa_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "--k",
            "13",
            "--w",
            "5",
            "-o",
            lidx_p.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    let mut tx = Vec::new();
    tx.extend_from_slice(&chrom[500..900]);
    tx.extend_from_slice(&chrom[1400..1800]);
    let (mut r1, mut r2) = simulate_pe_reads(&mut rng, &tx, 160, 90, 160, 200, true, 0.0, b'I');

    // Spike in 40 unmapped read pairs carrying real cassette sequence from the built-in PerturbAtlas
    // 17-cassette screen to verify zero-DB built-in QC actively screens unmapped reads.
    let (cassette_name, _, cassette_seq) = loris_core::microbial::BUILTIN_VECTOR_CASSETTES[0];
    for i in 0..40 {
        let off1 = (i * 19) % (cassette_seq.len() - 95);
        let off2 = (off1 + 37) % (cassette_seq.len() - 95);
        r1.push((cassette_seq[off1..off1 + 90].to_vec(), vec![b'I'; 90]));
        r2.push((cassette_seq[off2..off2 + 90].to_vec(), vec![b'I'; 90]));
    }

    let r1_p = dir.path().join("sample_R1.fq");
    let r2_p = dir.path().join("sample_R2.fq");
    write_fastq(&r1_p, &r1, "r").unwrap();
    write_fastq(&r2_p, &r2, "r").unwrap();

    // 1. Default `loris profile` (NO `-d/--db`) with `-t 1` and `-t 4` -> built-in DepMap +
    //    Mycoplasma/viral/vector QC enabled automatically and bitwise deterministic across `-t`!
    let out_t1 = dir.path().join("builtin_t1");
    let out_t4 = dir.path().join("builtin_t4");
    for (threads, out_p) in [("1", &out_t1), ("4", &out_t4)] {
        assert!(Command::new(bin)
            .args([
                "-t",
                threads,
                "profile",
                "-x",
                lidx_p.to_str().unwrap(),
                "--stranded",
                "rf",
                "--sample-name",
                "BUILTIN_TEST",
                "-1",
                r1_p.to_str().unwrap(),
                "-2",
                r2_p.to_str().unwrap(),
                "-o",
                out_p.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success());
    }

    for ext in ["qc.tsv", "fingerprint.tsv", "fp_sites.tsv.gz", "microbial.tsv"] {
        let p1 = dir.path().join(format!("builtin_t1.{ext}"));
        let p4 = dir.path().join(format!("builtin_t4.{ext}"));
        assert!(p1.exists(), "missing default built-in QC output {}", p1.display());
        assert!(p4.exists(), "missing default built-in QC output {}", p4.display());
        assert_eq!(
            std::fs::read(&p1).unwrap(),
            std::fs::read(&p4).unwrap(),
            "-t 1 vs -t 4 mismatch on builtin QC output .{ext}"
        );
    }

    // Verify SAMv1 BGZF 28-byte EOF block on `.fp_sites.tsv.gz`
    let fp_bytes = std::fs::read(dir.path().join("builtin_t1.fp_sites.tsv.gz")).unwrap();
    let bgzf_eof: [u8; 28] = [
        0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
        0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    ];
    assert!(
        fp_bytes.len() >= 28 && fp_bytes[fp_bytes.len() - 28..] == bgzf_eof,
        "expected SAMv1 BGZF EOF marker on builtin_t1.fp_sites.tsv.gz"
    );

    let qc_txt = std::fs::read_to_string(dir.path().join("builtin_t1.qc.tsv")).unwrap();
    let qc_lines: Vec<&str> = qc_txt.lines().collect();
    assert_eq!(qc_lines.len(), 2);
    let headers: Vec<&str> = qc_lines[0].split('\t').collect();
    let vals: Vec<&str> = qc_lines[1].split('\t').collect();
    let col = |name: &str| -> &str {
        let i = headers.iter().position(|&h| h == name).unwrap();
        vals[i]
    };
    assert_eq!(col("Sample"), "BUILTIN_TEST");
    assert_eq!(col("FP_Status"), "Insufficient_Coverage");
    assert_eq!(col("FP_Sites_Covered"), "0/8000");
    assert_eq!(col("Mycoplasma_Status"), "Clean");
    assert!(
        col("Vector_Hits").contains(cassette_name),
        "expected {cassette_name} in Vector_Hits via built-in QC, got: {}",
        col("Vector_Hits")
    );

    let micro_txt = std::fs::read_to_string(dir.path().join("builtin_t1.microbial.tsv")).unwrap();
    assert!(
        micro_txt.contains(cassette_name),
        "expected {cassette_name} in builtin_t1.microbial.tsv:\n{micro_txt}"
    );

    // 2. `--no-qc` opt-out (NO `-d/--db`) cleanly skips built-in DepMap FP + microbial/vector QC!
    let out_noqc = dir.path().join("noqc_run");
    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "--no-qc",
            "--stranded",
            "rf",
            "--sample-name",
            "NOQC_TEST",
            "-1",
            r1_p.to_str().unwrap(),
            "-2",
            r2_p.to_str().unwrap(),
            "-o",
            out_noqc.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    assert!(dir.path().join("noqc_run.qc.tsv").exists());
    assert!(
        !dir.path().join("noqc_run.fingerprint.tsv").exists(),
        "--no-qc must not emit .fingerprint.tsv"
    );
    assert!(
        !dir.path().join("noqc_run.fp_sites.tsv.gz").exists(),
        "--no-qc must not emit .fp_sites.tsv.gz"
    );
    assert!(
        !dir.path().join("noqc_run.microbial.tsv").exists(),
        "--no-qc must not emit .microbial.tsv"
    );

    let noqc_txt = std::fs::read_to_string(dir.path().join("noqc_run.qc.tsv")).unwrap();
    let nlines: Vec<&str> = noqc_txt.lines().collect();
    assert_eq!(nlines.len(), 2);
    let nh: Vec<&str> = nlines[0].split('\t').collect();
    let nv: Vec<&str> = nlines[1].split('\t').collect();
    let ncol = |name: &str| -> &str {
        let i = nh.iter().position(|&h| h == name).unwrap();
        nv[i]
    };
    assert_eq!(ncol("FP_Status"), "NoDB");
    assert_eq!(ncol("Contam_Alpha"), "NA");
    assert_eq!(ncol("Mycoplasma_Status"), "NA");
    assert_eq!(ncol("Vector_Hits"), "NA");
}

#[test]
fn cli_index_sj_and_pas_supplementation_preserves_variant_decoys() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1218);
    let mut chr1 = rng.random_dna(8000);

    // Annotated Gene 1 (+ strand): E1 [501..800], E2 [2001..2400]
    // Cryptic exon in intron 1: [1101..1200] (GT/AG introns 801..1100 and 1201..2000)
    // Orphan intronic spliced-IPA acceptor at 1501 bounded by PAS at 1620
    chr1[800..802].copy_from_slice(b"GT");
    chr1[1098..1100].copy_from_slice(b"AG");
    chr1[1200..1202].copy_from_slice(b"GT");
    chr1[1498..1500].copy_from_slice(b"AG");
    chr1[1998..2000].copy_from_slice(b"AG");

    // Processed pseudogene decoy copy of Gene 1 spliced sequence placed at [5001..5700] with 1 PSV
    let mut pseudo = Vec::new();
    pseudo.extend_from_slice(&chr1[500..800]);
    pseudo.extend_from_slice(&chr1[2000..2400]);
    pseudo[150] = if pseudo[150] == b'A' { b'G' } else { b'A' };
    chr1[5000..5700].copy_from_slice(&pseudo);

    let fa_p = dir.path().join("genome.fa");
    let gtf_p = dir.path().join("genes.gtf");
    std::fs::write(
        &fa_p,
        format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap()),
    )
    .unwrap();
    std::fs::write(
        &gtf_p,
        "chr1\tsim\texon\t501\t800\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t2001\t2400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();

    // Novel splice-junction table (`loris --emit-novel-sj` / `langur discover` TSV format):
    // 1. Cryptic exon cassette junctions (801..1100 and 1201..2000)
    // 2. Orphan intronic spliced-IPA junction (801..1500) to be bounded by `--pas` BED
    let sj_p = dir.path().join("novel.sj.tsv");
    std::fs::write(
        &sj_p,
        "Chrom\tIntron_Start\tIntron_End\tStrand\tReads\n\
         chr1\t801\t1100\t+\t12\n\
         chr1\t1201\t2000\t+\t11\n\
         chr1\t801\t1500\t+\t9\n",
    )
    .unwrap();
    let pas_p = dir.path().join("novel.pas.bed");
    std::fs::write(&pas_p, "chr1\t1615\t1625\tIPA_PAS\t10.0\t+\n").unwrap();

    let bin = env!("CARGO_BIN_EXE_loris");
    let base_lidx = dir.path().join("base.lidx");
    let aug_lidx = dir.path().join("aug.lidx");

    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "index",
            "--fasta",
            fa_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "--k",
            "13",
            "--w",
            "5",
            "-o",
            base_lidx.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "index",
            "--fasta",
            fa_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "--k",
            "13",
            "--w",
            "5",
            "--sj",
            sj_p.to_str().unwrap(),
            "--sj-min-reads",
            "5",
            "--sj-min-frac",
            "0.0",
            "--sj-format",
            "auto",
            "--pas",
            pas_p.to_str().unwrap(),
            "--pas-min-score",
            "1.0",
            "-o",
            aug_lidx.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    // Inspect both with `--verify-crc` and open via `langur_core::index::MmapIndex`
    let inspect_aug = Command::new(bin)
        .args(["inspect-index", "-x", aug_lidx.to_str().unwrap(), "--verify-crc"])
        .output()
        .unwrap();
    assert!(inspect_aug.status.success(), "inspect-index --verify-crc failed on aug.lidx");
    let inspect_out = String::from_utf8_lossy(&inspect_aug.stdout);
    assert!(inspect_out.contains("crc32=OK"), "unexpected inspect-index output: {inspect_out}");

    let base_idx = langur_core::index::MmapIndex::open(&base_lidx).unwrap();
    let aug_idx = langur_core::index::MmapIndex::open(&aug_lidx).unwrap();
    assert_eq!(base_idx.nodes().len(), 2, "base index should have 2 annotated exon nodes");
    assert_eq!(
        aug_idx.nodes().len(),
        4,
        "expected --sj + --pas augmented index to add cryptic exon + PAS-bounded IPA terminal exon (4 nodes vs {})",
        base_idx.nodes().len()
    );
    let aug_coords: Vec<(u32, u32)> = aug_idx
        .gene_nodes(0)
        .iter()
        .map(|n| (n.genomic_coord, n.genomic_coord + n.len - 1))
        .collect();
    assert!(
        aug_coords.contains(&(1101, 1200)),
        "expected cryptic exon [1101..1200] in augmented CSG nodes, got {aug_coords:?}"
    );
    assert!(
        aug_coords.iter().any(|&(s, e)| s == 1501 && (1615..=1625).contains(&e)),
        "expected PAS-bounded spliced-IPA terminal exon starting at 1501 ending near 1620, got {aug_coords:?}"
    );
    assert!(
        !aug_idx.decoys().is_empty(),
        "variant-grade decoy capture must be preserved when supplementing with --sj / --pas"
    );
}

#[test]
fn cli_qc_zero_index_emits_all_outputs_and_is_thread_deterministic() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1219);
    let (cassette_name, _, cassette_seq) = loris_core::microbial::BUILTIN_VECTOR_CASSETTES[0];

    let mut r1 = Vec::with_capacity(80);
    let mut r2 = Vec::with_capacity(80);
    for i in 0..40 {
        let s1 = rng.random_dna(100);
        let s2 = rng.random_dna(100);
        r1.push((s1, vec![b'I'; 100]));
        r2.push((s2, vec![b'I'; 100]));
        let off1 = (i * 17) % (cassette_seq.len() - 100);
        let off2 = (off1 + 29) % (cassette_seq.len() - 100);
        r1.push((cassette_seq[off1..off1 + 100].to_vec(), vec![b'I'; 100]));
        r2.push((cassette_seq[off2..off2 + 100].to_vec(), vec![b'I'; 100]));
    }

    let r1_p = dir.path().join("qc_R1.fq");
    let r2_p = dir.path().join("qc_R2.fq");
    write_fastq(&r1_p, &r1, "q").unwrap();
    write_fastq(&r2_p, &r2, "q").unwrap();

    let bin = env!("CARGO_BIN_EXE_loris");
    let out_t1 = dir.path().join("qc_t1");
    let out_t4 = dir.path().join("qc_t4");

    // Verify both `loris qc -t 1 ...` and `loris -t 4 qc ...` work cleanly without clap conflict!
    assert!(Command::new(bin)
        .args([
            "qc",
            "-t",
            "1",
            "-1",
            r1_p.to_str().unwrap(),
            "-2",
            r2_p.to_str().unwrap(),
            "--sample-name",
            "ZERO_IDX_QC",
            "--max-reads",
            "5000",
            "--assay",
            "auto",
            "--min-bq",
            "20",
            "-o",
            out_t1.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    assert!(Command::new(bin)
        .args([
            "-t",
            "4",
            "qc",
            "-1",
            r1_p.to_str().unwrap(),
            "-2",
            r2_p.to_str().unwrap(),
            "--sample-name",
            "ZERO_IDX_QC",
            "--max-reads",
            "5000",
            "--assay",
            "auto",
            "--min-bq",
            "20",
            "-o",
            out_t4.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    for ext in ["qc.tsv", "fp_sites.tsv.gz", "fingerprint.tsv", "microbial.tsv"] {
        let p1 = dir.path().join(format!("qc_t1.{ext}"));
        let p4 = dir.path().join(format!("qc_t4.{ext}"));
        assert!(p1.exists(), "missing loris qc output {}", p1.display());
        assert!(p4.exists(), "missing loris qc output {}", p4.display());
        assert_eq!(
            std::fs::read(&p1).unwrap(),
            std::fs::read(&p4).unwrap(),
            "-t 1 vs -t 4 mismatch on loris qc .{ext}"
        );
    }

    let qc_txt = std::fs::read_to_string(dir.path().join("qc_t1.qc.tsv")).unwrap();
    let lines: Vec<&str> = qc_txt.lines().collect();
    assert_eq!(lines.len(), 2, "expected 2-line horizontal .qc.tsv:\n{qc_txt}");
    assert!(
        lines[0].starts_with(
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status"
        ),
        "unexpected loris qc header: {}",
        lines[0]
    );
    assert!(lines[1].starts_with("ZERO_IDX_QC\t80\t"));

    let micro_txt = std::fs::read_to_string(dir.path().join("qc_t1.microbial.tsv")).unwrap();
    assert!(
        micro_txt.contains(cassette_name),
        "expected {cassette_name} in loris qc .microbial.tsv:\n{micro_txt}"
    );
}

#[test]
fn cli_build_db_gtf_subtracts_spliced_human_junction_kmers() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1218);
    let human_chr = rng.random_dna(3000);

    // Human gene with 2 exons: [201..300] and [1201..1300] (spliced junction joins 200..300 + 1200..1300)
    let fa_p = dir.path().join("human.fa");
    let gtf_p = dir.path().join("human.gtf");
    std::fs::write(
        &fa_p,
        format!(">chr1\n{}\n", std::str::from_utf8(&human_chr).unwrap()),
    )
    .unwrap();
    std::fs::write(
        &gtf_p,
        "chr1\tsim\texon\t201\t300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t1201\t1300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();

    // Synthetic CrossSpecies transcript containing the exact spliced human exon1+exon2 sequence
    // (the 24 junction-spanning 25-mers do NOT exist in unspliced human.fa, ONLY in spliced GTF!)
    let mut xsp_seq = rng.random_dna(400);
    xsp_seq.extend_from_slice(&human_chr[200..300]);
    xsp_seq.extend_from_slice(&human_chr[1200..1300]);
    xsp_seq.extend_from_slice(&rng.random_dna(400));
    let xsp_fa = dir.path().join("mouse.fa");
    std::fs::write(
        &xsp_fa,
        format!(">mouse_tx\n{}\n", std::str::from_utf8(&xsp_seq).unwrap()),
    )
    .unwrap();

    let manifest_p = dir.path().join("manifest.tsv");
    std::fs::write(
        &manifest_p,
        format!("Name\tCategory\tAccession\tFasta_Path\nMus_musculus\tCrossSpecies\tGRCm39\t{}\n", xsp_fa.display()),
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_loris");
    let db_no_gtf = dir.path().join("no_gtf.gann");
    let db_with_gtf = dir.path().join("with_gtf.gann");

    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "build-db",
            "--fasta",
            fa_p.to_str().unwrap(),
            "--microbial-manifest",
            manifest_p.to_str().unwrap(),
            "--microbial-stride-shift",
            "0",
            "--no-builtin-masks",
            "-o",
            db_no_gtf.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "build-db",
            "--fasta",
            fa_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "--microbial-manifest",
            manifest_p.to_str().unwrap(),
            "--microbial-stride-shift",
            "0",
            "--no-builtin-masks",
            "-o",
            db_with_gtf.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    let ann_no_gtf = loris_core::lann::MmapAnn::open(&db_no_gtf).unwrap();
    let ann_with_gtf = loris_core::lann::MmapAnn::open(&db_with_gtf).unwrap();
    assert!(
        ann_with_gtf.microbial_kmers().len() < ann_no_gtf.microbial_kmers().len(),
        "expected build-db --gtf to subtract spliced exon-exon junction k-mers ({} vs {} without --gtf)",
        ann_with_gtf.microbial_kmers().len(),
        ann_no_gtf.microbial_kmers().len(),
    );
}

#[test]
fn cli_no_vcf_emit_langur_quant_tpm_dedup_cohort_fallback_and_determinism() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1227);
    let chrom = rng.random_dna(5000);

    let fa_p = dir.path().join("ref.fa");
    let gtf_p = dir.path().join("ref.gtf");
    std::fs::write(
        &fa_p,
        format!(">chr1\n{}\n", std::str::from_utf8(&chrom).unwrap()),
    )
    .unwrap();
    // Two-exon gene G1 (1-based 501..900 and 1401..1800) so both Loris VBEM and Langur quant emit TPM
    std::fs::write(
        &gtf_p,
        "chr1\tsim\texon\t501\t900\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t1401\t1800\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_loris");
    let lidx_p = dir.path().join("ref.lidx");
    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "index",
            "--fasta",
            fa_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "-o",
            lidx_p.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    // Build spliced transcript sequence + 60 PE reads with a planted SNV in exon 1
    let mut tx: Vec<u8> = Vec::new();
    tx.extend_from_slice(&chrom[500..900]);
    tx.extend_from_slice(&chrom[1400..1800]);
    let mut tx_alt = tx.clone();
    tx_alt[120] = match tx_alt[120] {
        b'A' => b'G',
        _ => b'A',
    };

    let revcomp = |seq: &[u8]| -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'N',
            })
            .collect()
    };
    let read_gz = |p: std::path::PathBuf| -> String {
        let mut s = String::new();
        MultiGzDecoder::new(std::fs::File::open(p).unwrap())
            .read_to_string(&mut s)
            .unwrap();
        s
    };

    let r1_p = dir.path().join("sample_R1.fq");
    let r2_p = dir.path().join("sample_R2.fq");
    let mut r1_buf = String::new();
    let mut r2_buf = String::new();
    let qual = "I".repeat(100);
    for i in 0..60usize {
        let src = if i % 2 == 0 { &tx_alt } else { &tx };
        let off = 40 + (i % 10) * 5;
        let f1 = &src[off..off + 100];
        let f2 = revcomp(&src[off + 150..off + 250]);
        r1_buf.push_str(&format!(
            "@r{i}/1\n{}\n+\n{qual}\n",
            std::str::from_utf8(f1).unwrap()
        ));
        r2_buf.push_str(&format!(
            "@r{i}/2\n{}\n+\n{qual}\n",
            std::str::from_utf8(&f2).unwrap()
        ));
    }
    std::fs::write(&r1_p, &r1_buf).unwrap();
    std::fs::write(&r2_p, &r2_buf).unwrap();

    // 1. Default run (NO --emit-langur-quant, NO --no-vcf): emits .gene.tpm.tsv.gz AND .variants.vcf.gz
    let def_out = dir.path().join("default_run");
    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "-1",
            r1_p.to_str().unwrap(),
            "-2",
            r2_p.to_str().unwrap(),
            "--no-qc",
            "-o",
            def_out.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());
    assert!(
        dir.path().join("default_run.gene.tpm.tsv.gz").exists(),
        "default profile without --emit-langur-quant must emit .gene.tpm.tsv.gz"
    );
    assert!(
        dir.path().join("default_run.variants.tsv.gz").exists(),
        "default profile must emit .variants.tsv.gz"
    );
    assert!(
        dir.path().join("default_run.variants.vcf.gz").exists(),
        "default profile without --no-vcf must emit .variants.vcf.gz"
    );

    // 2. Joint `--emit-langur-quant <same_prefix> --no-vcf` across -t 1, -t 4, -t 8:
    //    - Omits duplicate .gene.tpm.tsv.gz (Langur emits .gene.tpm.gz)
    //    - Omits .variants.vcf.gz (retains .variants.tsv.gz identical to default)
    //    - 100% bit-identical across -t 1 == -t 4 == -t 8
    let cohort_dir = dir.path().join("joint_cohort");
    std::fs::create_dir_all(&cohort_dir).unwrap();
    let prefixes = [
        ("s_t1", "1"),
        ("s_t4", "4"),
        ("s_t8", "8"),
    ];
    for (name, t) in prefixes {
        let p = cohort_dir.join(name);
        assert!(Command::new(bin)
            .args([
                "-t",
                t,
                "profile",
                "-x",
                lidx_p.to_str().unwrap(),
                "-1",
                r1_p.to_str().unwrap(),
                "-2",
                r2_p.to_str().unwrap(),
                "--no-qc",
                "--no-vcf",
                "--sample-name",
                name,
                "--emit-langur-quant",
                p.to_str().unwrap(),
                "-o",
                p.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success());
        assert!(
            !cohort_dir.join(format!("{name}.gene.tpm.tsv.gz")).exists(),
            "{name}: duplicate .gene.tpm.tsv.gz must be omitted with --emit-langur-quant"
        );
        assert!(
            !cohort_dir.join(format!("{name}.variants.vcf.gz")).exists(),
            "{name}: .variants.vcf.gz must be omitted with --no-vcf"
        );
        for ext in [".gene.tpm.gz", ".psi.gz", ".variants.tsv.gz", ".cnv.arms.tsv", ".qc.tsv"] {
            assert!(
                cohort_dir.join(format!("{name}{ext}")).exists(),
                "{name}: expected output {name}{ext}"
            );
        }
    }

    // Verify .variants.tsv.gz matches default run and -t 1 == -t 4 == -t 8 determinism
    let def_vars = read_gz(dir.path().join("default_run.variants.tsv.gz"));
    for ext in [".variants.tsv.gz", ".gene.tpm.gz", ".psi.gz", ".cnv.arms.tsv"] {
        let b1 = std::fs::read(cohort_dir.join(format!("s_t1{ext}"))).unwrap();
        let b4 = std::fs::read(cohort_dir.join(format!("s_t4{ext}"))).unwrap();
        let b8 = std::fs::read(cohort_dir.join(format!("s_t8{ext}"))).unwrap();
        assert_eq!(b1, b4, "determinism mismatch (-t 1 vs -t 4) on {ext}");
        assert_eq!(b1, b8, "determinism mismatch (-t 1 vs -t 8) on {ext}");
    }
    assert_eq!(
        read_gz(cohort_dir.join("s_t1.variants.tsv.gz")),
        def_vars,
        "--no-vcf + --emit-langur-quant must not alter .variants.tsv.gz"
    );

    // 3. `loris cohort-qc` on `joint_cohort/` (which has ONLY Langur `.gene.tpm.gz` and NO
    //    `.gene.tpm.tsv.gz`) must fall back cleanly and emit `<out>.cohort_median_baseline.tsv`!
    let merged_out = dir.path().join("langur_fallback_cohort");
    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "cohort-qc",
            "-i",
            cohort_dir.to_str().unwrap(),
            "-o",
            merged_out.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());
    let base_path = dir.path().join("langur_fallback_cohort.cohort_median_baseline.tsv");
    assert!(
        base_path.exists(),
        "cohort-qc must fall back to Langur .gene.tpm.gz and emit cohort_median_baseline.tsv"
    );
    let base_txt = std::fs::read_to_string(&base_path).unwrap();
    assert!(
        base_txt.contains("G1\t"),
        "expected G1 in Langur-fallback cohort_median_baseline.tsv, got:\n{base_txt}"
    );
}

#[test]
fn cli_gzip_level_langur_compaction_forwarding_and_variants_filter_determinism() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1230);
    let mut chrom = rng.random_dna(3000);
    chrom[900] = b'G';
    chrom[901] = b'T';
    chrom[1398] = b'A';
    chrom[1399] = b'G';
    let fa_p = dir.path().join("ref.fa");
    let gtf_p = dir.path().join("ref.gtf");
    std::fs::write(&fa_p, format!(">chr1\n{}\n", std::str::from_utf8(&chrom).unwrap())).unwrap();
    std::fs::write(
        &gtf_p,
        "chr1\tsim\texon\t501\t900\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t1401\t1800\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_loris");
    let lidx_p = dir.path().join("ref.lidx");
    assert!(Command::new(bin)
        .args([
            "-t", "2", "index",
            "--fasta", fa_p.to_str().unwrap(),
            "--gtf", gtf_p.to_str().unwrap(),
            "-o", lidx_p.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    let revcomp = |seq: &[u8]| -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'N',
            })
            .collect()
    };
    let read_gz = |p: std::path::PathBuf| -> String {
        let mut s = String::new();
        MultiGzDecoder::new(std::fs::File::open(p).unwrap())
            .read_to_string(&mut s)
            .unwrap();
        s
    };

    // Build spliced transcript with:
    //  - 1 high-confidence PASS SNV at tx[120] (genomic 621, 50% VAF)
    //  - 1 low-support artifact SNV at tx[170] (only 2 alt reads -> LOW_ALT filtered)
    let mut tx: Vec<u8> = Vec::new();
    tx.extend_from_slice(&chrom[500..900]);
    tx.extend_from_slice(&chrom[1400..1800]);
    let mut tx_pass = tx.clone();
    tx_pass[120] = if tx_pass[120] == b'A' { b'G' } else { b'A' };
    let mut tx_low = tx.clone();
    tx_low[170] = if tx_low[170] == b'C' { b'T' } else { b'C' };

    let r1_p = dir.path().join("s_R1.fq");
    let r2_p = dir.path().join("s_R2.fq");
    let mut r1_buf = String::new();
    let mut r2_buf = String::new();
    let qual = "I".repeat(100);
    for i in 0..60usize {
        let src = if i < 2 {
            &tx_low
        } else if i % 2 == 0 {
            &tx_pass
        } else {
            &tx
        };
        let off = 40 + (i % 10) * 5;
        let f1 = &src[off..off + 100];
        let f2 = revcomp(&src[off + 150..off + 250]);
        r1_buf.push_str(&format!("@r{i}/1\n{}\n+\n{qual}\n", std::str::from_utf8(f1).unwrap()));
        r2_buf.push_str(&format!("@r{i}/2\n{}\n+\n{qual}\n", std::str::from_utf8(&f2).unwrap()));
    }
    std::fs::write(&r1_p, &r1_buf).unwrap();
    std::fs::write(&r2_p, &r2_buf).unwrap();

    // 1. Validate CLI guardrails: --compact-psi without --emit-langur-quant and --gzip-level 10 must fail
    let bad_cmp = Command::new(bin)
        .args([
            "profile", "-x", lidx_p.to_str().unwrap(),
            "-1", r1_p.to_str().unwrap(), "-2", r2_p.to_str().unwrap(),
            "--no-qc", "--compact-psi", "-o", dir.path().join("bad1").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!bad_cmp.status.success(), "--compact-psi must require --emit-langur-quant");
    let bad_gz = Command::new(bin)
        .args([
            "profile", "-x", lidx_p.to_str().unwrap(),
            "-1", r1_p.to_str().unwrap(), "-2", r2_p.to_str().unwrap(),
            "--no-qc", "--gzip-level", "10", "-o", dir.path().join("bad2").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!bad_gz.status.success(), "--gzip-level 10 must be rejected");

    // 2. Default run (`--variants-filter all`, `--gzip-level 1`) with `--emit-langur-quant`
    let def_p = dir.path().join("def");
    assert!(Command::new(bin)
        .args([
            "-t", "2", "profile", "-x", lidx_p.to_str().unwrap(),
            "-1", r1_p.to_str().unwrap(), "-2", r2_p.to_str().unwrap(),
            "--no-qc", "--sample-name", "S1",
            "--emit-langur-quant", def_p.to_str().unwrap(),
            "-o", def_p.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());
    let def_qc = std::fs::read_to_string(dir.path().join("def.qc.tsv")).unwrap();
    assert!(dir.path().join("def.jnc.gz").exists());
    assert!(dir.path().join("def.isoform.tpm.gz").exists());

    // 3. Compact run (`--gzip-level 6 --compact-psi --no-jnc --no-isoform-tpm --variants-filter somatic-pass --no-vcf`)
    //    across -t 1, -t 4, -t 8 -> exact determinism, preserved `.qc.tsv`, omitted `.jnc.gz`/`.isoform.tpm.gz`/`.variants.vcf.gz`,
    //    and `.psi.gz` cols 12-14 == `.`.
    for t in ["1", "4", "8"] {
        let p = dir.path().join(format!("cmp_t{t}"));
        assert!(Command::new(bin)
            .args([
                "-t", t, "profile", "-x", lidx_p.to_str().unwrap(),
                "-1", r1_p.to_str().unwrap(), "-2", r2_p.to_str().unwrap(),
                "--no-qc", "--no-vcf", "--sample-name", "S1",
                "--gzip-level", "6",
                "--compact-psi", "--no-jnc", "--no-isoform-tpm",
                "--variants-filter", "somatic-pass",
                "--emit-langur-quant", p.to_str().unwrap(),
                "-o", p.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success());
        assert!(!dir.path().join(format!("cmp_t{t}.jnc.gz")).exists());
        assert!(!dir.path().join(format!("cmp_t{t}.isoform.tpm.gz")).exists());
        assert!(!dir.path().join(format!("cmp_t{t}.variants.vcf.gz")).exists());
        assert!(!dir.path().join(format!("cmp_t{t}.gene.tpm.tsv.gz")).exists());
        assert_eq!(
            std::fs::read_to_string(dir.path().join(format!("cmp_t{t}.qc.tsv"))).unwrap(),
            def_qc,
            "--variants-filter somatic-pass must preserve .qc.tsv summary counts identically"
        );
    }

    for ext in [".psi.gz", ".gene.tpm.gz", ".variants.tsv.gz", ".ase.snps.tsv.gz", ".cis_splice.tsv.gz"] {
        let b1 = std::fs::read(dir.path().join(format!("cmp_t1{ext}"))).unwrap();
        let b4 = std::fs::read(dir.path().join(format!("cmp_t4{ext}"))).unwrap();
        let b8 = std::fs::read(dir.path().join(format!("cmp_t8{ext}"))).unwrap();
        assert_eq!(b1, b4, "determinism mismatch (-t 1 vs -t 4) on {ext}");
        assert_eq!(b1, b8, "determinism mismatch (-t 1 vs -t 8) on {ext}");
    }

    // Check compact .psi.gz cols 12-14 are `.` on expressed events & BGZF level-6 valid
    let psi_txt = read_gz(dir.path().join("cmp_t1.psi.gz"));
    for (li, line) in psi_txt.lines().enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 15, "compact .psi.gz line {li} must have 15 columns");
        if li > 0 && cols[5] != "NA" {
            assert_eq!(cols[11], ".");
            assert_eq!(cols[12], ".");
            assert_eq!(cols[13], ".");
        }
    }

    // Check `--variants-filter somatic-pass` emitted only PASS non-germline/non-editing rows
    let vars_txt = read_gz(dir.path().join("cmp_t1.variants.tsv.gz"));
    let data_rows: Vec<&str> = vars_txt.lines().skip(1).collect();
    assert!(!data_rows.is_empty(), "expected PASS somatic/rare SNV under somatic-pass");
    for row in data_rows {
        let cols: Vec<&str> = row.split('\t').collect();
        assert_eq!(cols[9], "PASS", "somatic-pass must only emit PASS rows: {row}");
        assert_ne!(cols[10], "Likely_Germline");
        assert_ne!(cols[10], "RNA_Edit");
    }

    // Verify `--variants-filter pass` and `--variants-filter non-germline` also succeed cleanly
    for vf in ["pass", "non-germline"] {
        let p = dir.path().join(format!("vf_{vf}"));
        assert!(Command::new(bin)
            .args([
                "-t", "2", "profile", "-x", lidx_p.to_str().unwrap(),
                "-1", r1_p.to_str().unwrap(), "-2", r2_p.to_str().unwrap(),
                "--no-qc", "--sample-name", "S1",
                "--gzip-level", "6",
                "--variants-filter", vf,
                "-o", p.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success());
        assert_eq!(
            std::fs::read_to_string(dir.path().join(format!("vf_{vf}.qc.tsv"))).unwrap(),
            def_qc,
            "--variants-filter {vf} must preserve .qc.tsv counts"
        );
    }
}

#[test]
fn cli_compare_posthoc_multi_replicate_from_loris_profile_outputs_and_determinism() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1231);
    let mut chrom = rng.random_dna(3000);
    chrom[900] = b'G';
    chrom[901] = b'T';
    chrom[1398] = b'A';
    chrom[1399] = b'G';
    let fa_p = dir.path().join("ref.fa");
    let gtf_p = dir.path().join("ref.gtf");
    std::fs::write(&fa_p, format!(">chr1\n{}\n", std::str::from_utf8(&chrom).unwrap())).unwrap();
    std::fs::write(
        &gtf_p,
        "chr1\tsim\texon\t501\t900\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t1401\t1800\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_loris");
    let lidx_p = dir.path().join("ref.lidx");
    assert!(Command::new(bin)
        .args([
            "-t", "2", "index",
            "--fasta", fa_p.to_str().unwrap(),
            "--gtf", gtf_p.to_str().unwrap(),
            "-o", lidx_p.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    let revcomp = |seq: &[u8]| -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'N',
            })
            .collect()
    };
    let read_gz = |p: std::path::PathBuf| -> String {
        let mut s = String::new();
        MultiGzDecoder::new(std::fs::File::open(p).unwrap())
            .read_to_string(&mut s)
            .unwrap();
        s
    };

    let mut tx_ref: Vec<u8> = Vec::new();
    tx_ref.extend_from_slice(&chrom[500..900]);
    tx_ref.extend_from_slice(&chrom[1400..1800]);
    let mut tx_acq = tx_ref.clone();
    tx_acq[120] = if tx_acq[120] == b'A' { b'G' } else { b'A' };
    let mut tx_shared = tx_ref.clone();
    tx_shared[240] = if tx_shared[240] == b'C' { b'T' } else { b'C' };

    let run_profile_rep = |name: &str, has_acq: bool| -> std::path::PathBuf {
        let r1_p = dir.path().join(format!("{name}_R1.fq"));
        let r2_p = dir.path().join(format!("{name}_R2.fq"));
        let mut r1_buf = String::new();
        let mut r2_buf = String::new();
        let qual = "I".repeat(100);
        for i in 0..60usize {
            let src = if i % 3 == 0 {
                &tx_shared
            } else if has_acq && i % 3 == 1 {
                &tx_acq
            } else {
                &tx_ref
            };
            let off = 40 + (i % 10) * 5;
            let f1 = &src[off..off + 100];
            let f2 = revcomp(&src[off + 150..off + 250]);
            r1_buf.push_str(&format!("@r{i}/1\n{}\n+\n{qual}\n", std::str::from_utf8(f1).unwrap()));
            r2_buf.push_str(&format!("@r{i}/2\n{}\n+\n{qual}\n", std::str::from_utf8(&f2).unwrap()));
        }
        std::fs::write(&r1_p, &r1_buf).unwrap();
        std::fs::write(&r2_p, &r2_buf).unwrap();
        let out_p = dir.path().join(name);
        assert!(Command::new(bin)
            .args([
                "-t", "2", "profile", "-x", lidx_p.to_str().unwrap(),
                "-1", r1_p.to_str().unwrap(), "-2", r2_p.to_str().unwrap(),
                "--no-qc", "--no-vcf", "--sample-name", name,
                "--emit-langur-quant", out_p.to_str().unwrap(),
                "--compact-psi", "--no-jnc", "--no-isoform-tpm",
                "-o", out_p.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success());
        out_p
    };

    let c1 = run_profile_rep("Res1", true);
    let c2 = run_profile_rep("Res2", true);
    let p1 = run_profile_rep("Par1", false);
    let p2 = run_profile_rep("Par2", false);

    let case_csv = format!("{},{}", c1.display(), c2.display());
    let ctrl_csv = format!("{},{}", p1.display(), p2.display());

    // 1. Verify mode-mixing guardrail rejects --case-prefixes + -x
    let bad = Command::new(bin)
        .args([
            "compare", "-x", lidx_p.to_str().unwrap(),
            "--case-prefixes", &case_csv,
            "--control-prefixes", &ctrl_csv,
            "-o", dir.path().join("bad_mix").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!bad.status.success(), "mixing --case-prefixes and -x must fail");

    // 2. Run post-hoc 2v2 compare at -t 1 and -t 4 with --gzip-level 6
    let out_t1 = dir.path().join("cmp_t1");
    let out_t4 = dir.path().join("cmp_t4");
    for (t, out_p) in [("1", &out_t1), ("4", &out_t4)] {
        let st = Command::new(bin)
            .args([
                "-t", t, "compare",
                "--case-name", "Resistant",
                "--control-name", "Parental",
                "--case-prefixes", &case_csv,
                "--control-prefixes", &ctrl_csv,
                "--gzip-level", "6",
                "-o", out_p.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(st.status.success(), "posthoc compare -t {t} failed: {}", String::from_utf8_lossy(&st.stderr));
    }

    for ext in [
        ".compare.qc.tsv",
        ".compare.kinship.tsv",
        ".compare.variants.tsv.gz",
        ".compare.fusions.tsv",
        ".compare.loh.arms.tsv",
        ".compare.ase.tsv.gz",
    ] {
        let b1 = std::fs::read(format!("{}{ext}", out_t1.display())).unwrap();
        let b4 = std::fs::read(format!("{}{ext}", out_t4.display())).unwrap();
        assert_eq!(b1, b4, "posthoc compare determinism mismatch (-t 1 vs -t 4) on {ext}");
    }

    let qc_txt = std::fs::read_to_string(format!("{}.compare.qc.tsv", out_t1.display())).unwrap();
    assert!(qc_txt.contains("Mode\tPosthoc_Replicate_Compare"), "unexpected qc:\n{qc_txt}");
    assert!(qc_txt.contains("Putative_Acquired_Variants\t1"), "expected 1 Putative_Acquired variant:\n{qc_txt}");

    let vars_txt = read_gz(std::path::PathBuf::from(format!("{}.compare.variants.tsv.gz", out_t1.display())));
    assert!(
        vars_txt.contains("\tPutative_Acquired\t")
            && vars_txt.contains("\t2/2\t2/2\t0/2\t0/2\t")
            && vars_txt.contains("\t0\t0\tNA\tNA\t"),
        "expected 2/2 vs 0/2 Putative_Acquired variant with NA Fisher_P/Q_Value in compare.variants.tsv.gz:\n{vars_txt}"
    );
    assert!(
        vars_txt.contains("\tShared\t"),
        "expected Shared variant in compare.variants.tsv.gz:\n{vars_txt}"
    );
}
