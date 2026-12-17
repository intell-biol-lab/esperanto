use rust_htslib::bam::{
    self,
    header::HeaderRecord,
    record::{Aux, Cigar, CigarString},
};
use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
    sync::atomic::{AtomicUsize, Ordering},
};
static NEXT: AtomicUsize = AtomicUsize::new(0);
fn fixture() -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "esp-coedit-{}-{}",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    ));
    fs::create_dir(&dir).unwrap();
    fs::write(
        dir.join("ref.fa"),
        format!(
            ">c\n{}{}\n>missing\nAAAAAAA\n",
            "A".repeat(30),
            "T".repeat(30)
        ),
    )
    .unwrap();
    rust_htslib::faidx::build(dir.join("ref.fa")).unwrap();
    let mut h = bam::Header::new();
    h.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "c")
            .push_tag(b"LN", 60),
    );
    let path = dir.join("a.bam");
    let mut w = bam::Writer::from_path(&path, &h, bam::Format::Bam).unwrap();
    let mut put = |name: &[u8],
                   flags: u16,
                   pos: i64,
                   seq: &[u8],
                   ops: Vec<Cigar>,
                   rg: &str,
                   nh: u8,
                   mq: u8,
                   bq: u8| {
        let mut r = bam::Record::new();
        r.set(name, Some(&CigarString(ops)), seq, &vec![bq; seq.len()]);
        r.set_tid(0);
        r.set_pos(pos);
        r.set_flags(flags);
        r.set_mapq(mq);
        r.push_aux(b"RG", Aux::String(rg)).unwrap();
        r.push_aux(b"NH", Aux::U8(nh)).unwrap();
        w.write(&r).unwrap();
    };
    // The two loci are 6 and 12. Each matching pair of mates counts once.
    for (name, flag, rg, l, r) in [
        ("m/1", 65, "A", b'G', b'G'),
        ("m/2", 129, "A", b'G', b'G'),
        ("m/1", 65, "B", b'A', b'A'),
        ("one", 0, "A", b'A', b'G'),
        ("two", 0, "A", b'G', b'A'),
        ("conf", 65, "A", b'G', b'G'),
        ("conf", 129, "A", b'A', b'G'),
        ("third", 0, "A", b'C', b'G'),
    ] {
        let mut seq = [b'A'; 18];
        seq[5] = l;
        seq[11] = r;
        put(
            name.as_bytes(),
            flag,
            0,
            &seq,
            vec![Cigar::Match(18)],
            rg,
            1,
            60,
            32,
        );
    }
    for (k, (flag, nh, mq, bq)) in [
        (1024, 1, 60, 40),
        (0, 2, 60, 40),
        (0, 1, 19, 40),
        (0, 1, 60, 19),
        (0, 1, 60, 255),
        (256, 1, 60, 40),
        (2048, 1, 60, 40),
        (512, 1, 60, 40),
    ]
    .into_iter()
    .enumerate()
    {
        put(
            format!("bad{k}").as_bytes(),
            flag,
            0,
            &[b'G'; 18],
            vec![Cigar::Match(18)],
            "A",
            nh,
            mq,
            bq,
        );
    }
    put(
        b"split",
        65,
        0,
        b"AAAAAG",
        vec![Cigar::Match(6)],
        "A",
        1,
        60,
        40,
    );
    put(
        b"split",
        129,
        11,
        b"G",
        vec![Cigar::Match(1)],
        "A",
        1,
        60,
        40,
    );
    put(
        b"splice",
        16,
        30,
        b"CC",
        vec![Cigar::Equal(1), Cigar::RefSkip(4), Cigar::Diff(1)],
        "A",
        1,
        60,
        40,
    );
    drop(w);
    bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
    // The second library has only concordant alleles at 6 and 12.
    let b = dir.join("b.bam");
    let mut w = bam::Writer::from_path(&b, &h, bam::Format::Bam).unwrap();
    for allele in [b'A', b'G'] {
        let mut r = bam::Record::new();
        r.set(
            &[allele],
            Some(&CigarString(vec![Cigar::Match(18)])),
            &[allele; 18],
            &[35; 18],
        );
        r.set_tid(0);
        r.set_pos(0);
        r.set_flags(0);
        r.set_mapq(60);
        w.write(&r).unwrap();
    }
    drop(w);
    bam::index::build(&b, None, bam::index::Type::Bai, 1).unwrap();
    fs::write(
        dir.join("in.tsv"),
        "sample\tbam\tcondition\nb\tb.bam\tKO\na\ta.bam\tWT\n",
    )
    .unwrap();
    fs::write(
        dir.join("pairs.tsv"),
        "chrom\tleft\tright\nc\t6\t12\nc\t31\t36\nmissing\t1\t7\nc\t52\t60\n",
    )
    .unwrap();
    dir
}
fn cli(d: &Path) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_esperanto"));
    cmd.current_dir(d).args([
        "coedit",
        "--samples",
        "in.tsv",
        "--fasta",
        "ref.fa",
        "--out",
        "out",
        "--min-depth",
        "2",
        "--contrast",
        "WT",
        "KO",
    ]);
    cmd
}
fn rows(d: &Path, name: &str) -> Vec<std::collections::BTreeMap<String, String>> {
    let t = fs::read_to_string(d.join("out").join(name)).unwrap();
    let mut lines = t.lines();
    let keys = lines.next().unwrap().split('\t').collect::<Vec<_>>();
    lines
        .map(|line| {
            assert_eq!(keys.len(), line.split('\t').count());
            keys.iter()
                .zip(line.split('\t'))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect()
        })
        .collect()
}
#[test]
fn counts_same_end_templates_and_retains_unmeasurable_pairs() {
    let d = fixture();
    let result = cli(&d).args(["--pairs", "pairs.tsv"]).output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let r = rows(&d, "pairs.tsv");
    assert_eq!(r.len(), 24);
    let p = |l: &str, m: &str| {
        r.iter()
            .find(|v| v["sample"] == "a" && v["left"] == l && v["mode"] == m)
            .unwrap()
    };
    let a = p("6", "base");
    for k in [
        "n00",
        "n01",
        "n10",
        "n11",
        "conflict",
        "mates_only",
        "other",
    ] {
        assert_eq!(a[k], "1", "{k}");
    }
    assert_eq!(a["n"], "4");
    assert_eq!(a["expected"].parse::<f64>().unwrap(), 1.);
    assert_eq!(p("6", "strict")["n"], "4");
    assert_eq!(p("6", "collapse")["n"], "3");
    assert_eq!(p("31", "base")["n11"], "1");
    assert_eq!(p("31", "base")["state"], "LOW_DEPTH");
    assert_eq!(p("31", "strict")["n"], "0");
    assert_eq!(p("52", "base")["expected"], "NA");
    assert_eq!(p("1", "base")["state"], "CONTIG_ABSENT");
    let s = rows(&d, "sites.tsv");
    let l = s.iter().find(|v| v["pos"] == "6").unwrap();
    assert_eq!(l["depth"], "5");
    assert_eq!(l["alt_count"], "3");
    let q = rows(&d, "contrasts.tsv");
    let q6 = q
        .iter()
        .find(|v| v["left"] == "6" && v["mode"] == "base")
        .unwrap();
    assert_eq!(q6["delta_per_10k"].parse::<f64>().unwrap(), 2500.);
    assert_eq!(q6["test_mh_or"], "NA");
    assert_eq!(p("1", "base")["n"], "NA");
    assert!(q
        .iter()
        .filter(|v| v["left"] == "31")
        .all(|v| v["delta_per_10k"] == "NA"));
    assert!(d.join("out/completion.json").is_file());
    assert!(!cli(&d)
        .args(["--pairs", "pairs.tsv"])
        .output()
        .unwrap()
        .status
        .success());
    fs::remove_dir_all(d).unwrap();
}
#[test]
fn bed_discovers_pairs_by_reference_and_distance() {
    let d = fixture();
    fs::write(
        d.join("in.bed"),
        "c\t30\t31\nc\t35\t36\nc\t29\t30\nc\t0\t1\n",
    )
    .unwrap();
    let result = cli(&d)
        .args(["--sites-bed", "in.bed", "--max-gap", "6"])
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let rows = rows(&d, "pairs.tsv");
    assert_eq!(rows.len(), 6);
    assert!(rows
        .iter()
        .all(|v| v["left"] == "31" && v["right"] == "36" && v["ref"] == "T"));
    fs::remove_dir_all(d).unwrap();
}
#[test]
fn rejects_bad_panels_before_publishing() {
    let d = fixture();
    for pair in [
        "c\t0\t1",
        "c\t1\t31",
        "c\t1\t61",
        "c\t2\t1",
        "c\t1\t2\nc\t1\t2",
        "c\t1\t1",
    ] {
        fs::write(d.join("pairs.tsv"), pair).unwrap();
        let r = cli(&d).args(["--pairs", "pairs.tsv"]).output().unwrap();
        assert!(!r.status.success());
        assert!(!d.join("out").exists());
    }
    fs::remove_dir_all(d).unwrap();
}
