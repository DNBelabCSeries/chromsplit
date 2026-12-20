use flate2::{write::GzEncoder, Compression};
use std::{fs, io::Write, process::Command};
use tempfile::{tempdir, TempDir};
struct Case(TempDir);
impl Case {
    fn new(seq: &str) -> Self {
        let c = Self(tempdir().unwrap());
        c.put("in.fa", seq);
        c
    }
    fn put(&self, path: &str, data: &str) {
        let file = self.0.path().join(path);
        if path.ends_with(".gz") {
            let mut gz = GzEncoder::new(fs::File::create(file).unwrap(), Compression::fast());
            gz.write_all(data.as_bytes()).unwrap();
            gz.finish().unwrap();
        } else {
            fs::write(file, data).unwrap();
        }
    }
    fn read(&self, path: &str) -> String {
        fs::read_to_string(self.0.path().join(path)).unwrap()
    }
    fn run(&self, ok: bool, extra: &[&str]) {
        let r = Command::new(env!("CARGO_BIN_EXE_chromsplit"))
            .current_dir(self.0.path())
            .args(["-f", "in.fa", "-o", "out"])
            .args(extra)
            .output()
            .unwrap();
        assert_eq!(
            r.status.code(),
            Some(if ok { 0 } else { 1 }),
            "{}",
            String::from_utf8_lossy(&r.stderr)
        );
    }
    fn reconstruct(&self) -> String {
        self.read("out.fa")
            .lines()
            .filter(|l| !l.starts_with('>'))
            .inspect(|l| assert!(!l.is_empty() && l.len() <= 60))
            .collect()
    }
}
const ARGS: &[&str] = &["--min_length", "8", "--max_length", "10", "-g", "a.gtf"];

#[test]
fn regression_stalled_midpoint_and_replay() {
    let seq = "A".repeat(30);
    let c = Case::new(&format!(">c\n{seq}"));
    c.put(
        "a.gtf",
        "c\t.\tgene\t2\t3\t.\t+\t.\tgene_id \"x\";\nc\t.\tgene\t27\t28\t.\t+\t.\tgene_id \"y\";\n",
    );
    c.run(true, ARGS);
    assert_eq!(
        c.read("out.cutsite.tsv"),
        "c\t1\t10\nc\t11\t20\nc\t21\t30\n"
    );
    assert_eq!(c.reconstruct(), seq);
    assert!(c.read("out.gtf").contains("c_21_30\t.\tgene\t7\t8\t"));
    for ext in ["fa", "gtf", "cutsite.tsv"] {
        c.put(&format!("old.{ext}"), &c.read(&format!("out.{ext}")));
    }
    c.run(true, &["--cut_site", "old.cutsite.tsv", "-g", "a.gtf"]);
    for ext in ["fa", "gtf", "cutsite.tsv"] {
        assert_eq!(c.read(&format!("old.{ext}")), c.read(&format!("out.{ext}")));
    }
}
#[test]
fn exon_span_and_right_tolerance() {
    let c = Case::new(">c\nAAAAAAAAAAAAAAAAAAAA\n");
    c.put(
        "a.gtf",
        "c\t.\texon\t7\t8\t.\t+\t.\tgene_id \"x\";\nc\t.\texon\t11\t11\t.\t+\t.\tgene_id \"x\";\n",
    );
    c.run(true, ARGS);
    assert_eq!(c.read("out.cutsite.tsv"), "c\t1\t11\nc\t12\t20\n");
}
#[test]
fn left_edge_and_adjacent_genes() {
    let c = Case::new(">c\nAAAAAAAAAAAAAAAAAAAA\n");
    c.put(
        "a.gtf",
        "c\t.\tgene\t1\t8\t.\t+\t.\t.\nc\t.\tgene\t9\t14\t.\t+\t.\t.\n",
    );
    c.run(true, ARGS);
    assert!(c.read("out.cutsite.tsv").starts_with("c\t1\t8\n"));
}
#[test]
fn impossible_split_keeps_existing_results() {
    let c = Case::new(">c\nAAAAAAAAAAAAAAAAAAAA\n");
    c.put("a.gtf", "c\t.\tgene\t1\t15\t.\t+\t.\t.\n");
    for path in ["out.fa", "out.gtf", "out.cutsite.tsv"] {
        c.put(path, "original");
    }
    c.run(false, ARGS);
    for path in ["out.fa", "out.gtf", "out.cutsite.tsv"] {
        assert_eq!(c.read(path), "original");
    }
}
#[test]
fn invalid_custom_and_conflicts() {
    let c = Case::new(">c\nACGT\n");
    for t in [
        "c\t0\t2",
        "c\t3\t2",
        "c\t1\t5",
        "c\t1\t3\nc\t3\t4",
        "d\t1\t2",
        "c\t2",
        "",
    ] {
        c.put("sites", t);
        c.run(false, &["--cut_site", "sites"]);
    }
    c.put("out.cutsite.tsv", "c\t1\t4");
    c.run(false, &["--cut_site", "out.cutsite.tsv"]);
    assert_eq!(c.read("out.cutsite.tsv"), "c\t1\t4");
    fs::hard_link(c.0.path().join("in.fa"), c.0.path().join("out.fa")).unwrap();
    c.run(false, &[]);
    assert_eq!(c.read("in.fa"), ">c\nACGT\n");
}
#[test]
fn lowercase_gap_across_lines_and_short_tail() {
    let c = Case::new(">c description\r\nAAAAAn\r\nNnGTAA\n>d\nT");
    c.run(
        true,
        &["--min_length", "4", "--max_length", "10", "--Ns", "3"],
    );
    assert_eq!(c.read("out.fa"), ">c_1_5\nAAAAA\n>c_6_12\nnNnGTAA\n>d\nT\n");
}
#[test]
fn unwrapped_and_buffer_boundary() {
    let seq = format!("{}nnNN{}", "A".repeat(262139), "G".repeat(410000));
    let c = Case::new(&format!(">c\n{seq}"));
    c.run(
        true,
        &[
            "--min_length",
            "200000",
            "--max_length",
            "300000",
            "--Ns",
            "4",
        ],
    );
    assert!(c.read("out.cutsite.tsv").starts_with("c\t1\t262139\n"));
    assert_eq!(c.reconstruct(), seq);
}
#[test]
fn gzip_custom_selection_and_gff() {
    let c = Case::new("");
    c.put("x.fa.gz", ">c\nACGTACGT\n>d\nA\n");
    c.put("a.gff3.gz","##gff-version 3\n##sequence-region c 1 8\nc\t.\tregion\t1\t8\t.\t+\t.\tID=r\nc\t.\texon\t6\t7\t.\t-\t.\tParent=t\n");
    c.put("sites.gz", "c\t2\t3\nc\t5\t8\n");
    let result = Command::new(env!("CARGO_BIN_EXE_chromsplit"))
        .current_dir(c.0.path())
        .args([
            "-f",
            "x.fa.gz",
            "-o",
            "out",
            "-g",
            "a.gff3.gz",
            "--cut_site",
            "sites.gz",
        ])
        .status()
        .unwrap();
    assert!(result.success());
    assert_eq!(c.read("out.fa"), ">c_2_3\nCG\n>c_5_8\nACGT\n");
    let gff = c.read("out.gff3");
    assert!(gff.contains("##sequence-region c_5_8 1 4"));
    assert!(gff.contains("c_5_8\t.\texon\t2\t3\t"));
    assert!(gff.contains("ID=r_2_3"));
}
#[test]
fn bad_inputs_fail_cleanly() {
    for input in ["", ">a\n", ">a\nA\n>a\nT", ">a\nA你", "AAA"] {
        Case::new(input).run(false, &[]);
    }
    let c = Case::new(">c\nA");
    for flag in ["--Ns", "--min_length", "--max_length"] {
        c.run(false, &[flag, "0"]);
    }
}

#[test]
fn gff_region_parent_and_protected_custom_boundary() {
    let c = Case::new(">c\nAAAAAAAAAAAA\n");
    c.put("a.gff","c\t.\tregion\t1\t12\t.\t+\t.\tID=r\nc\t.\tgene\t2\t5\t.\t+\t.\tID=g;Parent=r\nc\t.\tgene\t8\t12\t.\t+\t.\tID=h;Parent=r\n");
    let args = ["-g", "a.gff", "--cut_site", "s"];
    c.put("s", "c\t1\t4\nc\t5\t12");
    c.run(false, &args);
    c.put("s", "c\t1\t5\nc\t6\t12");
    c.run(true, &args);
    assert!(c.read("out.gff").contains("ID=h;Parent=r_6_12"));
}
