//! Round 10 audit regressions exercised through the executable.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round10-{label}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&directory);
        std::fs::create_dir_all(&directory).unwrap();
        WorkDir(directory)
    }
    fn path(&self) -> &Path {
        &self.0
    }
    fn join(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for WorkDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn data(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/round10")
        .join(name)
        .to_str()
        .unwrap()
        .to_string()
}

fn diamond(directory: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_diamond"))
        .current_dir(directory)
        .args(args)
        .output()
        .unwrap()
}

fn run_ok(directory: &Path, args: &[&str]) -> String {
    let output = diamond(directory, args);
    assert!(
        output.status.success(),
        "diamond {:?} failed: {}",
        args,
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn rows(text: &str) -> Vec<String> {
    text.lines().map(str::to_string).collect()
}

/// BP-1: upstream's 3-frame traceback leaves `Hsp::d_begin` at 0, so HSPs
/// of equal score are ordered by their query source start. The port copied
/// the DP target's band into the HSP, and the minus/minus read reported its
/// second copy (5686-3494, frame -1) instead of the first (2493-301).
#[test]
fn frameshift_equal_score_hsps_break_ties_like_upstream() {
    let dir = WorkDir::new("bp1");
    let (query, db) = (data("tie_1000.fna"), data("t146.faa"));
    let expected = [
        "plus_then_minus\tt14_6\t3969\t301\t2493\t1\t731\t1",
        "minus_then_plus\tt14_6\t3969\t2493\t301\t1\t731\t-2",
        "plus_plus\tt14_6\t3969\t301\t2493\t1\t731\t1",
        "minus_minus\tt14_6\t3969\t2493\t301\t1\t731\t-2",
    ];
    for mode in [&["-F", "15"][..], &["--long-reads"][..]] {
        let mut args = vec!["blastx", "-q", &query, "-d", &db, "-p", "1", "--quiet"];
        args.extend_from_slice(mode);
        args.extend_from_slice(&[
            "-f", "6", "qseqid", "sseqid", "score", "qstart", "qend", "sstart", "send", "qframe",
        ]);
        let out = rows(&run_ok(dir.path(), &args));
        assert_eq!(out, expected, "{mode:?}");
    }
}

/// BP-2: upstream builds the legacy 3-frame targets with qlen 0, which sets
/// the `cols` key of the batch sort. With the true query length the batches
/// were grouped differently, t3_15 was scored in a wider band (907, upstream
/// 863) and query range culling removed t3_12.
#[test]
fn long_reads_range_culling_keeps_upstream_batches() {
    let dir = WorkDir::new("bp2");
    let (query, db) = (data("mb_1000000.fna.gz"), data("four.faa"));
    let expected = [
        "mb1000000\tt3_15\t3342\t906582\t904690\t1\t631",
        "mb1000000\tt3_12\t3192\t37507\t35684\t1\t608",
        "mb1000000\tt23_10\t3177\t985563\t983686\t1\t626",
        "mb1000000\tt4_16\t441\t819283\t819648\t14\t131",
    ];
    let out = rows(&run_ok(
        dir.path(),
        &[
            "blastx",
            "-q",
            &query,
            "-d",
            &db,
            "--long-reads",
            "-p",
            "1",
            "--quiet",
            "-f",
            "6",
            "qseqid",
            "sseqid",
            "score",
            "qstart",
            "qend",
            "sstart",
            "send",
        ],
    ));
    assert_eq!(out, expected);
    let out = rows(&run_ok(
        dir.path(),
        &[
            "blastx",
            "-q",
            &query,
            "-d",
            &db,
            "-F",
            "15",
            "--range-culling",
            "--top",
            "10",
            "-p",
            "1",
            "--quiet",
            "-f",
            "6",
            "sseqid",
            "score",
        ],
    ));
    assert!(out.iter().any(|row| row == "t3_12\t3192"), "{out:?}");
}

/// R10-RR-1: chaining sorts equal-score diagonal nodes with `std::sort`,
/// whose tie order decides which copy of a perfect tandem repeat the banded
/// extension reports. Upstream's copy is its C++ library's tie order
/// (libc++: 6701-9700 by default, 6601-9600 with `--ultra-sensitive`); the
/// port uses stable sorts (round 23 policy, no library emulation), so it
/// reports an equal-score copy chosen by node order, the same at every
/// thread count.
#[test]
fn tandem_repeat_reports_a_full_copy_deterministically() {
    let dir = WorkDir::new("rr1");
    let unit = "IWVFNYSWDYASKVIHSVVSPFIFTPADGWCLAKSYPQPWRFNECFSHKQLQTPWNVWQWIMAKYGMVWWEHWKLEDSSDNDQFALQQECYYCPWMVKTI";
    std::fs::write(dir.join("q.faa"), format!(">q\n{}\n", unit.repeat(30))).unwrap();
    std::fs::write(dir.join("t.faa"), format!(">t\n{}\n", unit.repeat(100))).unwrap();
    let fields = ["-f", "6", "score", "qstart", "qend", "sstart", "send"];
    for (extra, expected) in [
        (&[][..], "17884\t1\t3000\t6001\t9000"),
        (&["--ultra-sensitive"][..], "17884\t1\t3000\t5901\t8900"),
        (&["--ext", "full"][..], "17884\t1\t3000\t1\t3000"),
    ] {
        for threads in ["1", "2"] {
            let mut args = vec!["blastp", "-q", "q.faa", "-d", "t.faa", "-p", threads, "--quiet"];
            args.extend_from_slice(extra);
            args.extend_from_slice(&fields);
            let out = rows(&run_ok(dir.path(), &args));
            assert_eq!(out, [expected], "{extra:?} -p {threads}");
        }
    }
}

const BLOSUM62: &str = "\
A 4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
R -1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
N -2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
D -2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
C 0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
Q -1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
E -1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
G 0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
H -2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
I -1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
L -1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
K -1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
M -1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
F -2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
S 1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
T 0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
Y -2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
V 0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4";

/// BLOSUM62 11/1 score of a printed (gapped) alignment.
fn rescore(query: &str, subject: &str) -> i32 {
    let rows: Vec<Vec<&str>> = BLOSUM62.lines().map(|l| l.split(' ').collect()).collect();
    let index = |c: char| rows.iter().position(|r| r[0].starts_with(c)).unwrap();
    let mut score = 0;
    let mut gap: Option<bool> = None;
    for (q, s) in query.chars().zip(subject.chars()) {
        if q == '-' || s == '-' {
            let in_query = q == '-';
            score -= if gap == Some(in_query) { 1 } else { 12 };
            gap = Some(in_query);
        } else {
            score += rows[index(q)][index(s) + 1].parse::<i32>().unwrap();
            gap = None;
        }
    }
    score
}

fn ext_global_rows(dir: &Path, fields: &[&str]) -> Vec<String> {
    let mut args = vec![
        "blastp",
        "-q",
        "q.faa",
        "-d",
        "t.faa",
        "--ext",
        "global",
        "-p",
        "1",
        "--quiet",
        "--evalue",
        "10",
        "--comp-based-stats",
        "0",
        "--masking",
        "0",
        "-f",
        "6",
        "qseqid",
        "sseqid",
        "score",
        "evalue",
    ];
    args.extend_from_slice(fields);
    rows(&run_ok(dir, &args))
}

/// R10-RR-2: a semi-global path can begin with a gap that runs out of the
/// computed region without an opening penalty. Upstream stops with
/// "Traceback error."; round 9 printed the alignment after the gap but kept
/// the DP end score 81, 16 below the printed alignment's 97. Every field set
/// now reports the score of the printed alignment.
#[test]
fn ext_global_score_matches_the_printed_alignment() {
    let dir = WorkDir::new("rr2-boundary");
    std::fs::write(
        dir.join("q.faa"),
        ">q6\nMPTIFEHLHHIWKIPEAICQGMIGRMWKMPWHFMWYFRCGNGHFRDNVMNTSSHYHQVWDYGHHGHRNGAFYPSVYSMQD\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("t.faa"),
        ">t6_5\nNGGSEAHQIPFLAKIPNHCKSEQRKECFNEDDTHLETCRTPIHFFIKMWYYRIRCNPRFRDNRMNTSSHYHQ\n",
    )
    .unwrap();
    let full = ext_global_rows(
        dir.path(),
        &[
            "qstart",
            "qend",
            "sstart",
            "send",
            "qseq_gapped",
            "sseq_gapped",
        ],
    );
    assert_eq!(full.len(), 1, "{full:?}");
    let f: Vec<&str> = full[0].split('\t').collect();
    assert_eq!(f[2], "97", "{full:?}");
    assert_eq!(rescore(f[8], f[9]), 97, "{full:?}");
    let coords = ext_global_rows(dir.path(), &["qstart", "qend", "sstart", "send"]);
    assert_eq!(coords, [f[..8].join("\t")]);
    let score_only = ext_global_rows(dir.path(), &[]);
    assert_eq!(score_only, [f[..4].join("\t")]);
}

/// R10-RR-2: where upstream's walk succeeds the semi-global DP is
/// unchanged. q1/t1_0 enters through a one-letter boundary gap, q14/t14_0
/// through a longer one whose prefix happens to total zero; upstream reports
/// both (128 and 75) without an error.
#[test]
fn ext_global_keeps_upstream_scores_where_upstream_succeeds() {
    let cases = [
        (
            "q1",
            "CWTAEMMNVCNWDSDVRMTVAGMNHFWFWEPMTQNMKYNC",
            "t1_0",
            "ASAEWTAEMVNVCNWDSDVMWVHGMNHFWFVDTPHHRLIMTGNMYQWMMDQHTSYWVTSYWRYSGKTLWPYVKKLAYCRRNITRHSMFPQCENAKVCLPAMMLWCHDMEDFLQYMIAGTWNLLPQTRDHQIYCYIIIPPHYFLNALRSGFANQVMTSMYEWLVKQALDSETIYKQNICEYTTTGFLCDHACQADCACVMMAYAVHSHKLWVTKIGHPCIVRCMMQEAWGTDGHIGLECMFDRFICLNCWDRHIGECHCEDILKTQICKHMNNRYPPDQISMGYEIDQKVLMNQRNNMPSTANFLGLWFVFGRFFGDYKINMGKSLDQFVNREFMDGSVCCHNNT",
            "q1\tt1_0\t128\t2\t28\t5\t30\tWTAEMMNVCNWDSDVRMTVAGMNHFWF\tWTAEMVNVCNWDSDV-MWVHGMNHFWF",
        ),
        (
            "q14",
            "YLYSGLKWRQMQAFLQMHRISMWSGSSFVGNTPTKAPSFC",
            "t14_0",
            "SAEMAAGLLREKQRVPLCDTFMTSVNWFRQVHQYVGIWVREGGVSLLIPQDTKNYFVKQSSSWLIMPFRHPWYWISEMMIDFEDLGECMFDKCWIMPQFDIQGIVGQDEHTMFMKKFLFFRKMEEHLLGEISLQQYMFYCLIDCYEEHCTPIWVPQYRIADIVGPKNCFKVIINNMVVHHQACGPRANMEESVTYKWIHTMCDTLNFHQGKSDHEGQGVRKKAAGMYNPSQWEVYGKNGGNRMRWGFYDFGPWTYAYYFRDSWPLHTFFKQVMASSSETLSADRLLRRISSDEISRQSEMKWRQMQAFLQMHRNDQGEHEPTADWVLEPFCQIFDQTSTFGVCGHALATQPRCINKSEFVSCHMGATGVFYWSKDALKFEADRQANTADVHGKICSIACLTKNQIVSPLKAKMNLAPTWNYSAREFMHKGHNIMWNCFMMFLQVVFITVFYDLLCKTQCHLFP",
            "q14\tt14_0\t75\t6\t19\t300\t313\tLKWRQMQAFLQMHR\tMKWRQMQAFLQMHR",
        ),
    ];
    for (qn, q, tn, t, expected) in cases {
        let dir = WorkDir::new(&format!("rr2-{qn}"));
        std::fs::write(dir.join("q.faa"), format!(">{qn}\n{q}\n")).unwrap();
        std::fs::write(dir.join("t.faa"), format!(">{tn}\n{t}\n")).unwrap();
        let out = rows(&run_ok(
            dir.path(),
            &[
                "blastp",
                "-q",
                "q.faa",
                "-d",
                "t.faa",
                "--ext",
                "global",
                "-p",
                "1",
                "--quiet",
                "--evalue",
                "10",
                "--comp-based-stats",
                "0",
                "--masking",
                "0",
                "-f",
                "6",
                "qseqid",
                "sseqid",
                "score",
                "qstart",
                "qend",
                "sstart",
                "send",
                "qseq_gapped",
                "sseq_gapped",
            ],
        ));
        assert_eq!(out, [expected]);
        let f: Vec<&str> = expected.split('\t').collect();
        assert_eq!(rescore(f[7], f[8]).to_string(), f[2]);
    }
}
