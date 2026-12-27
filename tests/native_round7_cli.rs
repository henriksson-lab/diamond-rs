//! Round 7 audit regressions exercised through the executable.

use std::path::{Path, PathBuf};
use std::process::Command;

const BLOSUM62: &str = "   A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V  B  Z  X  *
A   4  -1  -2  -2   0  -1  -1   0  -2  -1  -1  -1  -1  -2  -1   1   0  -3  -2   0  -2  -1   0  -4
R  -1   5   0  -2  -3   1   0  -2   0  -3  -2   2  -1  -3  -2  -1  -1  -3  -2  -3  -1   0  -1  -4
N  -2   0   6   1  -3   0   0   0   1  -3  -3   0  -2  -3  -2   1   0  -4  -2  -3   3   0  -1  -4
D  -2  -2   1   6  -3   0   2  -1  -1  -3  -4  -1  -3  -3  -1   0  -1  -4  -3  -3   4   1  -1  -4
C   0  -3  -3  -3   9  -3  -4  -3  -3  -1  -1  -3  -1  -2  -3  -1  -1  -2  -2  -1  -3  -3  -2  -4
Q  -1   1   0   0  -3   5   2  -2   0  -3  -2   1   0  -3  -1   0  -1  -2  -1  -2   0   3  -1  -4
E  -1   0   0   2  -4   2   5  -2   0  -3  -3   1  -2  -3  -1   0  -1  -3  -2  -2   1   4  -1  -4
G   0  -2   0  -1  -3  -2  -2   6  -2  -4  -4  -2  -3  -3  -2   0  -2  -2  -3  -3  -1  -2  -1  -4
H  -2   0   1  -1  -3   0   0  -2   8  -3  -3  -1  -2  -1  -2  -1  -2  -2   2  -3   0   0  -1  -4
I  -1  -3  -3  -3  -1  -3  -3  -4  -3   4   2  -3   1   0  -3  -2  -1  -3  -1   3  -3  -3  -1  -4
L  -1  -2  -3  -4  -1  -2  -3  -4  -3   2   4  -2   2   0  -3  -2  -1  -2  -1   1  -4  -3  -1  -4
K  -1   2   0  -1  -3   1   1  -2  -1  -3  -2   5  -1  -3  -1   0  -1  -3  -2  -2   0   1  -1  -4
M  -1  -1  -2  -3  -1   0  -2  -3  -2   1   2  -1   5   0  -2  -1  -1  -1  -1   1  -3  -1  -1  -4
F  -2  -3  -3  -3  -2  -3  -3  -3  -1   0   0  -3   0   6  -4  -2  -2   1   3  -1  -3  -3  -1  -4
P  -1  -2  -2  -1  -3  -1  -1  -2  -2  -3  -3  -1  -2  -4   7  -1  -1  -4  -3  -2  -2  -1  -2  -4
S   1  -1   1   0  -1   0   0   0  -1  -2  -2   0  -1  -2  -1   4   1  -3  -2  -2   0   0   0  -4
T   0  -1   0  -1  -1  -1  -1  -2  -2  -1  -1  -1  -1  -2  -1   1   5  -2  -2   0  -1  -1   0  -4
W  -3  -3  -4  -4  -2  -2  -3  -2  -2  -3  -2  -3  -1   1  -4  -3  -2  11   2  -3  -4  -3  -2  -4
Y  -2  -2  -2  -3  -2  -1  -2  -3   2  -1  -1  -2  -1   3  -3  -2  -2   2   7  -1  -3  -2  -1  -4
V   0  -3  -3  -3  -1  -2  -2  -3  -3   3   1  -2   1  -1  -2  -2   0  -3  -1   4  -3  -2  -1  -4
B  -2  -1   3   4  -3   0   1  -1   0  -3  -4   0  -3  -3  -2   0  -1  -4  -3  -3   4   1  -1  -4
Z  -1   0   0   1  -3   3   4  -2   0  -3  -3   1  -1  -3  -1   0  -1  -3  -2  -2   1   4  -1  -4
X   0  -1  -1  -1  -2  -1  -1  -1  -1  -1  -1  -1  -1  -1  -2   0   0  -2  -1  -1  -1  -1  -1  -4
*  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4   1
";

fn work_dir(label: &str) -> PathBuf {
    let directory =
        std::env::temp_dir().join(format!("diamond-round7-{label}-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    directory
}

fn search(directory: &Path, extra: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_diamond"))
        .current_dir(directory)
        .args([
            "blastp", "-q", "q.faa", "-d", "t.faa", "-p1", "--quiet", "-o", "out.tsv",
        ])
        .args(extra)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{extra:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    std::fs::read_to_string(directory.join("out.tsv")).unwrap()
}

/// Plain local Gotoh alignment score (no saturation).
fn smith_waterman(query: &str, subject: &str, gap_open: i32, gap_extend: i32) -> i32 {
    let mut lines = BLOSUM62.lines();
    let columns: Vec<char> = lines
        .next()
        .unwrap()
        .split_whitespace()
        .map(|c| c.chars().next().unwrap())
        .collect();
    let mut score = std::collections::HashMap::new();
    for line in lines {
        let mut fields = line.split_whitespace();
        let row = fields.next().unwrap().chars().next().unwrap();
        for (column, value) in columns.iter().zip(fields) {
            score.insert((row, *column), value.parse::<i32>().unwrap());
        }
    }
    let query: Vec<char> = query.chars().collect();
    let open = gap_open + gap_extend;
    let mut h = vec![0i32; query.len() + 1];
    let mut e = vec![i32::MIN / 2; query.len() + 1];
    let mut best = 0;
    for s in subject.chars() {
        let mut diagonal = 0;
        let mut f = i32::MIN / 2;
        for (i, &q) in query.iter().enumerate() {
            let cell = (diagonal + score[&(q, s)]).max(e[i + 1]).max(f).max(0);
            best = best.max(cell);
            diagonal = h[i + 1];
            h[i + 1] = cell;
            e[i + 1] = (e[i + 1] - gap_extend).max(cell - open);
            f = (f - gap_extend).max(cell - open);
        }
    }
    best
}

/// R7-RR-1: the full-matrix score-only SWIPE kernels narrowed
/// `gap_open + gap_extend` into the byte/word lane (upstream
/// `full_swipe.h:156`), so 250/10 became a gap-open cost of 4 and the score
/// used a cheap gap. A tier that cannot hold the penalties is now skipped.
/// The 32-bit tier also floors cells at zero, as upstream's
/// `saturate(int32_t&)`. Score-only, traceback and an exact Gotoh score
/// must agree for every penalty.
#[test]
fn full_matrix_score_only_handles_large_gap_penalties() {
    let directory = work_dir("full-gap");
    let half_a = "MKTAYIAKQRQISFVKSHFSRQLEERLG";
    let half_b = "WCWHMYFWCHWYMCWHFWYCWHMWCYHWFMCW";
    let query = format!("{half_a}{half_b}");
    let subject = format!("{half_a}GGG{half_b}");
    std::fs::write(directory.join("q.faa"), format!(">q\n{query}\n")).unwrap();
    std::fs::write(directory.join("t.faa"), format!(">t\n{subject}\n")).unwrap();
    std::fs::write(directory.join("b62.mat"), BLOSUM62).unwrap();
    for (gap_open, gap_extend) in [(11, 1), (120, 10), (250, 10), (32000, 767), (32767, 1), (40000, 10)] {
        let open = gap_open.to_string();
        let extend = gap_extend.to_string();
        let common = [
            "--custom-matrix",
            "b62.mat",
            "--gapopen",
            &open,
            "--gapextend",
            &extend,
            "--comp-based-stats",
            "0",
            "--masking",
            "0",
            "--swipe",
            "--evalue",
            "100000",
        ];
        let expected = smith_waterman(&query, &subject, gap_open, gap_extend);
        let score_only = search(
            &directory,
            &[&common[..], &["-f", "6", "qseqid", "sseqid", "score"]].concat(),
        );
        assert_eq!(
            score_only,
            format!("q\tt\t{expected}\n"),
            "score-only {gap_open}/{gap_extend}"
        );
        let traceback = search(
            &directory,
            &[&common[..], &["-f", "6", "qseqid", "sseqid", "score", "pident"]].concat(),
        );
        assert!(
            traceback.starts_with(&format!("q\tt\t{expected}\t")),
            "traceback {gap_open}/{gap_extend}: {traceback}"
        );
    }
    std::fs::remove_dir_all(directory).unwrap();
}
