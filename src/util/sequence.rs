use crate::basic::translate::{translate_6_frames, translate_6_frames_with_genetic_code};
use crate::basic::value::{
    letter_mask, Letter, Loc, Score, ValueTraits, AMINO_ACID_COUNT, MASK_LETTER, STOP_LETTER,
    TRUE_AA,
};
use crate::util::text_buffer::{find_first_of, TextBuffer};

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct AccessionParsing {
    pub uniref_prefix: i64,
    pub gi_prefix: i64,
    pub prefix_before_pipe: i64,
    pub suffix_after_pipe: i64,
    pub suffix_after_dot: i64,
    pub pdb_suffix: i64,
}

impl std::fmt::Display for AccessionParsing {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut table = crate::util::table::Table::new();
        table
            .add_i64("UniRef prefix", self.uniref_prefix, "")
            .add_i64("gi|xxx| prefix", self.gi_prefix, "")
            .add_i64("xxx| prefix", self.prefix_before_pipe, "")
            .add_i64("|xxx suffix", self.suffix_after_pipe, "")
            .add_i64(".xxx suffix", self.suffix_after_dot, "")
            .add_i64(":PDB= suffix", self.pdb_suffix, "");
        write!(f, "{table}")
    }
}

pub const ID_DELIMITERS: &str = " \u{0007}\u{0008}\u{000c}\n\r\t\u{000b}\u{0001}";
pub const FASTA_HEADER_SEP: [&str; 2] = ["\u{0001}", " >"];
pub const TAB_ERR: &str = "Tabulator character in sequence title";
pub const SPACES_ERR: &str = "Leading spaces in sequence title";
pub const BLANK_ERR: &str = "Blank sequence title";

pub fn format(
    seq: &[Letter],
    id: &str,
    qual: Option<&[u8]>,
    out: &mut TextBuffer,
    format: &str,
    value_traits: &ValueTraits,
    wrap: Loc,
) -> Result<(), String> {
    format_bytes(seq, id.as_bytes(), qual, out, format, value_traits, wrap)
}

pub fn format_bytes(
    seq: &[Letter],
    id: &[u8],
    qual: Option<&[u8]>,
    out: &mut TextBuffer,
    format: &str,
    value_traits: &ValueTraits,
    wrap: Loc,
) -> Result<(), String> {
    format_bytes_with_format(seq, id, qual, out, format.as_bytes(), value_traits, wrap)
}

pub fn format_bytes_with_format(
    seq: &[Letter],
    id: &[u8],
    qual: Option<&[u8]>,
    out: &mut TextBuffer,
    format: &[u8],
    value_traits: &ValueTraits,
    wrap: Loc,
) -> Result<(), String> {
    let id = c_string_bytes(id);
    if format == b"fasta" {
        out.append_char('>');
        out.write_raw(id);
        out.append_char('\n');
        let mut i = 0usize;
        let wrap = wrap as usize;
        while i < seq.len() {
            let end = (i + wrap).min(seq.len());
            for &letter in &seq[i..end] {
                // Corrupt databases can hold codes outside the alphabet; the
                // source read past its alphabet string here.
                let char = *value_traits
                    .alphabet
                    .get(letter_mask(letter) as usize)
                    .ok_or_else(|| "Invalid sequence letter in database file.".to_string())?;
                out.push_back(char);
            }
            out.append_char('\n');
            i += wrap;
        }
    } else if format == b"fastq" {
        out.append_char('@');
        out.write_raw(id);
        out.append_char('\n');
        for &letter in seq {
            let l = letter as u8;
            let char = *value_traits
                .alphabet
                .get((l & 127) as usize)
                .ok_or_else(|| "Invalid sequence letter in database file.".to_string())?;
            if (l & 128) == 0 {
                out.push_back(char);
            } else {
                out.push_back(char.to_ascii_lowercase());
            }
        }
        out.append_str("\n+\n");
        out.write_raw(c_string_bytes(qual.unwrap_or(&[])));
        out.append_char('\n');
    } else {
        return Err("Invalid sequence file format".to_string());
    }
    Ok(())
}

#[inline(always)]
pub fn clip(seq: &[Letter], anchor: i32) -> &[Letter] {
    let anchor = anchor as usize;
    let mut begin = 0usize;
    loop {
        let remaining = &seq[begin..];
        // Keep upstream's C-runtime memchr exactly: on glibc this resolves to
        // its CPU-specific EVEX implementation, which is materially faster in
        // this stage-2 hotspot than the portable crate's AVX2 dispatcher. The
        // maintained libc crate supplies the target ABI, so no handwritten
        // declaration remains. `remaining` is live for the call and contains
        // exactly `remaining.len()` contiguous one-byte letters.
        let found = unsafe {
            let ptr = libc::memchr(
                remaining.as_ptr().cast(),
                crate::basic::value::DELIMITER_LETTER as libc::c_int,
                remaining.len(),
            );
            (!ptr.is_null()).then(|| ptr as usize - remaining.as_ptr() as usize)
        };
        match found {
            None => return &seq[begin..],
            Some(p) => {
                let p = begin + p;
                if p >= anchor {
                    return &seq[begin..p];
                }
                begin = p + 1;
            }
        }
    }
}

/// Source const-char consumers stop at NUL; stored std::string titles do not.
pub fn c_string_bytes(bytes: &[u8]) -> &[u8] {
    &bytes[..bytes
        .iter()
        .position(|&byte| byte == 0)
        .unwrap_or(bytes.len())]
}
pub fn seqid_bytes(title: &[u8]) -> Vec<u8> {
    let title = c_string_bytes(title);
    let end = title
        .iter()
        .position(|byte| ID_DELIMITERS.as_bytes().contains(byte))
        .unwrap_or(title.len());
    title[..end].to_vec()
}
pub fn seqid(title: &str) -> String {
    String::from_utf8(seqid_bytes(title.as_bytes())).expect("ASCII delimiter preserves UTF-8")
}

pub fn get_accession_bytes(title: &[u8], stat: &mut AccessionParsing) -> Vec<u8> {
    let mut t = title.to_vec();
    if t.starts_with(b"UniRef") {
        let n = t.iter().position(|&byte| byte == b'_').map_or(0, |i| i + 1);
        t.drain(..n);
        stat.uniref_prefix += 1;
    } else if let Some(mut i) = t.iter().position(|&byte| byte == b'|') {
        if t.starts_with(b"gi|") {
            let n = t[i + 1..]
                .iter()
                .position(|&byte| byte == b'|')
                .map_or(0, |j| i + j + 2);
            t.drain(..n);
            i = t
                .iter()
                .position(|&byte| byte == b'|')
                .unwrap_or(usize::MAX);
            stat.gi_prefix += 1;
        }
        let n = i.wrapping_add(1);
        if n != 0 {
            t.drain(..n);
        }
        stat.prefix_before_pipe += 1;
        if let Some(j) = t.iter().position(|&byte| byte == b'|') {
            t.truncate(j);
            stat.suffix_after_pipe += 1;
        }
    }
    if let Some(i) = t.iter().rposition(|&byte| byte == b'.') {
        t.truncate(i);
        stat.suffix_after_dot += 1;
    }
    t
}
pub fn get_accession(title: &str, stat: &mut AccessionParsing) -> String {
    String::from_utf8(get_accession_bytes(title.as_bytes(), stat))
        .expect("ASCII delimiter preserves UTF-8")
}

/// StringDelimiters scans delimiters in declaration priority, not earliest position.
fn title_tokens(title: &[u8]) -> impl Iterator<Item = &[u8]> {
    let mut rest = c_string_bytes(title);
    std::iter::from_fn(move || {
        if rest.is_empty() {
            return None;
        }
        let (end, skip) = if let Some(i) = rest.iter().position(|&byte| byte == 1) {
            (i, 1)
        } else if let Some(i) = rest.windows(2).position(|bytes| bytes == b" >") {
            (i, 2)
        } else {
            (rest.len(), 0)
        };
        let token = &rest[..end];
        rest = &rest[end + skip..];
        Some(token)
    })
}
pub fn accession_from_title_bytes(
    title: &[u8],
    parse_seqids: bool,
    stat: &mut AccessionParsing,
) -> Vec<Vec<u8>> {
    title_tokens(title)
        .map(|token| {
            let id = seqid_bytes(token);
            if parse_seqids {
                get_accession_bytes(&id, stat)
            } else {
                id
            }
        })
        .collect()
}
pub fn accession_from_title(
    title: &str,
    parse_seqids: bool,
    stat: &mut AccessionParsing,
) -> Vec<String> {
    accession_from_title_bytes(title.as_bytes(), parse_seqids, stat)
        .into_iter()
        .map(|id| String::from_utf8(id).expect("ASCII delimiter preserves UTF-8"))
        .collect()
}
pub fn all_seqids_bytes(title: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for (n, token) in title_tokens(title).enumerate() {
        if n != 0 {
            out.push(1);
        }
        out.extend(seqid_bytes(token));
    }
    out
}
pub fn all_seqids(title: &str) -> String {
    String::from_utf8(all_seqids_bytes(title.as_bytes())).expect("ASCII delimiter preserves UTF-8")
}
pub fn fix_title_bytes(title: &mut Vec<u8>) -> Option<&'static str> {
    // Preserve the target C ABI char signedness used by Source.
    let n = title
        .iter()
        .take_while(|&&byte| (byte as libc::c_char) < 33)
        .count();
    let mut result = None;
    if n > 0 {
        title.drain(..n);
        result = Some(SPACES_ERR);
    }
    if title.is_empty() {
        title.extend_from_slice(b"N/A");
        return Some(BLANK_ERR);
    }
    let mut i = 0;
    while i < title.len() {
        if title[i] == b'\t' {
            title.splice(i..i + 1, b"\\t".iter().copied());
            result = Some(TAB_ERR);
            i += 2;
        } else {
            i += 1;
        }
    }
    result
}
pub fn fix_title(title: &mut String) -> Option<&'static str> {
    let mut bytes = std::mem::take(title).into_bytes();
    let result = fix_title_bytes(&mut bytes);
    *title = String::from_utf8(bytes).expect("ASCII edits preserve UTF-8");
    result
}

pub fn get_title_def_bytes(title: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let end = title
        .iter()
        .position(|byte| *byte == 0 || ID_DELIMITERS.as_bytes().contains(byte))
        .unwrap_or(title.len());
    (
        title[..end].to_vec(),
        if end >= title.len() {
            Vec::new()
        } else {
            title[end + 1..].to_vec()
        },
    )
}
pub fn get_title_def(s: &str) -> (String, String) {
    let i = find_first_of(s, ID_DELIMITERS);
    let title = s[..i].to_string();
    let def = if i >= s.len() {
        String::new()
    } else {
        s[i + 1..].to_string()
    };
    (title, def)
}

pub fn is_fully_masked(seq: &[Letter]) -> bool {
    let mut n = 0usize;
    for &letter in seq {
        if letter >= TRUE_AA as Letter {
            n += 1;
        }
    }
    n == seq.len()
}

pub fn translate(seq: &[Letter]) -> [Vec<Letter>; 6] {
    if seq.len() < 3 {
        return Default::default();
    }
    let dna: Vec<u8> = seq.iter().map(|&x| x as u8).collect();
    translate_6_frames(&dna).map(|frame| frame.into_iter().map(|x| x as Letter).collect())
}

/// Translate with the formerly global genetic-code selection supplied
/// explicitly. `translate` remains the standard-code compatibility wrapper.
pub fn translate_with_genetic_code(
    seq: &[Letter],
    genetic_code: u32,
) -> Result<[Vec<Letter>; 6], String> {
    if seq.len() < 3 {
        return Ok(Default::default());
    }
    let dna: Vec<u8> = seq.iter().map(|&x| x as u8).collect();
    translate_6_frames_with_genetic_code(&dna, genetic_code)
        .map(|frames| frames.map(|frame| frame.into_iter().map(|x| x as Letter).collect()))
}

pub fn find_orfs(seq: &mut [Letter], min_len: Loc) -> Loc {
    let mut begin = 0usize;
    let mut n = 0;
    while let Some(offset) = seq[begin..].iter().position(|&x| x == STOP_LETTER) {
        let it = begin + offset;
        let l = (it - begin) as Loc;
        if l < min_len {
            seq[begin..it].fill(MASK_LETTER);
        } else {
            n += l;
        }
        begin = it + 1;
    }
    let l = (seq.len() - begin) as Loc;
    if l < min_len {
        seq[begin..].fill(MASK_LETTER);
    } else {
        n += l;
    }
    n
}

pub fn looks_like_dna(seq: &[Letter], value_traits: &ValueTraits) -> Result<bool, String> {
    let mut count = [0i32; AMINO_ACID_COUNT];
    for &letter in seq {
        count[letter_mask(letter) as usize] += 1;
    }
    let a = value_traits.from_char.convert(b'A')? as usize;
    let c = value_traits.from_char.convert(b'C')? as usize;
    let g = value_traits.from_char.convert(b'G')? as usize;
    let t = value_traits.from_char.convert(b'T')? as usize;
    let n = value_traits.from_char.convert(b'N')? as usize;
    Ok((count[a] + count[c] + count[g] + count[t] + count[n]) as usize == seq.len())
}

pub fn window_scores<F>(
    seq1: &[Letter],
    seq2: &[Letter],
    window: Loc,
    score_matrix: F,
) -> Vec<Score>
where
    F: Fn(Letter, Letter) -> Score,
{
    assert_eq!(seq1.len(), seq2.len());
    let mut v = Vec::with_capacity(seq1.len());
    let mut s = 0;
    let l = seq1.len().min(window as usize);
    for i in 0..l {
        s += score_matrix(letter_mask(seq1[i]), letter_mask(seq2[i]));
        v.push(s);
    }
    let mut j = 0usize;
    for i in window as usize..seq1.len() {
        s += score_matrix(letter_mask(seq1[i]), letter_mask(seq2[i]));
        s -= score_matrix(letter_mask(seq1[j]), letter_mask(seq2[j]));
        v.push(s);
        j += 1;
    }
    v
}

pub fn from_string(s: &str, t: &ValueTraits, _line: i64) -> Result<Vec<Letter>, String> {
    let mut v = Vec::with_capacity(s.len());
    for c in s.bytes() {
        v.push(t.from_char.convert(c)?);
    }
    Ok(v)
}

pub fn from_string_into(
    s: &str,
    out: &mut Vec<Letter>,
    t: &ValueTraits,
    _line: i64,
) -> Result<(), String> {
    out.clear();
    out.reserve(s.len());
    for c in s.bytes() {
        if c == b'\n' || c == b'\r' {
            continue;
        }
        out.push(t.from_char.convert(c)?);
    }
    Ok(())
}

pub fn remove_newlines(s: &str) -> String {
    let mut r = String::with_capacity(s.len());
    for c in s.chars() {
        if c != '\n' && c != '\r' {
            r.push(c);
        }
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::basic::value::{
        SequenceType, AMINO_ACID_ALPHABET, MASK_LETTER, NUCLEOTIDE_ALPHABET,
    };

    #[test]
    fn byte_title_utilities_preserve_storage_and_apply_c_string_boundaries() {
        assert_eq!(seqid_bytes(b"q\xff rest\0tail"), b"q\xff");
        assert_eq!(
            all_seqids_bytes(b"a\xff desc\x01b\xfe rest"),
            b"a\xff\x01b\xfe"
        );
        assert_eq!(
            get_title_def_bytes(b"id\0raw\xff"),
            (b"id".to_vec(), b"raw\xff".to_vec())
        );
        let mut title = b"q\xff\tdesc".to_vec();
        assert_eq!(fix_title_bytes(&mut title), Some(TAB_ERR));
        assert_eq!(title, b"q\xff\\tdesc");
        let mut stats = AccessionParsing::default();
        assert_eq!(
            get_accession_bytes(b"sp|A\xff.2|desc", &mut stats),
            b"A\xff"
        );
        assert_eq!(stats.prefix_before_pipe, 1);
    }

    #[test]
    fn test_seqid_and_all_seqids() {
        assert_eq!(seqid("sp|P12345|ABC desc"), "sp|P12345|ABC");
        assert_eq!(seqid("abc\tdef"), "abc");
        assert_eq!(
            all_seqids("a desc\u{0001}b more >c tail"),
            "a\u{0001}b\u{0001}c"
        );
        assert_eq!(all_seqids("a >b\u{0001}c"), "a\u{0001}c");
    }

    #[test]
    fn test_get_accession_cpp_rules() {
        let mut s = AccessionParsing::default();
        assert_eq!(get_accession("UniRef90_P12345.1", &mut s), "P12345");
        assert_eq!(s.uniref_prefix, 1);
        assert_eq!(s.suffix_after_dot, 1);
        assert_eq!(get_accession("gi|1|ref|XP_1.2|", &mut s), "XP_1");
        assert_eq!(s.gi_prefix, 1);
        assert_eq!(s.prefix_before_pipe, 1);
        assert_eq!(s.suffix_after_pipe, 1);
        assert_eq!(get_accession("sp|Q9ABC1|NAME", &mut s), "Q9ABC1");

        let before = s.prefix_before_pipe;
        assert_eq!(get_accession("gi|123|", &mut s), "");
        assert_eq!(s.gi_prefix, 2);
        assert_eq!(s.prefix_before_pipe, before + 1);
        let rendered = s.to_string();
        assert!(rendered.contains("UniRef prefix"));
        assert!(rendered.contains("gi|xxx| prefix"));
        assert!(rendered.contains(":PDB= suffix"));
    }

    #[test]
    fn test_accession_from_title() {
        let mut s = AccessionParsing::default();
        assert_eq!(
            accession_from_title("sp|Q1|x text\u{0001}UniRef50_A0.1", true, &mut s),
            vec!["Q1".to_string(), "A0".to_string()]
        );
        assert_eq!(
            accession_from_title("sp|Q1|x text", false, &mut s),
            vec!["sp|Q1|x".to_string()]
        );
        assert_eq!(
            accession_from_title("a >b\u{0001}c", false, &mut s),
            vec!["a".to_string(), "c".to_string()]
        );
    }

    #[test]
    fn test_format_fasta_and_fastq() {
        let traits = ValueTraits::new(
            AMINO_ACID_ALPHABET,
            MASK_LETTER,
            b"UO-",
            SequenceType::AminoAcid,
        );
        let mut out = TextBuffer::new();
        format(
            &[0, 1, 2, 3, 4],
            "id desc",
            None,
            &mut out,
            "fasta",
            &traits,
            2,
        )
        .unwrap();
        assert_eq!(
            std::str::from_utf8(out.data()).unwrap(),
            ">id desc\nAR\nND\nC\n"
        );

        out.clear();
        format(
            &[0, -127, 2],
            "id",
            Some(b"abc"),
            &mut out,
            "fastq",
            &traits,
            160,
        )
        .unwrap();
        assert_eq!(
            std::str::from_utf8(out.data()).unwrap(),
            "@id\nArN\n+\nabc\n"
        );
        assert_eq!(
            format(&[0], "id", None, &mut out, "bad", &traits, 160).unwrap_err(),
            "Invalid sequence file format"
        );
    }

    #[test]
    fn test_clip_title_and_masking_utilities() {
        assert_eq!(clip(&[1, 2, 31, 3, 4, 31, 5], 4), &[3, 4]);
        assert_eq!(clip(&[1, 2, 31, 3, 4], 1), &[1, 2]);

        let mut title = "\t abc\tdef".to_string();
        assert_eq!(fix_title(&mut title), Some(TAB_ERR));
        assert_eq!(title, "abc\\tdef");
        let mut blank = "\r\n".to_string();
        assert_eq!(fix_title(&mut blank), Some(BLANK_ERR));
        assert_eq!(blank, "N/A");
        let mut spaces = " \u{0007}name".to_string();
        assert_eq!(fix_title(&mut spaces), Some(SPACES_ERR));
        assert_eq!(spaces, "name");
        assert_eq!(
            get_title_def("abc def ghi"),
            ("abc".to_string(), "def ghi".to_string())
        );
        assert_eq!(
            get_title_def("abc\u{0001}def"),
            ("abc".to_string(), "def".to_string())
        );
        assert!(is_fully_masked(&[MASK_LETTER, STOP_LETTER]));
        assert!(!is_fully_masked(&[0, MASK_LETTER]));
    }

    #[test]
    fn clip_matches_scalar_reference_for_edge_layouts() {
        fn scalar_clip(seq: &[Letter], anchor: i32) -> &[Letter] {
            let anchor = anchor as usize;
            let mut begin = 0;
            loop {
                match seq[begin..]
                    .iter()
                    .position(|&letter| letter == crate::basic::value::DELIMITER_LETTER)
                {
                    None => return &seq[begin..],
                    Some(relative) => {
                        let delimiter = begin + relative;
                        if delimiter >= anchor {
                            return &seq[begin..delimiter];
                        }
                        begin = delimiter + 1;
                    }
                }
            }
        }

        let non_delimiters = [i8::MIN, -1, 0, 30, 32, i8::MAX];
        for len in 0..=10 {
            for delimiter_mask in 0..(1usize << len) {
                let seq = (0..len)
                    .map(|index| {
                        if delimiter_mask & (1 << index) != 0 {
                            crate::basic::value::DELIMITER_LETTER
                        } else {
                            non_delimiters[index % non_delimiters.len()]
                        }
                    })
                    .collect::<Vec<_>>();

                for anchor in -2..=(len as i32 + 2) {
                    let actual = clip(&seq, anchor);
                    let expected = scalar_clip(&seq, anchor);
                    assert_eq!(
                        actual, expected,
                        "len={len}, mask={delimiter_mask:#x}, anchor={anchor}"
                    );
                    assert!(
                        std::ptr::eq(actual.as_ptr(), expected.as_ptr()),
                        "wrong subslice start for len={len}, mask={delimiter_mask:#x}, anchor={anchor}"
                    );
                }
            }
        }
    }

    /// Diagnostic microbenchmark for the stage-2 delimiter scan. Run with:
    /// `cargo test --release --lib benchmark_clip_memchr_layouts -- --ignored --nocapture`
    #[test]
    #[ignore = "release-mode diagnostic benchmark"]
    fn benchmark_clip_memchr_layouts() {
        use std::hint::black_box;
        use std::time::Instant;

        fn scalar_clip(seq: &[Letter], anchor: i32) -> &[Letter] {
            let anchor = anchor as usize;
            let mut begin = 0;
            loop {
                match seq[begin..]
                    .iter()
                    .position(|&letter| letter == crate::basic::value::DELIMITER_LETTER)
                {
                    None => return &seq[begin..],
                    Some(relative) => {
                        let delimiter = begin + relative;
                        if delimiter >= anchor {
                            return &seq[begin..delimiter];
                        }
                        begin = delimiter + 1;
                    }
                }
            }
        }

        const LEN: usize = 64 * 1024;
        const ITERATIONS: usize = 20_000;
        let delimiter = crate::basic::value::DELIMITER_LETTER;
        let layouts = [
            ("delimiter-free", vec![1; LEN]),
            (
                "dense-delimiter",
                (0..LEN)
                    .map(|index| if index % 17 == 0 { delimiter } else { 1 })
                    .collect(),
            ),
            (
                "near-anchor",
                (0..LEN)
                    .map(|index| {
                        if index == LEN / 2 - 1 || index == LEN / 2 + 1 {
                            delimiter
                        } else {
                            1
                        }
                    })
                    .collect(),
            ),
        ];

        for (name, sequence) in layouts {
            let anchor = (LEN / 2) as i32;
            let started = Instant::now();
            let mut memchr_checksum = 0;
            for _ in 0..ITERATIONS {
                memchr_checksum += black_box(clip(black_box(&sequence), anchor)).len();
            }
            let memchr_elapsed = started.elapsed();

            let started = Instant::now();
            let mut scalar_checksum = 0;
            for _ in 0..ITERATIONS {
                scalar_checksum += black_box(scalar_clip(black_box(&sequence), anchor)).len();
            }
            let scalar_elapsed = started.elapsed();

            assert_eq!(memchr_checksum, scalar_checksum);
            eprintln!(
                "clip/{name}: memchr={memchr_elapsed:?} scalar={scalar_elapsed:?} ratio={:.3}",
                memchr_elapsed.as_secs_f64() / scalar_elapsed.as_secs_f64()
            );
        }
    }

    #[test]
    fn test_find_orfs_dna_translate_and_string_conversion() {
        let mut seq = vec![0, 1, STOP_LETTER, 2, 3, 4, STOP_LETTER, 5];
        assert_eq!(find_orfs(&mut seq, 3), 3);
        assert_eq!(
            seq,
            vec![
                MASK_LETTER,
                MASK_LETTER,
                STOP_LETTER,
                2,
                3,
                4,
                STOP_LETTER,
                MASK_LETTER
            ]
        );

        let nuc = ValueTraits::new(NUCLEOTIDE_ALPHABET, 4, b"", SequenceType::Nucleotide);
        let dna = from_string("ACGTN", &nuc, 1).unwrap();
        assert!(looks_like_dna(&dna, &nuc).unwrap());
        let frames = translate(&dna);
        assert_eq!(frames.len(), 6);

        let six = from_string("ATGAAA", &nuc, 1).unwrap();
        assert_eq!(
            translate(&six),
            [
                vec![12, 11],
                vec![24],
                vec![6],
                vec![13, 8],
                vec![13],
                vec![15]
            ]
        );
        let tga = from_string("TGA", &nuc, 1).unwrap();
        assert_eq!(translate_with_genetic_code(&tga, 1).unwrap()[0], vec![24]);
        assert_eq!(translate_with_genetic_code(&tga, 2).unwrap()[0], vec![17]);
        assert!(translate_with_genetic_code(&tga, 0).is_err());

        let mut out = Vec::new();
        from_string_into("AC\nGT\rN", &mut out, &nuc, 2).unwrap();
        assert_eq!(out, dna);
        assert_eq!(remove_newlines("a\nb\rc"), "abc");
        assert!(from_string("AC\nGT", &nuc, 1).is_err());

        let mut edge_orfs = vec![STOP_LETTER, 0, 1, STOP_LETTER, STOP_LETTER, 2, 3];
        assert_eq!(find_orfs(&mut edge_orfs, 2), 4);
        assert_eq!(
            edge_orfs,
            vec![STOP_LETTER, 0, 1, STOP_LETTER, STOP_LETTER, 2, 3]
        );
    }

    #[test]
    fn test_window_scores_cpp_shape() {
        let q = vec![0, 1, 2, 3];
        let s = vec![0, 2, 2, 4];
        let scores = window_scores(&q, &s, 2, |a, b| if a == b { 2 } else { -1 });
        assert_eq!(scores, vec![2, 1, 1, 1]);
    }
}
