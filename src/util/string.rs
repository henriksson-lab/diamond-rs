use std::collections::BTreeSet;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TokenizerException {
    msg: String,
}

impl TokenizerException {
    pub fn new() -> Self {
        Self {
            msg: "Tokenizer Exception".to_string(),
        }
    }

    pub fn with_msg(msg: &str) -> Self {
        Self {
            msg: msg.to_string(),
        }
    }
}

impl std::fmt::Display for TokenizerException {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.msg)
    }
}

impl std::error::Error for TokenizerException {}

fn narrow_token<T: TryFrom<i64>>(value: i64) -> Result<T, TokenizerException> {
    T::try_from(value).map_err(|_| TokenizerException::with_msg("Integer value out of range"))
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Skip;

pub trait Delimiter {
    fn scan(&self, s: &str, p: usize) -> Option<(usize, usize)>;
    fn next(&self, s: &str, p: usize) -> Result<Option<usize>, TokenizerException>;
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CharDelimiter {
    pub c: char,
}

impl CharDelimiter {
    pub fn new(c: char) -> Self {
        Self { c }
    }
}

impl Delimiter for CharDelimiter {
    fn scan(&self, s: &str, p: usize) -> Option<(usize, usize)> {
        s[p..].find(self.c).map(|q| {
            let begin = p + q;
            (begin, begin + self.c.len_utf8())
        })
    }

    fn next(&self, s: &str, p: usize) -> Result<Option<usize>, TokenizerException> {
        if s[p..].starts_with(self.c) {
            Ok(Some(p + self.c.len_utf8()))
        } else if p == s.len() {
            Ok(None)
        } else {
            Err(TokenizerException::new())
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StringDelimiter {
    pub s: String,
    pub len: usize,
}

impl StringDelimiter {
    pub fn new(s: &str) -> Self {
        Self {
            s: s.to_string(),
            len: s.len(),
        }
    }
}

impl Delimiter for StringDelimiter {
    fn scan(&self, s: &str, p: usize) -> Option<(usize, usize)> {
        s[p..].find(&self.s).map(|q| {
            let begin = p + q;
            (begin, begin + self.len)
        })
    }

    fn next(&self, s: &str, p: usize) -> Result<Option<usize>, TokenizerException> {
        if s[p..].starts_with(&self.s) {
            Ok(Some(p + self.len))
        } else if p == s.len() {
            Ok(None)
        } else {
            Err(TokenizerException::new())
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StringDelimiters {
    pub s: Vec<String>,
}

impl StringDelimiters {
    pub fn new(s: &[&str]) -> Self {
        Self {
            s: s.iter().map(|x| x.to_string()).collect(),
        }
    }
}

impl Delimiter for StringDelimiters {
    fn scan(&self, s: &str, p: usize) -> Option<(usize, usize)> {
        for delimiter in &self.s {
            if let Some(q) = s[p..].find(delimiter) {
                let begin = p + q;
                return Some((begin, begin + delimiter.len()));
            }
        }
        None
    }

    fn next(&self, s: &str, p: usize) -> Result<Option<usize>, TokenizerException> {
        for delimiter in &self.s {
            if s[p..].starts_with(delimiter) {
                return Ok(Some(p + delimiter.len()));
            }
        }
        if p == s.len() {
            Ok(None)
        } else {
            Err(TokenizerException::new())
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Tokenizer<'a, Delimiters> {
    s: &'a str,
    p: Option<usize>,
    delimiters: Delimiters,
}

impl<'a, Delimiters> Tokenizer<'a, Delimiters>
where
    Delimiters: Delimiter,
{
    pub fn new(s: &'a str, delimiters: Delimiters) -> Self {
        Self {
            s,
            p: Some(0),
            delimiters,
        }
    }

    pub fn ptr(&self) -> Option<usize> {
        self.p
    }

    pub fn set(&mut self, ptr: Option<usize>) {
        self.p = ptr;
    }

    pub fn read_skip(&mut self, _skip: Skip) -> Result<&mut Self, TokenizerException> {
        let p = self.p.ok_or_else(TokenizerException::new)?;
        self.p = self.delimiters.scan(self.s, p).map(|(_, next)| next);
        Ok(self)
    }

    pub fn read_string(&mut self) -> Result<String, TokenizerException> {
        let p = self.p.ok_or_else(TokenizerException::new)?;
        let out = if let Some((begin, next)) = self.delimiters.scan(self.s, p) {
            self.p = Some(next);
            self.s[p..begin].to_string()
        } else {
            self.p = None;
            self.s[p..].to_string()
        };
        Ok(out)
    }

    pub fn read_i64(&mut self) -> Result<i64, TokenizerException> {
        let (token, end) = self.read_integer_prefix()?;
        // Source uses strtoll without inspecting errno, so range overflow
        // retains the signed saturation value before any narrower cast.
        let value = match token.parse::<i64>() {
            Ok(value) => value,
            Err(error) => match error.kind() {
                std::num::IntErrorKind::PosOverflow => i64::MAX,
                std::num::IntErrorKind::NegOverflow => i64::MIN,
                _ => return Err(TokenizerException::new()),
            },
        };
        self.p = self.delimiters.next(self.s, end)?;
        Ok(value)
    }

    pub fn read_u64(&mut self) -> Result<u64, TokenizerException> {
        self.read_i64().map(|value| value as u64)
    }

    // The source narrowed the 64-bit value with a plain cast (a taxid of
    // 4294967306 silently became 10). Out-of-range values are an error.
    pub fn read_i32(&mut self) -> Result<i32, TokenizerException> {
        self.read_i64().and_then(narrow_token)
    }

    pub fn read_u32(&mut self) -> Result<u32, TokenizerException> {
        self.read_i64().and_then(narrow_token)
    }

    pub fn read_f64(&mut self) -> Result<f64, TokenizerException> {
        let (token, end) = self.read_float_prefix("No token left", "Unable to parse double")?;
        let value = token
            .parse::<f64>()
            .map_err(|_| TokenizerException::with_msg("Unable to parse double"))?;
        self.p = self.delimiters.next(self.s, end)?;
        Ok(value)
    }

    pub fn read_f32(&mut self) -> Result<f32, TokenizerException> {
        let (token, end) = self.read_float_prefix("No token left", "Unable to parse float")?;
        let value = token
            .parse::<f32>()
            .map_err(|_| TokenizerException::with_msg("Unable to parse float"))?;
        self.p = self.delimiters.next(self.s, end)?;
        Ok(value)
    }

    pub fn good(&self) -> bool {
        self.p.is_some_and(|p| p < self.s.len())
    }

    pub fn skip_to(&mut self, c: char) {
        self.p = self
            .p
            .and_then(|p| self.s[p..].find(c).map(|q| p + q + c.len_utf8()));
    }

    pub fn getline(&self) -> String {
        let p = self.p.unwrap_or(self.s.len());
        let q = self.s[p..]
            .find('\n')
            .map(|i| p + i)
            .unwrap_or(self.s.len());
        self.s[p..q].to_string()
    }

    fn read_integer_prefix(&self) -> Result<(&str, usize), TokenizerException> {
        if !self.good() {
            return Err(TokenizerException::new());
        }
        let p = self.p.unwrap();
        let mut start = p;
        let bytes = self.s.as_bytes();
        while start < self.s.len() && bytes[start].is_ascii_whitespace() {
            start += 1;
        }
        let mut end = start;
        if end < self.s.len() && (bytes[end] == b'+' || bytes[end] == b'-') {
            end += 1;
        }
        let digits_begin = end;
        while end < self.s.len() && bytes[end].is_ascii_digit() {
            end += 1;
        }
        if end == digits_begin {
            return Err(TokenizerException::new());
        }
        Ok((&self.s[start..end], end))
    }

    fn read_float_prefix(
        &self,
        empty_msg: &str,
        parse_msg: &str,
    ) -> Result<(&str, usize), TokenizerException> {
        if !self.good() {
            return Err(TokenizerException::with_msg(empty_msg));
        }
        let p = self.p.unwrap();
        let (start, end) = scan_decimal_float_prefix(self.s, p)
            .ok_or_else(|| TokenizerException::with_msg(parse_msg))?;
        Ok((&self.s[start..end], end))
    }
}

pub fn ends_with(s: &str, t: &str) -> bool {
    s.ends_with(t)
}

pub fn rstrip(s: &str, t: &str) -> String {
    s.strip_suffix(t).unwrap_or(s).to_string()
}

pub fn max_len(s: &[&str]) -> usize {
    let mut l = 0;
    for item in s {
        l = l.max(item.len());
    }
    l
}

/// Safe view-based counterpart of C++ `charp_array(begin, end)`.
pub fn charp_array(values: &[String]) -> Vec<&str> {
    values.iter().map(String::as_str).collect()
}

pub fn convert_size(mut size: usize) -> String {
    const SIZES: [&str; 6] = ["B", "KB", "MB", "GB", "TB", "PB"];
    let mut div = 0usize;
    let mut rem = 0usize;

    while size >= 1024 && div < SIZES.len() {
        rem = size % 1024;
        div += 1;
        size /= 1024;
    }

    format!("{:.1} {}", size as f64 + rem as f64 / 1024.0, SIZES[div])
}

pub fn join<T: std::fmt::Display>(sep: &str, values: &[T]) -> String {
    let mut out = String::new();
    let mut first = true;
    for value in values {
        if !first {
            out.push_str(sep);
        }
        first = false;
        out.push_str(&value.to_string());
    }
    out
}

/// Writer-oriented counterpart of the C++ `join(sep, begin, end, out)`
/// overload. [`join`] maps the overload that returns a string.
pub fn write_join<W, T>(writer: &mut W, sep: &str, values: &[T]) -> std::io::Result<()>
where
    W: std::io::Write,
    T: std::fmt::Display,
{
    for (index, value) in values.iter().enumerate() {
        if index > 0 {
            writer.write_all(sep.as_bytes())?;
        }
        write!(writer, "{value}")?;
    }
    Ok(())
}

pub fn format_double(x: f64) -> String {
    if x >= 100.0 {
        format!("{}", x.floor() as i64)
    } else {
        let i = (x * 10.0).round() as i64;
        format!("{}.{}", i / 10, i % 10)
    }
}

pub fn replace(s: &str, a: char, b: char) -> String {
    s.chars().map(|c| if c == a { b } else { c }).collect()
}

pub fn ratio_percentage_f64(x: f64, y: f64) -> String {
    use crate::output::format::format_fixed_precision;
    format!(
        "{}/{} ({}%)",
        format_fixed_precision(x, 0),
        format_fixed_precision(y, 0),
        format_fixed_precision(x / y * 100.0, 2)
    )
}

pub fn ratio_percentage_usize(x: usize, y: usize) -> String {
    ratio_percentage_f64(x as f64, y as f64)
}

pub trait RatioPercentageArg {
    fn to_f64(self) -> f64;
}

impl RatioPercentageArg for f64 {
    fn to_f64(self) -> f64 {
        self
    }
}

impl RatioPercentageArg for usize {
    fn to_f64(self) -> f64 {
        self as f64
    }
}

pub fn ratio_percentage<T>(x: T, y: T) -> String
where
    T: RatioPercentageArg + Copy,
{
    ratio_percentage_f64(x.to_f64(), y.to_f64())
}

pub fn interpret_number(s: &str) -> Result<i64, String> {
    interpret_number_bytes(s.as_bytes()).map_err(|error| error.to_string())
}

/// Source stringstream double/char extraction in the classic locale. Only
/// the extracted ASCII numeric token is converted to Rust text; diagnostics
/// and the remaining stream retain the original byte extent.
pub fn interpret_number_bytes(s: &[u8]) -> std::io::Result<i64> {
    fn diagnostic(prefix: &[u8], value: &[u8], suffix: &[u8]) -> std::io::Error {
        let mut message = prefix.to_vec();
        message.extend_from_slice(value);
        message.extend_from_slice(suffix);
        crate::util::io::RawDiagnosticError(message).into_io()
    }
    fn skip_space(s: &[u8], at: &mut usize) {
        while s.get(*at).is_some_and(u8::is_ascii_whitespace) {
            *at += 1;
        }
    }
    let mut at = 0;
    skip_space(s, &mut at);
    let start = at;
    if matches!(s.get(at), Some(b'+' | b'-')) {
        at += 1;
    }
    let mut digits = false;
    while s.get(at).is_some_and(u8::is_ascii_digit) {
        digits = true;
        at += 1;
    }
    if s.get(at) == Some(&b'.') {
        at += 1;
        while s.get(at).is_some_and(u8::is_ascii_digit) {
            digits = true;
            at += 1;
        }
    }
    let mut exponent_valid = true;
    if digits && matches!(s.get(at), Some(b'e' | b'E')) {
        at += 1;
        if matches!(s.get(at), Some(b'+' | b'-')) {
            at += 1;
        }
        let exponent_start = at;
        while s.get(at).is_some_and(u8::is_ascii_digit) {
            at += 1;
        }
        exponent_valid = at != exponent_start;
    }
    let n = std::str::from_utf8(&s[start..at])
        .ok()
        .and_then(|token| token.parse::<f64>().ok());
    let failed = !digits || !exponent_valid || n.is_none_or(|value| !value.is_finite());
    let mut eof = at == s.len();
    // Failed extraction inhibits both later formatted char extractions. The
    // Source initializes that char to NUL before attempting the first one.
    let mut suffix = 0;
    if !failed && !eof {
        skip_space(s, &mut at);
        if at == s.len() {
            eof = true;
        } else {
            suffix = s[at];
            at += 1;
        }
    }
    if eof {
        return Err(diagnostic(
            b"Missing size specifier in number: ",
            s,
            b". Permitted values: T, G, M, K",
        ));
    }
    let mult = match suffix {
        b'T' | b't' => 1e12,
        b'G' | b'g' => 1e9,
        b'M' | b'm' => 1e6,
        b'K' | b'k' => 1e3,
        _ => {
            let mut prefix = b"Invalid size specifier (".to_vec();
            prefix.push(suffix);
            prefix.extend_from_slice(b") in number: ");
            return Err(diagnostic(&prefix, s, b". Permitted suffixes: T, G, M, K"));
        }
    };
    skip_space(s, &mut at);
    if at != s.len() {
        return Err(diagnostic(b"Invalid number format: ", s, b""));
    }
    let size = n.unwrap_or(0.0) * mult;
    // The source converts such values to int64 (undefined behavior) and accepts
    // negative sizes (upstream bug DIAMOND-B042). `i64::MAX as f64` is 2^63.
    if size < 0.0 || size >= i64::MAX as f64 {
        return Err(diagnostic(
            b"Size is out of range: ",
            s,
            b". It must not be negative, and must be less than 2^63 bytes",
        ));
    }
    Ok(size as i64)
}

/// Canonical byte overload of Source Util::String::tokenize(const char*,...).
/// Both arguments have C-string extent; empty delimiter runs are skipped.
pub fn tokenize_bytes(input: &[u8], delimiters: &[u8]) -> Vec<Vec<u8>> {
    let input = &input[..input
        .iter()
        .position(|&byte| byte == 0)
        .unwrap_or(input.len())];
    let delimiters = &delimiters[..delimiters
        .iter()
        .position(|&byte| byte == 0)
        .unwrap_or(delimiters.len())];
    let mut tokens = input
        .split(|byte| delimiters.contains(byte))
        .filter(|token| !token.is_empty())
        .map(<[u8]>::to_vec)
        .collect::<Vec<_>>();
    if tokens.is_empty() {
        tokens.push(Vec::new());
    }
    tokens
}

/// Source CharDelimiter tokenizer over raw bytes. Numeric conversion uses
/// the selected C runtime's strtoll, including its whitespace, saturation and
/// ignored errno behavior; a suffix must be exactly the delimiter or NUL.
pub struct ByteTokenizer<'a> {
    input: &'a [u8],
    position: Option<usize>,
    delimiter: u8,
}
impl<'a> ByteTokenizer<'a> {
    pub fn new(input: &'a [u8], delimiter: u8) -> Self {
        let end = input
            .iter()
            .position(|&byte| byte == 0)
            .unwrap_or(input.len());
        Self {
            input: &input[..end],
            position: Some(0),
            delimiter,
        }
    }
    pub fn good(&self) -> bool {
        self.position
            .is_some_and(|position| position < self.input.len())
    }
    pub fn read_bytes(&mut self) -> Result<Vec<u8>, TokenizerException> {
        let start = self.position.ok_or_else(TokenizerException::new)?;
        let end = self.input[start..]
            .iter()
            .position(|&byte| byte == self.delimiter)
            .map(|offset| start + offset);
        match end {
            Some(end) => {
                self.position = Some(end + 1);
                Ok(self.input[start..end].to_vec())
            }
            None => {
                self.position = None;
                Ok(self.input[start..].to_vec())
            }
        }
    }
    pub fn read_i64(&mut self) -> Result<i64, TokenizerException> {
        if !self.good() {
            return Err(TokenizerException::new());
        }
        let position = self.position.unwrap();
        // Raw Rust slices need a temporary terminator for the actual CRT
        // parser. This workspace is discarded immediately, never an ID cache.
        let mut terminated = self.input[position..].to_vec();
        terminated.push(0);
        let begin = terminated.as_ptr().cast::<libc::c_char>();
        let mut end = std::ptr::null_mut();
        let value = unsafe { libc::strtoll(begin, &mut end, 10) };
        let consumed = unsafe { end.offset_from(begin) } as usize;
        if consumed == 0 {
            return Err(TokenizerException::new());
        }
        let next = position + consumed;
        self.position = if next == self.input.len() {
            None
        } else if self.input[next] == self.delimiter {
            Some(next + 1)
        } else {
            return Err(TokenizerException::new());
        };
        Ok(value as i64)
    }
    /// Source Tokenizer<double>: use the selected CRT's strtod, ignore errno,
    /// then require exactly the delimiter or the current C-string terminator.
    pub fn read_f64(&mut self) -> Result<f64, TokenizerException> {
        if !self.good() {
            return Err(TokenizerException::with_msg("No token left"));
        }
        let position = self.position.unwrap();
        let mut terminated = self.input[position..].to_vec();
        terminated.push(0);
        let begin = terminated.as_ptr().cast::<libc::c_char>();
        let mut end = std::ptr::null_mut();
        let value = unsafe { libc::strtod(begin, &mut end) };
        let consumed = unsafe { end.offset_from(begin) } as usize;
        if consumed == 0 {
            return Err(TokenizerException::with_msg("Unable to parse double"));
        }
        let next = position + consumed;
        self.position = if next == self.input.len() {
            None
        } else if self.input[next] == self.delimiter {
            Some(next + 1)
        } else {
            return Err(TokenizerException::new());
        };
        Ok(value)
    }
    pub fn read_u64(&mut self) -> Result<u64, TokenizerException> {
        self.read_i64().map(|value| value as u64)
    }
    pub fn read_i32(&mut self) -> Result<i32, TokenizerException> {
        self.read_i64().and_then(narrow_token)
    }
    pub fn read_u32(&mut self) -> Result<u32, TokenizerException> {
        self.read_i64().and_then(narrow_token)
    }
}

pub fn tokenize(str_: &str, delimiters: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut i = 0usize;
    let bytes = str_.as_bytes();
    while i < bytes.len() {
        while i < bytes.len() && delimiters.as_bytes().contains(&bytes[i]) {
            i += 1;
        }
        let start = i;
        while i < bytes.len() && !delimiters.as_bytes().contains(&bytes[i]) {
            i += 1;
        }
        if i > start {
            out.push(str_[start..i].to_string());
        }
    }
    if out.is_empty() {
        out.push(String::new());
    }
    out
}

pub fn parse_csv(s: &str) -> BTreeSet<i32> {
    let mut r = BTreeSet::new();
    let t = tokenize(s, ",");
    for item in t {
        if !item.is_empty() {
            r.insert(atoi_compat(&item));
        }
    }
    r
}

fn atoi_compat(value: &str) -> i32 {
    let bytes = value.as_bytes();
    let mut position = 0;
    while position < bytes.len() && bytes[position].is_ascii_whitespace() {
        position += 1;
    }
    let mut negative = false;
    if position < bytes.len() && (bytes[position] == b'+' || bytes[position] == b'-') {
        negative = bytes[position] == b'-';
        position += 1;
    }
    let mut parsed = 0i64;
    let mut any = false;
    while position < bytes.len() && bytes[position].is_ascii_digit() {
        parsed = parsed
            .saturating_mul(10)
            .saturating_add((bytes[position] - b'0') as i64);
        position += 1;
        any = true;
    }
    if !any {
        return 0;
    }
    if negative {
        parsed = -parsed;
    }
    parsed as i32
}

fn scan_decimal_float_prefix(value: &str, position: usize) -> Option<(usize, usize)> {
    let bytes = value.as_bytes();
    let mut start = position;
    while start < bytes.len() && bytes[start].is_ascii_whitespace() {
        start += 1;
    }
    let mut end = start;
    if end < bytes.len() && (bytes[end] == b'+' || bytes[end] == b'-') {
        end += 1;
    }
    let mut seen_digit = false;
    while end < bytes.len() && bytes[end].is_ascii_digit() {
        end += 1;
        seen_digit = true;
    }
    if end < bytes.len() && bytes[end] == b'.' {
        end += 1;
        while end < bytes.len() && bytes[end].is_ascii_digit() {
            end += 1;
            seen_digit = true;
        }
    }
    if !seen_digit {
        return None;
    }
    if end < bytes.len() && (bytes[end] == b'e' || bytes[end] == b'E') {
        let exponent = end;
        end += 1;
        if end < bytes.len() && (bytes[end] == b'+' || bytes[end] == b'-') {
            end += 1;
        }
        let exponent_digits = end;
        while end < bytes.len() && bytes[end].is_ascii_digit() {
            end += 1;
        }
        if end == exponent_digits {
            end = exponent;
        }
    }
    Some((start, end))
}

/// Source `convert_string<int64_t>(const char*)`, including its C-string
/// boundary and the deliberately rejected signed extrema and noncanonical zero.
pub fn convert_string_i64_bytes(s: &[u8]) -> std::io::Result<i64> {
    let s = crate::util::sequence::c_string_bytes(s);
    let mut terminated = s.to_vec();
    terminated.push(0);
    let begin = terminated.as_ptr().cast::<libc::c_char>();
    let mut end = std::ptr::null_mut();
    let value = unsafe { libc::strtoll(begin, &mut end, 10) } as i64;
    if (value == 0 && s != b"0") || value == i64::MAX || value == i64::MIN || unsafe { *end } != 0 {
        let mut message = b"Error converting integer value: ".to_vec();
        message.extend_from_slice(s);
        return Err(crate::util::io::RawDiagnosticError(message).into_io());
    }
    Ok(value)
}

pub fn convert_string_i64(s: &str) -> Result<i64, String> {
    convert_string_i64_bytes(s.as_bytes()).map_err(|error| error.to_string())
}

pub fn convert_string_i32(s: &str) -> Result<i32, String> {
    convert_string_i64(s).and_then(|value| {
        i32::try_from(value).map_err(|_| format!("Error converting integer value: {}", s))
    })
}

pub fn convert_string_u64(s: &str) -> Result<u64, String> {
    let trimmed = s.trim_start_matches(|c: char| c.is_ascii_whitespace());
    let value = if let Some(rest) = trimmed.strip_prefix('-') {
        let magnitude = rest
            .parse::<u64>()
            .map_err(|_| format!("Error converting integer value: {}", s))?;
        0u64.wrapping_sub(magnitude)
    } else if let Some(rest) = trimmed.strip_prefix('+') {
        rest.parse::<u64>()
            .map_err(|_| format!("Error converting integer value: {}", s))?
    } else {
        trimmed
            .parse::<u64>()
            .map_err(|_| format!("Error converting integer value: {}", s))?
    };
    if value == u64::MAX {
        return Err(format!("Error converting integer value: {}", s));
    }
    Ok(value)
}

pub fn convert_string_u32(s: &str) -> Result<u32, String> {
    convert_string_i64(s).and_then(|value| {
        u32::try_from(value).map_err(|_| format!("Error converting integer value: {}", s))
    })
}

pub trait ConvertString: Sized {
    fn convert_string(s: &str) -> Result<Self, String>;
}

impl ConvertString for i64 {
    fn convert_string(s: &str) -> Result<Self, String> {
        convert_string_i64(s)
    }
}

impl ConvertString for i32 {
    fn convert_string(s: &str) -> Result<Self, String> {
        convert_string_i32(s)
    }
}

impl ConvertString for u64 {
    fn convert_string(s: &str) -> Result<Self, String> {
        convert_string_u64(s)
    }
}

impl ConvertString for u32 {
    fn convert_string(s: &str) -> Result<Self, String> {
        convert_string_u32(s)
    }
}

pub fn convert_string<T>(s: &str) -> Result<T, String>
where
    T: ConvertString,
{
    T::convert_string(s)
}

pub fn format_number(number: f64) -> String {
    const SUFFIXES: [&str; 7] = ["", "K", "M", "G", "T", "P", "E"];

    if number == 0.0 {
        return "0".to_string();
    }

    let is_negative = number < 0.0;
    let abs_number = number.abs();

    let mut suffix_index = 0usize;
    if abs_number >= 1000.0 {
        let exp = (abs_number.log10() / 3.0) as usize;
        suffix_index = exp.min(SUFFIXES.len() - 1);
    }

    let mut divisor = 1000.0f64.powi(suffix_index as i32);
    let mut formatted_number = abs_number / divisor;
    let mut num_str = format!("{:.2}", formatted_number);
    while num_str.ends_with('0') {
        num_str.pop();
    }
    if num_str.ends_with('.') {
        num_str.pop();
    }

    if formatted_number >= 999.995 && suffix_index < SUFFIXES.len() - 1 {
        suffix_index += 1;
        divisor *= 1000.0;
        formatted_number = abs_number / divisor;
        num_str = format!("{:.2}", formatted_number);
        while num_str.ends_with('0') {
            num_str.pop();
        }
        if num_str.ends_with('.') {
            num_str.pop();
        }
    }

    format!(
        "{}{}{}",
        if is_negative { "-" } else { "" },
        num_str,
        SUFFIXES[suffix_index]
    )
}

pub trait FormatNumber {
    fn to_format_f64(self) -> f64;
}

impl FormatNumber for f64 {
    fn to_format_f64(self) -> f64 {
        self
    }
}

impl FormatNumber for u64 {
    fn to_format_f64(self) -> f64 {
        self as f64
    }
}

impl FormatNumber for u32 {
    fn to_format_f64(self) -> f64 {
        self as f64
    }
}

impl FormatNumber for u16 {
    fn to_format_f64(self) -> f64 {
        self as f64
    }
}

impl FormatNumber for u8 {
    fn to_format_f64(self) -> f64 {
        self as f64
    }
}

impl FormatNumber for usize {
    fn to_format_f64(self) -> f64 {
        self as f64
    }
}

impl FormatNumber for i64 {
    fn to_format_f64(self) -> f64 {
        self as f64
    }
}

impl FormatNumber for i32 {
    fn to_format_f64(self) -> f64 {
        self as f64
    }
}

impl FormatNumber for i16 {
    fn to_format_f64(self) -> f64 {
        self as f64
    }
}

impl FormatNumber for i8 {
    fn to_format_f64(self) -> f64 {
        self as f64
    }
}

impl FormatNumber for isize {
    fn to_format_f64(self) -> f64 {
        self as f64
    }
}

pub fn format<T>(number: T) -> String
where
    T: FormatNumber,
{
    format_number(number.to_format_f64())
}

pub fn trim_cr<'a>(begin: &'a str, end: usize) -> &'a str {
    let mut end = end;
    if end > 0 && begin.as_bytes()[end - 1] == b'\r' {
        end -= 1;
    }
    &begin[..end]
}

pub fn find_newline(begin: &str) -> (usize, i32) {
    match begin.as_bytes().iter().position(|&b| b == b'\n') {
        Some(p) => {
            if p > 0 && begin.as_bytes()[p - 1] == b'\r' {
                (p + 1, 2)
            } else {
                (p + 1, 1)
            }
        }
        None => (begin.len(), 0),
    }
}

pub fn is_whitespace(s: &str) -> bool {
    for c in s.chars() {
        if c != ' ' && c != '\n' && c != '\r' {
            return false;
        }
    }
    true
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CharTokenizer<'a> {
    delimiter: u8,
    ptr: usize,
    end: usize,
    s: &'a str,
}

impl<'a> CharTokenizer<'a> {
    pub fn new(delimiter: char) -> Self {
        Self {
            delimiter: delimiter as u8,
            ptr: 0,
            end: 0,
            s: "",
        }
    }

    pub fn reset(&mut self, s: &'a str) {
        self.ptr = 0;
        self.end = s.len();
        self.s = s;
    }

    pub fn good(&self) -> bool {
        self.ptr < self.end
    }

    pub fn ptr(&self) -> usize {
        self.ptr
    }

    pub fn current(&self) -> String {
        let q = self.s.as_bytes()[self.ptr..self.end]
            .iter()
            .position(|&b| b == self.delimiter)
            .map(|i| self.ptr + i)
            .unwrap_or(self.end);
        self.s[self.ptr..q].to_string()
    }

    pub fn increment(&mut self) -> &mut Self {
        self.ptr = self.s.as_bytes()[self.ptr..self.end]
            .iter()
            .position(|&b| b == self.delimiter)
            .map(|i| self.ptr + i)
            .unwrap_or(self.end);
        if self.ptr < self.end {
            self.ptr += 1;
        }
        self
    }

    pub fn read_record(&mut self) -> (bool, String) {
        if self.ptr >= self.end {
            return (false, String::new());
        }
        let b = self.ptr;
        let found = self.s.as_bytes()[self.ptr..self.end]
            .iter()
            .position(|&c| c == b'\n')
            .map(|i| self.ptr + i);
        self.ptr = found.unwrap_or(self.end);
        if found.is_none() {
            return (true, self.s[b..self.end].to_string());
        }
        if self.ptr > b && self.s.as_bytes()[self.ptr - 1] == b'\r' {
            self.ptr += usize::from(self.ptr < self.end);
            (true, self.s[b..self.ptr - 2].to_string())
        } else {
            self.ptr += usize::from(self.ptr < self.end);
            let end = self.ptr.saturating_sub(1).max(b);
            (true, self.s[b..end].to_string())
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TokenIterator<'a, const DELIMITER: u8> {
    ptr: usize,
    end: usize,
    s: &'a str,
}

impl<'a, const DELIMITER: u8> TokenIterator<'a, DELIMITER> {
    pub fn new(s: &'a str) -> Self {
        Self {
            ptr: 0,
            end: s.len(),
            s,
        }
    }

    pub fn good(&self) -> bool {
        self.ptr < self.end
    }

    pub fn current(&self) -> String {
        let q = self.s.as_bytes()[self.ptr..self.end]
            .iter()
            .position(|&b| b == DELIMITER)
            .map(|i| self.ptr + i)
            .unwrap_or(self.end);
        self.s[self.ptr..q].to_string()
    }

    pub fn increment(&mut self) -> &mut Self {
        self.ptr = self.s.as_bytes()[self.ptr..self.end]
            .iter()
            .position(|&b| b == DELIMITER)
            .map(|i| self.ptr + i)
            .unwrap_or(self.end);
        if self.ptr < self.end {
            self.ptr += 1;
        }
        self
    }

    pub fn ptr(&self) -> usize {
        self.ptr
    }
}

pub type TabIterator<'a> = TokenIterator<'a, b'\t'>;
pub type LineIterator<'a> = TokenIterator<'a, b'\n'>;

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct FastaTokenizer<'a> {
    ptr: usize,
    end: usize,
    s: &'a str,
}

impl<'a> FastaTokenizer<'a> {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn reset(&mut self, s: &'a str) {
        self.ptr = 0;
        self.end = s.len();
        self.s = s;
    }

    pub fn good(&self) -> bool {
        self.ptr < self.end
    }

    pub fn current(&self) -> String {
        if self.s.as_bytes()[self.ptr] == b'>' {
            let i = self.s.as_bytes()[self.ptr..self.end]
                .iter()
                .position(|&b| b == b'\n')
                .map(|i| self.ptr + i)
                .unwrap_or(self.end);
            trim_cr(&self.s[self.ptr + 1..], i - self.ptr - 1).to_string()
        } else {
            let mut r = String::new();
            let mut p = self.ptr;
            while p < self.end {
                let i = self.s.as_bytes()[p..self.end]
                    .iter()
                    .position(|&b| b == b'\n')
                    .map(|i| p + i)
                    .unwrap_or(self.end);
                r.push_str(trim_cr(&self.s[p..], i - p));
                p = i + usize::from(i < self.end);
            }
            r
        }
    }

    pub fn increment(&mut self) -> &mut Self {
        if self.s.as_bytes()[self.ptr] == b'>' {
            self.ptr = self.s.as_bytes()[self.ptr..self.end]
                .iter()
                .position(|&b| b == b'\n')
                .map(|i| self.ptr + i + 1)
                .unwrap_or(self.end);
        } else {
            self.ptr = self.end;
        }
        self
    }

    pub fn read_record(&mut self) -> (bool, String) {
        if self.ptr >= self.end {
            return (false, String::new());
        }
        let p = self.ptr;
        self.ptr = self.s[self.ptr..self.end]
            .find("\n>")
            .map(|i| self.ptr + i)
            .unwrap_or(self.end);
        (true, self.s[p..self.ptr].to_string())
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MalformedFastqRecord {
    line: i64,
}

impl MalformedFastqRecord {
    pub fn new(line: i64) -> Self {
        Self { line }
    }
}

impl std::fmt::Display for MalformedFastqRecord {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.line == -1 {
            f.write_str("Malformed FASTQ record")
        } else {
            write!(f, "Malformed FASTQ record on line {}", self.line)
        }
    }
}

impl std::error::Error for MalformedFastqRecord {}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct FastqTokenizer<'a> {
    ptr: usize,
    end: usize,
    s: &'a str,
}

impl<'a> FastqTokenizer<'a> {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn reset(&mut self, s: &'a str) {
        self.ptr = 0;
        self.end = s.len();
        self.s = s;
    }

    pub fn current(&self) -> String {
        match self.s.as_bytes()[self.ptr] {
            b'@' => {
                let i = self.find_byte(self.ptr, b'\n');
                trim_cr(&self.s[self.ptr + 1..], i - self.ptr - 1).to_string()
            }
            b'+' => {
                let i = self.find_byte(self.ptr, b'\n');
                if i == self.end {
                    String::new()
                } else {
                    trim_cr(&self.s[i + 1..], self.end - i - 1).to_string()
                }
            }
            _ => {
                let i = self.find_byte(self.ptr, b'\n');
                trim_cr(&self.s[self.ptr..], i - self.ptr).to_string()
            }
        }
    }

    pub fn increment(&mut self) -> Result<&mut Self, MalformedFastqRecord> {
        match self.s.as_bytes()[self.ptr] {
            b'@' => self.ptr = (self.find_byte(self.ptr, b'\n') + 1).min(self.end),
            b'+' => self.ptr = self.end,
            _ => {
                self.ptr = (self.find_byte(self.ptr, b'\n') + 1).min(self.end);
                if self.ptr < self.end && self.s.as_bytes()[self.ptr] != b'+' {
                    return Err(MalformedFastqRecord::new(-1));
                }
            }
        }
        Ok(self)
    }

    pub fn read_record(&mut self) -> Result<(bool, String), MalformedFastqRecord> {
        // Blank lines between or after records are skipped, as in FASTA
        // input (upstream throws here, IO-4).
        loop {
            let rest = &self.s.as_bytes()[self.ptr..self.end];
            if rest.starts_with(b"\n") {
                self.ptr += 1;
            } else if rest.starts_with(b"\r\n") {
                self.ptr += 2;
            } else {
                break;
            }
        }
        if self.ptr == self.end {
            return Ok((false, String::new()));
        }
        if self.s.as_bytes()[self.ptr] != b'@' {
            return Err(MalformedFastqRecord::new(-1));
        }
        let begin = self.ptr;
        let (mut l, mut n) = find_newline(&self.s[self.ptr..self.end]);
        if n == 0 {
            return Err(MalformedFastqRecord::new(-1));
        }
        l += self.ptr;
        self.ptr = l;
        let mut len = 0i64;
        loop {
            let r = find_newline(&self.s[self.ptr..self.end]);
            l = self.ptr + r.0;
            n = r.1;
            if n == 0 {
                return Err(MalformedFastqRecord::new(-1));
            }
            len += (l - self.ptr - n as usize) as i64;
            self.ptr = l;
            if self.ptr == self.end {
                return Err(MalformedFastqRecord::new(-1));
            }
            if self.s.as_bytes()[self.ptr] == b'+' {
                let r = find_newline(&self.s[self.ptr..self.end]);
                l = self.ptr + r.0;
                n = r.1;
                if n == 0 {
                    return Err(MalformedFastqRecord::new(-1));
                }
                self.ptr = l;
                break;
            }
        }
        let mut qlen = 0i64;
        loop {
            let r = find_newline(&self.s[self.ptr..self.end]);
            l = self.ptr + r.0;
            n = r.1;
            qlen += (l - self.ptr - n as usize) as i64;
            self.ptr = l;
            if self.ptr == self.end || qlen >= len {
                break;
            }
        }
        Ok((true, self.s[begin..self.ptr].to_string()))
    }

    fn find_byte(&self, p: usize, c: u8) -> usize {
        self.s.as_bytes()[p..self.end]
            .iter()
            .position(|&b| b == c)
            .map(|i| p + i)
            .unwrap_or(self.end)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn byte_size_numbers_keep_source_stream_state_and_raw_diagnostics() {
        assert_eq!(interpret_number_bytes(b" 1.5e2 K\t").unwrap(), 150_000);
        let error = interpret_number_bytes(b"2K\xff").unwrap_err();
        assert_eq!(
            crate::util::io::RawDiagnosticError::find(&error).unwrap(),
            b"Invalid number format: 2K\xff"
        );
        // DIAMOND-B042
        for size in [&b"-1G"[..], b"-1e-9K", b"9223372036854776K", b"1e300T"] {
            let error = interpret_number_bytes(size).unwrap_err().to_string();
            assert!(error.starts_with("Size is out of range: "), "{error}");
        }
        assert_eq!(interpret_number_bytes(b"0G").unwrap(), 0);
        assert_eq!(interpret_number_bytes(b"-0G").unwrap(), 0);
        assert_eq!(
            interpret_number_bytes(b"9.2e6T").unwrap(),
            9_200_000_000_000_000_000
        );
        // Numeric extraction failed before EOF: c remains its initialized NUL,
        // and the Source main's what() C string stops at that byte.
        let error = interpret_number_bytes(b"1e K").unwrap_err();
        assert_eq!(
            crate::util::io::RawDiagnosticError::find(&error).unwrap(),
            b"Invalid size specifier ("
        );
        assert!(interpret_number_bytes(b"10")
            .unwrap_err()
            .to_string()
            .starts_with("Missing size specifier"));
    }

    #[test]
    fn byte_tokenizer_preserves_raw_fields_c_extent_and_source_integer_suffix_rules() {
        assert_eq!(
            tokenize_bytes(b"\tkey\xff\t\tvalue\xfe\0ignored", b"\t"),
            vec![b"key\xff".to_vec(), b"value\xfe".to_vec()]
        );
        assert_eq!(tokenize_bytes(b"\t\t", b"\t"), vec![Vec::<u8>::new()]);
        let mut tokens = ByteTokenizer::new(b"999999999999999999999999\t\xff\t-1", b'\t');
        assert_eq!(tokens.read_i64().unwrap(), i64::MAX);
        assert_eq!(tokens.read_bytes().unwrap(), b"\xff");
        assert_eq!(tokens.read_u64().unwrap(), u64::MAX);
        assert!(!tokens.good());
        assert!(ByteTokenizer::new(b"12\xff", b'\t').read_u64().is_err());
        assert_eq!(
            ByteTokenizer::new(b"12\0\xff", b'\t').read_u64().unwrap(),
            12
        );
    }

    #[test]
    fn test_suffix_helpers() {
        assert!(ends_with("abc.dmnd", ".dmnd"));
        assert!(!ends_with("abc", ".dmnd"));
        assert_eq!(rstrip("abc.dmnd", ".dmnd"), "abc");
        assert_eq!(rstrip("abc", ".dmnd"), "abc");
        assert!(!ends_with("é", "x"));
        assert_eq!(rstrip("café", "fé"), "ca");
        assert_eq!(max_len(&["a", "abcd", "xy"]), 4);
        let owned = vec!["alpha".to_string(), "beta".to_string()];
        assert_eq!(charp_array(&owned), ["alpha", "beta"]);
    }

    #[test]
    fn test_convert_size_join_and_format_double() {
        assert_eq!(convert_size(1), "1.0 B");
        assert_eq!(convert_size(1536), "1.5 KB");
        assert_eq!(join(",", &[1, 2, 3]), "1,2,3");
        let mut joined = Vec::new();
        write_join(&mut joined, "::", &[1, 2, 3]).unwrap();
        assert_eq!(joined, b"1::2::3");
        assert_eq!(format_double(99.94), "99.9");
        assert_eq!(format_double(99.95), "100.0");
        assert_eq!(format_double(100.9), "100");
        assert_eq!(format_double(-0.5), "0.-5");
        assert_eq!(format_double(-1.5), "-1.-5");
    }

    #[test]
    fn test_replace_ratio_interpret_number() {
        assert_eq!(replace("a-b-c", '-', '_'), "a_b_c");
        assert_eq!(ratio_percentage_usize(1, 4), "1/4 (25.00%)");
        assert_eq!(ratio_percentage(1usize, 4usize), "1/4 (25.00%)");
        assert_eq!(ratio_percentage(1.5f64, 3.0f64), "2/3 (50.00%)");
        assert_eq!(interpret_number("1.5K").unwrap(), 1500);
        assert_eq!(interpret_number("2M").unwrap(), 2_000_000);
        assert_eq!(interpret_number(" 2M \t").unwrap(), 2_000_000);
        assert_eq!(interpret_number("1.5e2 K").unwrap(), 150_000);
        assert_eq!(interpret_number(".25 M").unwrap(), 250_000);
        assert!(interpret_number("10").is_err());
        assert!(interpret_number("10X").is_err());
        assert!(interpret_number("1e K").is_err());
    }

    #[test]
    fn test_tokenize_parse_csv_convert_string() {
        assert_eq!(tokenize("a,b;;c", ",;"), vec!["a", "b", "c"]);
        assert_eq!(tokenize(",,,", ","), vec![""]);
        assert_eq!(
            parse_csv("1,2,,2").into_iter().collect::<Vec<_>>(),
            vec![1, 2]
        );
        assert_eq!(
            parse_csv(" 3x,-2junk,nan").into_iter().collect::<Vec<_>>(),
            vec![-2, 0, 3]
        );
        assert_eq!(convert_string_i64("-7").unwrap(), -7);
        assert_eq!(convert_string_i64(" +7").unwrap(), 7);
        assert!(convert_string_i64("7 ").is_err());
        assert_eq!(convert_string_i32("2147483647").unwrap(), i32::MAX);
        assert!(convert_string_i32("2147483648").is_err());
        assert_eq!(convert_string_u64("7").unwrap(), 7);
        assert_eq!(convert_string_u64(" -2").unwrap(), u64::MAX - 1);
        assert!(convert_string_u64("-1").is_err());
        assert!(convert_string_u32("-1").is_err());
        assert!(convert_string_i64(&i64::MAX.to_string()).is_err());
        assert!(convert_string_i64(&i64::MIN.to_string()).is_err());
        assert_eq!(convert_string::<i64>("-8").unwrap(), -8);
        assert_eq!(convert_string::<u32>("8").unwrap(), 8);
    }

    #[test]
    fn test_format_number() {
        assert_eq!(format_number(0.0), "0");
        assert_eq!(format_number(999.0), "999");
        assert_eq!(format_number(1000.0), "1K");
        assert_eq!(format_number(1_234_567.0), "1.23M");
        assert_eq!(format_number(-1500.0), "-1.5K");
        assert_eq!(format_number(999_995.0), "1M");
        assert_eq!(format(1_234_567u64), "1.23M");
        assert_eq!(format(1_234_567u32), "1.23M");
        assert_eq!(format(-1500i64), "-1.5K");
        assert_eq!(format(-1500i32), "-1.5K");
    }

    #[test]
    fn test_dyn_tokenizer_helpers() {
        assert_eq!(trim_cr("abc\r\n", 4), "abc");
        assert_eq!(trim_cr("abc\n", 3), "abc");
        assert_eq!(find_newline("abc\nrest"), (4, 1));
        assert_eq!(find_newline("abc\r\nrest"), (5, 2));
        assert_eq!(find_newline("abc"), (3, 0));
        assert!(is_whitespace(" \r\n"));
        assert!(!is_whitespace(" \tx"));
    }

    #[test]
    fn test_delimiters_and_tokenizer() {
        let d = CharDelimiter::new(',');
        assert_eq!(d.scan("a,b", 0), Some((1, 2)));
        assert_eq!(d.next("a,", 2).unwrap(), None);
        assert!(d.next("a,b", 1).is_ok());
        assert!(d.next("a,b", 0).is_err());

        let d = StringDelimiter::new("::");
        assert_eq!(d.scan("a::b", 0), Some((1, 3)));
        assert_eq!(d.next("a::b", 1).unwrap(), Some(3));

        let d = StringDelimiters::new(&["::", "|"]);
        assert_eq!(d.scan("a|b::c", 0), Some((3, 5)));
        assert_eq!(d.next("::x", 0).unwrap(), Some(2));

        let mut t = Tokenizer::new("12,34,tail", CharDelimiter::new(','));
        assert_eq!(t.read_i32().unwrap(), 12);
        assert_eq!(t.read_u64().unwrap(), 34);
        assert_eq!(t.read_string().unwrap(), "tail");
        assert!(!t.good());

        let mut t = Tokenizer::new("x=2.5", CharDelimiter::new('='));
        assert_eq!(t.read_skip(Skip).unwrap().ptr(), Some(2));
        assert_eq!(t.read_f32().unwrap(), 2.5);
        assert_eq!(t.getline(), "");

        let mut t = Tokenizer::new("12abc,7", CharDelimiter::new(','));
        assert!(t.read_i64().is_err());
        assert_eq!(t.ptr(), Some(0));

        let mut t = Tokenizer::new("12,7", CharDelimiter::new(','));
        assert_eq!(t.read_i64().unwrap(), 12);
        assert_eq!(t.ptr(), Some(3));

        let mut t = Tokenizer::new("1.5e2,tail", CharDelimiter::new(','));
        assert_eq!(t.read_f64().unwrap(), 150.0);
        assert_eq!(t.read_string().unwrap(), "tail");

        let mut t = Tokenizer::new("1e,tail", CharDelimiter::new(','));
        assert!(t.read_f64().is_err());
        assert_eq!(t.ptr(), Some(0));

        let mut t = Tokenizer::new("  -12, .5,1.e2", CharDelimiter::new(','));
        assert_eq!(t.read_i64().unwrap(), -12);
        assert_eq!(t.read_f64().unwrap(), 0.5);
        assert_eq!(t.read_f64().unwrap(), 100.0);

        let mut t = Tokenizer::new("abc\ndef", CharDelimiter::new(','));
        assert_eq!(t.getline(), "abc");
        t.skip_to('\n');
        assert_eq!(t.getline(), "def");
    }

    #[test]
    fn tokenizer_integer_overflow_preserves_source_strtoll_saturation() {
        let mut tokens = Tokenizer::new(
            "9223372036854775808,-9223372036854775809,+999999999999999999999999999999,9223372036854775808",
            CharDelimiter::new(','),
        );
        assert_eq!(tokens.read_i64().unwrap(), i64::MAX);
        assert_eq!(tokens.read_i64().unwrap(), i64::MIN);
        assert_eq!(tokens.read_u64().unwrap(), i64::MAX as u64);
        // Narrowing is range-checked (the source wrapped to -1 and 0).
        assert!(tokens.read_i32().is_err());
        assert!(!tokens.good());
        assert!(
            Tokenizer::new("9223372036854775808junk", CharDelimiter::new(','))
                .read_i64()
                .is_err()
        );
    }

    #[test]
    fn test_char_and_token_iterators() {
        let mut t = CharTokenizer::new('\t');
        t.reset("a\tb\nc");
        assert!(t.good());
        assert_eq!(t.current(), "a");
        t.increment();
        assert_eq!(t.current(), "b\nc");

        let mut lines = LineIterator::new("a\nb\n");
        assert_eq!(lines.current(), "a");
        lines.increment();
        assert_eq!(lines.current(), "b");
        lines.increment();
        assert!(!lines.good());

        let mut tab = TabIterator::new("x\ty");
        assert_eq!(tab.current(), "x");
        tab.increment();
        assert_eq!(tab.ptr(), 2);
        assert_eq!(tab.current(), "y");

        let mut r = CharTokenizer::new(',');
        r.reset("abc\r\ndef");
        assert_eq!(r.read_record(), (true, "abc".to_string()));
        assert_eq!(r.read_record(), (true, "def".to_string()));
        assert_eq!(r.read_record(), (false, String::new()));
    }

    #[test]
    fn test_fasta_tokenizer() {
        let mut t = FastaTokenizer::new();
        t.reset(">id\r\nAC\nGT\r\n");
        assert_eq!(t.current(), "id");
        t.increment();
        assert_eq!(t.current(), "ACGT");

        t.reset(">a\nAA\n>b\nBB\n");
        assert_eq!(t.read_record(), (true, ">a\nAA".to_string()));
        assert_eq!(t.read_record(), (true, String::new()));
    }

    #[test]
    fn test_fastq_tokenizer() {
        let mut t = FastqTokenizer::new();
        t.reset("@id\r\nAC\n+\n!!\n");
        assert_eq!(t.current(), "id");
        t.increment().unwrap();
        assert_eq!(t.current(), "AC");
        t.increment().unwrap();
        assert_eq!(t.current(), "!!\n");

        t.reset("@id\nAC\n+\n!!\n");
        assert_eq!(
            t.read_record().unwrap(),
            (true, "@id\nAC\n+\n!!\n".to_string())
        );
        assert_eq!(t.read_record().unwrap(), (false, String::new()));

        // IO-4: blank lines between and after records are skipped.
        t.reset("@a\nAC\n+\n!!\n\n\r\n@b\nA\n+\n!\n\n");
        assert_eq!(t.read_record().unwrap(), (true, "@a\nAC\n+\n!!\n".to_string()));
        assert_eq!(t.read_record().unwrap(), (true, "@b\nA\n+\n!\n".to_string()));
        assert_eq!(t.read_record().unwrap(), (false, String::new()));

        t.reset("bad\n");
        assert!(t.read_record().is_err());
        assert_eq!(
            MalformedFastqRecord::new(7).to_string(),
            "Malformed FASTQ record on line 7"
        );
    }
}


/// Pure-Rust equivalent of glibc/macOS `atoll` for internally generated text
/// fields: skips C-locale whitespace, takes an optional sign and the leading
/// decimal digits, ignores the rest and saturates on overflow (ISO C leaves
/// `atoll` overflow undefined; the supported C libraries saturate).
pub fn c_atoll_saturating(value: &[u8]) -> i64 {
    let value = value.split(|&b| b == 0).next().unwrap_or_default();
    let mut i = 0;
    while i < value.len() && matches!(value[i], b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r') {
        i += 1;
    }
    let negative = value.get(i) == Some(&b'-');
    if matches!(value.get(i), Some(b'+' | b'-')) {
        i += 1;
    }
    let mut magnitude: i128 = 0;
    while let Some(digit) = value.get(i).filter(|b| b.is_ascii_digit()) {
        magnitude = (magnitude * 10 + i128::from(digit - b'0')).min(i128::from(i64::MAX) + 1);
        i += 1;
    }
    let signed = if negative { -magnitude } else { magnitude };
    signed.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64
}
