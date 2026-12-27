//! Scalar banded three-frame Smith-Waterman.
//!
//! This is a direct Rust counterpart for the core recurrence in
//! `diamond/src/dp/swipe/banded_3frame_swipe.cpp`. It evaluates three translated
//! query frames together and permits frame-shift transitions with the matrix
//! frame-shift penalty.

use crate::align::hsp::Hsp;
use crate::basic::packed_transcript::EditOperation;
use crate::basic::translate::{Frame, Strand, TranslatedPosition};
use crate::basic::value::{Letter, LETTER_MASK};
use crate::dp::smith_waterman::SwResult;
use crate::dp::swipe::DpTarget;
use crate::stats::score_matrix::ScoreMatrix;
use crate::util::interval::Interval;

#[derive(Debug, Clone, Default)]
pub struct ThreeFrameSwResult {
    pub sw: SwResult,
    pub frame_begin: usize,
    pub frame_end: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Trace {
    Zero,
    Diag,
    ForwardShift,
    ReverseShift,
    HGapOpen,
    HGapExtend,
    VGapOpen,
    VGapExtend,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct DpStat {
    pub gross_cells: usize,
    pub net_cells: usize,
}

/// Source's separate `::dp_stat` accumulator (align.cpp). These three-frame
/// cells are not the SWIPE counters in basic::statistics::Statistics.
pub static DP_STAT: std::sync::LazyLock<std::sync::Mutex<DpStat>> =
    std::sync::LazyLock::new(|| std::sync::Mutex::new(DpStat::default()));

pub(crate) fn merge_dp_stat(worker: &DpStat) {
    let mut total = DP_STAT.lock().unwrap();
    total.gross_cells += worker.gross_cells;
    total.net_cells += worker.net_cells;
}

#[derive(Debug, Clone)]
pub struct Banded3FrameSwipeMatrix {
    band: usize,
    hgap: Vec<i32>,
    score: Vec<i32>,
}

impl Banded3FrameSwipeMatrix {
    pub fn new(band: usize, _cols: usize) -> Self {
        Banded3FrameSwipeMatrix {
            band,
            hgap: vec![0; band + 3],
            score: vec![0; band + 1],
        }
    }

    pub fn begin(&mut self, offset: usize, _col: usize) -> ColumnIterator<'_> {
        ColumnIterator::new(&mut self.hgap, &mut self.score, offset)
    }

    pub fn band(&self) -> usize {
        self.band
    }
}

pub struct ColumnIterator<'a> {
    hgap: &'a mut [i32],
    score: &'a mut [i32],
    offset: usize,
    pub sm4: i32,
    pub sm3: i32,
    pub sm2: i32,
}

impl<'a> ColumnIterator<'a> {
    pub fn new(hgap: &'a mut [i32], score: &'a mut [i32], offset: usize) -> Self {
        let sm3 = score.get(offset).copied().unwrap_or(0);
        let sm2 = score.get(offset + 1).copied().unwrap_or(0);
        ColumnIterator {
            hgap,
            score,
            offset,
            sm4: 0,
            sm3,
            sm2,
        }
    }

    pub fn next(&mut self) {
        self.offset += 1;
        self.sm4 = self.sm3;
        self.sm3 = self.sm2;
        self.sm2 = self.score.get(self.offset + 1).copied().unwrap_or(0);
    }

    pub fn hgap(&self) -> i32 {
        self.hgap.get(self.offset + 3).copied().unwrap_or(0)
    }

    pub fn set_hgap(&mut self, x: i32) {
        if let Some(slot) = self.hgap.get_mut(self.offset) {
            *slot = x;
        }
    }

    pub fn set_score(&mut self, x: i32) {
        if let Some(slot) = self.score.get_mut(self.offset) {
            *slot = x;
        }
    }

    pub fn set_zero(&mut self) {
        for delta in 1..=3 {
            if let Some(slot) = self
                .offset
                .checked_sub(delta)
                .and_then(|i| self.score.get_mut(i))
            {
                *slot = 0;
            }
        }
    }
}

#[derive(Debug, Clone)]
pub struct Banded3FrameSwipeTracebackMatrix {
    band: usize,
    hgap: Vec<i32>,
    score: Vec<i32>,
    cols: usize,
}

impl Banded3FrameSwipeTracebackMatrix {
    pub fn new(band: usize, cols: usize) -> Self {
        Banded3FrameSwipeTracebackMatrix {
            band,
            hgap: vec![0; band + 3],
            score: vec![0; (band + 1) * (cols + 1)],
            cols,
        }
    }

    pub fn begin(&mut self, offset: usize, col: usize) -> TracebackColumnIterator<'_> {
        TracebackColumnIterator::new(&mut self.hgap, &mut self.score, self.band, offset, col)
    }

    pub fn band(&self) -> usize {
        self.band
    }

    pub fn traceback(
        &self,
        col: usize,
        i0: i32,
        j: i32,
        dna_len: i32,
        channel: usize,
        score: i32,
    ) -> TracebackIterator<'_> {
        let i_start = (-i0).max(0) as usize * 3;
        let i_end = self.band.min((dna_len - 2 - i0 * 3).max(0) as usize);
        let base = col.min(self.cols) * (self.band + 1);
        for i in i_start..i_end {
            let idx = base + i + channel;
            if self.score.get(idx).copied().unwrap_or(i32::MIN) == score {
                return TracebackIterator::new(
                    &self.score,
                    self.band,
                    i % 3,
                    i0 + i as i32 / 3,
                    j,
                    idx,
                );
            }
        }
        TracebackIterator::new(&self.score, self.band, 0, i0, j, base + channel)
    }
}

pub struct TracebackColumnIterator<'a> {
    hgap: &'a mut [i32],
    score: &'a mut [i32],
    band: usize,
    offset: usize,
    col: usize,
    pub sm4: i32,
    pub sm3: i32,
    pub sm2: i32,
}

impl<'a> TracebackColumnIterator<'a> {
    pub fn new(
        hgap: &'a mut [i32],
        score: &'a mut [i32],
        band: usize,
        offset: usize,
        col: usize,
    ) -> Self {
        let base = col * (band + 1);
        let sm3 = score.get(base + offset).copied().unwrap_or(0);
        let sm2 = score.get(base + offset + 1).copied().unwrap_or(0);
        TracebackColumnIterator {
            hgap,
            score,
            band,
            offset,
            col,
            sm4: 0,
            sm3,
            sm2,
        }
    }

    pub fn next(&mut self) {
        self.offset += 1;
        self.sm4 = self.sm3;
        self.sm3 = self.sm2;
        let base = self.col * (self.band + 1);
        self.sm2 = self.score.get(base + self.offset + 1).copied().unwrap_or(0);
    }

    pub fn hgap(&self) -> i32 {
        self.hgap.get(self.offset + 3).copied().unwrap_or(0)
    }

    pub fn set_hgap(&mut self, x: i32) {
        if let Some(slot) = self.hgap.get_mut(self.offset) {
            *slot = x;
        }
    }

    pub fn set_score(&mut self, x: i32) {
        let base = (self.col + 1) * (self.band + 1);
        if let Some(slot) = self.score.get_mut(base + self.offset) {
            *slot = x;
        }
    }

    pub fn set_zero(&mut self) {
        let base = (self.col + 1) * (self.band + 1);
        for delta in 1..=3 {
            if let Some(slot) = self
                .offset
                .checked_sub(delta)
                .and_then(|i| self.score.get_mut(base + i))
            {
                *slot = 0;
            }
        }
    }
}

pub struct TracebackIterator<'a> {
    band: usize,
    score: &'a [i32],
    index: usize,
    pub frame: usize,
    pub i: i32,
    pub j: i32,
}

impl<'a> TracebackIterator<'a> {
    pub fn new(score: &'a [i32], band: usize, frame: usize, i: i32, j: i32, index: usize) -> Self {
        TracebackIterator {
            band,
            score,
            index,
            frame,
            i,
            j,
        }
    }

    pub fn score(&self) -> i32 {
        self.score.get(self.index).copied().unwrap_or(0)
    }

    pub fn sm3(&self) -> i32 {
        self.score
            .get(self.index.saturating_sub(self.band + 1))
            .copied()
            .unwrap_or(0)
    }

    pub fn sm4(&self) -> i32 {
        self.score
            .get(self.index.saturating_sub(self.band + 2))
            .copied()
            .unwrap_or(0)
    }

    pub fn sm2(&self) -> i32 {
        self.score
            .get(self.index.saturating_sub(self.band))
            .copied()
            .unwrap_or(0)
    }

    pub fn walk_diagonal(&mut self) {
        self.index = self.index.saturating_sub(self.band + 1);
        self.i -= 1;
        self.j -= 1;
    }

    pub fn walk_forward_shift(&mut self) {
        self.index = self.index.saturating_sub(self.band + 2);
        self.i -= 1;
        self.j -= 1;
        if self.frame == 0 {
            self.frame = 2;
            self.i -= 1;
        } else {
            self.frame -= 1;
        }
    }

    pub fn walk_reverse_shift(&mut self) {
        self.index = self.index.saturating_sub(self.band);
        self.i -= 1;
        self.j -= 1;
        self.frame += 1;
        if self.frame == 3 {
            self.frame = 0;
            self.i += 1;
        }
    }

    pub fn walk_gap(
        &mut self,
        _d0: i32,
        _d1: i32,
        op: EditOperation,
        len: i32,
    ) -> (EditOperation, i32) {
        match op {
            EditOperation::Deletion => self.walk_hgap(len),
            EditOperation::Insertion => self.walk_vgap(len),
            _ => {}
        }
        (op, len)
    }

    pub fn walk_hgap(&mut self, len: i32) {
        self.j -= len;
        self.index = self
            .index
            .saturating_sub((len as usize).saturating_mul(self.band.saturating_sub(2).max(1)));
    }

    pub fn walk_vgap(&mut self, len: i32) {
        self.i -= len;
        self.index = self.index.saturating_sub((len as usize).saturating_mul(3));
    }
}

pub fn banded_3frame_swipe(
    query: [&[Letter]; 3],
    subject: &[Letter],
    query_anchor: usize,
    subject_anchor: usize,
    band_width: i32,
    score_matrix: &ScoreMatrix,
) -> ThreeFrameSwResult {
    let qlen = query.iter().map(|q| q.len()).max().unwrap_or(0);
    let slen = subject.len();
    if qlen == 0 || slen == 0 {
        return ThreeFrameSwResult::default();
    }

    let gap_open = score_matrix.gap_open() + score_matrix.gap_extend();
    let gap_extend = score_matrix.gap_extend();
    let frame_shift = score_matrix.frame_shift();
    let neg_inf = i32::MIN / 4;
    let states = (qlen + 1) * (slen + 1) * 3;
    let idx = |frame: usize, i: usize, j: usize| -> usize { ((j * (qlen + 1) + i) * 3) + frame };

    let mut h = vec![0i32; states];
    let mut hgap = vec![neg_inf; states];
    let mut vgap = vec![neg_inf; states];
    let mut trace = vec![Trace::Zero; states];
    let mut best_score = 0i32;
    let mut best_frame = 0usize;
    let mut best_i = 0usize;
    let mut best_j = 0usize;
    let diag = query_anchor as i32 - subject_anchor as i32;

    for j in 1..=slen {
        let subject_pos = j as i32 - 1;
        let lower = (subject_pos + diag - band_width).max(0);
        let upper = (subject_pos + diag + band_width).min(qlen as i32 - 1);
        if lower > upper {
            continue;
        }

        for i in (lower as usize + 1)..=(upper as usize + 1) {
            for frame in 0..3 {
                if i > query[frame].len() {
                    continue;
                }
                let q = query[frame][i - 1] & LETTER_MASK;
                let s = subject[j - 1] & LETTER_MASK;
                let match_score = score_matrix.score(q, s);
                let current = idx(frame, i, j);

                let mut score = h[idx(frame, i - 1, j - 1)] + match_score;
                let mut source = Trace::Diag;

                let fwd_pred_frame = if frame == 0 { 2 } else { frame - 1 };
                let fwd_pred_i = if frame == 0 {
                    i.checked_sub(2)
                } else {
                    i.checked_sub(1)
                };
                if let Some(pi) = fwd_pred_i {
                    if pi <= query[fwd_pred_frame].len() {
                        let candidate =
                            h[idx(fwd_pred_frame, pi, j - 1)] + match_score - frame_shift;
                        if candidate > score {
                            score = candidate;
                            source = Trace::ForwardShift;
                        }
                    }
                }

                let rev_pred_frame = if frame == 2 { 0 } else { frame + 1 };
                let rev_pred_i = if frame == 2 {
                    Some(i)
                } else {
                    i.checked_sub(1)
                };
                if let Some(pi) = rev_pred_i {
                    if pi <= query[rev_pred_frame].len() {
                        let candidate =
                            h[idx(rev_pred_frame, pi, j - 1)] + match_score - frame_shift;
                        if candidate > score {
                            score = candidate;
                            source = Trace::ReverseShift;
                        }
                    }
                }

                let h_open = h[idx(frame, i, j - 1)] - gap_open;
                let h_extend = hgap[idx(frame, i, j - 1)] - gap_extend;
                if h_open >= h_extend {
                    hgap[current] = h_open;
                    if h_open > score {
                        score = h_open;
                        source = Trace::HGapOpen;
                    }
                } else {
                    hgap[current] = h_extend;
                    if h_extend > score {
                        score = h_extend;
                        source = Trace::HGapExtend;
                    }
                }

                let v_open = h[idx(frame, i - 1, j)] - gap_open;
                let v_extend = vgap[idx(frame, i - 1, j)] - gap_extend;
                if v_open >= v_extend {
                    vgap[current] = v_open;
                    if v_open > score {
                        score = v_open;
                        source = Trace::VGapOpen;
                    }
                } else {
                    vgap[current] = v_extend;
                    if v_extend > score {
                        score = v_extend;
                        source = Trace::VGapExtend;
                    }
                }

                if score <= 0 {
                    h[current] = 0;
                    trace[current] = Trace::Zero;
                } else {
                    h[current] = score;
                    trace[current] = source;
                    if score > best_score {
                        best_score = score;
                        best_frame = frame;
                        best_i = i;
                        best_j = j;
                    }
                }
            }
        }
    }

    if best_score == 0 {
        return ThreeFrameSwResult::default();
    }

    let mut frame = best_frame;
    let mut i = best_i;
    let mut j = best_j;
    let mut ops = Vec::new();
    let mut sw = SwResult {
        score: best_score,
        query_end: best_i as i32,
        subject_end: best_j as i32,
        ..Default::default()
    };

    while i > 0 && j > 0 && h[idx(frame, i, j)] > 0 {
        match trace[idx(frame, i, j)] {
            Trace::Diag => {
                let q = query[frame][i - 1] & LETTER_MASK;
                let s = subject[j - 1] & LETTER_MASK;
                if q == s {
                    sw.identities += 1;
                    ops.push((EditOperation::Match, 1));
                } else {
                    sw.mismatches += 1;
                    ops.push((EditOperation::Substitution, 1));
                }
                sw.length += 1;
                i -= 1;
                j -= 1;
            }
            Trace::ForwardShift => {
                let q = query[frame][i - 1] & LETTER_MASK;
                let s = subject[j - 1] & LETTER_MASK;
                if q == s {
                    sw.identities += 1;
                    ops.push((EditOperation::Match, 1));
                } else {
                    sw.mismatches += 1;
                    ops.push((EditOperation::Substitution, 1));
                }
                ops.push((EditOperation::FrameshiftForward, 1));
                sw.length += 1;
                j -= 1;
                if frame == 0 {
                    frame = 2;
                    i -= 2;
                } else {
                    frame -= 1;
                    i -= 1;
                }
            }
            Trace::ReverseShift => {
                let q = query[frame][i - 1] & LETTER_MASK;
                let s = subject[j - 1] & LETTER_MASK;
                if q == s {
                    sw.identities += 1;
                    ops.push((EditOperation::Match, 1));
                } else {
                    sw.mismatches += 1;
                    ops.push((EditOperation::Substitution, 1));
                }
                ops.push((EditOperation::FrameshiftReverse, 1));
                sw.length += 1;
                j -= 1;
                if frame == 2 {
                    frame = 0;
                } else {
                    frame += 1;
                    i -= 1;
                }
            }
            Trace::HGapOpen | Trace::HGapExtend => {
                let mut gap_len = 0;
                loop {
                    gap_len += 1;
                    let t = trace[idx(frame, i, j)];
                    j -= 1;
                    if t == Trace::HGapOpen || j == 0 {
                        break;
                    }
                }
                ops.push((EditOperation::Deletion, gap_len));
                sw.gap_openings += 1;
                sw.gaps += gap_len;
                sw.length += gap_len;
            }
            Trace::VGapOpen | Trace::VGapExtend => {
                let mut gap_len = 0;
                loop {
                    gap_len += 1;
                    let t = trace[idx(frame, i, j)];
                    i -= 1;
                    if t == Trace::VGapOpen || i == 0 {
                        break;
                    }
                }
                ops.push((EditOperation::Insertion, gap_len));
                sw.gap_openings += 1;
                sw.gaps += gap_len;
                sw.length += gap_len;
            }
            Trace::Zero => break,
        }
    }

    sw.query_begin = i as i32;
    sw.subject_begin = j as i32;
    ops.reverse();
    sw.operations = ops;

    ThreeFrameSwResult {
        sw,
        frame_begin: frame,
        frame_end: best_frame,
    }
}

pub fn banded_3frame_swipe_range(
    query: [&[Letter]; 3],
    subject: &[Letter],
    d_begin: i32,
    d_end: i32,
    score_matrix: &ScoreMatrix,
) -> ThreeFrameSwResult {
    let qlen = query[0].len();
    let slen = subject.len();
    if qlen == 0 || slen == 0 || d_end <= d_begin {
        return ThreeFrameSwResult::default();
    }

    let gap_open = score_matrix.gap_open() + score_matrix.gap_extend();
    let gap_extend = score_matrix.gap_extend();
    let frame_shift = score_matrix.frame_shift();
    let neg_inf = i32::MIN / 4;
    // Source's traceback matrix has one fixed-width diagonal band per
    // subject column, interleaving the three frames. Slot zero represents
    // every local-alignment boundary and every cell outside the band.
    let band = (i64::from(d_end) - i64::from(d_begin)) as usize;
    // DpTarget::banded_cols excludes subject prefixes and suffixes that
    // never intersect the query. A distant seed must not allocate storage
    // for its whole (potentially very long) target prefix.
    let column_begin = (1 - i64::from(d_end)).clamp(0, slen as i64) as usize;
    let column_end = (qlen as i64 - i64::from(d_begin)).clamp(0, slen as i64) as usize;
    if column_begin >= column_end {
        return ThreeFrameSwResult::default();
    }
    let states = band
        .checked_mul(column_end - column_begin)
        .and_then(|cells| cells.checked_mul(3))
        .and_then(|cells| cells.checked_add(1))
        .expect("Three-frame band storage overflow");
    let idx = |frame: usize, i: usize, j: usize| -> usize {
        let diagonal = i as i64 - j as i64;
        if i == 0
            || j <= column_begin
            || j > column_end
            || diagonal < i64::from(d_begin)
            || diagonal >= i64::from(d_end)
        {
            0
        } else {
            1 + ((j - column_begin - 1) * band + (diagonal - i64::from(d_begin)) as usize) * 3
                + frame
        }
    };

    let mut h = vec![0i32; states];
    let mut previous_hgap = vec![neg_inf; band * 3];
    let mut current_hgap = vec![neg_inf; band * 3];
    let mut trace = vec![Trace::Zero; states];
    let mut best_score = 0i32;
    let mut best_frame = 0usize;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for j in column_begin + 1..=column_end {
        current_hgap.fill(neg_inf);
        let mut vgap = [neg_inf; 3];
        let subject_pos = j as i32 - 1;
        let lower = (d_begin + subject_pos).max(0);
        let upper = (d_end + subject_pos - 1).min(qlen as i32 - 1);
        if lower > upper {
            std::mem::swap(&mut previous_hgap, &mut current_hgap);
            continue;
        }

        for i in (lower as usize + 1)..=(upper as usize + 1) {
            for frame in 0..3 {
                if i > query[frame].len() {
                    continue;
                }
                let q = query[frame][i - 1] & LETTER_MASK;
                let s = subject[j - 1] & LETTER_MASK;
                let match_score = score_matrix.score(q, s);
                let current = idx(frame, i, j);

                let mut score = h[idx(frame, i - 1, j - 1)] + match_score;
                let mut source = Trace::Diag;

                let fwd_pred_frame = if frame == 0 { 2 } else { frame - 1 };
                let fwd_pred_i = if frame == 0 {
                    i.checked_sub(2)
                } else {
                    i.checked_sub(1)
                };
                if let Some(pi) = fwd_pred_i {
                    if pi <= query[fwd_pred_frame].len() {
                        let candidate =
                            h[idx(fwd_pred_frame, pi, j - 1)] + match_score - frame_shift;
                        if candidate > score {
                            score = candidate;
                            source = Trace::ForwardShift;
                        }
                    }
                }

                let rev_pred_frame = if frame == 2 { 0 } else { frame + 1 };
                let rev_pred_i = if frame == 2 {
                    Some(i)
                } else {
                    i.checked_sub(1)
                };
                if let Some(pi) = rev_pred_i {
                    if pi <= query[rev_pred_frame].len() {
                        let candidate =
                            h[idx(rev_pred_frame, pi, j - 1)] + match_score - frame_shift;
                        if candidate > score {
                            score = candidate;
                            source = Trace::ReverseShift;
                        }
                    }
                }

                let diagonal = i as i64 - j as i64;
                let row = (diagonal - i64::from(d_begin)) as usize;
                let h_open = h[idx(frame, i, j - 1)] - gap_open;
                let h_extend = if row + 1 < band {
                    previous_hgap[(row + 1) * 3 + frame] - gap_extend
                } else {
                    neg_inf
                };
                if h_open >= h_extend {
                    current_hgap[row * 3 + frame] = h_open;
                    if h_open > score {
                        score = h_open;
                        source = Trace::HGapOpen;
                    }
                } else {
                    current_hgap[row * 3 + frame] = h_extend;
                    if h_extend > score {
                        score = h_extend;
                        source = Trace::HGapExtend;
                    }
                }

                let v_open = h[idx(frame, i - 1, j)] - gap_open;
                let v_extend = vgap[frame] - gap_extend;
                if v_open >= v_extend {
                    vgap[frame] = v_open;
                    if v_open > score {
                        score = v_open;
                        source = Trace::VGapOpen;
                    }
                } else {
                    vgap[frame] = v_extend;
                    if v_extend > score {
                        score = v_extend;
                        source = Trace::VGapExtend;
                    }
                }

                if score <= 0 {
                    h[current] = 0;
                    trace[current] = Trace::Zero;
                } else {
                    h[current] = score;
                    trace[current] = source;
                    if score > best_score {
                        best_score = score;
                        best_frame = frame;
                        best_i = i;
                        best_j = j;
                    }
                }
            }
        }
        std::mem::swap(&mut previous_hgap, &mut current_hgap);
    }

    traceback_3frame_with_index(
        query,
        subject,
        &h,
        &trace,
        idx,
        Some((score_matrix.gap_open(), gap_extend)),
        best_score,
        best_frame,
        best_i,
        best_j,
    )
}

pub fn traceback_3frame(
    query: [&[Letter]; 3],
    subject: &[Letter],
    h: &[i32],
    trace: &[Trace],
    qlen: usize,
    best_score: i32,
    best_frame: usize,
    best_i: usize,
    best_j: usize,
) -> ThreeFrameSwResult {
    traceback_3frame_with_index(
        query,
        subject,
        h,
        trace,
        |frame, i, j| ((j * (qlen + 1) + i) * 3) + frame,
        None,
        best_score,
        best_frame,
        best_i,
        best_j,
    )
}

#[allow(clippy::too_many_arguments)]
fn traceback_3frame_with_index<I: Fn(usize, usize, usize) -> usize>(
    query: [&[Letter]; 3],
    subject: &[Letter],
    h: &[i32],
    trace: &[Trace],
    idx: I,
    gap_scheme: Option<(i32, i32)>,
    best_score: i32,
    best_frame: usize,
    best_i: usize,
    best_j: usize,
) -> ThreeFrameSwResult {
    if best_score == 0 {
        return ThreeFrameSwResult::default();
    }
    let mut frame = best_frame;
    let mut i = best_i;
    let mut j = best_j;
    let mut ops = Vec::new();
    let mut sw = SwResult {
        score: best_score,
        query_end: best_i as i32,
        subject_end: best_j as i32,
        ..Default::default()
    };

    while i > 0 && j > 0 && h[idx(frame, i, j)] > 0 {
        let current_trace = trace[idx(frame, i, j)];
        if matches!(
            current_trace,
            Trace::HGapOpen | Trace::HGapExtend | Trace::VGapOpen | Trace::VGapExtend
        ) {
            if let Some((open, extend)) = gap_scheme {
                // Source traceback walks H scores at increasing gap length,
                // checking horizontal before vertical at each length. A gap
                // state's predecessor need not have been the best H state,
                // so following best-cell trace flags alone loses affine gaps.
                let score = h[idx(frame, i, j)];
                let mut found = false;
                for length in 1..=i.max(j) {
                    let penalty = open + extend * length as i32;
                    if length <= j && score + penalty == h[idx(frame, i, j - length)] {
                        j -= length;
                        ops.push((EditOperation::Deletion, length as i32));
                        sw.gap_openings += 1;
                        sw.gaps += length as i32;
                        sw.length += length as i32;
                        found = true;
                        break;
                    }
                    if length <= i && score + penalty == h[idx(frame, i - length, j)] {
                        i -= length;
                        ops.push((EditOperation::Insertion, length as i32));
                        sw.gap_openings += 1;
                        sw.gaps += length as i32;
                        sw.length += length as i32;
                        found = true;
                        break;
                    }
                }
                assert!(
                    found,
                    "Three-frame affine-gap traceback predecessor is absent"
                );
                continue;
            }
        }
        match current_trace {
            Trace::Diag => {
                let q = query[frame][i - 1] & LETTER_MASK;
                let s = subject[j - 1] & LETTER_MASK;
                if q == s {
                    sw.identities += 1;
                    ops.push((EditOperation::Match, 1));
                } else {
                    sw.mismatches += 1;
                    ops.push((EditOperation::Substitution, 1));
                }
                sw.length += 1;
                i -= 1;
                j -= 1;
            }
            Trace::ForwardShift => {
                let q = query[frame][i - 1] & LETTER_MASK;
                let s = subject[j - 1] & LETTER_MASK;
                if q == s {
                    sw.identities += 1;
                    ops.push((EditOperation::Match, 1));
                } else {
                    sw.mismatches += 1;
                    ops.push((EditOperation::Substitution, 1));
                }
                ops.push((EditOperation::FrameshiftForward, 1));
                sw.length += 1;
                j -= 1;
                if frame == 0 {
                    frame = 2;
                    i -= 2;
                } else {
                    frame -= 1;
                    i -= 1;
                }
            }
            Trace::ReverseShift => {
                let q = query[frame][i - 1] & LETTER_MASK;
                let s = subject[j - 1] & LETTER_MASK;
                if q == s {
                    sw.identities += 1;
                    ops.push((EditOperation::Match, 1));
                } else {
                    sw.mismatches += 1;
                    ops.push((EditOperation::Substitution, 1));
                }
                ops.push((EditOperation::FrameshiftReverse, 1));
                sw.length += 1;
                j -= 1;
                if frame == 2 {
                    frame = 0;
                } else {
                    frame += 1;
                    i -= 1;
                }
            }
            Trace::HGapOpen | Trace::HGapExtend => {
                let mut gap_len = 0;
                loop {
                    gap_len += 1;
                    let t = trace[idx(frame, i, j)];
                    j -= 1;
                    if t == Trace::HGapOpen || j == 0 {
                        break;
                    }
                }
                ops.push((EditOperation::Deletion, gap_len));
                sw.gap_openings += 1;
                sw.gaps += gap_len;
                sw.length += gap_len;
            }
            Trace::VGapOpen | Trace::VGapExtend => {
                let mut gap_len = 0;
                loop {
                    gap_len += 1;
                    let t = trace[idx(frame, i, j)];
                    i -= 1;
                    if t == Trace::VGapOpen || i == 0 {
                        break;
                    }
                }
                ops.push((EditOperation::Insertion, gap_len));
                sw.gap_openings += 1;
                sw.gaps += gap_len;
                sw.length += gap_len;
            }
            Trace::Zero => break,
        }
    }

    sw.query_begin = i as i32;
    sw.subject_begin = j as i32;
    ops.reverse();
    sw.operations = ops;

    ThreeFrameSwResult {
        sw,
        frame_begin: frame,
        frame_end: best_frame,
    }
}

pub fn banded_3frame_swipe_targets(
    query: [&[Letter]; 3],
    targets: &[DpTarget],
    score_only: bool,
    score_matrix: &ScoreMatrix,
    stat: &mut DpStat,
    _parallel: bool,
    overflow: &mut Vec<DpTarget>,
    dna_len: i32,
) -> Vec<Hsp> {
    banded_3frame_swipe_targets_with_limit(
        query,
        targets,
        score_only,
        score_matrix,
        stat,
        overflow,
        dna_len,
        Some(i16::MAX as i32),
    )
}

fn banded_3frame_swipe_targets_with_limit(
    query: [&[Letter]; 3],
    targets: &[DpTarget],
    score_only: bool,
    score_matrix: &ScoreMatrix,
    stat: &mut DpStat,
    overflow: &mut Vec<DpTarget>,
    dna_len: i32,
    score_limit: Option<i32>,
) -> Vec<Hsp> {
    banded_3frame_swipe_targets_with_controls(
        query,
        targets,
        score_only,
        score_matrix,
        stat,
        overflow,
        dna_len,
        score_limit,
        1.0,
    )
}

fn banded_3frame_swipe_targets_with_controls(
    query: [&[Letter]; 3],
    targets: &[DpTarget],
    score_only: bool,
    score_matrix: &ScoreMatrix,
    stat: &mut DpStat,
    overflow: &mut Vec<DpTarget>,
    dna_len: i32,
    score_limit: Option<i32>,
    transcript_len_estimate: f64,
) -> Vec<Hsp> {
    // `None` denotes the i32 overflow retry. Do not dispatch saturated lanes
    // back into the narrow SIMD kernel.
    if score_only && score_limit.is_some() {
        if let Some(out) = banded_3frame_score_only_simd(
            query,
            targets,
            score_matrix,
            stat,
            overflow,
            dna_len,
            score_limit,
        ) {
            return out;
        }
    }
    let mut out = Vec::new();
    for target in targets {
        if target.seq.is_empty() || target.d_end <= target.d_begin {
            continue;
        }
        let mut result = banded_3frame_swipe_range(
            query,
            &target.seq,
            target.d_begin,
            target.d_end,
            score_matrix,
        );
        if score_limit.is_some_and(|limit| result.sw.score >= limit) {
            overflow.push(target.clone());
            continue;
        }
        if result.sw.score == 0 && !score_only {
            // Source traceback always uses scalar i32 lanes. A zero best
            // score leaves max_col=0 and selects the first valid zero cell
            // in the first computed column, then emits an empty transcript.
            let i0 = target.left_i1() + 1 - target.band();
            let query_pos = i0.max(0);
            let subject_pos = target.left_i1() - (target.d_end - 1);
            if query_pos >= query[0].len() as i32
                || subject_pos < 0
                || subject_pos >= target.seq.len() as i32
            {
                // No computed first-column cell: Source's traceback may
                // read unwritten storage or fail its scan. Preserve bounded
                // native handling outside that valid traceback domain.
                continue;
            }
            result.sw.query_begin = query_pos + 1;
            result.sw.query_end = query_pos + 1;
            result.sw.subject_begin = subject_pos + 1;
            result.sw.subject_end = subject_pos + 1;
            result.frame_begin = 0;
            result.frame_end = 0;
        }
        if score_only {
            let band = target.band();
            let i1 = target.left_i1();
            score_only_coordinates(
                &mut result,
                query[0].len() as i32,
                band,
                i1 + 1 - band,
                i1,
                target,
            );
        }
        out.push(traceback_to_hsp_with_estimate(
            result,
            query,
            target,
            score_only,
            score_matrix,
            dna_len,
            transcript_len_estimate,
        ));
    }
    out
}

/// Run the original target-parallel i16 score-only specialization.
///
/// Returning `None` leaves non-AVX2 machines and unusual penalty ranges on the
/// existing scalar i32 path. Saturated lanes are returned through `overflow`
/// and retried by the caller in i32, matching the C++ dispatch.
fn banded_3frame_score_only_simd(
    query: [&[Letter]; 3],
    targets: &[DpTarget],
    score_matrix: &ScoreMatrix,
    _stat: &mut DpStat,
    overflow: &mut Vec<DpTarget>,
    dna_len: i32,
    score_limit: Option<i32>,
) -> Option<Vec<Hsp>> {
    use crate::dp::swipe::banded_3frame_swipe::simd::{
        native_lane_count, score_batch_simd, Scratch,
    };

    let mut out = Vec::new();
    let mut scratch = Scratch::default();
    let lanes = native_lane_count();
    if lanes == 1 {
        return None;
    }
    for batch in targets.chunks(lanes) {
        let scores = score_batch_simd(query, batch, score_matrix, &mut scratch)?;
        for (lane, target) in batch.iter().enumerate() {
            let lane_score = scores.lanes[lane];
            if scores.overflow_mask & (1 << lane) != 0
                || score_limit.is_some_and(|limit| lane_score.score >= limit)
            {
                overflow.push(target.clone());
                continue;
            }
            let mut result = ThreeFrameSwResult {
                sw: SwResult {
                    score: lane_score.score,
                    subject_end: lane_score.subject_end,
                    ..Default::default()
                },
                ..Default::default()
            };
            let band = batch.iter().map(DpTarget::band).max().unwrap_or(0);
            let i1 = batch.iter().map(DpTarget::left_i1).min().unwrap_or(0);
            score_only_coordinates(
                &mut result,
                query[0].len() as i32,
                band,
                i1 + 1 - band,
                i1,
                target,
            );
            out.push(traceback_to_hsp(
                result,
                query,
                target,
                true,
                score_matrix,
                dna_len,
            ));
        }
    }
    Some(out)
}

pub fn banded_3frame_swipe_worker(
    query: [&[Letter]; 3],
    targets: &[DpTarget],
    score_only: bool,
    score_matrix: &ScoreMatrix,
    out: &mut Vec<Hsp>,
    overflow: &mut Vec<DpTarget>,
) {
    let mut stat = DpStat::default();
    out.extend(banded_3frame_swipe_targets(
        query,
        targets,
        score_only,
        score_matrix,
        &mut stat,
        true,
        overflow,
        (query[0].len() * 3) as i32,
    ));
}

pub fn banded_3frame_swipe_target_range(
    query: [&[Letter]; 3],
    targets: &mut [DpTarget],
    score_matrix: &ScoreMatrix,
    stat: &mut DpStat,
    score_only: bool,
    parallel: bool,
) -> Vec<Hsp> {
    banded_3frame_swipe_target_range_with_limit(
        query,
        targets,
        score_matrix,
        stat,
        score_only,
        parallel,
        i16::MAX as i32,
    )
}

fn banded_3frame_swipe_target_range_with_limit(
    query: [&[Letter]; 3],
    targets: &mut [DpTarget],
    score_matrix: &ScoreMatrix,
    stat: &mut DpStat,
    score_only: bool,
    _parallel: bool,
    score_only_limit: i32,
) -> Vec<Hsp> {
    crate::dp::swipe::sort(targets, 24, 400);
    let mut overflow16 = Vec::new();
    let mut overflow32 = Vec::new();
    let dna_len = (query[0].len() * 3) as i32;
    let mut out = if score_only {
        banded_3frame_swipe_targets_with_limit(
            query,
            targets,
            true,
            score_matrix,
            stat,
            &mut overflow16,
            dna_len,
            Some(score_only_limit),
        )
    } else {
        banded_3frame_swipe_targets_with_limit(
            query,
            targets,
            false,
            score_matrix,
            stat,
            &mut overflow16,
            dna_len,
            None,
        )
    };
    out.extend(banded_3frame_swipe_targets_with_limit(
        query,
        &overflow16,
        score_only,
        score_matrix,
        stat,
        &mut overflow32,
        dna_len,
        None,
    ));
    out
}

/// Source score-only traceback estimates query coverage from the shared band
/// and best column; it deliberately has neither a trace nor subject bounds.
fn score_only_coordinates(
    result: &mut ThreeFrameSwResult,
    query_len: i32,
    band: i32,
    i0: i32,
    i1: i32,
    target: &DpTarget,
) {
    let j0 = i1 - (target.d_end - 1);
    // best=zero and max_col=0 are Source's initial state; a zero score
    // never updates that column, irrespective of the target's first offset.
    let max_col = if result.sw.score == 0 {
        0
    } else {
        result.sw.subject_end - 1 - j0
    };
    let end = (i0 + max_col + band / 2).min(query_len);
    result.sw = SwResult {
        score: result.sw.score,
        query_begin: (end - (j0 + max_col)).max(0),
        query_end: end,
        ..Default::default()
    };
    result.frame_begin = 0;
    result.frame_end = 0;
}

/// Source strand-aware dispatcher with the actual untranslated DNA length.
/// The target-parallel path schedules bounded chunks on the caller's pool,
/// then merges real cell statistics and retries saturated i16 lanes in i32.
#[allow(clippy::too_many_arguments)]
pub fn banded_3frame_swipe_strand(
    query: [&[Letter]; 3],
    strand: Strand,
    dna_len: i32,
    targets: &mut [DpTarget],
    score_matrix: &ScoreMatrix,
    stat: &mut DpStat,
    score_only: bool,
    parallel: bool,
) -> Vec<Hsp> {
    banded_3frame_swipe_strand_with_controls(
        query,
        strand,
        dna_len,
        targets,
        score_matrix,
        stat,
        score_only,
        parallel,
        256,
        1.0,
    )
}

pub fn banded_3frame_swipe_strand_with_controls(
    query: [&[Letter]; 3],
    strand: Strand,
    dna_len: i32,
    targets: &mut [DpTarget],
    score_matrix: &ScoreMatrix,
    stat: &mut DpStat,
    score_only: bool,
    parallel: bool,
    swipe_chunk_size: u32,
    transcript_len_estimate: f64,
) -> Vec<Hsp> {
    banded_3frame_swipe_strand_with_controls_and_bins(
        query,
        strand,
        dna_len,
        targets,
        score_matrix,
        stat,
        score_only,
        parallel,
        swipe_chunk_size,
        transcript_len_estimate,
        24,
        400,
    )
}

/// Source DpTarget ordering uses configured band and column bins before
/// left-i1; keep the old entrypoint as a default-profile wrapper.
pub fn banded_3frame_swipe_strand_with_controls_and_bins(
    query: [&[Letter]; 3],
    strand: Strand,
    dna_len: i32,
    targets: &mut [DpTarget],
    score_matrix: &ScoreMatrix,
    stat: &mut DpStat,
    score_only: bool,
    parallel: bool,
    swipe_chunk_size: u32,
    transcript_len_estimate: f64,
    band_bin: i32,
    col_bin: i32,
) -> Vec<Hsp> {
    use rayon::prelude::*;
    use std::sync::atomic::{AtomicUsize, Ordering};
    crate::dp::swipe::sort(targets, band_bin, col_bin);
    if targets.is_empty() {
        return Vec::new();
    }
    let run = |targets: &[DpTarget]| {
        let mut stat = DpStat::default();
        let mut overflow = Vec::new();
        let hsps = banded_3frame_swipe_targets_with_controls(
            query,
            targets,
            score_only,
            score_matrix,
            &mut stat,
            &mut overflow,
            dna_len,
            score_only.then_some(i16::MAX as i32),
            transcript_len_estimate,
        );
        (hsps, stat, overflow)
    };
    let batches = if parallel {
        // Source fetch_add(0) never advances a nonempty worker cursor.
        // Fail at that actual liveness boundary instead of hanging.
        assert!(
            swipe_chunk_size != 0,
            "Source zero swipe chunk cannot make progress."
        );
        let next = AtomicUsize::new(0);
        let targets: &[DpTarget] = targets;
        (0..rayon::current_num_threads())
            .into_par_iter()
            .map(|_| {
                let mut output = Vec::new();
                let mut worker_stat = DpStat::default();
                let mut overflow = Vec::new();
                loop {
                    let begin = next.fetch_add(swipe_chunk_size as usize, Ordering::Relaxed);
                    if begin >= targets.len() {
                        break;
                    }
                    let end = begin
                        .saturating_add(swipe_chunk_size as usize)
                        .min(targets.len());
                    let (mut hsps, cells, mut failed) = run(&targets[begin..end]);
                    output.append(&mut hsps);
                    overflow.append(&mut failed);
                    worker_stat.gross_cells += cells.gross_cells;
                    worker_stat.net_cells += cells.net_cells;
                }
                (output, worker_stat, overflow)
            })
            .collect::<Vec<_>>()
    } else {
        vec![run(targets)]
    };
    let mut out = Vec::new();
    let mut overflow16 = Vec::new();
    for (mut hsps, cells, mut overflow) in batches {
        stat.gross_cells += cells.gross_cells;
        stat.net_cells += cells.net_cells;
        out.append(&mut hsps);
        overflow16.append(&mut overflow);
    }
    // Source joins every narrow worker before its single serial i32 retry.
    let mut overflow32 = Vec::new();
    out.extend(banded_3frame_swipe_targets_with_controls(
        query,
        &overflow16,
        score_only,
        score_matrix,
        stat,
        &mut overflow32,
        dna_len,
        None,
        transcript_len_estimate,
    ));
    if strand == Strand::Reverse {
        for hsp in &mut out {
            hsp.frame += 3;
            hsp.query_source_range = Interval::new(
                dna_len - hsp.query_source_range.end,
                dna_len - hsp.query_source_range.begin,
            );
        }
    }
    out
}

fn traceback_to_hsp(
    result: ThreeFrameSwResult,
    query: [&[Letter]; 3],
    target: &DpTarget,
    score_only: bool,
    score_matrix: &ScoreMatrix,
    dna_len: i32,
) -> Hsp {
    traceback_to_hsp_with_estimate(
        result,
        query,
        target,
        score_only,
        score_matrix,
        dna_len,
        1.0,
    )
}

fn traceback_to_hsp_with_estimate(
    result: ThreeFrameSwResult,
    query: [&[Letter]; 3],
    target: &DpTarget,
    score_only: bool,
    score_matrix: &ScoreMatrix,
    dna_len: i32,
    transcript_len_estimate: f64,
) -> Hsp {
    let mut hsp = Hsp::new();
    if !score_only {
        hsp.transcript
            .reserve((result.sw.score as f64 * transcript_len_estimate) as usize);
    }
    hsp.backtraced = !score_only;
    hsp.score = result.sw.score;
    hsp.bit_score = score_matrix.bitscore(result.sw.score as f64);
    hsp.evalue = score_matrix.evalue(
        result.sw.score,
        query[0].len() as u32,
        target.seq.len() as u32,
    );
    hsp.frame = result.frame_begin as i32;
    hsp.length = result.sw.length;
    hsp.identities = result.sw.identities;
    hsp.mismatches = result.sw.mismatches;
    hsp.gap_openings = result.sw.gap_openings;
    hsp.gaps = result.sw.gaps;
    hsp.query_range = Interval::new(result.sw.query_begin, result.sw.query_end);
    hsp.subject_range = Interval::new(result.sw.subject_begin, result.sw.subject_end);
    hsp.set_end(
        result.sw.query_end,
        result.sw.subject_end,
        Frame::from_index(result.frame_end as i32),
        dna_len,
    );
    hsp.set_begin(
        result.sw.query_begin,
        result.sw.subject_begin,
        Frame::from_index(result.frame_begin as i32),
        dna_len,
    );
    hsp.subject_source_range = hsp.subject_range;
    hsp.target_seq = target.seq.clone();
    hsp.swipe_target = target.target_idx as i32;
    // Upstream's 3-frame traceback (`banded_3frame_swipe.cpp` `traceback`)
    // never sets `Hsp::d_begin`/`d_end`: they stay 0 from `Hsp(bool)`. The
    // HSP sort (`Hsp::operator<`: score desc, d_begin, query source begin)
    // then breaks score ties by the query source start, not by the DP
    // target's diagonal (round 10 BP-1).
    if !score_only {
        let mut query_pos = TranslatedPosition::new(
            result.sw.query_begin,
            Frame::from_index(result.frame_begin as i32),
        );
        let mut subject_pos = result.sw.subject_begin as usize;
        for (op, len) in result.sw.operations {
            match op {
                EditOperation::Match => {
                    hsp.transcript
                        .push_with_count(EditOperation::Match, len as u32);
                    hsp.positives += len;
                    query_pos.translated += len;
                    subject_pos += len as usize;
                }
                EditOperation::Substitution => {
                    for _ in 0..len {
                        let frame = query_pos.frame.offset as usize;
                        let q = query[frame][query_pos.translated as usize];
                        let s = target.seq[subject_pos];
                        if score_matrix.score(q & LETTER_MASK, s & LETTER_MASK) > 0 {
                            hsp.positives += 1;
                        }
                        hsp.transcript
                            .push_with_letter(EditOperation::Substitution, s & LETTER_MASK);
                        query_pos.translated += 1;
                        subject_pos += 1;
                    }
                }
                EditOperation::Insertion => {
                    hsp.transcript
                        .push_with_count(EditOperation::Insertion, len as u32);
                    query_pos.translated += len;
                }
                EditOperation::Deletion => {
                    for _ in 0..len {
                        hsp.transcript.push_with_letter(
                            EditOperation::Deletion,
                            target.seq[subject_pos] & LETTER_MASK,
                        );
                        subject_pos += 1;
                    }
                }
                EditOperation::FrameshiftForward => {
                    for _ in 0..len {
                        hsp.transcript.push(EditOperation::FrameshiftForward);
                        query_pos.shift_forward();
                    }
                }
                EditOperation::FrameshiftReverse => {
                    for _ in 0..len {
                        hsp.transcript.push(EditOperation::FrameshiftReverse);
                        query_pos.shift_back();
                    }
                }
            }
        }
        hsp.transcript.push_terminator();
    }
    hsp
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::smith_waterman::smith_waterman;
    use crate::dp::swipe::{Anchor, CarryOver, DpTarget};

    #[test]
    fn test_banded_3frame_matches_single_frame_sw() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 1000, 1, 0).unwrap();
        let q0: Vec<Letter> = vec![0, 1, 2, 3, 4, 5, 6, 7];
        let q1: Vec<Letter> = vec![13, 13, 13, 13, 13, 13, 13];
        let q2: Vec<Letter> = vec![17, 17, 17, 17, 17, 17];
        let result = banded_3frame_swipe([&q0, &q1, &q2], &q0, 4, 4, 10, &sm);
        let sw = smith_waterman(&q0, &q0, &sm);
        assert_eq!(result.sw.score, sw.score);
        assert_eq!(result.frame_end, 0);
        assert_eq!(result.sw.identities, q0.len() as i32);
    }

    #[test]
    fn test_banded_3frame_can_use_frameshift() {
        let sm_shift = ScoreMatrix::new("blosum62", 11, 1, 1, 1, 0).unwrap();
        let sm_no_shift = ScoreMatrix::new("blosum62", 11, 1, 1000, 1, 0).unwrap();
        let q0: Vec<Letter> = vec![0, 1, 2, 3];
        let q1: Vec<Letter> = vec![0, 1, 4, 3];
        let q2: Vec<Letter> = vec![0, 1, 2, 3];
        let subject: Vec<Letter> = vec![0, 1, 4, 3];
        let shifted = banded_3frame_swipe([&q0, &q1, &q2], &subject, 2, 2, 10, &sm_shift);
        let unshifted = banded_3frame_swipe([&q0, &q1, &q2], &subject, 2, 2, 10, &sm_no_shift);
        assert!(shifted.sw.score >= unshifted.sw.score);
        assert!(shifted.sw.score > 0);
    }

    #[test]
    fn test_banded_3frame_range_matches_single_frame() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 1000, 1, 0).unwrap();
        let q0: Vec<Letter> = vec![0, 1, 2, 3, 4, 5];
        let q1: Vec<Letter> = vec![13; 5];
        let q2: Vec<Letter> = vec![17; 5];
        let result = banded_3frame_swipe_range([&q0, &q1, &q2], &q0, -1, 2, &sm);
        let sw = smith_waterman(&q0, &q0, &sm);
        assert_eq!(result.sw.score, sw.score);
        assert_eq!(result.sw.query_begin, 0);
        assert_eq!(result.sw.subject_begin, 0);
    }

    #[test]
    fn test_banded_3frame_swipe_targets_outputs_hsp() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 1000, 1, 0).unwrap();
        let q0: Vec<Letter> = vec![0, 1, 2, 3, 4, 5];
        let q1: Vec<Letter> = vec![13; 5];
        let q2: Vec<Letter> = vec![17; 5];
        let target = DpTarget::new(
            q0.clone(),
            q0.len() as i32,
            -1,
            2,
            42,
            q0.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        );
        let mut stat = DpStat::default();
        let mut overflow = Vec::new();
        let out = banded_3frame_swipe_targets(
            [&q0, &q1, &q2],
            &[target],
            false,
            &sm,
            &mut stat,
            false,
            &mut overflow,
            (q0.len() * 3) as i32,
        );
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].swipe_target, 42);
        assert!(out[0].backtraced);
        assert_eq!(out[0].frame, 0);
        assert_eq!(out[0].positives, q0.len() as i32);
        assert!(out[0].transcript.data().last().unwrap().is_terminator());
        assert!(overflow.is_empty());
        // Source's DP_STAT increments are commented out in the real kernel.
        assert_eq!(stat, DpStat::default());
    }

    #[test]
    fn test_banded_3frame_traceback_transcript_stores_subject_letters() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 1000, 1, 0).unwrap();
        let q0: Vec<Letter> = vec![0, 1];
        let q1: Vec<Letter> = vec![13; 2];
        let q2: Vec<Letter> = vec![17; 2];
        let target = DpTarget::new(
            vec![0, 2 | crate::basic::value::SEED_MASK, 1],
            3,
            -2,
            2,
            42,
            q0.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        );
        let result = ThreeFrameSwResult {
            sw: SwResult {
                score: 1,
                query_begin: 0,
                query_end: 2,
                subject_begin: 0,
                subject_end: 3,
                length: 3,
                identities: 2,
                gaps: 1,
                gap_openings: 1,
                operations: vec![
                    (EditOperation::Match, 1),
                    (EditOperation::Deletion, 1),
                    (EditOperation::Match, 1),
                ],
                ..Default::default()
            },
            frame_begin: 0,
            frame_end: 0,
        };
        let hsp = traceback_to_hsp(result, [&q0, &q1, &q2], &target, false, &sm, 6);
        let ops: Vec<_> = hsp.transcript.iter().collect();
        assert_eq!(ops.len(), 3);
        assert_eq!(ops[1].op, EditOperation::Deletion);
        assert_eq!(ops[1].letter, 2);
        assert_eq!(hsp.positives, 2);
        assert_eq!(hsp.frame, 0);
    }

    #[test]
    fn test_banded_3frame_query_source_range_uses_begin_frame() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 1000, 1, 0).unwrap();
        let q0: Vec<Letter> = vec![13; 3];
        let q1: Vec<Letter> = vec![0, 1, 2];
        let q2: Vec<Letter> = vec![17; 3];
        let target = DpTarget::new(
            q1.clone(),
            q1.len() as i32,
            -1,
            2,
            42,
            q1.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        );
        let result = ThreeFrameSwResult {
            sw: SwResult {
                score: 3,
                query_begin: 0,
                query_end: 3,
                subject_begin: 0,
                subject_end: 3,
                length: 3,
                identities: 3,
                operations: vec![(EditOperation::Match, 3)],
                ..Default::default()
            },
            frame_begin: 1,
            frame_end: 1,
        };
        let hsp = traceback_to_hsp(result, [&q0, &q1, &q2], &target, false, &sm, 12);
        assert_eq!(hsp.frame, 1);
        assert_eq!(hsp.query_range, Interval::new(0, 3));
        assert_eq!(hsp.query_source_range, Interval::new(1, 10));
    }

    #[test]
    fn test_banded_3frame_matrix_iterators() {
        let mut matrix = Banded3FrameSwipeMatrix::new(6, 2);
        assert_eq!(matrix.band(), 6);
        let mut it = matrix.begin(0, 0);
        it.set_hgap(7);
        it.set_score(11);
        assert_eq!(it.sm3, 0);
        it.next();

        let mut traceback = Banded3FrameSwipeTracebackMatrix::new(6, 2);
        assert_eq!(traceback.band(), 6);
        let mut col = traceback.begin(0, 0);
        col.set_hgap(3);
        col.set_score(5);
        col.next();
        let mut tb = traceback.traceback(1, 0, 0, 20, 0, 5);
        tb.walk_diagonal();
        tb.walk_forward_shift();
        tb.walk_reverse_shift();
        let _ = tb.walk_gap(-1, 2, EditOperation::Deletion, 1);
    }

    #[test]
    fn test_score_lane_overflow_is_retried_without_being_dropped() {
        // C++ runs this orchestration first with i16 lanes and then i32 lanes.
        // A small injected lane ceiling exercises the identical transition
        // without requiring a >3,000-residue full scalar DP allocation.
        const TEST_LANE_MAX: i32 = 100;
        let sm = ScoreMatrix::new("blosum62", 11, 1, 1000, 1, 0).unwrap();
        let q0 = vec![17 as Letter; 200];
        let q1 = vec![13 as Letter; 199];
        let q2 = vec![13 as Letter; 199];
        let make_target = || {
            DpTarget::new(
                q0.clone(),
                q0.len() as i32,
                -1,
                2,
                77,
                q0.len() as i32,
                CarryOver::default(),
                Anchor::default(),
            )
        };
        let mut targets = vec![make_target()];
        let mut stat = DpStat::default();
        let out = banded_3frame_swipe_target_range_with_limit(
            [&q0, &q1, &q2],
            &mut targets,
            &sm,
            &mut stat,
            true,
            false,
            TEST_LANE_MAX,
        );
        assert_eq!(out.len(), 1);
        assert!(out[0].score >= TEST_LANE_MAX);
        assert_eq!(out[0].swipe_target, 77);

        // Traceback mode mirrors C++ by using i32 directly and must agree.
        let mut traceback_targets = vec![make_target()];
        let mut traceback_stat = DpStat::default();
        let traceback = banded_3frame_swipe_target_range_with_limit(
            [&q0, &q1, &q2],
            &mut traceback_targets,
            &sm,
            &mut traceback_stat,
            false,
            false,
            TEST_LANE_MAX,
        );
        assert_eq!(traceback.len(), 1);
        assert_eq!(out[0].score, traceback[0].score);
    }
}
