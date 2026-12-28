//! LLVM libc++ `std::sort` with its exact tie movement.
//!
//! C++ leaves the order of comparator-equivalent elements unspecified. The
//! reference upstream binaries (arm64 and x86_64 macOS) are built against
//! Apple's libc++ (`_LIBCPP_VERSION` 220106), so where an upstream
//! `std::sort` with a user comparator decides output (equal-score chaining
//! nodes, for example), the port replays that implementation:
//! `__introsort<_ClassicAlgPolicy, Comp, It, /*UseBitSetPartition=*/false>`
//! from `__algorithm/sort.h`, with the `__partial_sort` heap fallback
//! (`make_heap`/`sort_heap`, `__floyd_sift_down`, `__sift_up`). The
//! branchless and bitset variants apply only to arithmetic element types
//! with `std::less`/`std::greater`, where ties are indistinguishable.
//!
//! Scope: this models libc++ `std::sort` for NON-arithmetic element types
//! only (upstream's call sites sort `DiagonalNode*` and `DiagonalNode`). For
//! an arithmetic element type (`int`, `double`, ...) libc++ also takes a
//! different heap path (`__make_heap` with `__assume_both_children =
//! is_arithmetic<T>`: odd-sized sift-down plus a final `__sift_up`) and a
//! different partition (branchless/bitset with `less`/`greater`), so the heap
//! fallback's permutation would differ. Do not use this module to replay an
//! upstream `std::sort` over arithmetic values without adding that variant.

const LIMIT: usize = 24;
const NINTHER_THRESHOLD: usize = 128;

/// `std::sort(first, last, less)` as libc++ 22 runs it for a user comparator.
pub fn sort_by<T: Copy, F: Fn(&T, &T) -> bool>(v: &mut [T], less: F) {
    if v.is_empty() {
        return;
    }
    let depth = 2 * (usize::BITS - 1 - v.len().leading_zeros()) as isize;
    let len = v.len();
    let mut s = Sorter { v, less };
    s.introsort(0, len, depth, true);
}

/// [`sort_by`] for non-`Copy` elements: sorts an index permutation with the
/// same comparisons and moves, then applies it.
pub fn sort_by_cloned<T: Clone, F: Fn(&T, &T) -> bool>(v: &mut Vec<T>, less: F) {
    let mut idx: Vec<usize> = (0..v.len()).collect();
    sort_by(&mut idx, |&a, &b| less(&v[a], &v[b]));
    let sorted: Vec<T> = idx.iter().map(|&i| v[i].clone()).collect();
    *v = sorted;
}

struct Sorter<'a, T, F> {
    v: &'a mut [T],
    less: F,
}

impl<T: Copy, F: Fn(&T, &T) -> bool> Sorter<'_, T, F> {
    #[inline]
    fn lt(&self, a: usize, b: usize) -> bool {
        (self.less)(&self.v[a], &self.v[b])
    }

    fn sort3(&mut self, x: usize, y: usize, z: usize) -> bool {
        if !self.lt(y, x) {
            if !self.lt(z, y) {
                return false;
            }
            self.v.swap(y, z);
            if self.lt(y, x) {
                self.v.swap(x, y);
            }
            return true;
        }
        if self.lt(z, y) {
            self.v.swap(x, z);
            return true;
        }
        self.v.swap(x, y);
        if self.lt(z, y) {
            self.v.swap(y, z);
        }
        true
    }

    fn sort4(&mut self, x1: usize, x2: usize, x3: usize, x4: usize) {
        self.sort3(x1, x2, x3);
        if self.lt(x4, x3) {
            self.v.swap(x3, x4);
            if self.lt(x3, x2) {
                self.v.swap(x2, x3);
                if self.lt(x2, x1) {
                    self.v.swap(x1, x2);
                }
            }
        }
    }

    fn sort5(&mut self, x1: usize, x2: usize, x3: usize, x4: usize, x5: usize) {
        self.sort4(x1, x2, x3, x4);
        if self.lt(x5, x4) {
            self.v.swap(x4, x5);
            if self.lt(x4, x3) {
                self.v.swap(x3, x4);
                if self.lt(x3, x2) {
                    self.v.swap(x2, x3);
                    if self.lt(x2, x1) {
                        self.v.swap(x1, x2);
                    }
                }
            }
        }
    }

    fn insertion_sort(&mut self, first: usize, last: usize) {
        if first == last {
            return;
        }
        for i in first + 1..last {
            let mut j = i - 1;
            if self.lt(i, j) {
                let t = self.v[i];
                let mut k = j;
                j = i;
                loop {
                    self.v[j] = self.v[k];
                    j = k;
                    if j == first {
                        break;
                    }
                    k -= 1;
                    if !(self.less)(&t, &self.v[k]) {
                        break;
                    }
                }
                self.v[j] = t;
            }
        }
    }

    /// Requires an element at `first - 1` that is not greater than any
    /// element of the range.
    fn insertion_sort_unguarded(&mut self, first: usize, last: usize) {
        if first == last {
            return;
        }
        for i in first + 1..last {
            let mut j = i - 1;
            if self.lt(i, j) {
                let t = self.v[i];
                let mut k = j;
                j = i;
                loop {
                    self.v[j] = self.v[k];
                    j = k;
                    k -= 1;
                    if !(self.less)(&t, &self.v[k]) {
                        break;
                    }
                }
                self.v[j] = t;
            }
        }
    }

    fn insertion_sort_incomplete(&mut self, first: usize, last: usize) -> bool {
        match last - first {
            0 | 1 => return true,
            2 => {
                if self.lt(last - 1, first) {
                    self.v.swap(first, last - 1);
                }
                return true;
            }
            3 => {
                self.sort3(first, first + 1, last - 1);
                return true;
            }
            4 => {
                self.sort4(first, first + 1, first + 2, last - 1);
                return true;
            }
            5 => {
                self.sort5(first, first + 1, first + 2, first + 3, last - 1);
                return true;
            }
            _ => {}
        }
        let mut j = first + 2;
        self.sort3(first, first + 1, j);
        const STOP: u32 = 8;
        let mut count = 0u32;
        let mut i = j + 1;
        while i != last {
            if self.lt(i, j) {
                let t = self.v[i];
                let mut k = j;
                j = i;
                loop {
                    self.v[j] = self.v[k];
                    j = k;
                    if j == first {
                        break;
                    }
                    k -= 1;
                    if !(self.less)(&t, &self.v[k]) {
                        break;
                    }
                }
                self.v[j] = t;
                count += 1;
                if count == STOP {
                    return i + 1 == last;
                }
            }
            j = i;
            i += 1;
        }
        true
    }

    fn partition_with_equals_on_right(&mut self, begin: usize, end: usize) -> (usize, bool) {
        let mut first = begin;
        let mut last = end;
        let pivot = self.v[first];
        loop {
            first += 1;
            if !(self.less)(&self.v[first], &pivot) {
                break;
            }
        }
        if begin == first - 1 {
            while first < last {
                last -= 1;
                if (self.less)(&self.v[last], &pivot) {
                    break;
                }
            }
        } else {
            loop {
                last -= 1;
                if (self.less)(&self.v[last], &pivot) {
                    break;
                }
            }
        }
        let already_partitioned = first >= last;
        while first < last {
            self.v.swap(first, last);
            loop {
                first += 1;
                if !(self.less)(&self.v[first], &pivot) {
                    break;
                }
            }
            loop {
                last -= 1;
                if (self.less)(&self.v[last], &pivot) {
                    break;
                }
            }
        }
        let pivot_pos = first - 1;
        if begin != pivot_pos {
            self.v[begin] = self.v[pivot_pos];
        }
        self.v[pivot_pos] = pivot;
        (pivot_pos, already_partitioned)
    }

    fn partition_with_equals_on_left(&mut self, begin: usize, end: usize) -> usize {
        let mut first = begin;
        let mut last = end;
        let pivot = self.v[first];
        if (self.less)(&pivot, &self.v[last - 1]) {
            loop {
                first += 1;
                if (self.less)(&pivot, &self.v[first]) {
                    break;
                }
            }
        } else {
            loop {
                first += 1;
                if !(first < last && !(self.less)(&pivot, &self.v[first])) {
                    break;
                }
            }
        }
        if first < last {
            loop {
                last -= 1;
                if !(self.less)(&pivot, &self.v[last]) {
                    break;
                }
            }
        }
        while first < last {
            self.v.swap(first, last);
            loop {
                first += 1;
                if (self.less)(&pivot, &self.v[first]) {
                    break;
                }
            }
            loop {
                last -= 1;
                if !(self.less)(&pivot, &self.v[last]) {
                    break;
                }
            }
        }
        let pivot_pos = first - 1;
        if begin != pivot_pos {
            self.v[begin] = self.v[pivot_pos];
        }
        self.v[pivot_pos] = pivot;
        first
    }

    // libc++ heap helpers on the subrange starting at `base`.
    fn sift_down(&mut self, base: usize, len: usize, mut start: usize) {
        if len < 2 || (len - 2) / 2 < start {
            return;
        }
        let mut child = 2 * start + 1;
        if child + 1 < len && self.lt(base + child, base + child + 1) {
            child += 1;
        }
        if self.lt(base + child, base + start) {
            return;
        }
        let top = self.v[base + start];
        loop {
            self.v[base + start] = self.v[base + child];
            start = child;
            if (len - 2) / 2 < child {
                break;
            }
            child = 2 * child + 1;
            if child + 1 < len && self.lt(base + child, base + child + 1) {
                child += 1;
            }
            if (self.less)(&self.v[base + child], &top) {
                break;
            }
        }
        self.v[base + start] = top;
    }

    fn floyd_sift_down(&mut self, base: usize, len: usize) -> usize {
        let mut hole = 0usize;
        let mut child_i = 0usize;
        let mut child = 0usize;
        loop {
            child_i += child + 1;
            child = 2 * child + 1;
            if child + 1 < len && self.lt(base + child_i, base + child_i + 1) {
                child_i += 1;
                child += 1;
            }
            self.v[base + hole] = self.v[base + child_i];
            hole = child_i;
            if child > (len - 2) / 2 {
                return hole;
            }
        }
    }

    /// `__sift_up(first, first + len, comp, len)`.
    fn sift_up(&mut self, base: usize, len: usize) {
        if len > 1 {
            let mut l = (len - 2) / 2;
            let mut ptr = l;
            let mut last = len - 1;
            if self.lt(base + ptr, base + last) {
                let t = self.v[base + last];
                loop {
                    self.v[base + last] = self.v[base + ptr];
                    last = ptr;
                    if l == 0 {
                        break;
                    }
                    l = (l - 1) / 2;
                    ptr = l;
                    if !(self.less)(&self.v[base + ptr], &t) {
                        break;
                    }
                }
                self.v[base + last] = t;
            }
        }
    }

    /// `__partial_sort(first, last, last)`: make_heap then sort_heap.
    fn heap_sort(&mut self, first: usize, last: usize) {
        let n = last - first;
        if n > 1 {
            let mut start = (n - 2) / 2;
            loop {
                self.sift_down(first, n, start);
                if start == 0 {
                    break;
                }
                start -= 1;
            }
        }
        let mut len = n;
        while len > 1 {
            let top = self.v[first];
            let hole = self.floyd_sift_down(first, len);
            let back = len - 1;
            if hole == back {
                self.v[first + hole] = top;
            } else {
                self.v[first + hole] = self.v[first + back];
                self.v[first + back] = top;
                self.sift_up(first, hole + 1);
            }
            len -= 1;
        }
    }

    fn introsort(
        &mut self,
        mut first: usize,
        mut last: usize,
        mut depth: isize,
        mut leftmost: bool,
    ) {
        loop {
            let len = last - first;
            match len {
                0 | 1 => return,
                2 => {
                    if self.lt(last - 1, first) {
                        self.v.swap(first, last - 1);
                    }
                    return;
                }
                3 => {
                    self.sort3(first, first + 1, last - 1);
                    return;
                }
                4 => {
                    self.sort4(first, first + 1, first + 2, last - 1);
                    return;
                }
                5 => {
                    self.sort5(first, first + 1, first + 2, first + 3, last - 1);
                    return;
                }
                _ => {}
            }
            if len < LIMIT {
                if leftmost {
                    self.insertion_sort(first, last);
                } else {
                    self.insertion_sort_unguarded(first, last);
                }
                return;
            }
            if depth == 0 {
                self.heap_sort(first, last);
                return;
            }
            depth -= 1;
            let half = len / 2;
            if len > NINTHER_THRESHOLD {
                self.sort3(first, first + half, last - 1);
                self.sort3(first + 1, first + (half - 1), last - 2);
                self.sort3(first + 2, first + (half + 1), last - 3);
                self.sort3(first + (half - 1), first + half, first + (half + 1));
                self.v.swap(first, first + half);
            } else {
                self.sort3(first + half, first, last - 1);
            }
            if !leftmost && !self.lt(first - 1, first) {
                first = self.partition_with_equals_on_left(first, last);
                continue;
            }
            let (i, partitioned) = self.partition_with_equals_on_right(first, last);
            if partitioned {
                let fs = self.insertion_sort_incomplete(first, i);
                if self.insertion_sort_incomplete(i + 1, last) {
                    if fs {
                        return;
                    }
                    last = i;
                    continue;
                } else if fs {
                    first = i + 1;
                    continue;
                }
            }
            self.introsort(first, i, depth, leftmost);
            leftmost = false;
            first = i + 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Upstream arm64 `Aligner::backtrace` on the round 10 R10-RR-1 tandem
    /// repeat: node rel_scores in node order, and the order libc++'s
    /// `std::sort(top_nodes, cmp_rel_score)` produced (instrumented
    /// upstream build).
    #[test]
    fn matches_upstream_libcxx_tie_order_on_chaining_nodes() {
        let mut scores = vec![13116, 13712, 14308, 14904, 15500, 16096, 16692, 17288];
        scores.extend(std::iter::repeat(17884).take(71)); // nodes 8..=78
        scores.extend([17284, 16688, 16092, 15496, 14900, 14304, 13708, 13112]);
        assert_eq!(scores.len(), 87);
        let mut idx: Vec<usize> = (0..scores.len()).collect();
        sort_by(&mut idx, |&a, &b| scores[a] > scores[b]);
        let mut expected: Vec<usize> = vec![8, 9, 10, 11, 12, 75];
        expected.extend(14..=50);
        expected.extend([13, 78, 77, 76]);
        expected.extend(51..=74);
        expected.extend([7, 79, 6, 80, 5, 81, 4, 82, 3, 83, 2, 84, 1, 85, 0, 86]);
        assert_eq!(idx, expected);
    }

    #[test]
    fn sorts_like_a_sort() {
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        for n in [0usize, 1, 2, 3, 5, 6, 23, 24, 25, 127, 128, 129, 500, 3000] {
            for modulo in [1u64, 3, 50, u64::MAX] {
                let mut v: Vec<(u64, usize)> = (0..n)
                    .map(|i| {
                        state ^= state << 13;
                        state ^= state >> 7;
                        state ^= state << 17;
                        (
                            if modulo == u64::MAX {
                                state
                            } else {
                                state % modulo
                            },
                            i,
                        )
                    })
                    .collect();
                let mut want = v.clone();
                sort_by(&mut v, |a, b| a.0 < b.0);
                want.sort_by_key(|x| x.0);
                assert_eq!(
                    v.iter().map(|x| x.0).collect::<Vec<_>>(),
                    want.iter().map(|x| x.0).collect::<Vec<_>>()
                );
                let mut ids: Vec<usize> = v.iter().map(|x| x.1).collect();
                ids.sort_unstable();
                assert_eq!(ids, (0..n).collect::<Vec<_>>());
            }
        }
    }

    #[test]
    fn heap_fallback_sorts() {
        // Force the depth-0 path directly.
        let mut v: Vec<i32> = (0..300).map(|i| (i * 7919) % 301).collect();
        let len = v.len();
        let mut s = Sorter {
            v: &mut v,
            less: |a: &i32, b: &i32| a < b,
        };
        s.introsort(0, len, 0, true);
        let mut want: Vec<i32> = (0..300).map(|i| (i * 7919) % 301).collect();
        want.sort();
        assert_eq!(v, want);
    }
}
