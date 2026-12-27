use std::cmp::Ordering;
use std::collections::BTreeSet;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use crate::util::data_structures::{DoubleArray, FlatIndex};
use crate::util::hash::murmur_hash_u64;
use crate::util::io::{
    Compressor, InputFile, IoError, IoErrorOwner, IoResult, TempFile, TempFileData,
};

pub mod greedy_vertex_cover;
pub mod libcxx_sort;
pub mod source_sort;

pub use greedy_vertex_cover::{
    greedy_vertex_cover, make_cluster_cc, make_cluster_gvc, neighbor_count, neighbor_count2,
    neighbor_count_with_member_counts, Entry,
};

pub const MAX_SHAPE_LEN: usize = 19;
pub const JOIN_SPLIT_SIZE: usize = 100_000;
pub const JOIN_SPLIT_KEY_LEN: u32 = 17;
pub const JOIN_HT_FACTOR: f64 = 1.3;
pub const HASH_JOIN_SWAP: bool = false;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Edge<Int> {
    pub node1: Int,
    pub node2: Int,
    pub weight: f64,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct RelPtr {
    pub r: u32,
    pub s: u32,
}

impl RelPtr {
    pub fn new(r: u32) -> Self {
        Self { r, s: 0 }
    }
}

impl From<RelPtr> for u32 {
    fn from(value: RelPtr) -> Self {
        value.r
    }
}

pub trait AlgoInt:
    Copy
    + Ord
    + Default
    + From<u8>
    + TryFrom<usize>
    + TryInto<usize>
    + std::ops::Add<Output = Self>
    + std::fmt::Debug
    + FlatIndex
where
    <Self as TryFrom<usize>>::Error: std::fmt::Debug,
    <Self as TryInto<usize>>::Error: std::fmt::Debug,
{
    const NIL: Self;
}

impl AlgoInt for u32 {
    const NIL: Self = u32::MAX;
}

impl AlgoInt for u64 {
    const NIL: Self = u64::MAX;
}

impl AlgoInt for usize {
    const NIL: Self = usize::MAX;
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PatternMatcher {
    min_len: u32,
    suffix_mask: u32,
    table: Vec<u8>,
}

impl PatternMatcher {
    pub const SIZE: usize = 1usize << MAX_SHAPE_LEN;

    pub fn new(patterns: &[u32]) -> Self {
        let mut matcher = Self {
            min_len: 32,
            suffix_mask: 0,
            table: vec![0],
        };
        for &pattern in patterns {
            matcher.add_pattern(pattern);
        }
        matcher
    }

    /// Add a shape to this matcher while preserving the lookup table for the
    /// existing prefix. DIAMOND's left-most filter accumulates shape patterns,
    /// so this avoids rebuilding every earlier prefix from scratch.
    pub fn add_pattern(&mut self, pattern: u32) {
        assert!(pattern != 0);
        let len = u32::BITS - pattern.leading_zeros();
        assert!(len as usize <= MAX_SHAPE_LEN);
        self.min_len = self.min_len.min(len);

        let table_len = (1usize << len).max(self.table.len());
        let old_len = self.table.len();
        if table_len > old_len {
            self.table.resize(table_len, 0);
            for suffix in old_len..table_len {
                self.table[suffix] = self.table[suffix % old_len];
            }
            self.suffix_mask = (table_len - 1) as u32;
        }
        for suffix in 0..table_len {
            if (suffix as u32 & pattern) == pattern {
                self.table[suffix] = 1;
            }
        }
    }

    #[inline(always)]
    pub fn hit(&self, h: u32, len: u32) -> u32 {
        if len < self.min_len {
            return 0;
        }

        // This mirrors upstream PatternMatcher: one suffix-table lookup for
        // every possible start, independent of the number of accumulated
        // shapes. Bit i denotes a match starting at bit i of h.
        let mut r = 0u32;
        let end = len - self.min_len + 1;
        let mut suffix = h;
        for i in 0..end {
            let index = (suffix & self.suffix_mask) as usize;
            // SAFETY: `table` always has a power-of-two length and the private
            // `suffix_mask` invariant is exactly `table.len() - 1`.
            let matched = unsafe { *self.table.get_unchecked(index) };
            r |= u32::from(matched) << i;
            suffix >>= 1;
        }
        r
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct JoinArrayIterator<'a, T> {
    data: &'a [T],
    ptr: usize,
    end: usize,
}

impl<'a, T> JoinArrayIterator<'a, T>
where
    T: Copy + Into<usize> + PartialEq + From<u8>,
{
    pub fn new(data: &'a [T]) -> Self {
        Self {
            data,
            ptr: 0,
            end: data.len(),
        }
    }

    pub fn range(&self) -> &[T] {
        let n = self.data[self.ptr].into();
        &self.data[self.ptr + 1..self.ptr + 1 + n]
    }

    pub fn increment(&mut self) -> &mut Self {
        self.ptr += self.data[self.ptr].into() + 1;
        while self.ptr < self.end && self.data[self.ptr] == T::from(0) {
            self.ptr += self.data[self.ptr + 1].into() + 1;
        }
        self
    }

    pub fn good(&self) -> bool {
        self.ptr < self.end
    }
}

#[derive(Debug, PartialEq, Eq)]
pub struct JoinArrayIteratorMut<'a, T> {
    data: &'a mut [T],
    ptr: usize,
    end: usize,
}

impl<'a, T> JoinArrayIteratorMut<'a, T>
where
    T: Copy + Into<usize> + PartialEq + From<u8>,
{
    pub fn new(data: &'a mut [T]) -> Self {
        let end = data.len();
        Self { data, ptr: 0, end }
    }

    pub fn range(&self) -> &[T] {
        let n = self.data[self.ptr].into();
        &self.data[self.ptr + 1..self.ptr + 1 + n]
    }

    pub fn increment(&mut self) -> &mut Self {
        self.ptr += self.data[self.ptr].into() + 1;
        while self.ptr < self.end && self.data[self.ptr] == T::from(0) {
            self.ptr += self.data[self.ptr + 1].into() + 1;
        }
        self
    }

    pub fn good(&self) -> bool {
        self.ptr < self.end
    }

    pub fn erase(&mut self) {
        self.data[self.ptr + 1] = self.data[self.ptr];
        self.data[self.ptr] = T::from(0);
    }
}

#[derive(Clone)]
pub struct TransformIterator<'a, T, F> {
    data: &'a [T],
    index: isize,
    f: F,
}

impl<'a, T, F, R> TransformIterator<'a, T, F>
where
    F: Copy + Fn(&T) -> R,
{
    pub fn new(data: &'a [T], f: F) -> Self {
        Self { data, index: 0, f }
    }

    pub fn get(&self) -> R {
        (self.f)(&self.data[self.index as usize])
    }

    pub fn increment(&mut self) -> &mut Self {
        self.index += 1;
        self
    }

    pub fn decrement(&mut self) -> &mut Self {
        self.index -= 1;
        self
    }

    pub fn add(&self, n: isize) -> Self {
        Self {
            data: self.data,
            index: self.index + n,
            f: self.f,
        }
    }

    pub fn distance(&self, it: &Self) -> isize {
        self.index - it.index
    }

    pub fn not_equal(&self, it: &Self) -> bool {
        self.index != it.index
    }
}

pub fn transform<T, F, R>(data: &[T], f: F) -> TransformIterator<'_, T, F>
where
    F: Copy + Fn(&T) -> R,
{
    TransformIterator::new(data, f)
}

pub fn join_sorted_lists<T1, T2, K1, K2, V, R>(
    a: &[T1],
    b: &[T2],
    key1: K1,
    key2: K2,
    value: V,
) -> Result<Vec<R>, String>
where
    K1: Copy + Fn(&T1) -> String,
    K2: Copy + Fn(&T2) -> String,
    V: Copy + Fn(&T1, &T2) -> R,
{
    let mut out = Vec::new();
    let mut i = 0usize;
    let mut j = 0usize;
    while i < a.len() && j < b.len() {
        let ka = key1(&a[i]);
        let kb = key2(&b[j]);
        if ka < kb {
            i += 1;
        } else if kb < ka {
            j += 1;
        } else {
            out.push(value(&a[i], &b[j]));
            i += 1;
            if i == a.len() {
                break;
            }
            if key2(&b[j]) == key1(&a[i]) {
                continue;
            }
            j += 1;
            if j == b.len() {
                break;
            }
            if ka == key2(&b[j]) {
                return Err(format!("Duplicate keys: {}", ka));
            }
        }
    }
    Ok(out)
}

pub fn merge_keys<T, K, V, KeyType, ValueType>(
    items: &[T],
    key: K,
    value: V,
    begin: KeyType,
    count: usize,
) -> Vec<(KeyType, BTreeSet<ValueType>)>
where
    K: Copy + Fn(&T) -> KeyType,
    V: Copy + Fn(&T) -> ValueType,
    KeyType: Copy + Ord + std::ops::AddAssign<i32>,
    ValueType: Ord,
{
    let mut out = Vec::new();
    let mut current = begin;
    let mut i = 0usize;
    for _ in 0..count {
        let mut set = BTreeSet::new();
        while i < items.len() && key(&items[i]) == current {
            set.insert(value(&items[i]));
            i += 1;
        }
        out.push((current, set));
        current += 1;
    }
    out
}

pub fn first<T1: Copy, T2>(p: &(T1, T2)) -> T1 {
    p.0
}

pub fn second<T1, T2: Copy>(p: &(T1, T2)) -> T2 {
    p.1
}

#[derive(Debug, Clone, PartialEq)]
pub struct HyperLogLog {
    p: i32,
    m: i32,
    registers: Vec<u8>,
    alpha: f64,
}

impl HyperLogLog {
    pub fn new(precision: i32) -> Result<Self, &'static str> {
        if !(4..=20).contains(&precision) {
            return Err("Precision must be between 4 and 20");
        }
        let m = 1 << precision;
        let mut hll = Self {
            p: precision,
            m,
            registers: vec![0; m as usize],
            alpha: 0.0,
        };
        hll.compute_alpha();
        Ok(hll)
    }

    pub fn with_default_precision() -> Self {
        Self::new(10).expect("valid default precision")
    }

    pub fn add(&mut self, x: i64) {
        let hash = murmur_hash_u64(x as u64);
        self.process_hash(hash);
    }

    pub fn estimate(&self) -> i64 {
        let mut sum = 0.0;
        let mut zeros = 0;
        let mut all_zero = true;

        for &r in &self.registers {
            sum += 1.0 / ((1u64 << r) as f64);
            if r != 0 {
                all_zero = false;
            }
            if r == 0 {
                zeros += 1;
            }
        }

        if all_zero {
            return 0;
        }

        let z = 1.0 / sum;
        let mut e = self.alpha * self.m as f64 * self.m as f64 * z;

        if e <= 2.5 * self.m as f64 && zeros > 0 {
            e = self.m as f64 * ((self.m as f64) / zeros as f64).ln();
        }

        e.round() as i64
    }

    pub fn merge(&mut self, other: &HyperLogLog) -> Result<(), &'static str> {
        if self.p != other.p {
            return Err("Precision must match for merging");
        }
        for i in 0..self.m as usize {
            if self.registers[i] < other.registers[i] {
                self.registers[i] = other.registers[i];
            }
        }
        Ok(())
    }

    fn compute_alpha(&mut self) {
        self.alpha = if self.m == 16 {
            0.673
        } else if self.m == 32 {
            0.697
        } else if self.m == 64 {
            0.709
        } else {
            0.7213 / (1.0 + 1.079 / self.m as f64)
        };
    }

    fn process_hash(&mut self, hash: u64) {
        let index = (hash >> (64 - self.p)) as u32;
        let w = hash & ((1u64 << (64 - self.p)) - 1);
        let rho_val = if w == 0 {
            (64 - self.p + 1) as u8
        } else {
            (w.leading_zeros() as i32 - self.p + 1) as u8
        };
        if self.registers[index as usize] < rho_val {
            self.registers[index as usize] = rho_val;
        }
    }
}

impl<Int> Edge<Int> {
    pub fn new(node1: Int, node2: Int, weight: f64) -> Self {
        Self {
            node1,
            node2,
            weight,
        }
    }
}

impl<Int: Ord> Eq for Edge<Int> {}

impl<Int: Ord> PartialOrd for Edge<Int> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<Int: Ord> Ord for Edge<Int> {
    fn cmp(&self, other: &Self) -> Ordering {
        self.node1
            .cmp(&other.node1)
            .then_with(|| self.node2.cmp(&other.node2))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Partition {
    pub parts: usize,
    items: usize,
    size: usize,
    remainder: usize,
}

impl Partition {
    pub fn new(items: usize, parts: usize) -> Self {
        let parts = parts.min(items);
        let (size, remainder) = if parts > 0 {
            (items / parts, items % parts)
        } else {
            (0, 0)
        };
        Self {
            parts,
            items,
            size,
            remainder,
        }
    }

    pub fn begin(&self, i: usize) -> usize {
        let b = i.min(self.remainder);
        b * (self.size + 1) + (i - b) * self.size
    }

    pub fn end(&self, i: usize) -> usize {
        self.begin(i) + self.size(i)
    }

    pub fn size(&self, i: usize) -> usize {
        if i < self.remainder {
            self.size + 1
        } else {
            self.size
        }
    }

    pub fn items(&self) -> usize {
        self.items
    }
}

impl Default for Partition {
    fn default() -> Self {
        Self {
            parts: 0,
            items: 0,
            size: 0,
            remainder: 0,
        }
    }
}

pub fn batch_binary_search<T, Cmp>(q: &[T], t: &[T], out: &mut Vec<isize>, cmp: Cmp, ti: isize)
where
    Cmp: Copy + Fn(&T, &T) -> bool,
{
    let nq = q.len();
    if nq == 0 {
        return;
    }
    if nq == 1 {
        let ub = t.partition_point(|x| !cmp(&q[0], x));
        out.push(ub as isize + ti - 1);
        return;
    }

    let nt = t.len();
    if nt == 1 {
        for _ in q {
            out.push(ti);
        }
        return;
    }

    let d = nt / 2;
    let mid_t = &t[d];
    let mid_q = q.partition_point(|x| cmp(x, mid_t));
    batch_binary_search(&q[..mid_q], &t[..d], out, cmp, ti);
    batch_binary_search(&q[mid_q..], &t[d..], out, cmp, ti + d as isize);
}

pub fn write_varuint32(x: u32, out: &mut Vec<u8>) {
    if x < 1 << 7 {
        out.push((x << 1 | 1) as u8);
    } else if x < 1 << 14 {
        out.extend_from_slice(&((x << 2 | 2) as u16).to_le_bytes());
    } else if x < 1 << 21 {
        out.push(((x & 31) << 3 | 4) as u8);
        out.extend_from_slice(&((x >> 5) as u16).to_le_bytes());
    } else if x < 1 << 28 {
        out.extend_from_slice(&(x << 4 | 8).to_le_bytes());
    } else {
        out.push(((x & 7) << 5 | 16) as u8);
        out.extend_from_slice(&(x >> 3).to_le_bytes());
    }
}

pub fn read_varuint32(ptr: &[u8]) -> Result<(u32, usize), String> {
    if ptr.is_empty() {
        return Err("Format error: Invalid varint encoding.".to_string());
    }
    let b0 = ptr[0];
    let c = b0.trailing_zeros();
    match c {
        0 => Ok(((b0 >> 1) as u32, 1)),
        1 => {
            if ptr.len() < 2 {
                return Err("Format error: Invalid varint encoding.".to_string());
            }
            Ok((((ptr[1] as u32) << 6) | ((b0 as u32) >> 2), 2))
        }
        2 => {
            if ptr.len() < 3 {
                return Err("Format error: Invalid varint encoding.".to_string());
            }
            let b2 = u16::from_le_bytes([ptr[1], ptr[2]]) as u32;
            Ok(((b2 << 5) | ((b0 as u32) >> 3), 3))
        }
        3 => {
            if ptr.len() < 4 {
                return Err("Format error: Invalid varint encoding.".to_string());
            }
            let b2 = u16::from_le_bytes([ptr[2], ptr[3]]) as u32;
            Ok(((b2 << 12) | ((ptr[1] as u32) << 4) | ((b0 as u32) >> 4), 4))
        }
        4 => {
            if ptr.len() < 5 {
                return Err("Format error: Invalid varint encoding.".to_string());
            }
            let b3 = u32::from_le_bytes([ptr[1], ptr[2], ptr[3], ptr[4]]);
            Ok(((b3 << 3) | ((b0 as u32) >> 5), 5))
        }
        _ => Err("Format error: Invalid varint encoding.".to_string()),
    }
}

pub fn merge_capped<T: Ord + Copy>(i: &[T], j: &[T], cap: usize, out: &mut Vec<T>) -> usize {
    let m = cap as isize;
    let mut n = 0isize;
    let mut count = 0usize;
    let mut i0 = 0usize;
    let mut j0 = 0usize;

    while n < m {
        if i0 == i.len() {
            let d = ((m - n) as usize).min(j.len() - j0);
            out.extend_from_slice(&j[j0..j0 + d]);
            return count + d;
        }
        if j0 == j.len() {
            let d = ((m - n) as usize).min(i.len() - i0);
            out.extend_from_slice(&i[i0..i0 + d]);
            return count;
        }
        if i[i0] < j[j0] {
            out.push(i[i0]);
            i0 += 1;
        } else {
            out.push(j[j0]);
            j0 += 1;
            count += 1;
        }
        n += 1;
    }
    count
}

pub fn sort_by_value<T>(slice: &[T], _threads: i32) -> Vec<(T, i64)>
where
    T: Copy + Ord,
{
    let mut out = Vec::with_capacity(slice.len());
    for (i, &value) in slice.iter().enumerate() {
        out.push((value, i as i64));
    }
    out.sort();
    out
}

pub fn insertion_sort_by<T, Compare>(slice: &mut [T], comp: Compare)
where
    T: Clone,
    Compare: Copy + Fn(&T, &T) -> bool,
{
    let n = slice.len();
    if n < 2 {
        return;
    }

    let mut min_it = 0usize;
    for it in 1..n {
        if comp(&slice[it], &slice[min_it]) {
            min_it = it;
        }
    }
    if min_it != 0 {
        slice.swap(0, min_it);
    }

    for i in 1..n {
        let val = slice[i].clone();
        let mut j = i;
        while comp(&val, &slice[j - 1]) {
            slice[j] = slice[j - 1].clone();
            j -= 1;
        }
        slice[j] = val;
    }
}

pub fn insertion_sort<T>(slice: &mut [T])
where
    T: Clone + Ord,
{
    insertion_sort_by(slice, |a, b| a < b);
}

pub fn merge_sort_by<T, Compare>(slice: &mut [T], n_threads: u32, cmp: Compare, level: u32)
where
    T: Clone,
    Compare: Copy + Fn(&T, &T) -> bool,
{
    let diff = slice.len();
    if diff <= 1 {
        return;
    }

    if (1u32 << level) >= n_threads {
        slice.sort_by(|a, b| {
            if cmp(a, b) {
                Ordering::Less
            } else if cmp(b, a) {
                Ordering::Greater
            } else {
                Ordering::Equal
            }
        });
        return;
    }

    let mid = diff / 2;
    merge_sort_by(&mut slice[..mid], n_threads, cmp, level + 1);
    merge_sort_by(&mut slice[mid..], n_threads, cmp, level + 1);

    let left = slice[..mid].to_vec();
    let right = slice[mid..].to_vec();
    let mut i = 0usize;
    let mut j = 0usize;
    let mut k = 0usize;
    while i < left.len() && j < right.len() {
        if cmp(&right[j], &left[i]) {
            slice[k] = right[j].clone();
            j += 1;
        } else {
            slice[k] = left[i].clone();
            i += 1;
        }
        k += 1;
    }
    while i < left.len() {
        slice[k] = left[i].clone();
        i += 1;
        k += 1;
    }
    while j < right.len() {
        slice[k] = right[j].clone();
        j += 1;
        k += 1;
    }
}

pub fn merge_sort<T>(slice: &mut [T], n_threads: u32)
where
    T: Clone + Ord,
{
    merge_sort_by(slice, n_threads, |a, b| a < b, 0);
}

pub fn partition_table<T, Key, F>(slice: &[T], n: usize, key: F) -> Vec<usize>
where
    Key: Eq,
    F: Copy + Fn(&T) -> Key,
{
    let mut v = Vec::new();
    let count = slice.len();
    if count == 0 {
        return v;
    }
    let p = Partition::new(count, n);
    v.reserve(p.parts);
    let mut e = 0usize;
    v.push(e);
    for i in 0..p.parts {
        let mut it = p.end(i);
        if it <= e {
            continue;
        }
        let k = key(&slice[it - 1]);
        while it < slice.len() && key(&slice[it]) == k {
            it += 1;
        }
        v.push(it);
        e = it;
    }
    v
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Relation<'a, T> {
    pub data: &'a [T],
    pub n: usize,
}

impl<'a, T> Relation<'a, T> {
    pub fn new(data: &'a [T], n: usize) -> Self {
        Self {
            data: &data[..n],
            n,
        }
    }

    pub fn end(&self) -> &'a [T] {
        &self.data[self.n..]
    }

    pub fn part(&self, begin: usize, n: usize) -> Self {
        Relation::new(&self.data[begin..], n)
    }
}

impl<T> std::ops::Index<usize> for Relation<'_, T> {
    type Output = T;

    fn index(&self, i: usize) -> &Self::Output {
        &self.data[i]
    }
}

pub trait HashJoinValue: Copy {
    fn write_ne_bytes(self, out: &mut Vec<u8>);
}

macro_rules! impl_hash_join_value {
    ($($t:ty),* $(,)?) => {
        $(
            impl HashJoinValue for $t {
                fn write_ne_bytes(self, out: &mut Vec<u8>) {
                    out.extend_from_slice(&self.to_ne_bytes());
                }
            }
        )*
    };
}

impl_hash_join_value!(u8, i8, u16, i16, u32, i32, u64, i64, usize, isize);

pub trait HashJoinRecord: Copy {
    type Key: Copy + Ord + From<u8> + TryFrom<usize> + TryInto<usize>;
    type Value: HashJoinValue;

    fn key(&self) -> Self::Key;
    fn value(&self) -> Self::Value;
}

/// Controls shared by Source's recursive radix/hash seed join.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HashJoinConfig {
    pub split_size: usize,
    pub split_key_len: u32,
    pub radix_bits: u32,
    pub ht_factor: f64,
    pub swap: bool,
    pub radix_cluster_buffered: bool,
}
impl Default for HashJoinConfig {
    fn default() -> Self {
        Self {
            split_size: JOIN_SPLIT_SIZE,
            split_key_len: JOIN_SPLIT_KEY_LEN,
            radix_bits: 8,
            ht_factor: JOIN_HT_FACTOR,
            swap: HASH_JOIN_SWAP,
            radix_cluster_buffered: false,
        }
    }
}

// Build group headers once, then scatter in input order, as Source does after
// replacing each key with its table slot. Values may have a packed wire size
// (PackedLoc is five bytes), which is independent of Rust's size_of::<Value>().
fn scatter_join<V: HashJoinValue>(
    table: &mut [RelPtr],
    r: impl Iterator<Item = (usize, V)>,
    s: impl Iterator<Item = (usize, V)>,
    dst_r: &mut DoubleArray,
    dst_s: &mut DoubleArray,
) {
    let mut encoded = Vec::new();
    let mut rows_r = r.peekable();
    let mut rows_s = s.peekable();
    let width = rows_r
        .peek()
        .or_else(|| rows_s.peek())
        .map(|(_, v)| {
            v.write_ne_bytes(&mut encoded);
            encoded.len()
        })
        .unwrap_or(0);
    let mut data_r = Vec::new();
    let mut data_s = Vec::new();
    for ptr in table.iter_mut() {
        if ptr.s == 0 {
            continue;
        }
        let nr = ptr.r as usize;
        let ns = ptr.s as usize;
        data_r.extend_from_slice(&ptr.r.to_ne_bytes());
        data_s.extend_from_slice(&ptr.s.to_ne_bytes());
        ptr.r =
            u32::try_from(data_r.len()).expect("Source join output exceeds unsigned byte offsets");
        ptr.s =
            u32::try_from(data_s.len()).expect("Source join output exceeds unsigned byte offsets");
        data_r.resize(
            data_r
                .len()
                .checked_add(nr.checked_mul(width).expect("join size overflow"))
                .expect("join size overflow"),
            0,
        );
        data_s.resize(
            data_s
                .len()
                .checked_add(ns.checked_mul(width).expect("join size overflow"))
                .expect("join size overflow"),
            0,
        );
    }
    for (slot, value) in rows_r {
        if table[slot].s == 0 {
            continue;
        }
        encoded.clear();
        value.write_ne_bytes(&mut encoded);
        assert_eq!(
            encoded.len(),
            width,
            "HashJoinValue must have a fixed encoded width"
        );
        let offset = table[slot].r as usize;
        data_r[offset..offset + width].copy_from_slice(&encoded);
        table[slot].r = table[slot]
            .r
            .checked_add(width as u32)
            .expect("join offset overflow");
    }
    for (slot, value) in rows_s {
        encoded.clear();
        value.write_ne_bytes(&mut encoded);
        assert_eq!(
            encoded.len(),
            width,
            "HashJoinValue must have a fixed encoded width"
        );
        let offset = table[slot].s as usize;
        data_s[offset..offset + width].copy_from_slice(&encoded);
        table[slot].s = table[slot]
            .s
            .checked_add(width as u32)
            .expect("join offset overflow");
    }
    let nr = data_r.len();
    let ns = data_s.len();
    *dst_r = DoubleArray::from_bytes(data_r, nr);
    *dst_s = DoubleArray::from_bytes(data_s, ns);
}

pub fn hash_table_join<T>(
    r: Relation<'_, T>,
    s: Relation<'_, T>,
    shift: u32,
    dst_r: &mut DoubleArray,
    dst_s: &mut DoubleArray,
) where
    T: HashJoinRecord,
    T::Key: RadixKey,
    <T::Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <T::Key as TryInto<usize>>::Error: std::fmt::Debug,
{
    hash_table_join_with_config(r, s, shift, dst_r, dst_s, &HashJoinConfig::default())
        .expect("hash table join failed");
}

fn hash_table_join_with_config<T>(
    r: Relation<'_, T>,
    s: Relation<'_, T>,
    shift: u32,
    dst_r: &mut DoubleArray,
    dst_s: &mut DoubleArray,
    config: &HashJoinConfig,
) -> Result<(), String>
where
    T: HashJoinRecord,
    T::Key: RadixKey,
    <T::Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <T::Key as TryInto<usize>>::Error: std::fmt::Debug,
{
    if r.n == 0 || s.n == 0 {
        return Ok(());
    }
    let n = join_table_size(r.n, config.ht_factor)?;
    let key = ExtractBits::new(
        T::Key::try_from(n).map_err(|_| "Source join table exceeds seed key width".to_string())?,
        shift,
    );
    let mut table = vec![(T::Key::from(0), RelPtr::default()); n];
    let mut r_slots = Vec::with_capacity(r.n);
    for item in r.data {
        let item_key = item.key();
        let mut p = key.get(item_key).try_into().unwrap();
        let mut wrapped = false;
        loop {
            // C++ HashTable uses ExtractBits only to choose the initial
            // bucket; Entry::key retains and compares the complete seed key.
            // Storing the extracted bucket here merged unrelated 32-bit keys
            // that collided in the same table slot.
            if table[p].0 == item_key || table[p].1 == RelPtr::default() {
                table[p].0 = item_key;
                table[p].1.r += 1;
                r_slots.push(p);
                break;
            }
            p += 1;
            if p == n {
                if wrapped {
                    return Err("Hash table overflow.".into());
                }
                p = 0;
                wrapped = true;
            }
        }
    }
    let mut s_hits = Vec::new();
    for item in s.data {
        let item_key = item.key();
        let mut p = key.get(item_key).try_into().unwrap();
        let mut wrapped = false;
        loop {
            if table[p].1 == RelPtr::default() {
                break;
            }
            if table[p].0 == item_key {
                table[p].1.s += 1;
                s_hits.push((p, item.value()));
                break;
            }
            p += 1;
            if p == n {
                if wrapped {
                    return Err("Hash table overflow.".into());
                }
                p = 0;
                wrapped = true;
            }
        }
    }
    let mut pointers: Vec<_> = table.into_iter().map(|(_, ptr)| ptr).collect();
    scatter_join(
        &mut pointers,
        r_slots
            .into_iter()
            .zip(r.data.iter().map(|item| item.value())),
        s_hits.into_iter(),
        dst_r,
        dst_s,
    );
    Ok(())
}

pub fn table_join<T>(
    r: Relation<'_, T>,
    s: Relation<'_, T>,
    total_bits: u32,
    shift: u32,
    dst_r: &mut DoubleArray,
    dst_s: &mut DoubleArray,
) where
    T: HashJoinRecord,
    T::Key: RadixKey,
    <T::Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <T::Key as TryInto<usize>>::Error: std::fmt::Debug,
{
    let keys = 1usize << (total_bits - shift);
    let key = ExtractBits::new(T::Key::try_from(keys).unwrap(), shift);
    let mut table = vec![RelPtr::default(); keys];
    for item in r.data {
        let p: usize = key.get(item.key()).try_into().unwrap();
        table[p].r += 1;
    }
    let mut s_hits = Vec::new();
    for item in s.data {
        let p: usize = key.get(item.key()).try_into().unwrap();
        if table[p].r != 0 {
            table[p].s += 1;
            s_hits.push((p, item.value()));
        }
    }
    scatter_join(
        &mut table,
        r.data
            .iter()
            .map(|item| (key.get(item.key()).try_into().unwrap(), item.value())),
        s_hits.into_iter(),
        dst_r,
        dst_s,
    );
}

pub fn hash_join_into<T>(
    r: Relation<'_, T>,
    s: Relation<'_, T>,
    out_r: &mut DoubleArray,
    out_s: &mut DoubleArray,
    total_bits: u32,
    shift: u32,
) where
    T: HashJoinRecord,
    T::Key: RadixKey,
    <T::Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <T::Key as TryInto<usize>>::Error: std::fmt::Debug,
{
    let config = HashJoinConfig::default();
    hash_join_configured_into(r, s, out_r, out_s, total_bits, shift, &config)
        .expect("hash join failed");
}

fn hash_join_configured_into<T>(
    r: Relation<'_, T>,
    s: Relation<'_, T>,
    out_r: &mut DoubleArray,
    out_s: &mut DoubleArray,
    total_bits: u32,
    shift: u32,
    config: &HashJoinConfig,
) -> Result<(), String>
where
    T: HashJoinRecord,
    T::Key: RadixKey,
    <T::Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <T::Key as TryInto<usize>>::Error: std::fmt::Debug,
{
    if r.n == 0 || s.n == 0 {
        return Ok(());
    }
    if hash_join_leaf(r.data, s.data, out_r, out_s, total_bits, shift, config)? {
        return Ok(());
    }
    // The public relation is immutable. Source mutates its caller's seed arrays;
    // these two owned arenas preserve that API while reusing both at every depth.
    let mut r = r.data.to_vec();
    let mut s = s.data.to_vec();
    let mut scratch_r = r.clone();
    let mut scratch_s = s.clone();
    hash_join_recursive(
        &mut r,
        &mut s,
        &mut scratch_r,
        &mut scratch_s,
        out_r,
        out_s,
        total_bits,
        shift,
        config,
    )?;
    Ok(())
}

fn hash_join_leaf<T>(
    r: &[T],
    s: &[T],
    out_r: &mut DoubleArray,
    out_s: &mut DoubleArray,
    total_bits: u32,
    shift: u32,
    config: &HashJoinConfig,
) -> Result<bool, String>
where
    T: HashJoinRecord,
    T::Key: RadixKey,
    <T::Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <T::Key as TryInto<usize>>::Error: std::fmt::Debug,
{
    let key_bits = total_bits
        .checked_sub(shift)
        .ok_or_else(|| "Source join shift exceeds key width".to_string())?;
    if r.len() < config.split_size || key_bits < config.split_key_len {
        let mut tmp_r = DoubleArray::new();
        let mut tmp_s = DoubleArray::new();
        let table_size = join_table_size(r.len(), config.ht_factor)?;
        let rr = Relation::new(r, r.len());
        let ss = Relation::new(s, s.len());
        if (table_size as u128) < (1u128 << key_bits) {
            hash_table_join_with_config(rr, ss, shift, &mut tmp_r, &mut tmp_s, config)?;
        } else {
            table_join(rr, ss, total_bits, shift, &mut tmp_r, &mut tmp_s);
        }
        out_r.append(&tmp_r);
        out_s.append(&tmp_s);
        return Ok(true);
    }
    Ok(false)
}

fn hash_join_recursive<T>(
    r: &mut [T],
    s: &mut [T],
    scratch_r: &mut [T],
    scratch_s: &mut [T],
    out_r: &mut DoubleArray,
    out_s: &mut DoubleArray,
    total_bits: u32,
    shift: u32,
    config: &HashJoinConfig,
) -> Result<(), String>
where
    T: HashJoinRecord,
    T::Key: RadixKey,
    <T::Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <T::Key as TryInto<usize>>::Error: std::fmt::Debug,
{
    if r.is_empty() || s.is_empty() {
        return Ok(());
    }
    if hash_join_leaf(r, s, out_r, out_s, total_bits, shift, config)? {
        return Ok(());
    }
    let key_bits = total_bits
        .checked_sub(shift)
        .ok_or_else(|| "Source join shift exceeds key width".to_string())?;
    if config.radix_bits == 0 || config.radix_bits > key_bits {
        return Err(
            "Source radix join requires a positive radix width within the remaining key bits"
                .into(),
        );
    }
    let clusters = 1usize
        .checked_shl(config.radix_bits)
        .ok_or_else(|| "Source radix width exceeds address width".to_string())?;
    let mut hr = vec![0; clusters];
    let mut hs = vec![0; clusters];
    radix_cluster(
        Relation::new(r, r.len()),
        shift,
        scratch_r,
        &mut hr,
        |item: &T| item.key(),
        config.radix_bits,
        config.radix_cluster_buffered,
    );
    radix_cluster(
        Relation::new(s, s.len()),
        shift,
        scratch_s,
        &mut hs,
        |item: &T| item.key(),
        config.radix_bits,
        config.radix_cluster_buffered,
    );
    let mut rb = 0;
    let mut sb = 0;
    for cluster in 0..clusters {
        let re = hr[cluster];
        let se = hs[cluster];
        hash_join_recursive(
            &mut scratch_r[rb..re],
            &mut scratch_s[sb..se],
            &mut r[rb..re],
            &mut s[sb..se],
            out_r,
            out_s,
            total_bits,
            shift + config.radix_bits,
            config,
        )?;
        rb = re;
        sb = se;
    }
    Ok(())
}

pub fn hash_join<'a, T>(
    r: Relation<'a, T>,
    s: Relation<'a, T>,
    total_bits: u32,
) -> (DoubleArray, DoubleArray)
where
    T: HashJoinRecord,
    T::Key: RadixKey,
    <T::Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <T::Key as TryInto<usize>>::Error: std::fmt::Debug,
{
    hash_join_with_config(r, s, total_bits, &HashJoinConfig::default())
}

pub fn hash_join_with_config<'a, T>(
    r: Relation<'a, T>,
    s: Relation<'a, T>,
    total_bits: u32,
    config: &HashJoinConfig,
) -> (DoubleArray, DoubleArray)
where
    T: HashJoinRecord,
    T::Key: RadixKey,
    <T::Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <T::Key as TryInto<usize>>::Error: std::fmt::Debug,
{
    try_hash_join_with_config(r, s, total_bits, config).expect("hash join failed")
}

pub fn try_hash_join_with_config<'a, T>(
    mut r: Relation<'a, T>,
    mut s: Relation<'a, T>,
    total_bits: u32,
    config: &HashJoinConfig,
) -> Result<(DoubleArray, DoubleArray), String>
where
    T: HashJoinRecord,
    T::Key: RadixKey,
    <T::Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <T::Key as TryInto<usize>>::Error: std::fmt::Debug,
{
    let swap = config.swap && r.n > s.n;
    if swap {
        std::mem::swap(&mut r, &mut s);
    }
    let mut out_r = DoubleArray::new();
    let mut out_s = DoubleArray::new();
    hash_join_configured_into(r, s, &mut out_r, &mut out_s, total_bits, 0, config)?;
    if swap {
        Ok((out_s, out_r))
    } else {
        Ok((out_r, out_s))
    }
}

fn join_table_size(rows: usize, factor: f64) -> Result<usize, String> {
    let size = (rows as f64 * factor).ceil();
    if !size.is_finite() || size < 0.0 || size >= usize::MAX as f64 {
        return Err("Source hash join table size is outside defined conversion bounds".into());
    }
    (size as usize)
        .max(1)
        .checked_next_power_of_two()
        .ok_or_else(|| "Source hash join table size overflows address width".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ExtractBits<Key> {
    pub shift: u32,
    pub mask: Key,
}

impl<Key> ExtractBits<Key>
where
    Key: Copy + From<u8> + std::ops::Sub<Output = Key>,
{
    pub fn new(n: Key, shift: u32) -> Self {
        Self {
            shift,
            mask: n - Key::from(1),
        }
    }
}

impl<Key> ExtractBits<Key>
where
    Key: Copy + std::ops::Shr<u32, Output = Key> + std::ops::BitAnd<Output = Key>,
{
    pub fn get(&self, x: Key) -> Key {
        (x >> self.shift) & self.mask
    }
}

pub trait RadixKey:
    Copy
    + From<u8>
    + TryFrom<usize>
    + TryInto<usize>
    + std::ops::Sub<Output = Self>
    + std::ops::Shr<u32, Output = Self>
    + std::ops::BitAnd<Output = Self>
{
}

impl<T> RadixKey for T where
    T: Copy
        + From<u8>
        + TryFrom<usize>
        + TryInto<usize>
        + std::ops::Sub<Output = T>
        + std::ops::Shr<u32, Output = T>
        + std::ops::BitAnd<Output = T>
{
}

pub fn radix_cluster<T, Key, GetKey>(
    input: Relation<'_, T>,
    shift: u32,
    out: &mut [T],
    hst: &mut [usize],
    get_key: GetKey,
    radix_bits: u32,
    radix_cluster_buffered: bool,
) where
    T: Copy,
    Key: RadixKey,
    <Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <Key as TryInto<usize>>::Error: std::fmt::Debug,
    GetKey: Copy + Fn(&T) -> Key,
{
    const BUF_SIZE: usize = 8;
    let clusters = 1usize << radix_bits;
    assert!(hst.len() >= clusters);
    let radix = ExtractBits::new(Key::try_from(clusters).unwrap(), shift);

    hst[..clusters].fill(0);
    for item in input.data {
        hst[radix.get(get_key(item)).try_into().unwrap()] += 1;
    }
    let mut sum = 0usize;
    for slot in hst.iter_mut().take(clusters) {
        let c = *slot;
        *slot = sum;
        sum += c;
    }

    if radix_cluster_buffered {
        let mut buf: Vec<Vec<T>> = (0..clusters)
            .map(|_| Vec::with_capacity(BUF_SIZE))
            .collect();
        for item in input.data {
            let r: usize = radix.get(get_key(item)).try_into().unwrap();
            buf[r].push(*item);
            if buf[r].len() == BUF_SIZE {
                let begin = hst[r];
                out[begin..begin + BUF_SIZE].copy_from_slice(&buf[r]);
                hst[r] += BUF_SIZE;
                buf[r].clear();
            }
        }
        // Source deletes partial eight-record buffers here without flushing:
        // its subsequent join can read uninitialized gaps. Keep a defined,
        // complete scatter for those inputs; literal parity applies only when
        // every bucket size is divisible by eight.
        for r in 0..clusters {
            let begin = hst[r];
            out[begin..begin + buf[r].len()].copy_from_slice(&buf[r]);
            hst[r] += buf[r].len();
        }
    } else {
        for item in input.data {
            let r: usize = radix.get(get_key(item)).try_into().unwrap();
            out[hst[r]] = *item;
            hst[r] += 1;
        }
    }
}

pub fn parallel_radix_cluster_build_hst<T, Key, GetKey>(
    input: Relation<'_, T>,
    shift: u32,
    hst: &mut [usize],
    get_key: GetKey,
    radix_bits: u32,
) where
    Key: RadixKey,
    <Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <Key as TryInto<usize>>::Error: std::fmt::Debug,
    GetKey: Copy + Fn(&T) -> Key,
{
    let clusters = 1usize << radix_bits;
    let radix = ExtractBits::new(Key::try_from(clusters).unwrap(), shift);
    for item in input.data {
        hst[radix.get(get_key(item)).try_into().unwrap()] += 1;
    }
}

pub fn parallel_radix_cluster_scatter<T, Key, GetKey>(
    input: Relation<'_, T>,
    shift: u32,
    hst: &mut [usize],
    out: &mut [T],
    get_key: GetKey,
    radix_bits: u32,
) where
    T: Copy,
    Key: RadixKey,
    <Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <Key as TryInto<usize>>::Error: std::fmt::Debug,
    GetKey: Copy + Fn(&T) -> Key,
{
    let clusters = 1usize << radix_bits;
    let radix = ExtractBits::new(Key::try_from(clusters).unwrap(), shift);
    for item in input.data {
        let r: usize = radix.get(get_key(item)).try_into().unwrap();
        out[hst[r]] = *item;
        hst[r] += 1;
    }
}

pub fn parallel_radix_cluster<T, Key, GetKey>(
    input: Relation<'_, T>,
    shift: u32,
    out: &mut [T],
    thread_count: usize,
    get_key: GetKey,
    radix_bits: u32,
) where
    T: Copy,
    Key: RadixKey,
    <Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <Key as TryInto<usize>>::Error: std::fmt::Debug,
    GetKey: Copy + Fn(&T) -> Key,
{
    let clusters = 1usize << radix_bits;
    let mut hst = vec![0usize; clusters];
    let p = Partition::new(input.n, thread_count);
    let nt = p.parts;

    let mut thread_hst = Vec::with_capacity(nt);
    for i in 0..nt {
        let mut local = vec![0usize; clusters];
        parallel_radix_cluster_build_hst(
            input.part(p.begin(i), p.size(i)),
            shift,
            &mut local,
            get_key,
            radix_bits,
        );
        for j in 0..clusters {
            hst[j] += local[j];
        }
        thread_hst.push(local);
    }

    let mut sum = 0usize;
    for i in 0..clusters {
        let c = hst[i];
        hst[i] = sum;
        sum += c;

        let mut sum2 = 0usize;
        for local in thread_hst.iter_mut().take(nt) {
            let d = local[i];
            local[i] = hst[i] + sum2;
            sum2 += d;
        }
    }

    for (i, local) in thread_hst.iter_mut().enumerate().take(nt) {
        parallel_radix_cluster_scatter(
            input.part(p.begin(i), p.size(i)),
            shift,
            local,
            out,
            get_key,
            radix_bits,
        );
    }
}

pub fn radix_sort<T, Key, GetKey>(
    slice: &mut [T],
    max_key: u32,
    threads: usize,
    get_key: GetKey,
    radix_bits: u32,
) where
    T: Copy,
    Key: RadixKey,
    <Key as TryFrom<usize>>::Error: std::fmt::Debug,
    <Key as TryInto<usize>>::Error: std::fmt::Debug,
    GetKey: Copy + Fn(&T) -> Key,
{
    let n = slice.len();
    if n <= 1 {
        return;
    }
    let bit_len = if max_key == 0 {
        0
    } else {
        u32::BITS - max_key.leading_zeros()
    };
    let rounds = bit_len.div_ceil(radix_bits);
    if rounds == 0 {
        return;
    }

    let mut in_buf = slice.to_vec();
    let mut out_buf = vec![slice[0]; n];
    for i in 0..rounds {
        if threads > 1 {
            parallel_radix_cluster(
                Relation::new(&in_buf, n),
                i * radix_bits,
                &mut out_buf,
                threads,
                get_key,
                radix_bits,
            );
        } else {
            let mut hst = vec![0usize; 1usize << radix_bits];
            radix_cluster(
                Relation::new(&in_buf, n),
                i * radix_bits,
                &mut out_buf,
                &mut hst,
                get_key,
                radix_bits,
                false,
            );
        }
        std::mem::swap(&mut in_buf, &mut out_buf);
    }
    slice.copy_from_slice(&in_buf);
}

pub fn merge_sorted_files<T, I, F>(begin: impl IntoIterator<Item = I>, mut f: F)
where
    T: Ord,
    I: IntoIterator<Item = T>,
    F: FnMut(T),
{
    // Upstream's Entry comparison is `!(value < other.value)`: equal heads
    // rise on insertion. Preserve the pinned standard-library heap's push
    // and adjust operations explicitly rather than adding a stream-index tie
    // breaker, which changes clustered realignment output across blocks.
    let mut streams: Vec<_> = begin.into_iter().map(IntoIterator::into_iter).collect();
    let mut heap = Vec::new();
    fn push<T: Ord>(heap: &mut Vec<(T, usize)>, value: (T, usize)) {
        heap.push(value);
        let mut hole = heap.len() - 1;
        while hole > 0 {
            let parent = (hole - 1) / 2;
            if heap[parent].0 < heap[hole].0 {
                break;
            }
            heap.swap(parent, hole);
            hole = parent;
        }
    }
    fn pop<T: Ord>(heap: &mut Vec<(T, usize)>) -> Option<(T, usize)> {
        let last = heap.pop()?;
        if heap.is_empty() {
            return Some(last);
        }
        let out = std::mem::replace(&mut heap[0], last);
        let mut hole = 0;
        while 2 * hole + 1 < heap.len() {
            let left = 2 * hole + 1;
            let right = left + 1;
            let child = if right < heap.len() && heap[right].0 < heap[left].0 {
                right
            } else {
                left
            };
            heap.swap(hole, child);
            hole = child;
        }
        while hole > 0 {
            let parent = (hole - 1) / 2;
            if heap[parent].0 < heap[hole].0 {
                break;
            }
            heap.swap(parent, hole);
            hole = parent;
        }
        Some(out)
    }
    for (index, stream) in streams.iter_mut().enumerate() {
        if let Some(value) = stream.next() {
            push(&mut heap, (value, index));
        }
    }
    while let Some((value, index)) = pop(&mut heap) {
        f(value);
        if let Some(value) = streams[index].next() {
            push(&mut heap, (value, index));
        }
    }
}

pub fn alloc_size<T>(_x: &T) -> usize {
    std::mem::size_of::<T>()
}

pub fn alloc_size_string_u32_pair(x: &(String, u32)) -> usize {
    4 + source_string_object_size() + x.0.len()
}

// Spill thresholds use C++ object sizes, not Rust's String/tuple layouts.
// The pinned GNU ABI has pointer + size + 16-byte SSO storage; Apple's
// libc++ string has three machine words. MSVC has the same object size as
// the GNU layout on the supported 32/64-bit targets.
const fn source_string_object_size() -> usize {
    if cfg!(target_vendor = "apple") {
        3 * std::mem::size_of::<usize>()
    } else {
        16 + 2 * std::mem::size_of::<usize>()
    }
}

const fn source_string_pair_size<T>() -> usize {
    let alignment = if std::mem::align_of::<T>() > std::mem::align_of::<usize>() {
        std::mem::align_of::<T>()
    } else {
        std::mem::align_of::<usize>()
    };
    let size = source_string_object_size() + std::mem::size_of::<T>();
    size.div_ceil(alignment) * alignment
}

/// On-disk representation used by DIAMOND's `ExternalSorter`.
///
/// Integer fields use the same little-endian representation as C++
/// `Serializer::operator<<`, and strings are NUL terminated.  The trait is
/// This is public only so additional translated sorter value types can define
/// their field codec. Callers should not depend on spill-run files, which are
/// deleted as they are consumed.
pub trait ExternalSortField: Sized {
    fn external_alloc_size(&self) -> usize;
    fn write_external<W: Write>(&self, out: &mut W) -> std::io::Result<()>;
    fn read_external<R: Read>(input: &mut R, eof_allowed: bool) -> std::io::Result<Option<Self>>;
}

macro_rules! external_sort_integer {
    ($($type:ty),+ $(,)?) => {$ (
        impl ExternalSortField for $type {
            fn external_alloc_size(&self) -> usize {
                std::mem::size_of::<Self>()
            }

            fn write_external<W: Write>(&self, out: &mut W) -> std::io::Result<()> {
                out.write_all(&self.to_le_bytes())
            }

            fn read_external<R: Read>(
                input: &mut R,
                eof_allowed: bool,
            ) -> std::io::Result<Option<Self>> {
                let mut bytes = [0u8; std::mem::size_of::<Self>()];
                let mut read = 0;
                while read < bytes.len() {
                    match input.read(&mut bytes[read..])? {
                        0 if read == 0 && eof_allowed => return Ok(None),
                        0 => {
                            return Err(std::io::Error::new(
                                std::io::ErrorKind::UnexpectedEof,
                                "truncated external-sort run",
                            ));
                        }
                        n => read += n,
                    }
                }
                Ok(Some(Self::from_le_bytes(bytes)))
            }
        }
    )+ };
}

external_sort_integer!(i32, u32, i64, u64, usize);

impl ExternalSortField for String {
    fn external_alloc_size(&self) -> usize {
        source_string_object_size()
    }

    fn write_external<W: Write>(&self, out: &mut W) -> std::io::Result<()> {
        out.write_all(self.as_bytes())?;
        out.write_all(&[0])
    }

    fn read_external<R: Read>(input: &mut R, eof_allowed: bool) -> std::io::Result<Option<Self>> {
        let mut bytes = Vec::new();
        let mut byte = [0u8; 1];
        loop {
            match input.read(&mut byte)? {
                0 if bytes.is_empty() && eof_allowed => return Ok(None),
                0 => {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::UnexpectedEof,
                        "unterminated string in external-sort run",
                    ));
                }
                _ if byte[0] == 0 => {
                    return String::from_utf8(bytes).map(Some).map_err(|error| {
                        std::io::Error::new(std::io::ErrorKind::InvalidData, error)
                    });
                }
                _ => bytes.push(byte[0]),
            }
        }
    }
}

impl ExternalSortField for Vec<u8> {
    fn external_alloc_size(&self) -> usize {
        source_string_object_size()
    }

    fn write_external<W: Write>(&self, out: &mut W) -> std::io::Result<()> {
        out.write_all(self)?;
        out.write_all(&[0])
    }

    fn read_external<R: Read>(input: &mut R, eof_allowed: bool) -> std::io::Result<Option<Self>> {
        let mut bytes = Vec::new();
        let mut byte = [0u8; 1];
        loop {
            match input.read(&mut byte)? {
                0 if bytes.is_empty() && eof_allowed => return Ok(None),
                0 => {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::UnexpectedEof,
                        "unterminated string in external-sort run",
                    ));
                }
                _ if byte[0] == 0 => {
                    return Ok(Some(bytes));
                }
                _ => bytes.push(byte[0]),
            }
        }
    }
}

/// Values which can be placed in an [`ExternalSorter`].
pub trait ExternalSortValue: Sized {
    fn external_alloc_size(&self) -> usize;
    fn write_external<W: Write>(&self, out: &mut W) -> std::io::Result<()>;
    fn read_external<R: Read>(input: &mut R) -> std::io::Result<Option<Self>>;
}

impl<T: ExternalSortField> ExternalSortValue for T {
    fn external_alloc_size(&self) -> usize {
        ExternalSortField::external_alloc_size(self)
    }

    fn write_external<W: Write>(&self, out: &mut W) -> std::io::Result<()> {
        ExternalSortField::write_external(self, out)
    }

    fn read_external<R: Read>(input: &mut R) -> std::io::Result<Option<Self>> {
        ExternalSortField::read_external(input, true)
    }
}

macro_rules! external_sort_pair {
    ($first:ty, $second:ty, $alloc:expr) => {
        impl ExternalSortValue for ($first, $second) {
            fn external_alloc_size(&self) -> usize {
                ($alloc)(self)
            }

            fn write_external<W: Write>(&self, out: &mut W) -> std::io::Result<()> {
                ExternalSortField::write_external(&self.0, out)?;
                ExternalSortField::write_external(&self.1, out)
            }

            fn read_external<R: Read>(input: &mut R) -> std::io::Result<Option<Self>> {
                let Some(first) = <$first as ExternalSortField>::read_external(input, true)? else {
                    return Ok(None);
                };
                let second = <$second as ExternalSortField>::read_external(input, false)?
                    .ok_or_else(|| {
                        std::io::Error::new(
                            std::io::ErrorKind::UnexpectedEof,
                            "truncated pair in external-sort run",
                        )
                    })?;
                Ok(Some((first, second)))
            }
        }
    };
}

// These are the three concrete pair instantiations in taxonomy-enabled
// `makedb`.  Upstream's generic `alloc_size` counts only sizeof(Type) for
// them, even for the string pairs; reproduce that threshold exactly rather
// than silently choosing a different spill boundary.
external_sort_pair!(String, u64, |_: &(String, u64)| source_string_pair_size::<
    u64,
>());
external_sort_pair!(String, i32, |_: &(String, i32)| source_string_pair_size::<
    i32,
>());
external_sort_pair!(
    Vec<u8>,
    u64,
    |_: &(Vec<u8>, u64)| source_string_pair_size::<u64>()
);
external_sort_pair!(
    Vec<u8>,
    i32,
    |_: &(Vec<u8>, i32)| source_string_pair_size::<i32>()
);
external_sort_pair!(u64, i32, |_: &(u64, i32)| std::mem::size_of::<(u64, i32,)>(
));

// This otherwise-unused specialization mirrors the sole pair overload in
// external_sort.h and keeps the translated primitive generally testable.
external_sort_pair!(String, u32, |value: &(String, u32)| {
    alloc_size_string_u32_pair(value)
});

pub fn external_sorter_default_cmp<Type: Ord>(a: &Type, b: &Type) -> bool {
    a < b
}

/// Explicit equivalents of Source config.no_unlink/file_buffer_size.
#[derive(Debug, Clone)]
pub struct ExternalSortIoOptions {
    pub no_unlink: bool,
    pub file_buffer_size: usize,
    /// Shared transport across Source's retained String-returning adapters.
    pub errors: IoErrorOwner,
}
impl Default for ExternalSortIoOptions {
    fn default() -> Self {
        Self {
            no_unlink: false,
            file_buffer_size: 1 << 20,
            errors: IoErrorOwner::default(),
        }
    }
}

#[derive(Debug)]
pub struct ExternalSorter<Type, Cmp = fn(&Type, &Type) -> bool> {
    cmp: Cmp,
    count: usize,
    size: usize,
    bucket_size: usize,
    temp_dir: PathBuf,
    io_options: ExternalSortIoOptions,
    files: Vec<ExternalSortRun>,
    buf: Vec<Type>,
    queue: Vec<ExternalSortEntry<Type>>,
}

#[derive(Debug)]
struct ExternalSortRun {
    #[cfg(test)]
    path: PathBuf,
    input: Option<InputFile>,
    preserve_on_drop: bool,
    #[cfg(all(test, unix))]
    writer_identity: (u64, u64),
}

impl Drop for ExternalSortRun {
    fn drop(&mut self) {
        if let Some(mut input) = self.input.take() {
            // Source explicitly closes/deletes consumed runs. For abandoned
            // raw-pointer runs it leaks ownership; Rust closes its descriptor
            // safely, retaining named --no-unlink artifacts for diagnosis.
            if self.preserve_on_drop {
                let _ = input.close();
            } else {
                let _ = input.close_and_delete();
            }
        }
    }
}

struct ExternalSortWriter<'a>(&'a mut TempFile);
impl Write for ExternalSortWriter<'_> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        self.0.write_raw(bytes).map_err(std::io::Error::other)?;
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.0.flush().map_err(std::io::Error::other)
    }
}

#[derive(Debug)]
struct ExternalSortEntry<Type> {
    bucket: usize,
    value: Type,
}

impl<Type> Default for ExternalSorter<Type, fn(&Type, &Type) -> bool>
where
    Type: ExternalSortValue + Ord + Sync,
{
    fn default() -> Self {
        Self::new(external_sorter_default_cmp::<Type>)
    }
}

impl<Type: ExternalSortValue + Ord + Sync> ExternalSorter<Type, fn(&Type, &Type) -> bool> {
    pub fn in_directory(directory: impl AsRef<Path>) -> Self {
        Self::with_bucket_size_in(
            external_sorter_default_cmp::<Type>,
            Self::BUCKET_SIZE,
            directory,
        )
    }
    pub fn in_directory_with_io(
        directory: impl AsRef<Path>,
        io_options: ExternalSortIoOptions,
    ) -> Self {
        Self::with_bucket_size_in_and_io(
            external_sorter_default_cmp::<Type>,
            Self::BUCKET_SIZE,
            directory,
            io_options,
        )
    }
}

impl<Type, Cmp> ExternalSorter<Type, Cmp>
where
    Type: ExternalSortValue + Sync,
    Cmp: Copy + Fn(&Type, &Type) -> bool + Sync,
{
    pub const BUCKET_SIZE: usize = 2 * 1024 * 1024 * 1024;

    pub fn new(cmp: Cmp) -> Self {
        Self::with_bucket_size_in(cmp, Self::BUCKET_SIZE, std::path::PathBuf::new())
    }

    pub fn with_bucket_size(cmp: Cmp, bucket_size: usize) -> Self {
        Self::with_bucket_size_in(cmp, bucket_size, std::path::PathBuf::new())
    }

    pub fn with_bucket_size_in(cmp: Cmp, bucket_size: usize, temp_dir: impl AsRef<Path>) -> Self {
        Self::with_bucket_size_in_and_io(
            cmp,
            bucket_size,
            temp_dir,
            ExternalSortIoOptions::default(),
        )
    }

    pub fn with_bucket_size_in_and_io(
        cmp: Cmp,
        bucket_size: usize,
        temp_dir: impl AsRef<Path>,
        io_options: ExternalSortIoOptions,
    ) -> Self {
        Self {
            cmp,
            count: 0,
            size: 0,
            bucket_size,
            temp_dir: temp_dir.as_ref().to_path_buf(),
            io_options,
            files: Vec::new(),
            buf: Vec::new(),
            queue: Vec::new(),
        }
    }

    pub fn push(&mut self, x: Type) {
        self.try_push(x).expect("external-sort spill failed");
    }

    pub fn try_push(&mut self, x: Type) -> IoResult<()> {
        self.try_push_impl(x)
            .map_err(|error| self.remember_error(error))
    }

    fn try_push_impl(&mut self, x: Type) -> IoResult<()> {
        self.count += 1;
        self.size += x.external_alloc_size();
        self.buf.push(x);
        if self.size > self.bucket_size {
            self.flush()?;
        }
        Ok(())
    }

    pub fn init_read(&mut self) {
        self.try_init_read().expect("external-sort read failed");
    }

    pub fn try_init_read(&mut self) -> IoResult<()> {
        self.try_init_read_impl()
            .map_err(|error| self.remember_error(error))
    }

    fn try_init_read_impl(&mut self) -> IoResult<()> {
        self.flush()?;
        self.queue.clear();
        for i in 0..self.files.len() {
            if let Some(value) = self.get_entry(i)? {
                self.heap_push(ExternalSortEntry { bucket: i, value });
            }
        }
        Ok(())
    }

    pub fn good(&self) -> bool {
        !self.queue.is_empty()
    }

    pub fn current(&self) -> Option<&Type> {
        self.queue.first().map(|entry| &entry.value)
    }

    pub fn increment(&mut self) {
        self.try_increment().expect("external-sort read failed");
    }

    pub fn try_increment(&mut self) -> IoResult<()> {
        self.try_increment_impl()
            .map_err(|error| self.remember_error(error))
    }

    fn try_increment_impl(&mut self) -> IoResult<()> {
        let Some(entry) = self.heap_pop() else {
            return Ok(());
        };
        if let Some(value) = self.get_entry(entry.bucket)? {
            self.heap_push(ExternalSortEntry {
                bucket: entry.bucket,
                value,
            });
        }
        Ok(())
    }

    pub fn count(&self) -> usize {
        self.count
    }

    pub fn run_count(&self) -> usize {
        self.files.len()
    }

    pub fn temporary_directory(&self) -> &Path {
        &self.temp_dir
    }

    pub fn io_options(&self) -> ExternalSortIoOptions {
        self.io_options.clone()
    }

    fn remember_error(&self, error: IoError) -> IoError {
        let _ = self
            .io_options
            .errors
            .capture::<()>(Err(std::io::Error::other(error.clone())));
        error
    }

    fn io_error(error: std::io::Error) -> IoError {
        if let Some(inner) = error
            .get_ref()
            .and_then(|error| error.downcast_ref::<IoError>())
        {
            inner.clone()
        } else if error.kind() == std::io::ErrorKind::UnexpectedEof {
            IoError::EndOfStream
        } else {
            IoError::Other(error.to_string())
        }
    }

    fn get_entry(&mut self, bucket: usize) -> IoResult<Option<Type>> {
        let input = self.files[bucket]
            .input
            .as_mut()
            .expect("external-sort run read after exhaustion");
        match Type::read_external(input).map_err(Self::io_error) {
            Ok(Some(value)) => Ok(Some(value)),
            Ok(None) | Err(IoError::EndOfStream) => {
                self.files[bucket]
                    .input
                    .as_mut()
                    .unwrap()
                    .close_and_delete()?;
                self.files[bucket].input = None;
                Ok(None)
            }
            Err(error) => Err(error),
        }
    }

    fn flush(&mut self) -> IoResult<()> {
        // Source flush creates a real TempFile even for an empty final run.
        // C++ materializes one uint32_t per buffered value and sorts that
        // index with ips4o::parallel. Keep both the 4-byte ownership and the
        // parallel unstable-sort boundary: usize would add roughly 256 MiB at
        // the production 2 GiB taxonomy spill threshold on a 64-bit host.
        let count = u32::try_from(self.buf.len()).map_err(|_| {
            IoError::Other("external-sort run exceeds the uint32 index range".to_owned())
        })?;
        let mut idx: Vec<u32> = (0..count).collect();
        let data = &self.buf;
        let compare = &self.cmp;
        idx.par_sort_unstable_by(|&x, &y| {
            let x = x as usize;
            let y = y as usize;
            if compare(&data[x], &data[y]) {
                Ordering::Less
            } else if compare(&data[y], &data[x]) {
                Ordering::Greater
            } else {
                Ordering::Equal
            }
        });

        let data = TempFileData::init_in(true, &self.temp_dir, self.io_options.no_unlink)?;
        let mut output = TempFile::from_temp_file_data_with_buffer_size(
            &data,
            self.io_options.file_buffer_size,
        )?;
        let path = output.file_path().to_path_buf();
        #[cfg(all(test, unix))]
        let writer_identity = {
            use std::os::unix::fs::MetadataExt;
            let metadata = output.file()?.metadata().map_err(Self::io_error)?;
            (metadata.dev(), metadata.ino())
        };
        let write_result = (|| -> std::io::Result<()> {
            let mut writer = ExternalSortWriter(&mut output);
            for i in idx {
                self.buf[i as usize].write_external(&mut writer)?;
            }
            writer.flush()
        })();
        if let Err(error) = write_result {
            let _ = output.close();
            if !data.unlinked && !self.io_options.no_unlink {
                let _ = std::fs::remove_file(&path);
            }
            return Err(Self::io_error(error));
        }
        let input = match InputFile::from_temp_file_with_buffer_size(
            &mut output,
            InputFile::BUFFERED,
            Compressor::None,
            self.io_options.file_buffer_size,
        ) {
            Ok(input) => input,
            Err(error) => {
                let _ = output.close();
                if !data.unlinked && !self.io_options.no_unlink {
                    let _ = std::fs::remove_file(&path);
                }
                return Err(error);
            }
        };
        self.files.push(ExternalSortRun {
            #[cfg(test)]
            path,
            input: Some(input),
            preserve_on_drop: self.io_options.no_unlink,
            #[cfg(all(test, unix))]
            writer_identity,
        });
        self.buf.clear();
        self.size = 0;
        Ok(())
    }

    fn heap_push(&mut self, entry: ExternalSortEntry<Type>) {
        self.queue.push(entry);
        let mut child = self.queue.len() - 1;
        while child != 0 {
            let parent = (child - 1) / 2;
            if !(self.cmp)(&self.queue[child].value, &self.queue[parent].value) {
                break;
            }
            self.queue.swap(child, parent);
            child = parent;
        }
    }

    fn heap_pop(&mut self) -> Option<ExternalSortEntry<Type>> {
        let last = self.queue.pop()?;
        if self.queue.is_empty() {
            return Some(last);
        }
        let out = std::mem::replace(&mut self.queue[0], last);
        let mut parent = 0;
        loop {
            let left = parent * 2 + 1;
            if left >= self.queue.len() {
                break;
            }
            let right = left + 1;
            let child = if right < self.queue.len()
                && (self.cmp)(&self.queue[right].value, &self.queue[left].value)
            {
                right
            } else {
                left
            };
            if !(self.cmp)(&self.queue[child].value, &self.queue[parent].value) {
                break;
            }
            self.queue.swap(parent, child);
            parent = child;
        }
        Some(out)
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Dsu {
    pub parent: Vec<usize>,
    pub rank: Vec<usize>,
}

impl Dsu {
    pub fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
            rank: vec![0; n],
        }
    }

    pub fn find(&mut self, mut x: usize) -> usize {
        while x != self.parent[x] {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }

    pub fn unite(&mut self, a: usize, b: usize) {
        let mut a = self.find(a);
        let mut b = self.find(b);
        if a != b {
            if self.rank[a] < self.rank[b] {
                std::mem::swap(&mut a, &mut b);
            }
            self.parent[b] = a;
            if self.rank[a] == self.rank[b] {
                self.rank[a] += 1;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::util::data_structures::FlatArray;

    #[test]
    fn test_edge_ordering() {
        let mut edges = vec![
            Edge::new(2, 1, 0.5),
            Edge::new(1, 9, 1.0),
            Edge::new(1, 3, 2.0),
        ];
        edges.sort();
        assert_eq!(edges[0].node2, 3);
        assert_eq!(edges[1].node2, 9);
        assert_eq!(edges[2].node1, 2);
    }

    #[test]
    fn test_partition() {
        let p = Partition::new(10, 3);
        assert_eq!(p.parts, 3);
        assert_eq!(p.items(), 10);
        assert_eq!(p.begin(0), 0);
        assert_eq!(p.end(0), 4);
        assert_eq!(p.begin(1), 4);
        assert_eq!(p.end(1), 7);
        assert_eq!(p.begin(2), 7);
        assert_eq!(p.end(2), 10);
        assert_eq!(Partition::new(0, 5).parts, 0);
    }

    #[test]
    fn test_pattern_matcher() {
        let matcher = PatternMatcher::new(&[0b11, 0b101]);
        assert_eq!(matcher.hit(0b0011, 4), 0b001);
        assert_eq!(matcher.hit(0b1010, 4), 0b010);
        assert_eq!(matcher.hit(0b0001, 1), 0);
    }

    #[test]
    fn test_pattern_matcher_matches_lookup_semantics() {
        fn reference(patterns: &[u32], mut h: u32, len: u32) -> u32 {
            let min_len = patterns
                .iter()
                .map(|p| u32::BITS - p.leading_zeros())
                .min()
                .unwrap_or(32);
            if len < min_len {
                return 0;
            }
            let mut r = 0;
            for i in 0..len - min_len + 1 {
                if patterns.iter().any(|p| (h & p) == *p) {
                    r |= 1 << i;
                }
                h >>= 1;
            }
            r
        }

        let pattern_sets: &[&[u32]] = &[
            &[],
            &[0b11],
            &[0b10101],
            &[0b111101011, 0b1101101011],
            &[0b100000000000000001, 0b101010101010101],
        ];
        let mut state = 0x9e37_79b9u32;
        for patterns in pattern_sets {
            let matcher = PatternMatcher::new(patterns);
            for len in 0..=32 {
                for _ in 0..256 {
                    state ^= state << 13;
                    state ^= state >> 17;
                    state ^= state << 5;
                    assert_eq!(matcher.hit(state, len), reference(patterns, state, len));
                }
            }
        }
    }

    #[test]
    fn test_pattern_matcher_incremental_prefixes_match_rebuilt_matchers() {
        let patterns = [
            0b11,
            0b10101,
            0b111101011,
            0b1101101011,
            0b100000000000000001,
            0b101010101010101,
        ];
        let mut incremental = PatternMatcher::new(&[]);
        let mut state = 0x243f_6a88u32;
        for end in 1..=patterns.len() {
            incremental.add_pattern(patterns[end - 1]);
            let rebuilt = PatternMatcher::new(&patterns[..end]);
            for len in 0..=32 {
                for _ in 0..32 {
                    state ^= state << 13;
                    state ^= state >> 17;
                    state ^= state << 5;
                    assert_eq!(incremental.hit(state, len), rebuilt.hit(state, len));
                }
            }
        }
    }

    #[test]
    fn test_join_array_iterator() {
        let data = [2usize, 10, 11, 0, 3, 1, 20, 1, 30];
        let mut it = JoinArrayIterator::new(&data);
        assert!(it.good());
        assert_eq!(it.range(), &[10, 11]);
        it.increment();
        assert_eq!(it.range(), &[30]);

        let mut data = [2usize, 10, 11, 1, 20];
        let mut it = JoinArrayIteratorMut::new(&mut data);
        it.erase();
        assert_eq!(it.range(), &[]);
        it.increment();
        assert_eq!(it.range(), &[11, 1]);
        assert_eq!(data, [0, 2, 11, 1, 20]);
    }

    #[test]
    fn test_transform_iterator() {
        let data = [1, 2, 3, 4];
        let mut it = transform(&data, |x| x * 10);
        assert_eq!(it.get(), 10);
        it.increment();
        assert_eq!(it.get(), 20);
        let it2 = it.add(2);
        assert_eq!(it2.get(), 40);
        assert_eq!(it2.distance(&it), 2);
        assert!(it.not_equal(&it2));
        it.increment().decrement();
        assert_eq!(it.get(), 20);
    }

    #[test]
    fn test_sorted_join_merge_keys_first_second() {
        let a = [("a", 1), ("b", 2), ("b", 3), ("d", 4)];
        let b = [("b", 20), ("d", 40)];
        let joined = join_sorted_lists(
            &a,
            &b,
            |x| x.0.to_string(),
            |x| x.0.to_string(),
            |x, y| (x.1, y.1),
        )
        .unwrap();
        assert_eq!(joined, vec![(2, 20), (3, 20), (4, 40)]);

        let duplicate = [("b", 20), ("b", 21)];
        assert!(join_sorted_lists(
            &[("b", 2), ("c", 3)],
            &duplicate,
            |x| x.0.to_string(),
            |x| x.0.to_string(),
            |x, y| (x.1, y.1),
        )
        .is_err());

        let merged = merge_keys(&[(0, 7), (0, 8), (2, 9)], |x| x.0, |x| x.1, 0, 3);
        assert_eq!(merged[0].1.iter().copied().collect::<Vec<_>>(), vec![7, 8]);
        assert!(merged[1].1.is_empty());
        assert_eq!(merged[2].1.iter().copied().collect::<Vec<_>>(), vec![9]);
        assert_eq!(first(&(1, 2)), 1);
        assert_eq!(second(&(1, 2)), 2);
    }

    #[test]
    fn test_hyper_log_log_add_estimate_and_merge() {
        assert!(HyperLogLog::new(3).is_err());
        assert!(HyperLogLog::new(21).is_err());

        let mut h = HyperLogLog::new(10).unwrap();
        assert_eq!(h.estimate(), 0);
        for i in 0..1_000 {
            h.add(i);
        }
        let estimate = h.estimate();
        assert!(estimate > 900 && estimate < 1_100, "{estimate}");

        let mut other = HyperLogLog::new(10).unwrap();
        for i in 1_000..2_000 {
            other.add(i);
        }
        h.merge(&other).unwrap();
        let estimate = h.estimate();
        assert!(estimate > 1_800 && estimate < 2_200, "{estimate}");

        assert!(h.merge(&HyperLogLog::new(9).unwrap()).is_err());
    }

    #[test]
    fn test_batch_binary_search() {
        let q = [1, 4, 7, 10];
        let t = [2, 5, 8];
        let mut out = Vec::new();
        batch_binary_search(&q, &t, &mut out, |a, b| a < b, 0);
        assert_eq!(out, vec![0, 0, 1, 2]);
    }

    #[test]
    fn test_merge_capped() {
        let mut out = Vec::new();
        let count = merge_capped(&[1, 4, 7], &[2, 3, 8], 5, &mut out);
        assert_eq!(out, vec![1, 2, 3, 4, 7]);
        assert_eq!(count, 2);
    }

    #[test]
    fn test_varuint32_roundtrip_boundaries_and_encoding() {
        let values = [
            0,
            1,
            (1 << 7) - 1,
            1 << 7,
            (1 << 14) - 1,
            1 << 14,
            (1 << 21) - 1,
            1 << 21,
            (1 << 28) - 1,
            1 << 28,
            u32::MAX,
        ];
        for value in values {
            let mut out = Vec::new();
            write_varuint32(value, &mut out);
            let (read, consumed) = read_varuint32(&out).unwrap();
            assert_eq!(read, value);
            assert_eq!(consumed, out.len());
        }

        let mut out = Vec::new();
        write_varuint32(0x7f, &mut out);
        assert_eq!(out, vec![0xff]);
        out.clear();
        write_varuint32(0x80, &mut out);
        assert_eq!(out, vec![0x02, 0x02]);
        out.clear();
        write_varuint32(0x123, &mut out);
        assert_eq!(out, vec![0x8e, 0x04]);
        assert!(read_varuint32(&[0]).is_err());
    }

    #[test]
    fn test_partition_table() {
        let rows = [1, 1, 2, 2, 2, 3, 4, 4, 5];
        let parts = partition_table(&rows, 3, |x| *x);
        assert_eq!(parts, vec![0, 5, 6, 9]);
    }

    #[test]
    fn test_sort_by_value() {
        let sorted = sort_by_value(&[30, 10, 20, 10], 4);
        assert_eq!(sorted, vec![(10, 1), (10, 3), (20, 2), (30, 0)]);
    }

    #[test]
    fn test_dsu_find_and_unite() {
        let mut dsu = Dsu::new(5);
        assert_eq!(dsu.find(3), 3);
        dsu.unite(0, 1);
        dsu.unite(1, 2);
        let root = dsu.find(0);
        assert_eq!(dsu.find(1), root);
        assert_eq!(dsu.find(2), root);
        assert_ne!(dsu.find(3), root);
        dsu.unite(3, 4);
        let other = dsu.find(3);
        assert_eq!(dsu.find(4), other);
    }

    #[test]
    fn test_insertion_sort_and_merge_sort() {
        let mut values = [5, 1, 4, 2, 3];
        insertion_sort(&mut values);
        assert_eq!(values, [1, 2, 3, 4, 5]);

        let mut pairs = [(2, 'b'), (1, 'z'), (2, 'a'), (1, 'a')];
        insertion_sort_by(&mut pairs, |a, b| a.1 < b.1);
        assert_eq!(pairs, [(2, 'a'), (1, 'a'), (2, 'b'), (1, 'z')]);

        let mut values = [9, 3, 7, 1, 5, 2, 8, 6, 4];
        merge_sort(&mut values, 4);
        assert_eq!(values, [1, 2, 3, 4, 5, 6, 7, 8, 9]);

        let mut values = [1, 2, 3, 4, 5];
        merge_sort_by(&mut values, 2, |a, b| a > b, 0);
        assert_eq!(values, [5, 4, 3, 2, 1]);
    }

    #[test]
    fn test_radix_cluster_and_parallel_radix_cluster() {
        let input = [(5u32, 'a'), (2, 'b'), (7, 'c'), (4, 'd'), (1, 'e')];
        let relation = Relation::new(&input, input.len());
        assert_eq!(relation[0], (5, 'a'));
        assert_eq!(relation.part(1, 2).data, &[(2, 'b'), (7, 'c')]);
        assert!(relation.end().is_empty());

        let extract = ExtractBits::new(4u32, 1);
        assert_eq!(extract.get(0b1011), 0b0001);

        let mut out = [(0u32, '\0'); 5];
        let mut hst = [0usize; 4];
        radix_cluster(relation, 0, &mut out, &mut hst, |x| x.0, 2, false);
        assert_eq!(out, [(4, 'd'), (5, 'a'), (1, 'e'), (2, 'b'), (7, 'c')]);
        assert_eq!(hst, [1, 3, 4, 5]);

        let mut buffered = [(0u32, '\0'); 5];
        let mut hst = [0usize; 4];
        radix_cluster(relation, 0, &mut buffered, &mut hst, |x| x.0, 2, true);
        assert_eq!(buffered, out);

        let mut parallel = [(0u32, '\0'); 5];
        parallel_radix_cluster(relation, 0, &mut parallel, 2, |x| x.0, 2);
        assert_eq!(parallel, out);
    }

    #[test]
    fn test_hash_join_groups_values_by_shared_key() {
        #[derive(Debug, Clone, Copy, PartialEq, Eq)]
        struct Item {
            key: u32,
            value: u32,
        }

        impl HashJoinRecord for Item {
            type Key = u32;
            type Value = u32;

            fn key(&self) -> Self::Key {
                self.key
            }

            fn value(&self) -> Self::Value {
                self.value
            }
        }

        let r = [
            Item { key: 1, value: 10 },
            Item { key: 2, value: 20 },
            Item { key: 1, value: 11 },
            Item { key: 4, value: 40 },
            // With five R records the join table has eight slots, so key 9
            // hashes to the same initial bucket as key 1. It must not be
            // merged into key 1's joined group.
            Item { key: 9, value: 90 },
        ];
        let s = [
            Item { key: 1, value: 100 },
            Item { key: 3, value: 300 },
            Item { key: 1, value: 101 },
            Item { key: 2, value: 200 },
        ];
        let (out_r, out_s) = hash_join(Relation::new(&r, r.len()), Relation::new(&s, s.len()), 4);
        let mut it_r = out_r.begin_with_elem_size(4);
        let mut it_s = out_s.begin_with_elem_size(4);

        assert!(it_r.good());
        assert!(it_s.good());
        assert_eq!(it_r.count(), 2);
        assert_eq!(it_s.count(), 2);
        assert_eq!(u32_values(it_r.range_bytes(4)), vec![10, 11]);
        assert_eq!(u32_values(it_s.range_bytes(4)), vec![100, 101]);
        it_r.increment(4);
        it_s.increment(4);
        assert!(it_r.good());
        assert!(it_s.good());
        assert_eq!(u32_values(it_r.range_bytes(4)), vec![20]);
        assert_eq!(u32_values(it_s.range_bytes(4)), vec![200]);
        it_r.increment(4);
        it_s.increment(4);
        assert!(!it_r.good());
        assert!(!it_s.good());
    }

    fn u32_values(bytes: &[u8]) -> Vec<u32> {
        bytes
            .chunks_exact(4)
            .map(|chunk| u32::from_ne_bytes(chunk.try_into().unwrap()))
            .collect()
    }

    #[test]
    fn test_radix_sort() {
        let mut input = [(5u32, 'a'), (2, 'b'), (7, 'c'), (4, 'd'), (1, 'e')];
        radix_sort(&mut input, 7, 1, |x| x.0, 2);
        assert_eq!(input, [(1, 'e'), (2, 'b'), (4, 'd'), (5, 'a'), (7, 'c')]);

        let mut input = [(3u32, 0), (1, 1), (3, 2), (0, 3), (1, 4)];
        radix_sort(&mut input, 3, 3, |x| x.0, 2);
        assert_eq!(input, [(0, 3), (1, 1), (1, 4), (3, 0), (3, 2)]);
    }

    #[test]
    fn test_merge_sorted_files() {
        let files = vec![vec![1, 4, 9], vec![2, 3, 10], vec![], vec![0, 5]];
        let mut out = Vec::new();
        merge_sorted_files::<i32, _, _>(files, |x| out.push(x));
        assert_eq!(out, vec![0, 1, 2, 3, 4, 5, 9, 10]);
    }

    #[test]
    fn merge_equal_heads_matches_pinned_upstream_heap() {
        #[derive(Eq)]
        struct Record(i32, usize);
        impl PartialEq for Record {
            fn eq(&self, other: &Self) -> bool {
                self.0 == other.0
            }
        }
        impl Ord for Record {
            fn cmp(&self, other: &Self) -> std::cmp::Ordering {
                self.0.cmp(&other.0)
            }
        }
        impl PartialOrd for Record {
            fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
                Some(self.cmp(other))
            }
        }
        let files = [[0, 0, 2], [0, 1, 2], [0, 0, 1], [0, 1, 1], [0, 0, 2]]
            .into_iter()
            .enumerate()
            .map(|(stream, keys)| {
                keys.into_iter()
                    .enumerate()
                    .map(move |(position, key)| Record(key, 10 * stream + position))
            });
        let mut ids = Vec::new();
        merge_sorted_files(files, |record: Record| ids.push(record.1));
        // Snapshot of upstream's Entry comparator with the pinned Linux
        // standard library; equal keys alone cannot establish this behavior.
        assert_eq!(
            ids,
            [40, 41, 30, 20, 21, 0, 1, 10, 11, 22, 31, 32, 12, 2, 42]
        );
    }

    #[test]
    fn test_external_sorter() {
        let mut s = ExternalSorter::default();
        for value in [5, 1, 4, 1, 3, 2] {
            s.push(value);
        }
        assert_eq!(s.count(), 6);
        s.init_read();
        let mut out = Vec::new();
        while s.good() {
            out.push(*s.current().unwrap());
            s.increment();
        }
        assert_eq!(out, vec![1, 1, 2, 3, 4, 5]);

        let mut s = ExternalSorter::new(|a: &i32, b: &i32| a > b);
        for value in [1, 3, 2] {
            s.push(value);
        }
        s.init_read();
        let mut out = Vec::new();
        while let Some(&value) = s.current() {
            out.push(value);
            s.increment();
        }
        assert_eq!(out, vec![3, 2, 1]);

        let p = ("abc".to_string(), 7u32);
        assert_eq!(
            alloc_size_string_u32_pair(&p),
            4 + source_string_object_size() + 3
        );
        assert_eq!(alloc_size(&7u32), std::mem::size_of::<u32>());
    }

    #[test]
    fn external_sorter_spills_multiple_runs_and_merges_exactly() {
        let temp_dir = std::env::temp_dir().join(format!(
            "diamond-rs-external-sort-{}-{}",
            std::process::id(),
            crate::util::test_path_component()
        ));
        std::fs::create_dir(&temp_dir).unwrap();
        let input = [
            ("zeta".to_string(), 9u64),
            ("alpha".to_string(), 7),
            ("alpha".to_string(), 2),
            ("gamma".to_string(), 1),
            ("beta".to_string(), 8),
            ("delta".to_string(), 4),
        ];
        let mut expected = input.clone().to_vec();
        expected.sort();

        // Every string pair is larger than this limit, forcing one physical
        // run per item and exercising the k-way merge rather than an in-memory
        // facsimile of it.
        let mut sorter =
            ExternalSorter::with_bucket_size_in(external_sorter_default_cmp, 1, &temp_dir);
        for value in input {
            sorter.try_push(value).unwrap();
        }
        assert_eq!(sorter.run_count(), expected.len());
        assert!(sorter.buf.is_empty());
        let paths: Vec<_> = sorter.files.iter().map(|run| run.path.clone()).collect();
        #[cfg(unix)]
        assert!(paths.iter().all(|path| !path.exists()));
        #[cfg(not(unix))]
        assert!(paths.iter().all(|path| path.is_file()));
        #[cfg(unix)]
        for run in &mut sorter.files {
            use std::os::unix::fs::MetadataExt;
            let metadata = run
                .input
                .as_mut()
                .unwrap()
                .file()
                .unwrap()
                .metadata()
                .unwrap();
            assert_eq!(metadata.nlink(), 0);
            assert_eq!((metadata.dev(), metadata.ino()), run.writer_identity);
        }

        sorter.try_init_read().unwrap();
        let mut actual = Vec::new();
        while let Some(value) = sorter.current().cloned() {
            actual.push(value);
            sorter.try_increment().unwrap();
        }
        assert_eq!(actual, expected);
        assert!(paths.iter().all(|path| !path.exists()));
        drop(sorter);
        let _ = std::fs::remove_dir(&temp_dir);
    }

    #[test]
    fn external_sorter_supports_taxonomy_pair_types_and_descending_order() {
        fn collect<T, C>(sorter: &mut ExternalSorter<T, C>) -> Vec<T>
        where
            T: ExternalSortValue + Clone + Sync,
            C: Copy + Fn(&T, &T) -> bool + Sync,
        {
            sorter.try_init_read().unwrap();
            let mut out = Vec::new();
            while let Some(value) = sorter.current().cloned() {
                out.push(value);
                sorter.try_increment().unwrap();
            }
            out
        }

        let mut acc_tax =
            ExternalSorter::with_bucket_size(|a: &(String, i32), b: &(String, i32)| a > b, 1);
        acc_tax.try_push(("A".into(), -1)).unwrap();
        acc_tax.try_push(("C".into(), 3)).unwrap();
        acc_tax.try_push(("B".into(), 2)).unwrap();
        assert_eq!(
            collect(&mut acc_tax),
            vec![("C".into(), 3), ("B".into(), 2), ("A".into(), -1)]
        );

        let mut oid_tax: ExternalSorter<(u64, i32)> = ExternalSorter::default();
        oid_tax.try_push((u64::MAX, i32::MIN)).unwrap();
        oid_tax.try_push((0, i32::MAX)).unwrap();
        assert_eq!(
            collect(&mut oid_tax),
            vec![(0, i32::MAX), (u64::MAX, i32::MIN)]
        );

        let accession_oid = ("long-accession".to_string(), 1u64);
        assert_eq!(
            ExternalSortValue::external_alloc_size(&accession_oid),
            source_string_pair_size::<u64>()
        );
        let legacy_specialization = ("long-accession".to_string(), 1u32);
        assert_eq!(
            ExternalSortValue::external_alloc_size(&legacy_specialization),
            4 + source_string_object_size() + legacy_specialization.0.len()
        );
    }

    #[test]
    fn external_sorter_drop_removes_unconsumed_runs() {
        let mut sorter = ExternalSorter::with_bucket_size(
            external_sorter_default_cmp::<i32>,
            std::mem::size_of::<i32>(),
        );
        sorter.try_push(2).unwrap();
        sorter.try_push(1).unwrap();
        assert_eq!(sorter.run_count(), 1);
        let path = sorter.files[0].path.clone();
        #[cfg(unix)]
        assert!(!path.exists());
        #[cfg(not(unix))]
        assert!(path.is_file());
        drop(sorter);
        assert!(!path.exists());
    }

    #[test]
    fn external_sorter_no_unlink_preserves_abandoned_but_deletes_consumed_runs() {
        let directory = std::env::temp_dir().join(format!(
            "diamond-sort-linked-{}-{}",
            std::process::id(),
            crate::util::test_path_component()
        ));
        std::fs::create_dir(&directory).unwrap();
        let options = ExternalSortIoOptions {
            no_unlink: true,
            file_buffer_size: 4096,
            ..Default::default()
        };
        let mut sorter = ExternalSorter::with_bucket_size_in_and_io(
            external_sorter_default_cmp::<i32>,
            1,
            &directory,
            options.clone(),
        );
        sorter.try_push(7).unwrap();
        let path = sorter.files[0].path.clone();
        assert!(path.is_file());
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let run = &mut sorter.files[0];
            let metadata = run
                .input
                .as_mut()
                .unwrap()
                .file()
                .unwrap()
                .metadata()
                .unwrap();
            assert_eq!(metadata.nlink(), 1);
            assert_eq!((metadata.dev(), metadata.ino()), run.writer_identity);
        }
        sorter.try_init_read().unwrap();
        assert_eq!(sorter.current(), Some(&7));
        sorter.try_increment().unwrap();
        assert!(
            !path.exists(),
            "Source EOF close_and_delete also deletes named no-unlink runs"
        );
        drop(sorter);
        let mut abandoned = ExternalSorter::with_bucket_size_in_and_io(
            external_sorter_default_cmp::<i32>,
            1,
            &directory,
            options,
        );
        abandoned.try_push(9).unwrap();
        let path = abandoned.files[0].path.clone();
        drop(abandoned);
        assert!(
            path.is_file(),
            "no-unlink preserves the named diagnostic artifact on early drop"
        );
        std::fs::remove_file(path).unwrap();
        std::fs::remove_dir(directory).unwrap();
    }

    #[test]
    fn external_sorter_empty_init_read_has_real_temp_constructor_and_typed_error() {
        let directory = std::env::temp_dir().join(format!(
            "diamond-sort-missing-{}-{}",
            std::process::id(),
            crate::util::test_path_component()
        ));
        let options = ExternalSortIoOptions::default();
        let errors = options.errors.clone();
        let mut sorter = ExternalSorter::with_bucket_size_in_and_io(
            external_sorter_default_cmp::<i32>,
            ExternalSorter::<i32>::BUCKET_SIZE,
            &directory,
            options,
        );
        let error = sorter.try_init_read().unwrap_err();
        #[cfg(unix)]
        assert!(matches!(&error, IoError::TemporaryFileOpenDetails(_)));
        #[cfg(windows)]
        assert!(matches!(&error, IoError::FileOpenDetails(_)));
        let restored = errors.finish::<()>(Err(error.to_string())).unwrap_err();
        #[cfg(unix)]
        assert!(crate::util::io::temp_file::find_temp_open(&restored).is_some());
        #[cfg(windows)]
        assert!(crate::util::io::file_open_error::find(&restored).is_some());
        assert!(!directory.exists());
    }

    #[test]
    fn test_dsu() {
        let mut d = Dsu::new(5);
        d.unite(0, 1);
        d.unite(3, 4);
        assert_eq!(d.find(0), d.find(1));
        assert_ne!(d.find(0), d.find(2));
        assert_eq!(d.find(3), d.find(4));
        d.unite(1, 4);
        assert_eq!(d.find(0), d.find(3));
    }

    #[test]
    fn test_neighbor_count_cpp_leaves() {
        let centroids = [u32::MAX, u32::MAX, 7, u32::MAX];
        let edges = [
            Edge::new(0, 1, 0.0),
            Edge::new(0, 1, 0.0),
            Edge::new(0, 2, 0.0),
            Edge::new(0, 3, 0.0),
        ];
        assert_eq!(neighbor_count2(&edges, &centroids), 2);

        let mut mutable_edges = [
            Edge::new(0, 1, 0.0),
            Edge::new(0, 2, 0.0),
            Edge::new(0, 3, 0.0),
            Edge::new(u32::MAX, 0, 0.0),
        ];
        assert_eq!(neighbor_count(&mut mutable_edges, &centroids), 2);
        assert_eq!(mutable_edges[0].node2, 1);
        assert_eq!(mutable_edges[1].node2, 3);
        assert_eq!(mutable_edges[2].node1, u32::MAX);

        let members = [5u32, 2, 11, 4];
        assert_eq!(
            neighbor_count_with_member_counts(0, &edges, &centroids, &members),
            13
        );
    }

    #[test]
    fn test_greedy_vertex_cover_basic_and_reassign() {
        let mut neighbors = FlatArray::<Edge<u32>, u32>::new();
        neighbors.push_back(&[Edge::new(0, 1, 0.5), Edge::new(0, 2, 0.1)]);
        neighbors.push_back(&[Edge::new(1, 0, 0.5), Edge::new(1, 2, 0.9)]);
        neighbors.push_back(&[Edge::new(2, 0, 0.1), Edge::new(2, 1, 0.9)]);
        let centroids = greedy_vertex_cover(&mut neighbors, None, false, true, 0);
        assert_eq!(centroids.len(), 3);
        assert!(centroids.iter().all(|&x| x != u32::MAX));
        assert!(centroids.iter().any(|&x| centroids[x as usize] == x));
    }

    #[test]
    fn test_greedy_vertex_cover_weighted_cc_and_merge() {
        let mut neighbors = FlatArray::<Edge<u64>, u64>::new();
        neighbors.push_back(&[Edge::new(0, 1, 1.0)]);
        neighbors.push_back(&[Edge::new(1, 2, 1.0)]);
        neighbors.push_back(&[Edge::new(2, 3, 1.0)]);
        neighbors.push_back(&[]);
        let members = [1u64, 3, 2, 1];
        let centroids = greedy_vertex_cover(&mut neighbors, Some(&members), true, false, 2);
        assert!(centroids.iter().all(|&x| x != u64::MAX));
        assert!(centroids.iter().any(|&x| centroids[x as usize] == x));
        assert_eq!(centroids[2], centroids[1]);
    }
}
