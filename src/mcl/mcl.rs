//! Markov clustering translated from `diamond/src/contrib/mcl/mcl.cpp` and
//! its inline `dense.h` and `sparse.h` implementations.

use super::{eigen_complex, source_eigen};
use nalgebra::DMatrix;
use std::collections::{BTreeMap, BTreeSet};

pub const MASK_INVERSE: u64 = 0xc000_0000_0000_0000;
pub const MASK_NORMAL_NODE: u64 = 0x4000_0000_0000_0000;
pub const MASK_ATTRACTOR_NODE: u64 = 0x8000_0000_0000_0000;
pub const MASK_SINGLE_NODE: u64 = 0xc000_0000_0000_0000;
pub const DEFAULT_CLUSTERING_THRESHOLD: f64 = 50.0;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Triplet {
    pub row: usize,
    pub col: usize,
    pub value: f32,
}

impl Triplet {
    pub const fn new(row: usize, col: usize, value: f32) -> Self {
        Self { row, col, value }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct DenseMatrix {
    n: usize,
    values: Vec<f32>,
}

impl DenseMatrix {
    pub fn zeros(n: usize) -> Self {
        Self {
            n,
            values: vec![0.0; n * n],
        }
    }

    pub fn from_triplets(n: usize, triplets: &[Triplet], symmetric: bool) -> Self {
        let mut matrix = Self::zeros(n);
        for triplet in triplets {
            matrix[(triplet.row, triplet.col)] = triplet.value;
            if symmetric && triplet.row != triplet.col {
                matrix[(triplet.col, triplet.row)] = triplet.value;
            }
        }
        matrix
    }

    pub fn size(&self) -> usize {
        self.n
    }

    pub fn norm(&self) -> f32 {
        super::eigen_hessenberg::squared_norm(&self.values).sqrt()
    }

    fn multiply(&self, rhs: &Self) -> Self {
        assert_eq!(self.n, rhs.n);
        let lhs = DMatrix::from_column_slice(self.n, self.n, &self.values);
        let rhs = DMatrix::from_column_slice(rhs.n, rhs.n, &rhs.values);
        let product = eigen_complex::real_product(&lhs, &rhs);
        Self {
            n: self.n,
            values: product.as_slice().to_vec(),
        }
    }
}

impl std::ops::Index<(usize, usize)> for DenseMatrix {
    type Output = f32;

    fn index(&self, (row, col): (usize, usize)) -> &Self::Output {
        &self.values[col * self.n + row]
    }
}

impl std::ops::IndexMut<(usize, usize)> for DenseMatrix {
    fn index_mut(&mut self, (row, col): (usize, usize)) -> &mut Self::Output {
        &mut self.values[col * self.n + row]
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct SparseMatrix {
    n: usize,
    values: BTreeMap<(usize, usize), f32>,
}

impl SparseMatrix {
    pub fn from_triplets(n: usize, triplets: &[Triplet], symmetric: bool) -> Self {
        let mut values = BTreeMap::new();
        // Source appends all mirrored entries after the original triplets,
        // then Eigen setFromTriplets sums duplicates in that insertion order.
        // Interleaving each mirror changes cancellation in f32 arithmetic.
        for triplet in triplets {
            *values.entry((triplet.row, triplet.col)).or_insert(0.0) += triplet.value;
        }
        if symmetric {
            for triplet in triplets {
                if triplet.row != triplet.col {
                    *values.entry((triplet.col, triplet.row)).or_insert(0.0) += triplet.value;
                }
            }
        }
        Self { n, values }
    }

    pub fn size(&self) -> usize {
        self.n
    }

    /// Per-column entries `(row, value)`, each column in ascending row order.
    fn columns(&self) -> Vec<Vec<(usize, f32)>> {
        let mut columns = vec![Vec::new(); self.n];
        for (&(row, col), &value) in &self.values {
            columns[col].push((row, value));
        }
        columns
    }

    pub fn triplets(&self) -> impl Iterator<Item = Triplet> + '_ {
        let mut entries = self
            .values
            .iter()
            .map(|(&(row, col), &value)| Triplet::new(row, col, value))
            .collect::<Vec<_>>();
        entries.sort_by_key(|entry| (entry.col, entry.row));
        entries.into_iter()
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MclConfig {
    pub inflation: f32,
    pub expansion: f32,
    pub max_iter: u32,
    pub sparsity_switch: f32,
    pub symmetric: bool,
}

impl Default for MclConfig {
    fn default() -> Self {
        Self {
            inflation: 2.0,
            expansion: 2.0,
            max_iter: 100,
            sparsity_switch: 0.8,
            symmetric: true,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NodeLabel {
    Singleton,
    Attractor,
    Normal,
    Unassigned,
}

impl NodeLabel {
    pub const fn code(self) -> char {
        match self {
            Self::Singleton => 's',
            Self::Attractor => 'a',
            Self::Normal => 'n',
            Self::Unassigned => 'u',
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Assignment {
    pub sequence_id: String,
    pub cluster_id: Option<u64>,
    pub label: NodeLabel,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct MclStatistics {
    pub elements: usize,
    pub components: usize,
    pub non_singleton_components: usize,
    pub clusters: usize,
    pub singleton_clusters: usize,
    pub dense_calculations: usize,
    pub sparse_calculations: usize,
    pub failed_to_converge: usize,
    pub component_sizes: Vec<usize>,
    pub sparsities: Vec<f32>,
    pub average_neighbors: Vec<f32>,
    pub rough_memory_bytes: f32,
}

#[derive(Debug, Clone, PartialEq)]
pub struct MclResult {
    pub assignments: Vec<Assignment>,
    pub encoded_assignments: Vec<u64>,
    pub statistics: MclStatistics,
}

#[derive(Debug, Clone, PartialEq)]
pub struct GraphHandle<S = String> {
    pub sequence_count: usize,
    pub symmetric: bool,
    pub edges: Vec<Triplet>,
    pub similarity: S,
    pub threshold: Option<f64>,
}

/// Explicit-input counterpart of the source graph/search dispatcher.
pub fn get_graph_handle(
    sequence_count: usize,
    edges: &[Triplet],
    symmetric: bool,
    similarity: Option<&str>,
    threshold: Option<f64>,
) -> GraphHandle {
    let default_similarity = similarity.is_none_or(str::is_empty);
    let similarity = similarity
        .filter(|value| !value.is_empty())
        .unwrap_or("normalized_bitscore_global");
    let threshold = if default_similarity {
        threshold
            .or(Some(DEFAULT_CLUSTERING_THRESHOLD))
            .filter(|value| *value != 0.0)
    } else {
        threshold
    };
    GraphHandle {
        sequence_count,
        symmetric,
        edges: edges.to_vec(),
        similarity: similarity.to_owned(),
        threshold,
    }
}

#[derive(Debug, Default)]
pub struct Mcl {
    pub failed_to_converge: usize,
}

impl Mcl {
    pub const fn get_description() -> &'static str {
        "Markov clustering according to doi:10.1137/040608635"
    }

    pub const fn get_key() -> &'static str {
        "mcl"
    }

    pub fn get_dense_matrix_and_clear(
        order: &[usize],
        triplets: &mut Vec<Triplet>,
        symmetric: bool,
    ) -> DenseMatrix {
        let matrix = DenseMatrix::from_triplets(order.len(), triplets, symmetric);
        triplets.clear();
        matrix
    }

    pub fn get_sparse_matrix_and_clear(
        order: &[usize],
        triplets: &mut Vec<Triplet>,
        symmetric: bool,
    ) -> SparseMatrix {
        let matrix = SparseMatrix::from_triplets(order.len(), triplets, symmetric);
        triplets.clear();
        matrix
    }

    pub fn get_gamma_dense(input: &DenseMatrix, r: f32) -> DenseMatrix {
        let mut output = DenseMatrix::zeros(input.n);
        for col in 0..input.n {
            let column_sum = (0..input.n)
                .map(|row| input[(row, col)].powf(r))
                .sum::<f32>();
            for row in 0..input.n {
                output[(row, col)] = input[(row, col)].powf(r) / column_sum;
            }
        }
        output
    }

    pub fn sparse_matrix_get_gamma(
        input: &SparseMatrix,
        r: f32,
        thread: usize,
        threads: usize,
    ) -> Vec<Triplet> {
        Self::sparse_columns_get_gamma(&input.columns(), r, thread, threads)
    }

    fn sparse_columns_get_gamma(
        columns: &[Vec<(usize, f32)>],
        r: f32,
        thread: usize,
        threads: usize,
    ) -> Vec<Triplet> {
        assert!(threads > 0 && thread < threads);
        let mut result = Vec::new();
        for col in (thread..columns.len()).step_by(threads) {
            let column = &columns[col];
            let sum = column.iter().map(|(_, value)| value.powf(r)).sum::<f32>();
            for &(row, value) in column {
                let value = value.powf(r) / sum;
                if value.abs() > f32::EPSILON {
                    result.push(Triplet::new(row, col, value));
                }
            }
        }
        result
    }

    pub fn get_gamma_sparse(input: &SparseMatrix, r: f32, threads: usize) -> SparseMatrix {
        let columns = input.columns();
        let mut values = BTreeMap::new();
        for thread in 0..threads.max(1) {
            for triplet in Self::sparse_columns_get_gamma(&columns, r, thread, threads.max(1)) {
                values.insert((triplet.row, triplet.col), triplet.value);
            }
        }
        SparseMatrix { n: input.n, values }
    }

    pub fn sparse_matrix_multiply(
        lhs: &SparseMatrix,
        rhs: &SparseMatrix,
        thread: usize,
        threads: usize,
    ) -> Vec<Triplet> {
        assert_eq!(lhs.n, rhs.n);
        Self::sparse_columns_multiply(&lhs.columns(), &rhs.columns(), thread, threads)
    }

    /// Column `col` of `lhs * rhs`: for each rhs entry `(k, col)` in ascending
    /// `k`, add `lhs[(row, k)] * rhs[(k, col)]` for the lhs column `k` in
    /// ascending `row`. Each coefficient is therefore a sequential f32 sum in
    /// ascending `k`. Work is proportional to the number of products, using
    /// one dense accumulator plus the list of rows it touched.
    fn sparse_columns_multiply(
        lhs: &[Vec<(usize, f32)>],
        rhs: &[Vec<(usize, f32)>],
        thread: usize,
        threads: usize,
    ) -> Vec<Triplet> {
        assert_eq!(lhs.len(), rhs.len());
        assert!(threads > 0 && thread < threads);
        let mut result = Vec::new();
        let mut column = vec![0.0f32; lhs.len()];
        let mut touched = vec![false; lhs.len()];
        let mut rows = Vec::new();
        for col in (thread..rhs.len()).step_by(threads) {
            for &(k, y) in &rhs[col] {
                for &(row, x) in &lhs[k] {
                    column[row] += x * y;
                    if !touched[row] {
                        touched[row] = true;
                        rows.push(row);
                    }
                }
            }
            rows.sort_unstable();
            for &row in &rows {
                let value = column[row];
                if value.abs() > f32::EPSILON {
                    result.push(Triplet::new(row, col, value));
                }
                column[row] = 0.0;
                touched[row] = false;
            }
            rows.clear();
        }
        result
    }

    pub fn get_exp_sparse(
        input: &SparseMatrix,
        r: f32,
        threads: usize,
    ) -> Result<SparseMatrix, String> {
        if r.fract() != 0.0 {
            return Err("Eigen does not provide an eigenvalue solver for sparse matrices".into());
        }
        let mut output = input.clone();
        let input_columns = input.columns();
        for _ in 1..r as u32 {
            let output_columns = output.columns();
            let mut values = BTreeMap::new();
            for thread in 0..threads.max(1) {
                for triplet in Self::sparse_columns_multiply(
                    &input_columns,
                    &output_columns,
                    thread,
                    threads.max(1),
                ) {
                    values.insert((triplet.row, triplet.col), triplet.value);
                }
            }
            output.values = values;
        }
        // Source's final pruned() has reference zero; unlike the explicit
        // pruned(1, epsilon) inside each multiplication it removes only zero.
        output.values.retain(|_, value| *value != 0.0);
        Ok(output)
    }

    /// Frobenius norm, summed sequentially in column-major order. Upstream
    /// adds per-thread partial sums (columns strided over the threads), so
    /// its f32 result depends on the thread count, and with the adaptive
    /// per-component thread count also on scheduling. That can flip the
    /// `> f32::EPSILON` convergence test. The sum here does not depend on
    /// `threads` and equals upstream's single-thread sum.
    pub fn sparse_matrix_get_norm(input: &SparseMatrix, _threads: usize) -> f32 {
        let mut sum = 0.0f32;
        for entry in input.triplets() {
            sum += entry.value * entry.value;
        }
        sum.sqrt()
    }

    pub fn get_exp_dense(input: &DenseMatrix, r: f32) -> DenseMatrix {
        let mut output = DenseMatrix::zeros(input.n);
        Self::get_exp_dense_into(input, &mut output, r);
        output
    }

    /// Source keeps the caller's existing output when the eigenvector
    /// determinant gate fails. The allocating convenience API starts at zero;
    /// native Markov iterations retain the actual previous expansion buffer.
    pub fn get_exp_dense_into(input: &DenseMatrix, output: &mut DenseMatrix, r: f32) {
        assert_eq!(input.n, output.n);
        if r.fract() == 0.0 {
            *output = input.clone();
            for _ in 1..r as u32 {
                *output = output.multiply(input);
            }
            return;
        }
        if input.n == 0 {
            return;
        }
        let matrix = DMatrix::from_column_slice(input.n, input.n, &input.values);
        let (values, vectors) = source_eigen::eigen(&matrix);
        let mut diagonal = DMatrix::zeros(input.n, input.n);
        for i in 0..input.n {
            diagonal[(i, i)] = eigen_complex::complex_pow(values[i], r).re;
        }
        let determinant = eigen_complex::complex_determinant(&vectors);
        let threshold = 0.5f64 * determinant.re.hypot(determinant.im) as f64;
        if threshold > f32::EPSILON as f64 {
            let inverse = eigen_complex::complex_inverse(&vectors);
            let left = eigen_complex::complex_real_product(&vectors, &diagonal);
            let powered = eigen_complex::complex_product(&left, &inverse);
            for i in 0..input.n * input.n {
                output.values[i] = powered.as_slice()[i].re;
            }
        }
    }

    pub fn markov_process_dense(
        &mut self,
        matrix: &mut DenseMatrix,
        inflation: f32,
        expansion: f32,
        max_iter: u32,
    ) {
        *matrix = Self::get_gamma_dense(matrix, 1.0);
        let mut iteration = 0;
        let mut diff_norm = f32::MAX;
        let mut expanded = DenseMatrix::zeros(matrix.n);
        while iteration < max_iter && diff_norm > f32::EPSILON {
            Self::get_exp_dense_into(matrix, &mut expanded, expansion);
            let update = Self::get_gamma_dense(&expanded, inflation);
            let difference = matrix
                .values
                .iter()
                .zip(&update.values)
                .map(|(left, right)| left - right)
                .collect::<Vec<_>>();
            diff_norm = super::eigen_hessenberg::squared_norm(&difference).sqrt();
            *matrix = update;
            iteration += 1;
        }
        if iteration == max_iter {
            self.failed_to_converge += 1;
        }
    }

    pub fn markov_process_sparse(
        &mut self,
        matrix: &mut SparseMatrix,
        inflation: f32,
        expansion: f32,
        max_iter: u32,
        threads: usize,
    ) -> Result<(), String> {
        self.markov_process_sparse_with_threads(matrix, inflation, expansion, max_iter, || threads)
    }

    fn markov_process_sparse_with_threads(
        &mut self,
        matrix: &mut SparseMatrix,
        inflation: f32,
        expansion: f32,
        max_iter: u32,
        get_threads: impl Fn() -> usize,
    ) -> Result<(), String> {
        *matrix = Self::get_gamma_sparse(matrix, 1.0, get_threads());
        let mut iteration = 0;
        let mut diff_norm = f32::MAX;
        while iteration < max_iter && diff_norm > f32::EPSILON {
            let expanded = Self::get_exp_sparse(matrix, expansion, get_threads())?;
            let update = Self::get_gamma_sparse(&expanded, inflation, get_threads());
            let mut difference = matrix.clone();
            for (&key, &value) in &update.values {
                *difference.values.entry(key).or_insert(0.0) -= value;
            }
            diff_norm = Self::sparse_matrix_get_norm(&difference, get_threads());
            *matrix = update;
            iteration += 1;
        }
        if iteration == max_iter {
            self.failed_to_converge += 1;
        }
        Ok(())
    }

    pub fn print_stats(
        sequence_count: usize,
        edges: &[Triplet],
        config: MclConfig,
        threads: usize,
    ) -> MclStatistics {
        let components = graph_components(sequence_count, edges);
        let mut component_sizes = Vec::new();
        let mut sparsities = Vec::new();
        let mut average_neighbors = Vec::new();
        let mut memories = Vec::new();
        for component in components.iter().filter(|component| component.len() > 1) {
            let members: BTreeSet<_> = component.iter().copied().collect();
            let local_edges = edges
                .iter()
                .filter(|edge| members.contains(&edge.row) && members.contains(&edge.col))
                .count();
            let size = component.len();
            let non_diagonal = edges
                .iter()
                .filter(|edge| {
                    edge.row != edge.col
                        && members.contains(&edge.row)
                        && members.contains(&edge.col)
                })
                .count();
            let sparsity = 1.0 - local_edges as f32 / (size * size) as f32;
            let neighbors = non_diagonal as f32 / size as f32;
            component_sizes.push(size);
            sparsities.push(sparsity);
            average_neighbors.push(neighbors);
            memories.push(if sparsity >= config.sparsity_switch {
                size as f32 * (1.0 + neighbors.powf(config.expansion)) * 12.0
            } else {
                4.0 * (size * size) as f32
            });
        }
        memories.sort_by(|left, right| right.total_cmp(left));
        let rough_memory_bytes = edges.len() as f32 * 12.0
            + memories
                .into_iter()
                .take(threads)
                .map(|value| 3.0 * value)
                .sum::<f32>();
        MclStatistics {
            elements: edges.len(),
            components: components.len(),
            non_singleton_components: components
                .iter()
                .filter(|component| component.len() > 1)
                .count(),
            component_sizes,
            sparsities,
            average_neighbors,
            rough_memory_bytes,
            ..MclStatistics::default()
        }
    }

    pub fn run(
        &mut self,
        sequence_ids: &[String],
        graph: &GraphHandle<impl AsRef<[u8]>>,
        config: MclConfig,
    ) -> Result<MclResult, String> {
        self.run_with_threads(sequence_ids, graph, config, || 1)
    }

    pub fn run_with_threads(
        &mut self,
        sequence_ids: &[String],
        graph: &GraphHandle<impl AsRef<[u8]>>,
        config: MclConfig,
        get_threads: impl Fn() -> usize,
    ) -> Result<MclResult, String> {
        self.run_impl(sequence_ids, graph, config, get_threads, false)
    }

    /// Process a single component already remapped by Source get_indices().
    /// Its member order is already final and is not re-derived.
    pub(crate) fn run_component_with_threads(
        &mut self,
        sequence_ids: &[String],
        graph: &GraphHandle<impl AsRef<[u8]>>,
        config: MclConfig,
        get_threads: impl Fn() -> usize,
    ) -> Result<MclResult, String> {
        self.run_impl(sequence_ids, graph, config, get_threads, true)
    }

    fn run_impl(
        &mut self,
        sequence_ids: &[String],
        graph: &GraphHandle<impl AsRef<[u8]>>,
        config: MclConfig,
        get_threads: impl Fn() -> usize,
        already_component: bool,
    ) -> Result<MclResult, String> {
        if graph.sequence_count != sequence_ids.len() {
            return Err("Graph and sequence counts differ".into());
        }
        for edge in &graph.edges {
            if edge.row >= graph.sequence_count || edge.col >= graph.sequence_count {
                return Err("Graph edge is outside the sequence range".into());
            }
        }

        let mut statistics = Self::print_stats(graph.sequence_count, &graph.edges, config, 1);
        let components = if already_component {
            if graph.sequence_count == 0 {
                Vec::new()
            } else {
                vec![(0..graph.sequence_count).collect()]
            }
        } else {
            graph_components(graph.sequence_count, &graph.edges)
        };
        let mut encoded = vec![0u64; graph.sequence_count];
        let mut next_cluster = 0u64;

        for order in components {
            if order.len() == 1 {
                encoded[order[0]] = MASK_SINGLE_NODE | next_cluster;
                next_cluster += 1;
                statistics.singleton_clusters += 1;
                continue;
            }

            let remap: BTreeMap<_, _> = order
                .iter()
                .enumerate()
                .map(|(local, &global)| (global, local))
                .collect();
            let mut triplets: Vec<_> = graph
                .edges
                .iter()
                .filter_map(|edge| {
                    Some(Triplet::new(
                        *remap.get(&edge.row)?,
                        *remap.get(&edge.col)?,
                        edge.value,
                    ))
                })
                .collect();
            let sparsity = 1.0 - triplets.len() as f32 / (order.len() * order.len()) as f32;
            let (sets, attractors) =
                if sparsity >= config.sparsity_switch && config.expansion.fract() == 0.0 {
                    statistics.sparse_calculations += 1;
                    let mut matrix =
                        Self::get_sparse_matrix_and_clear(&order, &mut triplets, config.symmetric);
                    self.markov_process_sparse_with_threads(
                        &mut matrix,
                        config.inflation,
                        config.expansion,
                        config.max_iter,
                        &get_threads,
                    )?;
                    sets_from_entries(order.len(), matrix.triplets())
                } else {
                    statistics.dense_calculations += 1;
                    let mut matrix =
                        Self::get_dense_matrix_and_clear(&order, &mut triplets, config.symmetric);
                    self.markov_process_dense(
                        &mut matrix,
                        config.inflation,
                        config.expansion,
                        config.max_iter,
                    );
                    let entries = (0..matrix.n).flat_map(|col| {
                        let matrix = &matrix;
                        (0..matrix.n).filter_map(move |row| {
                            let value = matrix[(row, col)];
                            (value.abs() > f32::EPSILON).then_some(Triplet::new(row, col, value))
                        })
                    });
                    sets_from_entries(order.len(), entries)
                };

            for set in sets {
                for &local in &set {
                    let mask = if attractors.contains(&local) {
                        MASK_ATTRACTOR_NODE
                    } else {
                        MASK_NORMAL_NODE
                    };
                    encoded[order[local]] = mask | next_cluster;
                }
                if set.len() == 1 {
                    statistics.singleton_clusters += 1;
                }
                next_cluster += 1;
            }
        }

        statistics.clusters = next_cluster as usize;
        statistics.failed_to_converge = self.failed_to_converge;
        let assignments = sequence_ids
            .iter()
            .zip(&encoded)
            .map(|(id, &value)| {
                let label = match value & MASK_INVERSE {
                    MASK_SINGLE_NODE => NodeLabel::Singleton,
                    MASK_ATTRACTOR_NODE => NodeLabel::Attractor,
                    MASK_NORMAL_NODE => NodeLabel::Normal,
                    _ => NodeLabel::Unassigned,
                };
                Assignment {
                    sequence_id: crate::util::sequence::seqid(id),
                    cluster_id: (label != NodeLabel::Unassigned)
                        .then_some((value & !MASK_INVERSE) + 1),
                    label,
                }
            })
            .collect();
        Ok(MclResult {
            assignments,
            encoded_assignments: encoded,
            statistics,
        })
    }
}

fn graph_components(sequence_count: usize, edges: &[Triplet]) -> Vec<Vec<usize>> {
    let mut union = UnionFind::new(sequence_count);
    for edge in edges {
        if edge.row < sequence_count && edge.col < sequence_count {
            union.merge(edge.row, edge.col);
        }
    }
    super::source_order::components(union.sets())
}

fn sets_from_entries(
    size: usize,
    entries: impl IntoIterator<Item = Triplet>,
) -> (Vec<Vec<usize>>, BTreeSet<usize>) {
    let mut union = UnionFind::new(size);
    let mut attractors = BTreeSet::new();
    for entry in entries {
        union.merge(entry.row, entry.col);
        if entry.row == entry.col {
            attractors.insert(entry.row);
        }
    }
    (union.sets(), attractors)
}

struct UnionFind {
    parent: Vec<usize>,
    rank: Vec<u32>,
}

impl UnionFind {
    fn new(size: usize) -> Self {
        Self {
            parent: (0..size).collect(),
            rank: vec![0; size],
        }
    }

    fn root(&mut self, value: usize) -> usize {
        if self.parent[value] != value {
            self.parent[value] = self.root(self.parent[value]);
        }
        self.parent[value]
    }

    fn merge(&mut self, left: usize, right: usize) {
        let mut left = self.root(left);
        let mut right = self.root(right);
        if left == right {
            return;
        }
        if self.rank[left] < self.rank[right] {
            std::mem::swap(&mut left, &mut right);
        }
        self.parent[right] = left;
        if self.rank[left] == self.rank[right] {
            self.rank[left] += 1;
        }
    }

    fn sets(&mut self) -> Vec<Vec<usize>> {
        let mut sets = BTreeMap::<usize, Vec<usize>>::new();
        for value in 0..self.parent.len() {
            sets.entry(self.root(value)).or_default().push(value);
        }
        let mut sets: Vec<_> = sets.into_values().collect();
        // Source assigns set IDs on the first member, not representative ID.
        sets.sort_by_key(|set| set[0]);
        sets
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(left: f32, right: f32) {
        assert!((left - right).abs() < 1e-4, "{left} != {right}");
    }

    #[test]
    fn dense_and_sparse_expansion_and_inflation_match() {
        let triplets = [
            Triplet::new(0, 0, 0.5),
            Triplet::new(1, 0, 0.5),
            Triplet::new(0, 1, 0.25),
            Triplet::new(1, 1, 0.75),
        ];
        let dense = DenseMatrix::from_triplets(2, &triplets, false);
        let sparse = SparseMatrix::from_triplets(2, &triplets, false);
        let dense_squared = Mcl::get_exp_dense(&dense, 2.0);
        let sparse_squared = Mcl::get_exp_sparse(&sparse, 2.0, 2).unwrap();
        for entry in sparse_squared.triplets() {
            close(dense_squared[(entry.row, entry.col)], entry.value);
        }
        let dense_gamma = Mcl::get_gamma_dense(&dense_squared, 2.0);
        let sparse_gamma = Mcl::get_gamma_sparse(&sparse_squared, 2.0, 2);
        for entry in sparse_gamma.triplets() {
            close(dense_gamma[(entry.row, entry.col)], entry.value);
        }
    }

    #[test]
    fn fractional_dense_power_handles_diagonal_matrix() {
        let matrix = DenseMatrix::from_triplets(
            2,
            &[Triplet::new(0, 0, 4.0), Triplet::new(1, 1, 9.0)],
            false,
        );
        let root = Mcl::get_exp_dense(&matrix, 0.5);
        close(root[(0, 0)], 2.0);
        close(root[(1, 1)], 3.0);
        close(root[(0, 1)], 0.0);
    }

    #[test]
    fn graph_defaults_and_matrix_constructors_preserve_source_rules() {
        let graph = get_graph_handle(2, &[], true, None, None);
        assert_eq!(graph.similarity, "normalized_bitscore_global");
        assert_eq!(graph.threshold, Some(50.0));
        assert_eq!(
            Mcl::get_description(),
            "Markov clustering according to doi:10.1137/040608635"
        );

        let mut entries = vec![Triplet::new(0, 1, 3.0)];
        let dense = Mcl::get_dense_matrix_and_clear(&[4, 8], &mut entries, true);
        assert!(entries.is_empty());
        assert_eq!(dense[(0, 1)], 3.0);
        assert_eq!(dense[(1, 0)], 3.0);
    }

    #[test]
    fn run_clusters_components_and_labels_singletons() {
        let ids = vec![
            "a description".to_owned(),
            "b".to_owned(),
            "c".to_owned(),
            "d".to_owned(),
        ];
        let edges = vec![
            Triplet::new(0, 0, 1.0),
            Triplet::new(0, 1, 0.9),
            Triplet::new(1, 1, 1.0),
            Triplet::new(2, 2, 1.0),
        ];
        let graph = get_graph_handle(ids.len(), &edges, true, None, None);
        let mut mcl = Mcl::default();
        let result = mcl
            .run(
                &ids,
                &graph,
                MclConfig {
                    max_iter: 20,
                    sparsity_switch: 1.0,
                    ..MclConfig::default()
                },
            )
            .unwrap();
        assert_eq!(result.assignments.len(), 4);
        assert_eq!(result.assignments[0].sequence_id, "a");
        assert_eq!(result.assignments[3].label, NodeLabel::Singleton);
        assert_eq!(result.statistics.components, 3);
        assert!(result.statistics.clusters >= 3);
    }

    #[test]
    fn sparse_fractional_expansion_matches_source_error() {
        let matrix = SparseMatrix::from_triplets(1, &[Triplet::new(0, 0, 1.0)], false);
        assert_eq!(
            Mcl::get_exp_sparse(&matrix, 1.5, 1).unwrap_err(),
            "Eigen does not provide an eigenvalue solver for sparse matrices"
        );
    }

    /// The pre-round-24 kernels, which scanned the whole map per column. The
    /// column-indexed kernels must give the same triplets, bit for bit.
    fn reference_multiply(lhs: &SparseMatrix, rhs: &SparseMatrix) -> Vec<Triplet> {
        let mut result = Vec::new();
        for col in 0..rhs.n {
            let rhs_column: Vec<_> = rhs
                .values
                .iter()
                .filter(|((_, entry_col), _)| *entry_col == col)
                .map(|(&(row, _), &value)| (row, value))
                .collect();
            let mut column = vec![0.0f32; lhs.n];
            for (k, y) in rhs_column {
                for (&(row, _), &x) in lhs.values.iter().filter(|((_, c), _)| *c == k) {
                    column[row] += x * y;
                }
            }
            for (row, value) in column.into_iter().enumerate() {
                if value.abs() > f32::EPSILON {
                    result.push(Triplet::new(row, col, value));
                }
            }
        }
        result
    }

    fn reference_gamma(input: &SparseMatrix, r: f32) -> Vec<Triplet> {
        let mut result = Vec::new();
        for col in 0..input.n {
            let column: Vec<_> = input
                .values
                .iter()
                .filter(|((_, entry_col), _)| *entry_col == col)
                .map(|(&(row, _), &value)| (row, value))
                .collect();
            let sum = column.iter().map(|(_, value)| value.powf(r)).sum::<f32>();
            for (row, value) in column {
                let value = value.powf(r) / sum;
                if value.abs() > f32::EPSILON {
                    result.push(Triplet::new(row, col, value));
                }
            }
        }
        result
    }

    fn random_sparse(n: usize, per_column: usize, seed: u64) -> SparseMatrix {
        let mut rng = crate::util::process_rng::Mt19937_64::new(seed);
        let mut triplets = Vec::new();
        for col in 0..n {
            for _ in 0..per_column {
                let row = (rng.next_u64() % n as u64) as usize;
                // Mixed signs exercise cancellation to (near) zero.
                let value = rng.uniform(-1.0, 1.0) as f32;
                triplets.push(Triplet::new(row, col, value));
            }
        }
        SparseMatrix::from_triplets(n, &triplets, true)
    }

    fn bits(triplets: &[Triplet]) -> Vec<(usize, usize, u32)> {
        let mut out: Vec<_> = triplets
            .iter()
            .map(|t| (t.row, t.col, t.value.to_bits()))
            .collect();
        out.sort_unstable();
        out
    }

    #[test]
    fn column_indexed_sparse_kernels_match_full_scan_bit_for_bit() {
        for (n, per_column, seed) in [(1, 1, 1), (7, 2, 2), (60, 3, 3), (150, 9, 4)] {
            let lhs = random_sparse(n, per_column, seed);
            let rhs = random_sparse(n, per_column, seed + 100);
            let expected = bits(&reference_multiply(&lhs, &rhs));
            for threads in [1, 2, 3] {
                let actual: Vec<_> = (0..threads)
                    .flat_map(|thread| Mcl::sparse_matrix_multiply(&lhs, &rhs, thread, threads))
                    .collect();
                assert_eq!(bits(&actual), expected, "multiply n={n} threads={threads}");
                for r in [1.0f32, 2.0, 1.7] {
                    let actual: Vec<_> = (0..threads)
                        .flat_map(|thread| Mcl::sparse_matrix_get_gamma(&lhs, r, thread, threads))
                        .collect();
                    assert_eq!(
                        bits(&actual),
                        bits(&reference_gamma(&lhs, r)),
                        "gamma n={n} r={r} threads={threads}"
                    );
                }
            }
        }
    }

    #[test]
    fn sparse_markov_process_scales_with_nonzeros() {
        // A 20000-node chain (about 3 entries per column). The full-scan
        // kernels needed minutes for this; the indexed ones take well under a
        // second in release builds.
        let n = 20_000;
        let mut triplets = Vec::new();
        for i in 0..n {
            triplets.push(Triplet::new(i, i, 1.0));
            if i + 1 < n {
                triplets.push(Triplet::new(i, i + 1, 0.5));
            }
        }
        let mut matrix = SparseMatrix::from_triplets(n, &triplets, true);
        let start = std::time::Instant::now();
        let mut mcl = Mcl::default();
        mcl.markov_process_sparse(&mut matrix, 2.0, 2.0, 3, 1).unwrap();
        assert!(matrix.values.len() >= n);
        assert!(
            start.elapsed() < std::time::Duration::from_secs(if cfg!(debug_assertions) {
                120
            } else {
                20
            }),
            "sparse MCL took {:?}",
            start.elapsed()
        );
    }
}
