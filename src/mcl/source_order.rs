//! MCL component order.
//!
//! Source `get_indices()` copies each component out of an
//! `std::unordered_set<int64_t>` and `MCL::run` then sorts the component
//! indices by size with `std::sort` (mcl.cpp:368-377). Both the unordered-set
//! iteration order and the sort's tie order are unspecified and differ
//! between C++ standard libraries, so the port does not emulate either: the
//! members of a component are listed in ascending vertex order and
//! equal-size components keep their first-member order (round 23 TO-3,
//! AUDIT_DECISIONS.md).

/// Source get_indices(): components ordered by their first (smallest)
/// member, members ascending. This order also determines serialized
/// checkpoint block headers. Work-size sorting belongs to MCL::run and must
/// not be applied while dumping a graph.
pub(super) fn indexed_components(mut components: Vec<Vec<usize>>) -> Vec<Vec<usize>> {
    for component in &mut components {
        component.sort_unstable();
    }
    components.sort_by_key(|component| component[0]);
    components
}

/// Source get_indices(), followed by MCL::run's size-only sort (largest
/// first; stable, so ties keep the get_indices() order).
pub(super) fn components(components: Vec<Vec<usize>>) -> Vec<Vec<usize>> {
    let mut components = indexed_components(components);
    components.sort_by_key(|component| std::cmp::Reverse(component.len()));
    components
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn components_are_ordered_deterministically() {
        let input = vec![vec![7, 3], vec![5], vec![9, 2, 4], vec![0, 8], vec![1, 6]];
        assert_eq!(
            indexed_components(input.clone()),
            vec![vec![0, 8], vec![1, 6], vec![2, 4, 9], vec![3, 7], vec![5]]
        );
        assert_eq!(
            components(input),
            vec![vec![2, 4, 9], vec![0, 8], vec![1, 6], vec![3, 7], vec![5]]
        );
    }
}
