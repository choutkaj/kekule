//! Disjoint sets: unions named by a root, and members added after them.

use kekule_core::math::DisjointSets;

fn roots(sets: &mut DisjointSets, members: usize) -> Vec<usize> {
    (0..members).map(|member| sets.find(member)).collect()
}

#[test]
fn a_union_is_named_by_its_lowest_member() {
    let mut sets = DisjointSets::new(6);
    assert_eq!(sets.union(4, 5), 4);
    assert_eq!(sets.union(5, 2), 2);
    assert_eq!(sets.union(2, 4), 2);
    assert_eq!(roots(&mut sets, 6), [0, 1, 2, 3, 2, 2]);
}

#[test]
fn a_directed_union_keeps_the_chosen_root() {
    let mut sets = DisjointSets::new(5);
    assert_eq!(sets.union_into(3, 1), 3);
    assert_eq!(sets.union_into(4, 1), 4);
    assert_eq!(sets.union_into(1, 0), 4);
    assert_eq!(sets.union_into(3, 0), 4);
    assert_eq!(roots(&mut sets, 5), [4, 4, 2, 4, 4]);
}

#[test]
fn members_can_be_added_after_a_union() {
    let mut sets = DisjointSets::default();
    let (first, second) = (sets.add(), sets.add());
    assert_eq!(sets.union(first, second), 0);
    let third = sets.add();
    assert_eq!(sets.find(third), 2);
    assert_eq!(sets.union(third, second), 0);
    assert_eq!(roots(&mut sets, 3), [0, 0, 0]);
}
