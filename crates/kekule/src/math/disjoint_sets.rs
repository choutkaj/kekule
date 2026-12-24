//! Disjoint sets (union-find) of dense indices.

/// Disjoint sets of the members `0..n`, each named by one of its members,
/// its root. The caller chooses which root a union keeps, so results that
/// follow roots do not depend on how the sets are stored.
#[derive(Debug, Clone, Default)]
pub(crate) struct DisjointSets {
    parents: Vec<usize>,
}

impl DisjointSets {
    /// `members` sets of one member each.
    pub(crate) fn new(members: usize) -> Self {
        Self {
            parents: (0..members).collect(),
        }
    }

    /// Adds a set of one new member and returns it.
    pub(crate) fn add(&mut self) -> usize {
        let member = self.parents.len();
        self.parents.push(member);
        member
    }

    /// The root of `member`'s set.
    pub(crate) fn find(&mut self, mut member: usize) -> usize {
        // Halving the path keeps later searches short.
        while self.parents[member] != member {
            self.parents[member] = self.parents[self.parents[member]];
            member = self.parents[member];
        }
        member
    }

    /// Joins the set of `other` to the set of `kept`, whose root names the
    /// union, and returns that root.
    pub(crate) fn union_into(&mut self, kept: usize, other: usize) -> usize {
        let (root, child) = (self.find(kept), self.find(other));
        self.parents[child] = root;
        root
    }

    /// Joins two sets and returns the root of the union: the lower of the
    /// two roots, so that a set built this way alone is named by its lowest
    /// member.
    pub(crate) fn union(&mut self, first: usize, second: usize) -> usize {
        let (a, b) = (self.find(first), self.find(second));
        self.union_into(a.min(b), a.max(b))
    }
}

#[cfg(test)]
mod tests;
