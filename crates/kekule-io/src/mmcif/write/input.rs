//! [`MmcifWriteInput`]: what [`write`](crate::mmcif::write) writes.

use super::MmcifBlockSource;
use crate::formats::macromolecular::{StructureInterpretation, StructureSetInterpretation};
use crate::provenance::{SourcedStructure, SourcedStructureSet};
use kekule_core::structure::{Structure, StructureSet, StructureView};

/// What [`write`](crate::mmcif::write) writes: one block (`&structure`, a
/// structure set, a view, an interpretation, or an [`MmcifBlockSource`]),
/// or blocks as an array, a `Vec`, a borrowed slice, array or `Vec`, or a
/// mapped iterator (`iter.map(..)`) of anything that converts into an
/// [`MmcifBlockSource`]. Collect other iterators of blocks into a `Vec`
/// first.
pub trait MmcifWriteInput<'a>: sealed::Sealed<'a> {}

pub(crate) mod sealed {
    use super::MmcifBlockSource;

    /// The blocks of an input, in order.
    pub trait Sealed<'a> {
        fn into_blocks(self) -> Vec<MmcifBlockSource<'a>>;
    }
}

/// The blocks of `input`, in order.
pub(crate) fn blocks<'a>(input: impl MmcifWriteInput<'a>) -> Vec<MmcifBlockSource<'a>> {
    sealed::Sealed::into_blocks(input)
}

macro_rules! single_blocks {
    ($($single:ty),* $(,)?) => {$(
        impl<'a> sealed::Sealed<'a> for $single {
            fn into_blocks(self) -> Vec<MmcifBlockSource<'a>> {
                vec![self.into()]
            }
        }

        impl<'a> MmcifWriteInput<'a> for $single {}
    )*};
}

single_blocks! {
    &'a Structure,
    &'a StructureSet,
    StructureView<'a>,
    &'a SourcedStructure,
    &'a SourcedStructureSet,
    &'a StructureInterpretation,
    &'a StructureSetInterpretation,
    MmcifBlockSource<'a>,
}

macro_rules! block_containers {
    ($(impl[$($generics:tt)*] for $container:ty where $item:ty;)*) => {$(
        impl<$($generics)*> sealed::Sealed<'a> for $container
        where
            $item: Into<MmcifBlockSource<'a>>,
        {
            fn into_blocks(self) -> Vec<MmcifBlockSource<'a>> {
                self.into_iter().map(Into::into).collect()
            }
        }

        impl<$($generics)*> MmcifWriteInput<'a> for $container
        where
            $item: Into<MmcifBlockSource<'a>>,
        {
        }
    )*};
}

block_containers! {
    impl['a, B, const N: usize] for [B; N] where B;
    impl['a, B] for Vec<B> where B;
    impl['a, T] for &'a [T] where &'a T;
    impl['a, T, const N: usize] for &'a [T; N] where &'a T;
    impl['a, T] for &'a Vec<T> where &'a T;
}

impl<'a, I, F, B> sealed::Sealed<'a> for std::iter::Map<I, F>
where
    I: Iterator,
    F: FnMut(I::Item) -> B,
    B: Into<MmcifBlockSource<'a>>,
{
    fn into_blocks(self) -> Vec<MmcifBlockSource<'a>> {
        self.map(Into::into).collect()
    }
}

impl<'a, I, F, B> MmcifWriteInput<'a> for std::iter::Map<I, F>
where
    I: Iterator,
    F: FnMut(I::Item) -> B,
    B: Into<MmcifBlockSource<'a>>,
{
}
