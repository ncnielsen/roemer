//! What a computer keeps for each of its own cards. Cards are numbered through the whole run: first those of the computer
//! with the run file, then the other's.

use std::ops::{Index, IndexMut, Range};

/// One `T` for each card of this computer, by the card's number in the run.
#[derive(Clone, Debug)]
pub(super) struct Here<T> {
    first: usize,
    each: Vec<T>,
}

impl<T> Here<T> {
    /// `each`, from card `first` on.
    pub fn new(first: usize, each: Vec<T>) -> Self {
        Self { first, each }
    }

    /// The numbers of these cards.
    pub fn numbers(&self) -> Range<usize> {
        self.first..self.first + self.each.len()
    }

    pub fn has(&self, card: usize) -> bool {
        self.numbers().contains(&card)
    }

    pub fn iter(&self) -> impl Iterator<Item = &T> {
        self.each.iter()
    }

    pub fn iter_mut(&mut self) -> impl Iterator<Item = &mut T> {
        self.each.iter_mut()
    }

    /// Those of all these cards, in order.
    pub fn each(&self) -> &[T] {
        &self.each
    }

    /// One `U` for each of the same cards.
    pub fn map<U>(&self, f: impl FnMut(usize) -> U) -> Here<U> {
        Here { first: self.first, each: self.numbers().map(f).collect() }
    }

    pub fn try_map<U, E>(&self, f: impl FnMut(usize) -> Result<U, E>) -> Result<Here<U>, E> {
        Ok(Here { first: self.first, each: self.numbers().map(f).collect::<Result<_, E>>()? })
    }

    /// Those of two different cards.
    pub fn two(&mut self, a: usize, b: usize) -> [&mut T; 2] {
        self.each.get_disjoint_mut([a - self.first, b - self.first]).expect("two different cards")
    }
}

impl<T> Index<usize> for Here<T> {
    type Output = T;
    fn index(&self, card: usize) -> &T {
        &self.each[card - self.first]
    }
}

impl<T> IndexMut<usize> for Here<T> {
    fn index_mut(&mut self, card: usize) -> &mut T {
        &mut self.each[card - self.first]
    }
}
