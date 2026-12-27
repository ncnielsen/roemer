//! The lower layer. The word after `WRONG:` is the module that the line uses.
//! In a comment it does not count: crate::high::big().

mod inner;

use crate::high::Big; // WRONG: high
use crate::{
    high::{
        big as renamed, // WRONG: high
        deep::Deep, // WRONG: high::deep
    },
    low::inner::passed_on, // WRONG: high
};
use crate::high; // WRONG: high

pub struct Small;

/* nor here: use crate::high::Big; /* crate::high::big() */ crate::high::big() */
pub fn small<'a>(x: &'a str) -> char {
    let texts = ["crate::high::big()", r#"use "crate::high::Big";"#, x];
    let _ = b"\"crate::high::big()";
    renamed();
    high::big(); // WRONG: high
    let _ = high::deep::Deep; // WRONG: high::deep
    if texts.is_empty() { '"' } else { '\'' }
}

#[cfg(test)]
mod tests {
    use crate::high::Big;
    fn f() {
        super::renamed();
    }
}
pub fn after_the_tests(_: crate::high::Big) {} // WRONG: high

#[cfg(test)]
use crate::high::big;

#[cfg(not(test))]
use crate::high::big as outside_tests; // WRONG: high
