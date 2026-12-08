//! This module implements the R1CS equivalent of `ark_ed_on_bls48_607`.
//!
//! It implements field variables for `crate::Fq`,
//! and group variables for `crate::EdwardsProjective`.
//!
//! The field underlying these constraints is `crate::Fq`.

mod curves;
mod fields;

pub use curves::*;
pub use fields::*;
