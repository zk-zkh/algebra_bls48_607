#![cfg_attr(not(feature = "std"), no_std)]
#![deny(
    warnings,
    unused,
    future_incompatible,
    nonstandard_style,
    rust_2018_idioms
)]
#![forbid(unsafe_code)]

//! This library implements a complete twisted Edwards curve whose base field is
//! the scalar field of the curve BLS48-607. This allows defining cryptographic
//! primitives (such as Schnorr signatures and Pedersen hashes) efficiently
//! inside arithmetic circuits over BLS48-607's scalar field.
//!
//! Curve information:
//! * Base field: q =
//!   6803764994037395332434128118853152100355896143269918576773816475678082520124274885955166836549489255007954959862946437029767291877106429638125576419436134400000001
//! * Scalar field: r =
//!   850470624254674416554266014856644012544487017908739822096727059459760315015534361318535423942981552169199108345522467820245840807050785204353071437991182642702091
//! * Cofactor: h = 8
//! * Curve equation: ax^2 + y^2 = 1 + dx^2y^2, where
//!   * a = -1
//!   * d = -(11000 / 11001) mod q

#[cfg(feature = "r1cs")]
pub mod constraints;
mod curves;
mod fields;

pub use curves::*;
pub use fields::*;
