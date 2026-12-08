#![cfg_attr(not(feature = "std"), no_std)]
#![deny(
    warnings,
    unused,
    future_incompatible,
    nonstandard_style,
    rust_2018_idioms
)]
#![forbid(unsafe_code)]

//! This library implements the BLS48-607 pairing-friendly elliptic curve.
//! The name denotes that it is a Barreto--Lynn--Scott curve of embedding degree
//! 48, defined over a 607-bit (prime) field.
//!
//! Curve information:
//! * Seed: u = -15033040640 = -2^34 + 2^31 - 2^19 - 2^17 + 2^8
//! * Base field: q = 512532857972666846935801702603600498162106669035736623357818487997210636608640055782182065916431802027769187647458676371005403624821301498184467848349817725313805850089693758419522987
//! * Scalar field: r = 6803764994037395332434128118853152100355896143269918576773816475678082520124274885955166836549489255007954959862946437029767291877106429638125576419436134400000001
//! * valuation(q - 1, 2) = 1
//! * valuation(r - 1, 2) = 64
//! * G1 curve equation: y^2 = x^3 + 6
//! * G2 curve equation (D-type sextic twist): y^2 = x^3 + 6/w over Fq8

#[cfg(feature = "curve")]
mod curves;
mod fields;

#[cfg(feature = "curve")]
pub use curves::*;
pub use fields::*;
