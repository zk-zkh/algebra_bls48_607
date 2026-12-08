use ark_ec::bls48::{Bls48, Bls48Config, TwistType};

use crate::{Fq, Fq24Config, Fq2Config, Fq48Config, Fq4Config, Fq8Config};

pub mod g1;
pub mod g2;

#[cfg(test)]
mod tests;

pub use self::{
    g1::{G1Affine, G1Projective},
    g2::{G2Affine, G2Projective},
};

pub type Bls48_607 = Bls48<Config>;

pub struct Config;

impl Bls48Config for Config {
    /// |u| = 15033040640 = 0x38009ff00 (u = -2^34 + 2^31 - 2^19 - 2^17 + 2^8)
    const X: &'static [u64] = &[0x38009ff00];
    const X_IS_NEGATIVE: bool = true;
    const TWIST_TYPE: TwistType = TwistType::D;
    type Fp = Fq;
    type Fp2Config = Fq2Config;
    type Fp4Config = Fq4Config;
    type Fp8Config = Fq8Config;
    type Fp24Config = Fq24Config;
    type Fp48Config = Fq48Config;
    type G1Config = self::g1::Config;
    type G2Config = self::g2::Config;
}
