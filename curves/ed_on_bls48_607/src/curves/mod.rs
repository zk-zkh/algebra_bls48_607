use ark_ec::{
    models::CurveConfig,
    twisted_edwards::{Affine, MontCurveConfig, Projective, TECurveConfig},
};
use ark_ff::MontFp;

use crate::{fq::Fq, fr::Fr};

#[cfg(test)]
mod tests;

pub type EdwardsAffine = Affine<EdwardsConfig>;
pub type EdwardsProjective = Projective<EdwardsConfig>;

#[derive(Clone, Default, PartialEq, Eq)]
pub struct EdwardsConfig;

impl CurveConfig for EdwardsConfig {
    type BaseField = Fq;
    type ScalarField = Fr;

    /// COFACTOR = 8
    const COFACTOR: &'static [u64] = &[8];

    /// COFACTOR_INV = 8^{-1} mod r
    const COFACTOR_INV: Fr = MontFp!(
        "531544140159171510346416259285402507840304386192962388810454412162350196884708975824084639964363470105749442715951542387653650504406740752720669648744489151688807"
    );
}

impl TECurveConfig for EdwardsConfig {
    /// COEFF_A = -1
    const COEFF_A: Fq = MontFp!("-1");

    /// COEFF_D = -(11000 / 11001) mod q
    const COEFF_D: Fq = MontFp!(
        "2524585829075597468138906552236939084960709758824453016124963080966996895477437513359602856721663043263564416522184106531725305466989223323591364689040841798091082"
    );

    const GENERATOR: EdwardsAffine = EdwardsAffine::new_unchecked(GENERATOR_X, GENERATOR_Y);

    type MontCurveConfig = EdwardsConfig;

    /// Multiplication by `a = -1` is just negation.
    #[inline(always)]
    fn mul_by_a(elem: Self::BaseField) -> Self::BaseField {
        -elem
    }
}

impl MontCurveConfig for EdwardsConfig {
    /// COEFF_A = 44002
    const COEFF_A: Fq = MontFp!("44002");

    /// COEFF_B = -44004
    const COEFF_B: Fq = MontFp!("-44004");

    type TECurveConfig = EdwardsConfig;
}

/// GENERATOR_X
pub const GENERATOR_X: Fq = MontFp!(
    "1861784210162147162735285266781950106438183584285416634073727674219369140064261981337921293364723972186269284448710619252974177610152739042457050100576321190190776"
);

/// GENERATOR_Y
pub const GENERATOR_Y: Fq = MontFp!(
    "4353045851774416449423740540838019062364328787431978634605294635769073719701773186401247450391202006872405975734880700470284378196543559261963980016298656736943326"
);
