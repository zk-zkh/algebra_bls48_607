use ark_ec::{
    bls48,
    bls48::Bls48Config,
    models::CurveConfig,
    scalar_mul::glv::GLVConfig,
    short_weierstrass::{Affine, SWCurveConfig},
    AffineRepr,
};
use ark_ff::{biginteger::arithmetic::find_naf, AdditiveGroup, BigInt, MontFp, PrimeField, Zero};

use crate::{Fq, Fr};

pub type G1Affine = bls48::G1Affine<crate::Config>;
pub type G1Projective = bls48::G1Projective<crate::Config>;

#[derive(Clone, Default, PartialEq, Eq)]
pub struct Config;

impl CurveConfig for Config {
    type BaseField = Fq;
    type ScalarField = Fr;

    /// COFACTOR = (u - 1)^2 / 3 = 75330770304652563627
    const COFACTOR: &'static [u64] = &[0x156ca878f95c54ab, 0x4];

    /// COFACTOR_INV = COFACTOR^{-1} mod r
    const COFACTOR_INV: Fr = MontFp!("6803764983175297387131616631977527749999167863825980487656632779716105623671170165000714841068607891043802594686787831517128340310870912640130849714305314315560937");
}

impl SWCurveConfig for Config {
    /// COEFF_A = 0
    const COEFF_A: Fq = Fq::ZERO;

    /// COEFF_B = 6
    const COEFF_B: Fq = MontFp!("6");

    /// AFFINE_GENERATOR_COEFFS = (G1_GENERATOR_X, G1_GENERATOR_Y)
    const GENERATOR: G1Affine = G1Affine::new_unchecked(G1_GENERATOR_X, G1_GENERATOR_Y);

    /// Correctness:
    /// Substituting (0, 0) into the curve equation gives 0^2 = b.
    /// Since b is not zero, the point (0, 0) is not on the curve.
    /// Therefore, we can safely use (0, 0) as a flag for the zero point.
    type ZeroFlag = ();

    #[inline(always)]
    fn mul_by_a(_: Self::BaseField) -> Self::BaseField {
        Self::BaseField::zero()
    }

    #[inline]
    fn mul_projective(p: &G1Projective, scalar: &[u64]) -> G1Projective {
        let s = Self::ScalarField::from_sign_and_limbs(true, scalar);
        GLVConfig::glv_mul_projective(*p, s)
    }

    #[inline]
    fn is_in_correct_subgroup_assuming_on_curve(p: &G1Affine) -> bool {
        // Check that [u^8]P + endomorphism(P) == O.
        // Since (phi + 1 - u^8)(phi + u^8) = -(u^16 - u^8 + 1) = -r in End(E),
        // this holds if and only if P is in the prime-order subgroup G1.
        if p.is_zero() {
            return true;
        }
        let naf = find_naf(crate::Config::X);
        let mut acc = p.into_group();
        for _ in 0..8 {
            acc = mul_by_naf(acc, &naf);
        }
        let endomorphism_p = endomorphism(p);
        (acc + endomorphism_p).is_zero()
    }
}

impl GLVConfig for Config {
    const ENDO_COEFFS: &'static [Self::BaseField] = &[BETA];

    /// LAMBDA = (-u^8) mod r
    const LAMBDA: Self::ScalarField = MontFp!("6803764994037395332434128118853152100355896143269918576773816475678082520124274883346764069713547690963598740154002226187620881531904550803836289478872268800000001");

    const SCALAR_DECOMP_COEFFS: [(bool, <Self::ScalarField as PrimeField>::BigInt); 4] = [
        (
            true,
            BigInt!("2608402766835941564044356219708944210842146410345201878834289286940563865600000000"),
        ),
        (true, BigInt!("1")),
        (false, BigInt!("1")),
        (
            true,
            BigInt!("2608402766835941564044356219708944210842146410345201878834289286940563865599999999"),
        ),
    ];

    fn endomorphism(p: &G1Projective) -> G1Projective {
        let mut res = *p;
        res.x *= Self::ENDO_COEFFS[0];
        res
    }

    fn endomorphism_affine(p: &Affine<Self>) -> Affine<Self> {
        let mut res = *p;
        res.x *= Self::ENDO_COEFFS[0];
        res
    }
}

/// G1_GENERATOR_X
pub const G1_GENERATOR_X: Fq = MontFp!("127155346471352920335480467974893961896040575926049877509092771756196311249014932638330771199935940823509218512615695128172072729137625695556033662973653055255441322086473965996754482");

/// G1_GENERATOR_Y
pub const G1_GENERATOR_Y: Fq = MontFp!("83655248128202342771788688294108314631784682620056987891537327316184355122257471232504109174716941638236105096559910376657546500052807201452682040600808333079773501450159955734080551");

/// BETA is a non-trivial cubic root of unity in Fq such that phi(x, y) = (BETA * x, y) = [-u^8]P on G1.
pub const BETA: Fq = MontFp!("102281275680784816696151093788764784997952669148452627293762713548108563044104744094581982172082065458545056649906134650438666146791638741884845965737299476012745608014332158");

pub fn endomorphism(p: &Affine<Config>) -> Affine<Config> {
    // Endomorphism of the points on the curve:
    // endomorphism(x, y) = (BETA * x, y)
    // where BETA is a non-trivial cubic root of unity in Fq.
    let mut res = *p;
    res.x *= BETA;
    res
}

#[inline]
fn mul_by_naf(p: G1Projective, naf: &[i8]) -> G1Projective {
    let neg_p = -p;
    let mut res = p;
    for &digit in naf.iter().rev().skip(1) {
        res.double_in_place();
        match digit {
            1 => res += p,
            -1 => res += neg_p,
            _ => {},
        }
    }
    res
}

#[cfg(test)]
mod test {
    use super::*;
    use ark_std::{rand::Rng, UniformRand};

    fn sample_unchecked() -> Affine<Config> {
        let mut rng = ark_std::test_rng();
        loop {
            let x = Fq::rand(&mut rng);
            let greatest = rng.gen();

            if let Some(p) = Affine::get_point_from_x_unchecked(x, greatest) {
                return p;
            }
        }
    }

    #[test]
    fn test_cofactor_clearing() {
        const SAMPLES: usize = 20;
        for _ in 0..SAMPLES {
            let p: Affine<Config> = sample_unchecked();
            let p = p.clear_cofactor();
            assert!(p.is_on_curve());
            assert!(p.is_in_correct_subgroup_assuming_on_curve());
        }
    }
}
