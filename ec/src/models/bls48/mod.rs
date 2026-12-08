use crate::{
    models::{short_weierstrass::SWCurveConfig, CurveConfig},
    pairing::{MillerLoopOutput, Pairing, PairingOutput},
    AffineRepr,
};
use ark_ff::{
    biginteger::arithmetic::find_naf,
    fields::{
        fp2::Fp2Config,
        fp24_3over8::Fp24Config,
        fp48_2over3over8::{Fp48, Fp48Config},
        fp4_2over2::Fp4Config,
        fp8_2over4::{Fp8, Fp8Config},
    },
    CyclotomicMultSubgroup, Field, PrimeField,
};
use ark_std::{cfg_chunks_mut, marker::PhantomData, vec::*};
use educe::Educe;
use num_traits::One;

#[cfg(feature = "parallel")]
use rayon::prelude::*;

/// A particular BLS48 group can have G2 being either a multiplicative or a
/// divisive twist.
pub enum TwistType {
    M,
    D,
}

pub trait Bls48Config: 'static + Sized {
    /// Parameterizes the BLS48 family (absolute value `|u|`).
    const X: &[u64];
    /// Is `Self::X` negative?
    const X_IS_NEGATIVE: bool;
    /// What kind of twist is this?
    const TWIST_TYPE: TwistType;

    type Fp: PrimeField + Into<<Self::Fp as PrimeField>::BigInt>;
    type Fp2Config: Fp2Config<Fp = Self::Fp>;
    type Fp4Config: Fp4Config<Fp2Config = Self::Fp2Config>;
    type Fp8Config: Fp8Config<Fp4Config = Self::Fp4Config>;
    type Fp24Config: Fp24Config<Fp8Config = Self::Fp8Config>;
    type Fp48Config: Fp48Config<Fp24Config = Self::Fp24Config>;
    type G1Config: SWCurveConfig<BaseField = Self::Fp>;
    type G2Config: SWCurveConfig<
        BaseField = Fp8<Self::Fp8Config>,
        ScalarField = <Self::G1Config as CurveConfig>::ScalarField,
    >;

    fn multi_miller_loop(
        a: impl IntoIterator<Item = impl Into<G1Prepared<Self>>>,
        b: impl IntoIterator<Item = impl Into<G2Prepared<Self>>>,
    ) -> MillerLoopOutput<Bls48<Self>> {
        use itertools::Itertools;

        let mut pairs = a
            .into_iter()
            .zip_eq(b)
            .filter_map(|(p, q)| {
                let (p, q) = (p.into(), q.into());
                match !p.is_zero() && !q.is_zero() {
                    true => Some((p, q.ell_coeffs.into_iter())),
                    false => None,
                }
            })
            .collect::<Vec<_>>();

        let x_naf = find_naf(Self::X);

        let mut f = cfg_chunks_mut!(pairs, 4)
            .map(|pairs| {
                let mut f = <Bls48<Self> as Pairing>::TargetField::one();
                for &digit in x_naf.iter().rev().skip(1) {
                    f.square_in_place();
                    for (p, coeffs) in pairs.iter_mut() {
                        Bls48::<Self>::ell(&mut f, &coeffs.next().unwrap(), &p.0);
                    }
                    if digit != 0 {
                        for (p, coeffs) in pairs.iter_mut() {
                            Bls48::<Self>::ell(&mut f, &coeffs.next().unwrap(), &p.0);
                        }
                    }
                }
                f
            })
            .product::<<Bls48<Self> as Pairing>::TargetField>();

        if Self::X_IS_NEGATIVE {
            f.cyclotomic_inverse_in_place();
        }
        MillerLoopOutput(f)
    }

    fn final_exponentiation(
        f: MillerLoopOutput<Bls48<Self>>,
    ) -> Option<PairingOutput<Bls48<Self>>> {
        // Computing the final exponentiation following
        // Hayashida, Hayasaka, and Teruya (https://eprint.iacr.org/2020/875).
        //
        // Easy part: f^((p^24 - 1) * (p^8 + 1))
        let f = f.0;
        let mut f1 = f;
        f1.cyclotomic_inverse_in_place();

        f.inverse().map(|f2| {
            // r = f^(p^24 - 1)
            let mut r = f1 * &f2;

            // r = f^((p^24 - 1) * (p^8 + 1))
            let f2 = r;
            r.frobenius_map_in_place(8);
            r *= &f2;

            // Hard part: r^(3 * Phi_48(p) / r_order)
            // where 3 * Phi_48(p) / r_order
            //   = (u - 1)^2 * (u + p) * (u^2 + p^2) * (u^4 + p^4) * (u^8 + p^8 - 1) + 3.
            let t0 = if Self::X_IS_NEGATIVE {
                // r^(|u| + 1) = r^(-(u - 1))
                Bls48::<Self>::exp_by_abs_x(&r) * &r
            } else {
                // r^(u - 1)
                let mut r_inv = r;
                r_inv.cyclotomic_inverse_in_place();
                Bls48::<Self>::exp_by_abs_x(&r) * &r_inv
            };

            let t1 = if Self::X_IS_NEGATIVE {
                // r^((|u| + 1)^2) = r^((u - 1)^2)
                Bls48::<Self>::exp_by_abs_x(&t0) * &t0
            } else {
                // r^((u - 1)^2)
                let mut t0_inv = t0;
                t0_inv.cyclotomic_inverse_in_place();
                Bls48::<Self>::exp_by_abs_x(&t0) * &t0_inv
            };

            // t2 = t1^(u + p)
            let mut tmp = t1;
            tmp.frobenius_map_in_place(1);
            let t2 = Bls48::<Self>::exp_by_x(&t1) * &tmp;

            // t3 = t2^(u^2 + p^2)
            let mut t3 = Bls48::<Self>::exp_by_abs_x(&Bls48::<Self>::exp_by_abs_x(&t2));
            tmp = t2;
            tmp.frobenius_map_in_place(2);
            t3 *= &tmp;

            // t4 = t3^(u^4 + p^4)
            let mut t4 = t3;
            for _ in 0..4 {
                t4 = Bls48::<Self>::exp_by_abs_x(&t4);
            }
            tmp = t3;
            tmp.frobenius_map_in_place(4);
            t4 *= &tmp;

            // t5 = t4^(u^8 + p^8 - 1)
            let mut t5 = t4;
            for _ in 0..8 {
                t5 = Bls48::<Self>::exp_by_abs_x(&t5);
            }
            tmp = t4;
            tmp.frobenius_map_in_place(8);
            t5 *= &tmp;
            let mut t4_inv = t4;
            t4_inv.cyclotomic_inverse_in_place();
            t5 *= &t4_inv;

            // result = t5 * r^3
            let r3 = r.cyclotomic_square() * &r;
            PairingOutput(t5 * &r3)
        })
    }
}

pub mod g1;
pub mod g2;

pub use self::{
    g1::{G1Affine, G1Prepared, G1Projective},
    g2::{G2Affine, G2Prepared, G2Projective},
};

#[derive(Educe)]
#[educe(Copy, Clone, PartialEq, Eq, Debug, Hash)]
pub struct Bls48<P: Bls48Config>(PhantomData<fn() -> P>);

impl<P: Bls48Config> Bls48<P> {
    // Evaluate the line function at point p.
    fn ell(f: &mut Fp48<P::Fp48Config>, coeffs: &g2::EllCoeff<P>, p: &G1Affine<P>) {
        let mut c0 = coeffs.0;
        let mut c1 = coeffs.1;
        let mut c2 = coeffs.2;
        let (px, py) = p.xy().unwrap();

        match P::TWIST_TYPE {
            TwistType::M => {
                c2.mul_assign_by_fp(&py);
                c1.mul_assign_by_fp(&px);
                f.mul_by_014(&c0, &c1, &c2);
            },
            TwistType::D => {
                c0.mul_assign_by_fp(&py);
                c1.mul_assign_by_fp(&px);
                f.mul_by_034(&c0, &c1, &c2);
            },
        }
    }

    // Exponentiates `f` by `|Self::X|` in the cyclotomic subgroup.
    fn exp_by_abs_x(f: &Fp48<P::Fp48Config>) -> Fp48<P::Fp48Config> {
        f.cyclotomic_exp(P::X)
    }

    // Exponentiates `f` by `Self::X` (including sign) in the cyclotomic subgroup.
    fn exp_by_x(f: &Fp48<P::Fp48Config>) -> Fp48<P::Fp48Config> {
        let mut result = Self::exp_by_abs_x(f);
        if P::X_IS_NEGATIVE {
            result.cyclotomic_inverse_in_place();
        }
        result
    }
}

impl<P: Bls48Config> Pairing for Bls48<P> {
    type BaseField = <P::G1Config as CurveConfig>::BaseField;
    type ScalarField = <P::G1Config as CurveConfig>::ScalarField;
    type G1 = G1Projective<P>;
    type G1Affine = G1Affine<P>;
    type G1Prepared = G1Prepared<P>;
    type G2 = G2Projective<P>;
    type G2Affine = G2Affine<P>;
    type G2Prepared = G2Prepared<P>;
    type TargetField = Fp48<P::Fp48Config>;

    fn multi_miller_loop(
        a: impl IntoIterator<Item = impl Into<Self::G1Prepared>>,
        b: impl IntoIterator<Item = impl Into<Self::G2Prepared>>,
    ) -> MillerLoopOutput<Self> {
        P::multi_miller_loop(a, b)
    }

    fn final_exponentiation(f: MillerLoopOutput<Self>) -> Option<PairingOutput<Self>> {
        P::final_exponentiation(f)
    }
}
