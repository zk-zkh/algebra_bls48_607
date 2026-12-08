use super::cubic_extension::{CubicExtConfig, CubicExtField};
use crate::fields::{
    fp4_2over2::Fp4Config as Fp4ConfigTrait,
    fp8_2over4::{Fp8, Fp8Config},
    CyclotomicMultSubgroup, Fp2Config as Fp2ConfigTrait, SqrtPrecomputation,
};
use core::marker::PhantomData;

type Fp4Config<P> = <<P as Fp24Config>::Fp8Config as Fp8Config>::Fp4Config;
type Fp2Config<P> = <Fp4Config<P> as Fp4ConfigTrait>::Fp2Config;

pub trait Fp24Config: 'static + Send + Sync + Copy {
    type Fp8Config: Fp8Config;

    const NONRESIDUE: Fp8<Self::Fp8Config>;

    /// Determines the algorithm for computing square roots.
    const SQRT_PRECOMP: Option<SqrtPrecomputation<Fp24<Self>>> = None;

    /// Coefficients for the Frobenius automorphism.
    const FROBENIUS_COEFF_FP24_C1: &[Fp8<Self::Fp8Config>];
    const FROBENIUS_COEFF_FP24_C2: &[Fp8<Self::Fp8Config>];

    #[inline(always)]
    fn mul_fp8_by_nonresidue_in_place(fe: &mut Fp8<Self::Fp8Config>) -> &mut Fp8<Self::Fp8Config> {
        *fe *= &Self::NONRESIDUE;
        fe
    }

    #[inline(always)]
    fn mul_fp8_by_nonresidue(mut fe: Fp8<Self::Fp8Config>) -> Fp8<Self::Fp8Config> {
        Self::mul_fp8_by_nonresidue_in_place(&mut fe);
        fe
    }
}

pub struct Fp24ConfigWrapper<P: Fp24Config>(PhantomData<P>);

impl<P: Fp24Config> CubicExtConfig for Fp24ConfigWrapper<P> {
    type BasePrimeField = <Fp2Config<P> as Fp2ConfigTrait>::Fp;
    type BaseField = Fp8<P::Fp8Config>;
    type FrobCoeff = Fp8<P::Fp8Config>;

    const SQRT_PRECOMP: Option<SqrtPrecomputation<CubicExtField<Self>>> = P::SQRT_PRECOMP;

    const DEGREE_OVER_BASE_PRIME_FIELD: usize = 24;

    const NONRESIDUE: Self::BaseField = P::NONRESIDUE;

    const FROBENIUS_COEFF_C1: &[Self::FrobCoeff] = P::FROBENIUS_COEFF_FP24_C1;
    const FROBENIUS_COEFF_C2: &[Self::FrobCoeff] = P::FROBENIUS_COEFF_FP24_C2;

    #[inline(always)]
    fn mul_base_field_by_nonresidue_in_place(fe: &mut Self::BaseField) -> &mut Self::BaseField {
        P::mul_fp8_by_nonresidue_in_place(fe)
    }

    fn mul_base_field_by_frob_coeff(
        c1: &mut Self::BaseField,
        c2: &mut Self::BaseField,
        power: usize,
    ) {
        *c1 *= &Self::FROBENIUS_COEFF_C1[power % Self::DEGREE_OVER_BASE_PRIME_FIELD];
        *c2 *= &Self::FROBENIUS_COEFF_C2[power % Self::DEGREE_OVER_BASE_PRIME_FIELD];
    }
}

pub type Fp24<P> = CubicExtField<Fp24ConfigWrapper<P>>;

impl<P: Fp24Config> Fp24<P> {
    pub fn mul_assign_by_fp8(&mut self, other: Fp8<P::Fp8Config>) {
        self.c0 *= &other;
        self.c1 *= &other;
        self.c2 *= &other;
    }

    pub fn mul_by_fp(&mut self, element: &<Fp2Config<P> as Fp2ConfigTrait>::Fp) {
        self.c0.mul_assign_by_fp(element);
        self.c1.mul_assign_by_fp(element);
        self.c2.mul_assign_by_fp(element);
    }

    pub fn mul_by_fp8(&mut self, element: &Fp8<P::Fp8Config>) {
        self.c0 *= element;
        self.c1 *= element;
        self.c2 *= element;
    }

    pub fn mul_by_1(&mut self, c1: &Fp8<P::Fp8Config>) {
        let mut b_b = self.c1;
        b_b *= c1;

        let mut t1 = *c1;
        {
            let mut tmp = self.c1;
            tmp += &self.c2;

            t1 *= &tmp;
            t1 -= &b_b;
            P::mul_fp8_by_nonresidue_in_place(&mut t1);
        }

        let mut t2 = *c1;
        {
            let mut tmp = self.c0;
            tmp += &self.c1;

            t2 *= &tmp;
            t2 -= &b_b;
        }

        self.c0 = t1;
        self.c1 = t2;
        self.c2 = b_b;
    }

    pub fn mul_by_01(&mut self, c0: &Fp8<P::Fp8Config>, c1: &Fp8<P::Fp8Config>) {
        let mut a_a = self.c0;
        let mut b_b = self.c1;
        a_a *= c0;
        b_b *= c1;

        let mut t1 = *c1;
        {
            let mut tmp = self.c1;
            tmp += &self.c2;

            t1 *= &tmp;
            t1 -= &b_b;
            P::mul_fp8_by_nonresidue_in_place(&mut t1);
            t1 += &a_a;
        }

        let mut t3 = *c0;
        {
            let mut tmp = self.c0;
            tmp += &self.c2;

            t3 *= &tmp;
            t3 -= &a_a;
            t3 += &b_b;
        }

        let mut t2 = *c0;
        t2 += c1;
        {
            let mut tmp = self.c0;
            tmp += &self.c1;

            t2 *= &tmp;
            t2 -= &a_a;
            t2 -= &b_b;
        }

        self.c0 = t1;
        self.c1 = t2;
        self.c2 = t3;
    }
}

// We just use the default algorithms; there don't seem to be any faster ones.
impl<P: Fp24Config> CyclotomicMultSubgroup for Fp24<P> {}
