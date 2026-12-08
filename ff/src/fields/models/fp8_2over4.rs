use super::quadratic_extension::{QuadExtConfig, QuadExtField};
use crate::{
    fields::{
        fp4_2over2::{Fp4, Fp4Config},
        Fp2Config as Fp2ConfigTrait,
    },
    CyclotomicMultSubgroup, Zero,
};
use core::{marker::PhantomData, ops::Not};

type Fp2Config<P> = <<P as Fp8Config>::Fp4Config as Fp4Config>::Fp2Config;

pub trait Fp8Config: 'static + Send + Sync + Copy {
    type Fp4Config: Fp4Config;

    /// Quadratic non-residue in `Fp4` used to construct `Fp8`.
    const NONRESIDUE: Fp4<Self::Fp4Config>;

    /// Coefficients for the Frobenius automorphism.
    const FROBENIUS_COEFF_FP8_C1: &[Fp4<Self::Fp4Config>];

    #[inline(always)]
    fn mul_fp4_by_nonresidue_in_place(fe: &mut Fp4<Self::Fp4Config>) -> &mut Fp4<Self::Fp4Config> {
        *fe *= &Self::NONRESIDUE;
        fe
    }

    #[inline(always)]
    fn mul_fp4_by_nonresidue(mut fe: Fp4<Self::Fp4Config>) -> Fp4<Self::Fp4Config> {
        Self::mul_fp4_by_nonresidue_in_place(&mut fe);
        fe
    }
}

pub struct Fp8ConfigWrapper<P: Fp8Config>(PhantomData<P>);

impl<P: Fp8Config> QuadExtConfig for Fp8ConfigWrapper<P> {
    type BasePrimeField = <Fp2Config<P> as Fp2ConfigTrait>::Fp;
    type BaseField = Fp4<P::Fp4Config>;
    type FrobCoeff = Fp4<P::Fp4Config>;

    const DEGREE_OVER_BASE_PRIME_FIELD: usize = 8;

    const NONRESIDUE: Self::BaseField = P::NONRESIDUE;

    const FROBENIUS_COEFF_C1: &[Self::FrobCoeff] = P::FROBENIUS_COEFF_FP8_C1;

    #[inline(always)]
    fn mul_base_field_by_nonresidue_in_place(fe: &mut Self::BaseField) -> &mut Self::BaseField {
        P::mul_fp4_by_nonresidue_in_place(fe)
    }

    fn mul_base_field_by_frob_coeff(fe: &mut Self::BaseField, power: usize) {
        *fe *= &Self::FROBENIUS_COEFF_C1[power % Self::DEGREE_OVER_BASE_PRIME_FIELD];
    }
}

pub type Fp8<P> = QuadExtField<Fp8ConfigWrapper<P>>;

impl<P: Fp8Config> Fp8<P> {
    pub fn mul_assign_by_fp(&mut self, element: &<Fp2Config<P> as Fp2ConfigTrait>::Fp) {
        self.c0.mul_assign_by_fp(element);
        self.c1.mul_assign_by_fp(element);
    }

    pub fn mul_by_fp(&mut self, element: &<Fp2Config<P> as Fp2ConfigTrait>::Fp) {
        self.mul_assign_by_fp(element);
    }

    pub fn mul_by_fp4(&mut self, element: &Fp4<P::Fp4Config>) {
        self.c0 *= element;
        self.c1 *= element;
    }
}

impl<P: Fp8Config> CyclotomicMultSubgroup for Fp8<P> {
    const INVERSE_IS_FAST: bool = true;

    fn cyclotomic_inverse_in_place(&mut self) -> Option<&mut Self> {
        self.is_zero().not().then(|| {
            self.conjugate_in_place();
            self
        })
    }
}
