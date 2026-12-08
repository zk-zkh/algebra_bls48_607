use super::{
    fp12_2over3over2::characteristic_square_mod_6_is_one,
    quadratic_extension::{QuadExtConfig, QuadExtField},
};
use crate::{
    fields::{
        fp24_3over8::{Fp24, Fp24Config},
        fp4_2over2::Fp4Config as Fp4ConfigTrait,
        fp8_2over4::{Fp8, Fp8Config as Fp8ConfigTrait},
        Field, Fp2Config as Fp2ConfigTrait,
    },
    AdditiveGroup, CyclotomicMultSubgroup, Zero,
};
use core::{marker::PhantomData, ops::Not};

type Fp8Config<P> = <<P as Fp48Config>::Fp24Config as Fp24Config>::Fp8Config;
type Fp4Config<P> = <Fp8Config<P> as Fp8ConfigTrait>::Fp4Config;
type Fp2Config<P> = <Fp4Config<P> as Fp4ConfigTrait>::Fp2Config;

pub trait Fp48Config: 'static + Send + Sync + Copy {
    type Fp24Config: Fp24Config;

    /// This *must* equal (0, 1, 0);
    /// see [[DESD06, Section 6.1]](https://eprint.iacr.org/2006/471.pdf).
    const NONRESIDUE: Fp24<Self::Fp24Config>;

    /// Coefficients for the Frobenius automorphism.
    const FROBENIUS_COEFF_FP48_C1: &[Fp8<Fp8Config<Self>>];

    /// Multiply by quadratic nonresidue y.
    #[inline(always)]
    fn mul_fp24_by_nonresidue_in_place(
        fe: &mut Fp24<Self::Fp24Config>,
    ) -> &mut Fp24<Self::Fp24Config> {
        let old_c1 = fe.c1;
        fe.c1 = fe.c0;
        fe.c0 = fe.c2;
        Self::Fp24Config::mul_fp8_by_nonresidue_in_place(&mut fe.c0);
        fe.c2 = old_c1;
        fe
    }
}

pub struct Fp48ConfigWrapper<P: Fp48Config>(PhantomData<P>);

impl<P: Fp48Config> QuadExtConfig for Fp48ConfigWrapper<P> {
    type BasePrimeField = <Fp2Config<P> as Fp2ConfigTrait>::Fp;
    type BaseField = Fp24<P::Fp24Config>;
    type FrobCoeff = Fp8<Fp8Config<P>>;

    const DEGREE_OVER_BASE_PRIME_FIELD: usize = 48;

    const NONRESIDUE: Self::BaseField = P::NONRESIDUE;

    const FROBENIUS_COEFF_C1: &[Self::FrobCoeff] = P::FROBENIUS_COEFF_FP48_C1;

    #[inline(always)]
    fn mul_base_field_by_nonresidue_in_place(fe: &mut Self::BaseField) -> &mut Self::BaseField {
        P::mul_fp24_by_nonresidue_in_place(fe)
    }

    fn mul_base_field_by_frob_coeff(fe: &mut Self::BaseField, power: usize) {
        fe.mul_assign_by_fp8(Self::FROBENIUS_COEFF_C1[power % Self::DEGREE_OVER_BASE_PRIME_FIELD]);
    }
}

pub type Fp48<P> = QuadExtField<Fp48ConfigWrapper<P>>;

impl<P: Fp48Config> Fp48<P> {
    pub fn mul_by_fp(&mut self, element: &<Self as Field>::BasePrimeField) {
        self.c0.mul_by_fp(element);
        self.c1.mul_by_fp(element);
    }

    pub fn mul_by_034(
        &mut self,
        c0: &Fp8<Fp8Config<P>>,
        c3: &Fp8<Fp8Config<P>>,
        c4: &Fp8<Fp8Config<P>>,
    ) {
        let a0 = self.c0.c0 * c0;
        let a1 = self.c0.c1 * c0;
        let a2 = self.c0.c2 * c0;
        let a = Fp24::new(a0, a1, a2);
        let mut b = self.c1;
        b.mul_by_01(c3, c4);

        let c0 = *c0 + c3;
        let c1 = c4;
        let mut e = self.c0 + &self.c1;
        e.mul_by_01(&c0, c1);
        self.c1 = e - &(a + &b);
        self.c0 = b;
        P::mul_fp24_by_nonresidue_in_place(&mut self.c0);
        self.c0 += &a;
    }

    pub fn mul_by_014(
        &mut self,
        c0: &Fp8<Fp8Config<P>>,
        c1: &Fp8<Fp8Config<P>>,
        c4: &Fp8<Fp8Config<P>>,
    ) {
        let mut aa = self.c0;
        aa.mul_by_01(c0, c1);
        let mut bb = self.c1;
        bb.mul_by_1(c4);
        let mut o = *c1;
        o += c4;
        self.c1 += &self.c0;
        self.c1.mul_by_01(c0, &o);
        self.c1 -= &aa;
        self.c1 -= &bb;
        self.c0 = bb;
        P::mul_fp24_by_nonresidue_in_place(&mut self.c0);
        self.c0 += &aa;
    }
}

impl<P: Fp48Config> CyclotomicMultSubgroup for Fp48<P> {
    const INVERSE_IS_FAST: bool = true;

    fn cyclotomic_inverse_in_place(&mut self) -> Option<&mut Self> {
        self.is_zero().not().then(|| self.conjugate_in_place())
    }

    fn cyclotomic_square_in_place(&mut self) -> &mut Self {
        // Faster Squaring in the Cyclotomic Subgroup of Sixth Degree Extensions
        // - Robert Granger and Michael Scott
        //
        if characteristic_square_mod_6_is_one(Self::characteristic()) {
            let fp8_nr = <P::Fp24Config as Fp24Config>::mul_fp8_by_nonresidue;

            let r0 = &self.c0.c0;
            let r4 = &self.c0.c1;
            let r3 = &self.c0.c2;
            let r2 = &self.c1.c0;
            let r1 = &self.c1.c1;
            let r5 = &self.c1.c2;

            // t0 + t1*y = (z0 + z1*y)^2 = a^2
            let mut tmp = *r0 * r1;
            let t0 = (*r0 + r1) * &(fp8_nr(*r1) + r0) - &tmp - &fp8_nr(tmp);
            let t1 = tmp.double();

            // t2 + t3*y = (z2 + z3*y)^2 = b^2
            tmp = *r2 * r3;
            let t2 = (*r2 + r3) * &(fp8_nr(*r3) + r2) - &tmp - &fp8_nr(tmp);
            let t3 = tmp.double();

            // t4 + t5*y = (z4 + z5*y)^2 = c^2
            tmp = *r4 * r5;
            let t4 = (*r4 + r5) * &(fp8_nr(*r5) + r4) - &tmp - &fp8_nr(tmp);
            let t5 = tmp.double();

            let z0 = &mut self.c0.c0;
            let z4 = &mut self.c0.c1;
            let z3 = &mut self.c0.c2;
            let z2 = &mut self.c1.c0;
            let z1 = &mut self.c1.c1;
            let z5 = &mut self.c1.c2;

            // for A

            // z0 = 3 * t0 - 2 * z0
            *z0 = t0 - &*z0;
            z0.double_in_place();
            *z0 += &t0;

            // z1 = 3 * t1 + 2 * z1
            *z1 = t1 + &*z1;
            z1.double_in_place();
            *z1 += &t1;

            // for B

            // z2 = 3 * (xi * t5) + 2 * z2
            tmp = fp8_nr(t5);
            *z2 += tmp;
            z2.double_in_place();
            *z2 += &tmp;

            // z3 = 3 * t4 - 2 * z3
            *z3 = t4 - &*z3;
            z3.double_in_place();
            *z3 += &t4;

            // for C

            // z4 = 3 * t2 - 2 * z4
            *z4 = t2 - &*z4;
            z4.double_in_place();
            *z4 += &t2;

            // z5 = 3 * t3 + 2 * z5
            *z5 += t3;
            z5.double_in_place();
            *z5 += &t3;
            self
        } else {
            self.square_in_place()
        }
    }
}
