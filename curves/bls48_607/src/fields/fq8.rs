use ark_ff::{
    fields::{fp4_2over2::Fp4Config, *},
    MontFp,
};

use crate::*;

pub type Fq8 = Fp8<Fq8Config>;

#[derive(Clone, Copy)]
pub struct Fq8Config;

impl Fp8Config for Fq8Config {
    type Fp4Config = Fq4Config;

    /// NONRESIDUE = v = (0, 1)
    const NONRESIDUE: Fq4 = Fq4::new(Fq2::ZERO, Fq2::ONE);

    /// Coefficients for the Frobenius automorphism.
    const FROBENIUS_COEFF_FP8_C1: &'static [Fq4] = &[
        Fq4::new(
            Fq2::new(MontFp!("1"), MontFp!("0")),
            Fq2::new(MontFp!("0"), MontFp!("0")),
        ),
        Fq4::new(
            Fq2::new(MontFp!("0"), MontFp!("0")),
            Fq2::new(MontFp!("0"), MontFp!("174437835458510634580489092609110756034768273685076311844326097887727716110801835549624205260576417539331303560641798441864111204781715941982431372646828426136622654322190600957293303")),
        ),
        Fq4::new(
            Fq2::new(MontFp!("0"), MontFp!("1")),
            Fq2::new(MontFp!("0"), MontFp!("0")),
        ),
        Fq4::new(
            Fq2::new(MontFp!("0"), MontFp!("0")),
            Fq2::new(MontFp!("174437835458510634580489092609110756034768273685076311844326097887727716110801835549624205260576417539331303560641798441864111204781715941982431372646828426136622654322190600957293303"), MontFp!("0")),
        ),
        Fq4::new(
            Fq2::new(MontFp!("512532857972666846935801702603600498162106669035736623357818487997210636608640055782182065916431802027769187647458676371005403624821301498184467848349817725313805850089693758419522986"), MontFp!("0")),
            Fq2::new(MontFp!("0"), MontFp!("0")),
        ),
        Fq4::new(
            Fq2::new(MontFp!("0"), MontFp!("0")),
            Fq2::new(MontFp!("0"), MontFp!("338095022514156212355312609994489742127338395350660311513492390109482920497838220232557860655855384488437884086816877929141292420039585556202036475702989299177183195767503157462229684")),
        ),
        Fq4::new(
            Fq2::new(MontFp!("0"), MontFp!("512532857972666846935801702603600498162106669035736623357818487997210636608640055782182065916431802027769187647458676371005403624821301498184467848349817725313805850089693758419522986")),
            Fq2::new(MontFp!("0"), MontFp!("0")),
        ),
        Fq4::new(
            Fq2::new(MontFp!("0"), MontFp!("0")),
            Fq2::new(MontFp!("338095022514156212355312609994489742127338395350660311513492390109482920497838220232557860655855384488437884086816877929141292420039585556202036475702989299177183195767503157462229684"), MontFp!("0")),
        ),
    ];

    /// Multiply this element by the quadratic nonresidue v = (0, 1).
    #[inline(always)]
    fn mul_fp4_by_nonresidue_in_place(fe: &mut Fq4) -> &mut Fq4 {
        let old_c0 = fe.c0;
        fe.c0 = fe.c1;
        Fq4Config::mul_fp2_by_nonresidue_in_place(&mut fe.c0);
        fe.c1 = old_c0;
        fe
    }
}
