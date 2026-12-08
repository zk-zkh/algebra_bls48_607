use ark_ff::{
    fields::{
        fp4_2over2::{Fp4, Fp4Config},
        *,
    },
    MontFp,
};

use crate::*;

pub type Fq4 = Fp4<Fq4Config>;

#[derive(Clone, Copy)]
pub struct Fq4Config;

impl Fp4Config for Fq4Config {
    type Fp2Config = Fq2Config;

    /// NONRESIDUE = (1 + i)
    const NONRESIDUE: Fq2 = Fq2::new(Fq::ONE, Fq::ONE);

    /// Coefficients for the Frobenius automorphism.
    const FROBENIUS_COEFF_FP4_C1: &'static [Fq2] = &[
        // (1 + i)^((q^0 - 1) / 2)
        Fq2::new(Fq::ONE, Fq::ZERO),
        // (1 + i)^((q^1 - 1) / 2)
        Fq2::new(
            MontFp!("435797233955520643606649222531152970976188596559544854769800062100789953387407299786519839369053157728954582503877513266575332878265231313141162576607693463369533059659909432443277697"),
            MontFp!("435797233955520643606649222531152970976188596559544854769800062100789953387407299786519839369053157728954582503877513266575332878265231313141162576607693463369533059659909432443277697"),
        ),
        // (1 + i)^((q^2 - 1) / 2)
        Fq2::new(MontFp!("-1"), Fq::ZERO),
        // (1 + i)^((q^3 - 1) / 2)
        Fq2::new(
            MontFp!("76735624017146203329152480072447527185918072476191768588018425896420683221232755995662226547378644298814605143581163104430070746556070185043305271742124261944272790429784325976245290"),
            MontFp!("76735624017146203329152480072447527185918072476191768588018425896420683221232755995662226547378644298814605143581163104430070746556070185043305271742124261944272790429784325976245290"),
        ),
    ];

    /// Multiply this element by the quadratic nonresidue 1 + i.
    #[inline(always)]
    fn mul_fp2_by_nonresidue_in_place(fe: &mut Fq2) -> &mut Fq2 {
        let t0 = fe.c0;
        fe.c0 -= &fe.c1;
        fe.c1 += &t0;
        fe
    }
}
