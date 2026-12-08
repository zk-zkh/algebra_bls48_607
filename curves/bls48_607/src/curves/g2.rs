use ark_ec::{
    bls48,
    bls48::Bls48Config,
    models::CurveConfig,
    scalar_mul::glv::GLVConfig,
    short_weierstrass::{Affine, Projective, SWCurveConfig},
    AffineRepr,
};
use ark_ff::{
    biginteger::arithmetic::find_naf, AdditiveGroup, BigInt, Field, MontFp, PrimeField, Zero,
};

use crate::*;

pub type G2Affine = bls48::G2Affine<crate::Config>;
pub type G2Projective = bls48::G2Projective<crate::Config>;

#[derive(Clone, Default, PartialEq, Eq)]
pub struct Config;

impl CurveConfig for Config {
    type BaseField = Fq8;
    type ScalarField = Fr;

    /// COFACTOR = #E'(Fq8) / r
    const COFACTOR: &'static [u64] = &[
        0x55c0c2d6987151b1,
        0x1cbfa9900a52539d,
        0xa8db0631c79b9986,
        0x220c20a414a304e2,
        0x761e748f0811bab2,
        0x4374df06f92cb738,
        0x657f66e5c72b5eb3,
        0xdd8c0687b955c64f,
        0xcfc5147e45ae2ad3,
        0x4acc9ea167747b9d,
        0x446bf10376e97bba,
        0xc00a0ed46ba0fe30,
        0x1eb7db9f6d2a737a,
        0x950b365a3b1a0ffe,
        0xeb6a0457b3d07eef,
        0xd42f78d5e57e89cb,
        0x9d54f0e741166946,
        0x610ef2b7482e9ea2,
        0x4237db7cd8b7c02e,
        0x26e678684ca51edb,
        0xfa66dfc960dc86ce,
        0x0d5ec4427d5b25f7,
        0x1bd9d81d3c4d85a5,
        0x1bdde68e684b0acb,
        0xfa5ba2c639152fb9,
        0x21ba4bd24ca0f8d4,
        0xdd3e961a02a9c111,
        0x749564066842c88c,
        0xaad3879f3d753de1,
        0x33ba094d6081d607,
        0xf33f83c014f72e8f,
        0xcd4ed2de53bcc887,
        0xd0b3962758640235,
        0xb1e584aa702ee0d9,
        0x95179abd07fcf506,
        0xe2dc25fcd2290382,
        0xd82bc3372cccb62e,
        0x2b00a4f02856e547,
        0x4f441da439a09d67,
        0xc6b6ae6dfb611883,
        0xe8be41b7656a84b8,
        0x981bd7cd296f057d,
        0x2ac87b813ea635f6,
        0x113d02d7187ccb9d,
        0x8cb466a8e19bd37f,
        0xbdaa7ebf6e91416e,
        0xd500ae340e611eb4,
        0x48028654588206b9,
        0xf758846dedd40d88,
        0xb4957066ca00a92f,
        0x0cd9e63be2fa3a02,
        0x35d84a2e243ea5d7,
        0xbc83ca8f9560b1f6,
        0xd89135ac7cf7a98f,
        0x9ece61d1408dcfe6,
        0x15d71e99be488485,
        0xc09b0d62cde6367b,
        0x09de52c6c5e6a2c8,
        0x40292e66d4ddf5d5,
        0xdbefd62d7e19e19e,
        0x76831fd55515935b,
        0x98a4e84101730d6b,
        0xc0d1af187fba06a4,
        0x2de0d3b68ba4b041,
        0xf7a348fe98934e40,
        0xd238420e1b2d43d8,
        0xbb78d9912f7ad434,
        0x00000000065d01e5,
    ];

    /// COFACTOR_INV = COFACTOR^{-1} mod r
    const COFACTOR_INV: Fr = MontFp!("2032754084939695753594294093069057303708738520767807227300521013750670259601088310658355935810041982854148624134174875255006566017102889095196554588901667021917852");
}

impl SWCurveConfig for Config {
    /// COEFF_A = 0
    const COEFF_A: Fq8 = Fq8::ZERO;

    /// COEFF_B = 6 / w
    const COEFF_B: Fq8 = G2_COEFF_B;

    /// AFFINE_GENERATOR_COEFFS = (G2_GENERATOR_X, G2_GENERATOR_Y)
    const GENERATOR: G2Affine = G2Affine::new_unchecked(G2_GENERATOR_X, G2_GENERATOR_Y);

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
    fn mul_projective(p: &G2Projective, scalar: &[u64]) -> G2Projective {
        let s = Self::ScalarField::from_sign_and_limbs(true, scalar);
        GLVConfig::glv_mul_projective(*p, s)
    }

    #[inline]
    fn is_in_correct_subgroup_assuming_on_curve(point: &G2Affine) -> bool {
        // Check that psi(Q) == [u]Q (i.e. psi(Q) + [|u|]Q == O since u < 0).
        // Since (psi - 1)(psi - u) = p - u = h1 * r and gcd(p - u, #E'(Fq8)) = r,
        // this holds if and only if Q is in the prime-order subgroup G2.
        if point.is_zero() {
            return true;
        }
        let naf = find_naf(crate::Config::X);
        let abs_u_times_point = mul_by_naf(point.into_group(), &naf);
        let p_times_point = p_power_endomorphism(point);
        (abs_u_times_point + p_times_point).is_zero()
    }
}

impl GLVConfig for Config {
    const ENDO_COEFFS: &'static [Self::BaseField] = &[Fq8::new(
        Fq4::new(Fq2::new(crate::g1::BETA, Fq::ZERO), Fq2::ZERO),
        Fq4::ZERO,
    )];

    /// LAMBDA = u^8 - 1 (since phi(x', y') = (BETA * x', y') = [u^8 - 1]Q on G2)
    const LAMBDA: Self::ScalarField = MontFp!("2608402766835941564044356219708944210842146410345201878834289286940563865599999999");

    const SCALAR_DECOMP_COEFFS: [(bool, <Self::ScalarField as PrimeField>::BigInt); 4] = [
        (
            false,
            BigInt!("2608402766835941564044356219708944210842146410345201878834289286940563865599999999"),
        ),
        (true, BigInt!("1")),
        (false, BigInt!("1")),
        (
            false,
            BigInt!("2608402766835941564044356219708944210842146410345201878834289286940563865600000000"),
        ),
    ];

    fn endomorphism(p: &Projective<Self>) -> Projective<Self> {
        let mut res = *p;
        res.x.mul_assign_by_fp(&crate::g1::BETA);
        res
    }

    fn endomorphism_affine(p: &Affine<Self>) -> Affine<Self> {
        let mut res = *p;
        res.x.mul_assign_by_fp(&crate::g1::BETA);
        res
    }
}

/// G2 twist equation: y'^2 = x'^3 + 6/w over Fq8
pub const G2_COEFF_B: Fq8 = Fq8::new(
    Fq4::new(Fq2::ZERO, Fq2::ZERO),
    Fq4::new(
        Fq2::ZERO,
        Fq2::new(
            MontFp!("3"),
            MontFp!("512532857972666846935801702603600498162106669035736623357818487997210636608640055782182065916431802027769187647458676371005403624821301498184467848349817725313805850089693758419522984"),
        ),
    ),
);

pub const G2_GENERATOR_X: Fq8 = Fq8::new(
    Fq4::new(
        Fq2::new(
            MontFp!("160636760635218432913436153231306667455918717324387208363981416116385534971179156139686055209088409063302274402009983236186169807231156240784991199678659144128852134920371635782845552"),
            MontFp!("303772155829796178469819055438473103115209899313042832105124152986517893179766638094220694656015492576666354356180056276057676650567924566387594413803693259876993811251274797502499418"),
        ),
        Fq2::new(
            MontFp!("51020151444574081290040993116916235165854445507920438569317892727585534947015829341613081755198918272066235625392416907434460588193630139369696567196050979652212441953541382536246466"),
            MontFp!("460152578062459487305722780828587480982709122126181283459772850275549931292625519265986196824705202053326953748807224449017784326678407046636324853923684064901228247736881283737882979"),
        ),
    ),
    Fq4::new(
        Fq2::new(
            MontFp!("422859762487128890735673592609943248989880402203341075091169322891119029739094377552997389239535134053566062484392970798567511666798920344004355879738551322987445546304607620689095084"),
            MontFp!("460765434852990027410719112239219368276464784594686014761467164521317075624315539779925109201547517239554079166785796278219559480940559076379137433723796933206243379270165526674979765"),
        ),
        Fq2::new(
            MontFp!("44123483240688220246798868754889060979380576702476203059298653128675856293980308940668510594791921244232572356238901369217226635251226940113940025654336319249675133023449775799448437"),
            MontFp!("108571983388706844369906894559576641385234800777177432867317870916569518696873661503807485143193686541655843014099131161704916035164789028123133379176813025170032197053795504741038743"),
        ),
    ),
);

pub const G2_GENERATOR_Y: Fq8 = Fq8::new(
    Fq4::new(
        Fq2::new(
            MontFp!("334820388561436618217781409038623931776273281533962335438316228193857423087600585847627137464030874456856722946057481723142156614645153499527096773996795359916125449379492112573469142"),
            MontFp!("110858494072776240090855973997747614241547431260010894527333470244874497645582694659953663866003250168368142384059853728716660921180641300789350333326571897070691093175824940287159985"),
        ),
        Fq2::new(
            MontFp!("43505032872972239457889724123640120483216449623339645427369695667707045543197287022715645965098902268526011260508021077074457653354205822767915043342603629967089315403390768727439835"),
            MontFp!("289451465100082564745462979300561086383392603426866407782479505739358881389422798993783488189039477373462045463792221180161139915761540888871441906948039530089167499917004042592516515"),
        ),
    ),
    Fq4::new(
        Fq2::new(
            MontFp!("295590533802509344792258930409681743837647136585345373164247566940918034594733644939925006127735996982279074393867250346362489223021873284372752693833903946361296256524339756810857164"),
            MontFp!("135280140963855985755485811178472329274858285711558213785862634264641835475957882484824319546010286454163840697633956947420518123565204515739655834673486661541019463822175534939132477"),
        ),
        Fq2::new(
            MontFp!("136775162046928041303407890079583354263163751183396788081160809389530291812507272071053390012743149981655129420259486433846825261829805026554460140295354597961394534906394796889131283"),
            MontFp!("427824190854754344920036155099541230496404966527601290102457825129054737759138398240341845948756184132604580204009529654023861386584427782523706500750509292868019146688858282122227198"),
        ),
    ),
);

/// Untwisted p-Frobenius X coefficient: w^((p - 1) / 3)
const P_POWER_ENDOMORPHISM_COEFF_0: Fq8 = Fq8::new(
    Fq4::new(
        Fq2::ZERO,
        Fq2::new(
            MontFp!("4315809352896313821640803278250417553263179127575157043076348193835614006603074599597465329384258495406982939532437627410556130860692510611518361661797922734130330813555877979668499"),
            MontFp!("508217048619770533114160899325350080608843489908161466314742139803375022602036981182584600587047543532362204707926238743594847493960608987572949486688019802579675519276137880439854488"),
        ),
    ),
    Fq4::ZERO,
);

/// Untwisted p-Frobenius Y coefficient: w^((p - 1) / 2)
const P_POWER_ENDOMORPHISM_COEFF_1: Fq8 = Fq8::new(
    Fq4::ZERO,
    Fq4::new(
        Fq2::new(
            MontFp!("254174596860909120206525172900588219757539568772016760290649463888003944466710453411969533374614114096273815184609046147093666122265909772206240939933413043444458486857161126573815268"),
            MontFp!("254174596860909120206525172900588219757539568772016760290649463888003944466710453411969533374614114096273815184609046147093666122265909772206240939933413043444458486857161126573815268"),
        ),
        Fq2::ZERO,
    ),
);

/// psi(Q) is the untwist-Frobenius-twist endomorphism on E'(Fq8).
/// It maps (x', y') -> (x'^p * w^((p-1)/3), y'^p * w^((p-1)/2)) and satisfies psi(Q) = [u]Q on G2.
fn p_power_endomorphism(p: &Affine<Config>) -> Affine<Config> {
    let mut res = *p;
    res.x.frobenius_map_in_place(1);
    res.y.frobenius_map_in_place(1);
    res.x *= P_POWER_ENDOMORPHISM_COEFF_0;
    res.y *= P_POWER_ENDOMORPHISM_COEFF_1;
    res
}

#[inline]
fn mul_by_naf(q: G2Projective, naf: &[i8]) -> G2Projective {
    let neg_q = -q;
    let mut res = q;
    for &digit in naf.iter().rev().skip(1) {
        res.double_in_place();
        match digit {
            1 => res += q,
            -1 => res += neg_q,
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
            let x = Fq8::rand(&mut rng);
            let greatest = rng.gen();

            if let Some(p) = Affine::get_point_from_x_unchecked(x, greatest) {
                return p;
            }
        }
    }

    #[test]
    fn test_cofactor_clearing() {
        const SAMPLES: usize = 3;
        for _ in 0..SAMPLES {
            let p: Affine<Config> = sample_unchecked();
            let p = p.clear_cofactor();
            assert!(p.is_on_curve());
            assert!(p.is_in_correct_subgroup_assuming_on_curve());
        }
    }
}
