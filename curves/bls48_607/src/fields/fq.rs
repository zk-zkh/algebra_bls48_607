use ark_ff::fields::{Fp640, MontBackend, MontConfig};

#[derive(MontConfig)]
#[modulus = "512532857972666846935801702603600498162106669035736623357818487997210636608640055782182065916431802027769187647458676371005403624821301498184467848349817725313805850089693758419522987"]
#[generator = "2"]
#[small_subgroup_base = "3"]
#[small_subgroup_power = "3"]
pub struct FqConfig;
pub type Fq = Fp640<MontBackend<FqConfig, 10>>;

pub const FQ_ONE: Fq = ark_ff::MontFp!("1");
pub const FQ_ZERO: Fq = ark_ff::MontFp!("0");
