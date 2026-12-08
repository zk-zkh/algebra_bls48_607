use ark_algebra_bench_templates::*;
use ark_bls48_607::{
    fq::Fq, fq8::Fq8, fr::Fr, Bls48_607, Fq48, G1Projective as G1, G2Projective as G2,
};

bench!(
    Name = "Bls48_607",
    Pairing = Bls48_607,
    G1 = G1,
    G2 = G2,
    ScalarField = Fr,
    G1BaseField = Fq,
    G2BaseField = Fq8,
    TargetField = Fq48,
);
