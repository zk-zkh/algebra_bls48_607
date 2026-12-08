use ark_algebra_bench_templates::*;
use ark_ed_on_bls48_607::{fq::Fq, fr::Fr, EdwardsProjective as G};

bench!(
    Name = "EdOnBls48_607",
    Group = G,
    ScalarField = Fr,
    PrimeBaseField = Fq,
);
