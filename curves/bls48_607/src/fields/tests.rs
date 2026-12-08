use ark_algebra_test_templates::*;
use ark_ff::{AdditiveGroup, CyclotomicMultSubgroup, Field, PrimeField, UniformRand};
use ark_std::test_rng;

use crate::{Fq, Fq2, Fq24, Fq4, Fq48, Fq8, Fr};

test_field!(100; fr; Fr; mont_prime_field);
test_field!(100; fq; Fq; mont_prime_field);
test_field!(50; fq2; Fq2);
test_field!(20; fq4; Fq4);
test_field!(10; fq8; Fq8);
test_field!(5; fq24; Fq24);
test_field!(2; fq48; Fq48);

#[test]
fn test_fq48_frobenius_all_48_powers() {
    let mut rng = test_rng();
    let x = Fq48::rand(&mut rng);
    let mut expected = x;
    for k in 1..=48 {
        expected = expected.pow(Fq::MODULUS);
        assert_eq!(x.frobenius_map(k), expected, "Frobenius mismatch at k={k}");
    }
    assert_eq!(expected, x);
}

#[test]
fn test_granger_scott_cyclotomic_square_and_inverse() {
    let mut rng = test_rng();
    let f = Fq48::rand(&mut rng);
    let mut f1 = f;
    f1.conjugate_in_place();
    f1 *= f.inverse().unwrap();
    let g = f1.frobenius_map(8) * f1;

    assert_eq!(g.cyclotomic_square(), g.square());
    assert_eq!(g.cyclotomic_inverse().unwrap(), g.inverse().unwrap());
    assert_eq!(
        g.cyclotomic_square().cyclotomic_square(),
        g.square().square()
    );
}

#[test]
fn test_sparse_mul_034_and_014() {
    let mut rng = test_rng();
    let base = Fq48::rand(&mut rng);
    let c0 = Fq8::rand(&mut rng);
    let c1 = Fq8::rand(&mut rng);
    let c3 = Fq8::rand(&mut rng);
    let c4 = Fq8::rand(&mut rng);

    let dense_034 = Fq48::new(
        Fq24::new(c0, Fq8::ZERO, Fq8::ZERO),
        Fq24::new(c3, c4, Fq8::ZERO),
    );
    let mut sparse_034 = base;
    sparse_034.mul_by_034(&c0, &c3, &c4);
    assert_eq!(sparse_034, base * dense_034);

    let dense_014 = Fq48::new(
        Fq24::new(c0, c1, Fq8::ZERO),
        Fq24::new(Fq8::ZERO, c4, Fq8::ZERO),
    );
    let mut sparse_014 = base;
    sparse_014.mul_by_014(&c0, &c1, &c4);
    assert_eq!(sparse_014, base * dense_014);
}
