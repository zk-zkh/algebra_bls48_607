# Run with: sage find_bls48_outer.sage
from itertools import combinations, product
from sage.all import ZZ, GF, EllipticCurve, PolynomialRing, ceil, floor, log

# =============================================================================
# Configuration
# =============================================================================
MIN_R_BITS   = 536      # 536 bits => >=256-bit Cheon security for SRS d <= 2^24
                        # Set to 540 for SRS d <= 2^28
MAX_R_BITS   = 542      # Stays inside 9 limbs for r and 10 limbs for p (<=610 bits)
MIN_LOW_BIT  = 4        # 2^4 | u => 2^32 | (r - 1) for radix-2 FFTs
MAX_NAF_W    = 5        # Max non-zero NAF digits in u (weight 4-5 usually finds hits in <30s)
SRS_DEGREE   = 2**24    # Max Groth16 SRS size d for Cheon's attack check
MAX_RESULTS  = 3        # Stop after finding this many verified curves


# =============================================================================
# 1. NAF Seed Generator (Strictly Non-Adjacent, Divisible by 2^MIN_LOW_BIT)
# =============================================================================
def iter_naf_seeds(min_abs_u, max_abs_u, low_bit, max_weight):
    """Yield signed NAF integers u with |u| in [min_abs_u, max_abs_u], 2^low_bit | u."""
    e0_min = max(low_bit, int(floor(log(3 * min_abs_u / 4, 2))))
    e0_max = int(ceil(log(3 * max_abs_u / 2, 2)))

    for w in range(2, max_weight + 1):
        for e0 in range(e0_min, e0_max + 1):
            # Stars-and-bars mapping guarantees e_i - e_{i+1} >= 2 and e_{w-1} >= low_bit
            upper = e0 - w + 1
            if upper < low_bit + (w - 1):
                continue
            for comb in combinations(range(low_bit, upper), w - 1):
                exps = [e0] + [c + idx for idx, c in enumerate(comb)][::-1]
                pows = [1 << e for e in exps]
                for signs in product((1, -1), repeat=w):
                    u = sum(s * pw for s, pw in zip(signs, pows))
                    au = abs(u)
                    if min_abs_u <= au <= max_abs_u and (u - 1) % 3 == 0:
                        yield w, exps, signs, ZZ(u)


# =============================================================================
# 2. Tower, Twist (D-type vs M-type), and Cheon's Attack Verification
# =============================================================================
def find_tower_xi(p):
    """
    Since 16 | u and u == 1 (mod 3), p == 3 (mod 8) and p == 1 (mod 3).
    Find smallest c >= 1 such that xi = c + i in GF(p^2) = GF(p)[i]/(i^2 + 1)
    is both a non-square and non-cube, making s^24 - xi irreducible over GF(p^2).
    """
    Fp = GF(p)
    R = PolynomialRing(Fp, "x")
    x = R.gen()
    Fp2 = GF(p**2, name="i", modulus=x**2 + 1)
    i = Fp2.gen()
    exp2 = (p**2 - 1) // 2
    exp3 = (p**2 - 1) // 3

    for c in range(1, 100):
        xi = Fp2(c) + i
        if xi**exp2 != 1 and xi**exp3 != 1:
            return c, xi
    raise RuntimeError("No small quadratic/cubic non-residue xi found")


def find_g1_curve(p, r, u):
    """Find smallest b >= 1 where E(Fp): y^2 = x^3 + b has order h1 * r."""
    Fp = GF(p)
    h1 = ((u - 1)**2) // 3
    for b in range(1, 200):
        E = EllipticCurve(Fp, [0, b])
        # Since r > 4*sqrt(p), a single point of order r uniquely proves #E(Fp) = h1 * r
        for _ in range(5):
            P = E.random_point()
            G1 = h1 * P
            if not G1.is_zero() and (r * G1).is_zero():
                return b, h1, (ZZ(G1[0]), ZZ(G1[1]))
    raise RuntimeError("No small b found for E(Fp)")


def identify_sextic_twist(p, r, u, b, c):
    """
    Compute exact #E'(Fp^8) via Frobenius pi^8 in Z[(1+sqrt(-3))/2] and identify
    whether the pairing-friendly sextic twist over Fp^8 = Fp[w]/(w^8 - 2c*w^4 + c^2 + 1)
    is D-type (y^2 = x^3 + b/w) or M-type (y^2 = x^3 + b*w).
    """
    # Frobenius pi = (T + Y*sqrt(-3))/2 satisfies T^2 + 3*Y^2 = 4*p
    T = u + 1
    Y = ((u - 1) * (2 * u**8 - 1)) // 3
    assert T**2 + 3 * Y**2 == 4 * p

    # Square three times to obtain pi^8 = (T8 + Y8*sqrt(-3))/2
    for _ in range(3):
        T, Y = (T**2 - 3 * Y**2) // 2, T * Y
    assert T**2 + 3 * Y**2 == 4 * p**8

    # The two degree-6 sextic twist traces are (T8 +- 3*Y8)/2
    cand1 = p**8 + 1 - (T + 3 * Y) // 2
    cand2 = p**8 + 1 - (T - 3 * Y) // 2
    if cand1 % r == 0:
        n_g2 = cand1
    elif cand2 % r == 0:
        n_g2 = cand2
    else:
        raise RuntimeError("Neither sextic twist order is divisible by r")
    h2 = n_g2 // r

    # Absolute extension Fp^8 matching tower Fp -> Fp^2(i) -> Fp^4(v) -> Fp^8(w), w^4 = c + i
    Fp = GF(p)
    R = PolynomialRing(Fp, "x")
    x = R.gen()
    mod_poly = x**8 - 2 * c * x**4 + (c**2 + 1)
    assert mod_poly.is_irreducible()
    Fp8 = GF(p**8, name="w", modulus=mod_poly)
    w = Fp8.gen()

    for twist_type, b_twist in (("D-type (b / w)", Fp8(b) / w),
                                ("M-type (b * w)", Fp8(b) * w)):
        E2 = EllipticCurve(Fp8, [0, b_twist])
        for _ in range(3):
            Q = E2.random_point()
            G2 = h2 * Q
            if not G2.is_zero() and (r * G2).is_zero():
                return twist_type, h2
    raise RuntimeError("Could not match D-type or M-type twist")


def cheon_security_report(u, r, srs_d=SRS_DEGREE):
    """
    Evaluate worst-case Cheon security floor 0.5*log2(r/d) and inspect the
    exact algebraic factorization of r - 1 = u^8 * (u-1)*(u+1)*(u^2+1)*(u^4+1).
    """
    worst_case_bits = float(0.5 * log(r / srs_d, 2))
    # Factor all algebraic components of r - 1 (each <= 136 bits, fast in Sage)
    fac = (
        ZZ(abs(u)).factor() ** 8
        * ZZ(abs(u - 1)).factor()
        * ZZ(abs(u + 1)).factor()
        * ZZ(u**2 + 1).factor()
        * ZZ(u**4 + 1).factor()
    )
    # Greedy lower bound on largest divisor D <= srs_d (at minimum 2^min(v2, log2(d)))
    v2 = (r - 1).valuation(2)
    return worst_case_bits, v2, fac


# =============================================================================
# Main Search
# =============================================================================
def main():
    min_abs_u = int(floor(2 ** ((MIN_R_BITS - 1) / 16)))
    max_abs_u = int(ceil(2 ** (MAX_R_BITS / 16)))

    print(f"Searching BLS48 seeds u with |r| in [{MIN_R_BITS}, {MAX_R_BITS}] bits, "
          f"2^{MIN_LOW_BIT} | u (2^{8*MIN_LOW_BIT} FFT), NAF weight <= {MAX_NAF_W}...")

    found = []
    tested = 0

    for w, exps, signs, u in iter_naf_seeds(min_abs_u, max_abs_u, MIN_LOW_BIT, MAX_NAF_W):
        tested += 1
        r = u**16 - u**8 + 1
        if not (MIN_R_BITS <= r.nbits() <= MAX_R_BITS):
            continue
        if not r.is_pseudoprime():
            continue

        p = ((u - 1)**2 * r) // 3 + u
        if not p.is_pseudoprime():
            continue

        # Full primality proof on surviving candidates
        if not (r.is_prime() and p.is_prime()):
            continue

        assert p % 8 == 3 and p % 3 == 1
        c, _ = find_tower_xi(p)
        b, h1, g1 = find_g1_curve(p, r, u)
        twist_type, h2 = identify_sextic_twist(p, r, u, b, c)
        cheon_floor, v2, _ = cheon_security_report(u, r)

        naf_str = " ".join(
            f"{'+' if s > 0 else '-'} 2^{e}" for s, e in zip(signs, exps)
        ).lstrip("+ ")

        print("\n" + "=" * 72)
        print(f"[FOUND #{len(found) + 1}] BLS48-{p.nbits()} (NAF weight = {w}, tested {tested} seeds)")
        print("=" * 72)
        print(f"  u (NAF)       = {naf_str}")
        print(f"  u (int)       = {u}")
        print(f"  |p|           = {p.nbits()} bits ({ceil(p.nbits()/64)} x 64-bit limbs, p mod 8 = {p % 8})")
        print(f"  |r|           = {r.nbits()} bits ({ceil(r.nbits()/64)} x 64-bit limbs)")
        print(f"  |p^48|        = {48 * p.nbits()} bits (STNFS 256-bit floor ~27,410 bits)")
        print(f"  2-adicity     = 2^{v2} (factor of r - 1)")
        print(f"  Cheon floor   = {cheon_floor:.2f} bits (for SRS d <= 2^{int(log(SRS_DEGREE, 2))})")
        print(f"  Tower         = Fp2[i]/(i^2+1), xi = {c} + i  (prefer c = 1)")
        print(f"  E(Fp)         = y^2 = x^3 + {b}  (h1 bits = {h1.nbits()})")
        print(f"  E'(Fp^8)      = {twist_type}  (h2 bits = {h2.nbits()})")
        print(f"  G1 generator  = {g1}")
        print(f"  --> Paste into find_bls48_embedded.sage: \"BLS48-{p.nbits()}\": {u}")

        found.append((w, c, b, u, p, r))
        if len(found) >= MAX_RESULTS:
            break

    if not found:
        print(f"No hits found in {tested} candidates. Try increasing MAX_NAF_W to 6.")


if __name__ == "__main__":
    main()
