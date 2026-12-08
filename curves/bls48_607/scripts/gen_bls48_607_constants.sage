# Run with: python3 -u gen_bls48_607_constants.sage > bls48_607_constants.rs
import sys
from sage.all import (
    ZZ, GF, EllipticCurve, PolynomialRing, legendre_symbol, inverse_mod
)

# =============================================================================
# 1. Fixed BLS48-607 Parameters
# =============================================================================
U = ZZ(-15033040640)    # -2^34 + 2^31 - 2^19 - 2^17 + 2^8
B_G1 = ZZ(6)            # E(Fp): y^2 = x^3 + 6
XI_C = ZZ(1)            # xi = 1 + i in Fp2 = Fp[i]/(i^2 + 1)

TEST_A = ZZ(123456789)
TEST_B = ZZ(987654321)


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def naf_digits(n):
    """Return signed NAF digits [d_0, d_1, ..., d_{L-1}] (LSB first) for n > 0."""
    n = ZZ(n)
    digits = []
    while n > 0:
        if n & 1:
            d = 2 - int(n % 4)
            digits.append(d)
            n -= d
        else:
            digits.append(0)
        n >>= 1
    return digits


# =============================================================================
# 2. Tower Conversions (Absolute Fp8 / Fp48 <-> Nested ark-ff Tower)
# =============================================================================
# Tower polynomials:
#   Fq2  = Fq[i] / (i^2 + 1)
#   Fq4  = Fq2[v] / (v^2 - (1 + i))
#   Fq8  = Fq4[w] / (w^2 - v)          => w^8  - 2*w^4  + 2 = 0
#   Fq24 = Fq8[y] / (y^3 - w)
#   Fq48 = Fq24[z] / (z^2 - y)         => z^48 - 2*z^24 + 2 = 0

def fp8_to_tower(elem):
    """Convert Fp8 element to nested Fq8 = ((c00, c01), (c10, c11)) over Fq2."""
    d = elem.polynomial().padded_list(8)
    # w^4 = 1 + i => d_j + d_{j+4}*w^4 = (d_j + d_{j+4}) + d_{j+4}*i
    e = [(ZZ(d[j] + d[j + 4]), ZZ(d[j + 4])) for j in range(4)]
    # Fq8 = Fq4(e0, e2) + Fq4(e1, e3) * w   (since v = w^2)
    return ((e[0], e[2]), (e[1], e[3]))


def fp8_is_in_fp4(elem):
    _, c1 = fp8_to_tower(elem)
    return c1 == ((0, 0), (0, 0))


def fp8_is_in_fp2(elem):
    (e0, e2), c1 = fp8_to_tower(elem)
    return c1 == ((0, 0), (0, 0)) and e2 == (0, 0)


def fp48_to_tower(elem):
    """
    Convert Fp48 element to nested Fq48 = (c0_fq24, c1_fq24)
    where Fq24 = (c0_fq8, c1_fq8, c2_fq8), Fq8 = (c0_fq4, c1_fq4),
    Fq4 = (c0_fq2, c1_fq2), Fq2 = (int_c0, int_c1).
    """
    d = elem.polynomial().padded_list(48)
    # z^24 = 1 + i => d_m + d_{m+24}*z^24 = (d_m + d_{m+24}) + d_{m+24}*i
    e = [(ZZ(d[m] + d[m + 24]), ZZ(d[m + 24])) for m in range(24)]

    def idx(bv, bw, ty, bz):
        # z^(12*bv + 6*bw + 2*ty + bz) = v^bv * w^bw * y^ty * z^bz
        return 12 * bv + 6 * bw + 2 * ty + bz

    return tuple(
        tuple(
            tuple(
                tuple(
                    e[idx(bv, bw, ty, bz)]
                    for bv in (0, 1)
                )
                for bw in (0, 1)
            )
            for ty in (0, 1, 2)
        )
        for bz in (0, 1)
    )


def tower_to_fp48(t, Fp48):
    """Reconstruct an Fp48 element from its nested ark-ff tower tuple."""
    z = Fp48.gen()
    y = z**2
    w = z**6
    v = z**12
    i = z**24 - 1
    acc = Fp48(0)
    for bz in (0, 1):
        for ty in (0, 1, 2):
            for bw in (0, 1):
                for bv in (0, 1):
                    a0, a1 = t[bz][ty][bw][bv]
                    acc += (Fp48(a0) + Fp48(a1) * i) * (v**bv) * (w**bw) * (y**ty) * (z**bz)
    return acc


def embed_fp8_in_fp48(elem, Fp48):
    """Embed Fp8 = Fp[w]/(w^8 - 2w^4 + 2) into Fp48 via w |-> z^6."""
    z6 = Fp48.gen()**6
    d = elem.polynomial().padded_list(8)
    acc = Fp48(0)
    cur = Fp48(1)
    for coeff in d:
        acc += Fp48(coeff) * cur
        cur *= z6
    return acc


# =============================================================================
# 3. Pure-Tower Frobenius Verification (Mirrors ark-ff Exactly)
# =============================================================================
def verify_tower_frobenius(p, Fp48, frob2, frob4, frob8, frob24_c1, frob24_c2, frob48_c1):
    Fp = GF(p)

    def fq2_mul(a, b):
        return ((a[0]*b[0] - a[1]*b[1]) % p, (a[0]*b[1] + a[1]*b[0]) % p)

    def fq2_mul_xi(a):
        return ((a[0] - a[1]) % p, (a[0] + a[1]) % p)

    def fq4_mul(a, b):
        c0 = ((fq2_mul(a[0], b[0])[0] + fq2_mul_xi(fq2_mul(a[1], b[1]))[0]) % p,
              (fq2_mul(a[0], b[0])[1] + fq2_mul_xi(fq2_mul(a[1], b[1]))[1]) % p)
        c1 = ((fq2_mul(a[0], b[1])[0] + fq2_mul(a[1], b[0])[0]) % p,
              (fq2_mul(a[0], b[1])[1] + fq2_mul(a[1], b[0])[1]) % p)
        return (c0, c1)

    def fq4_mul_v(a):
        return (fq2_mul_xi(a[1]), a[0])

    def fq8_mul(a, b):
        t00 = fq4_mul(a[0], b[0])
        t11 = fq4_mul_v(fq4_mul(a[1], b[1]))
        t01 = fq4_mul(a[0], b[1])
        t10 = fq4_mul(a[1], b[0])
        add4 = lambda x, y: tuple(((x[j][0] + y[j][0]) % p, (x[j][1] + y[j][1]) % p) for j in (0, 1))
        return (add4(t00, t11), add4(t01, t10))

    def frob_fq2(a, k):
        return (a[0], (a[1] * frob2[k % 2]) % p)

    def frob_fq4(a, k):
        return (frob_fq2(a[0], k), fq2_mul(frob_fq2(a[1], k), frob4[k % 4]))

    def frob_fq8(a, k):
        return (frob_fq4(a[0], k), fq4_mul(frob_fq4(a[1], k), frob8[k % 8]))

    def frob_fq24(a, k):
        return (
            frob_fq8(a[0], k),
            fq8_mul(frob_fq8(a[1], k), frob24_c1[k % 24]),
            fq8_mul(frob_fq8(a[2], k), frob24_c2[k % 24]),
        )

    def frob_fq48(a, k):
        c0 = frob_fq24(a[0], k)
        c1_raw = frob_fq24(a[1], k)
        coeff = frob48_c1[k % 48]
        c1 = tuple(fq8_mul(c1_raw[j], coeff) for j in (0, 1, 2))
        return (c0, c1)

    # Check round-trip and Frobenius across representative powers
    test_elem = Fp48.random_element()
    t = fp48_to_tower(test_elem)
    assert tower_to_fp48(t, Fp48) == test_elem, "Tower round-trip failed!"

    cur_pow = test_elem
    for k in range(1, 49):
        cur_pow = cur_pow**p
        got = tower_to_fp48(frob_fq48(t, k), Fp48)
        assert got == cur_pow, f"Fq48 Frobenius mismatch at k={k}!"
    log("[OK] All 48 Frobenius powers of Fq2/Fq4/Fq8/Fq24/Fq48 verified against Fp48 powering.")


# =============================================================================
# 4. Optimal Ate Miller Loop + HHT Final Exponentiation
# =============================================================================
def miller_loop_bls48(P, Q, abs_u_naf, Fp48):
    """
    Signed-NAF Optimal Ate Miller loop over |u| for D-type sextic twist:
      E': y'^2 = x'^3 + 6/w,  psi(x', y') = (x' * z^2, y' * z^3)
    Affine line evaluation at P = (xP, yP):
      ell(P) = yP + (-lam * xP) * z + (lam * xT - yT) * z^3
    Conjugates at the end because u < 0.
    """
    z = Fp48.gen()
    z3 = z**3
    xP = Fp48(P[0])
    yP = Fp48(P[1])

    T = Q
    neg_Q = -Q
    f = Fp48(1)

    def eval_line(T_pt, lam_fp8):
        xT = embed_fp8_in_fp48(T_pt[0], Fp48)
        yT = embed_fp8_in_fp48(T_pt[1], Fp48)
        lam = embed_fp8_in_fp48(lam_fp8, Fp48)
        return yP - (lam * xP) * z + (lam * xT - yT) * z3

    # Start below MSB (MSB is +1, already loaded into T = Q)
    for idx in range(len(abs_u_naf) - 2, -1, -1):
        f = f * f
        # Doubling step
        xT, yT = T[0], T[1]
        lam = (3 * xT**2) / (2 * yT)
        f *= eval_line(T, lam)
        T = T + T

        digit = abs_u_naf[idx]
        if digit != 0:
            R = Q if digit == 1 else neg_Q
            xT, yT = T[0], T[1]
            xR, yR = R[0], R[1]
            lam = (yR - yT) / (xR - xT)
            f *= eval_line(T, lam)
            T = T + R

    assert T == ZZ(abs(U)) * Q, "Miller loop final point T != |u| * Q!"

    # u < 0 => conjugate f in Fp48 (negate c1 in Fq48 = Fq24 + Fq24*z)
    t = fp48_to_tower(f)
    # Negate the z-branch (t[1]) directly
    p = Fp48.characteristic()
    def neg_nested(obj):
        if isinstance(obj, tuple):
            return tuple(neg_nested(x) for x in obj)
        return (-obj) % p

    f_conj = tower_to_fp48((t[0], neg_nested(t[1])), Fp48)
    assert f_conj == f**(p**24), "Conjugation != p^24 Frobenius!"
    return f_conj


def final_exp_hht(f, p, u, Fp48):
    """Exact easy part + Hayashida-Hayasaka-Teruya hard part (matches Rust hard_part)."""
    def conj(x):
        return x**(p**24)

    def frob(x, k):
        cur = x
        for _ in range(k):
            cur = cur**p
        return cur

    # Easy part: f^((p^24 - 1)(p^8 + 1))
    f1 = conj(f) / f
    g = frob(f1, 8) * f1

    # Hard part: g^(3 * Phi_48(p) / r)
    abs_u = ZZ(abs(u))
    exp_u = lambda x: x**abs_u

    t0 = exp_u(g) * g
    t1 = exp_u(t0) * t0
    t2 = conj(exp_u(t1)) * frob(t1, 1)
    t3 = exp_u(exp_u(t2)) * frob(t2, 2)

    u4 = t3
    for _ in range(4):
        u4 = exp_u(u4)
    t4 = u4 * frob(t3, 4)

    u8 = t4
    for _ in range(8):
        u8 = exp_u(u8)
    t5 = u8 * frob(t4, 8) * conj(t4)

    return t5 * (g**3)


# =============================================================================
# 5. Rust Formatting Helpers
# =============================================================================
def fmt_fq(x):
    return f'MontFp!("{ZZ(x)}")'


def fmt_fq2(t, ind=""):
    return f"{ind}Fq2::new({fmt_fq(t[0])}, {fmt_fq(t[1])})"


def fmt_fq4(t, ind=""):
    return (
        f"{ind}Fq4::new(\n"
        f"{fmt_fq2(t[0], ind + '    ')},\n"
        f"{fmt_fq2(t[1], ind + '    ')},\n"
        f"{ind})"
    )


def fmt_fq8(t, ind=""):
    return (
        f"{ind}Fq8::new(\n"
        f"{fmt_fq4(t[0], ind + '    ')},\n"
        f"{fmt_fq4(t[1], ind + '    ')},\n"
        f"{ind})"
    )


def fmt_fq24(t, ind=""):
    return (
        f"{ind}Fq24::new(\n"
        f"{fmt_fq8(t[0], ind + '    ')},\n"
        f"{fmt_fq8(t[1], ind + '    ')},\n"
        f"{fmt_fq8(t[2], ind + '    ')},\n"
        f"{ind})"
    )


def fmt_fq48(t, ind=""):
    return (
        f"{ind}Fq48::new(\n"
        f"{fmt_fq24(t[0], ind + '    ')},\n"
        f"{fmt_fq24(t[1], ind + '    ')},\n"
        f"{ind})"
    )


# =============================================================================
# 6. Main Generation & Verification Pipeline
# =============================================================================
def main():
    r = U**16 - U**8 + 1
    p = ((U - 1)**2 * r) // 3 + U
    assert p.is_prime() and r.is_prime()
    assert p % 8 == 3 and p % 6 == 1

    log(f"BLS48-607: |p|={p.nbits()} bits, |r|={r.nbits()} bits, 2-adicity=2^{(r-1).valuation(2)}")

    # --- Prime field generators ---
    # 1) Smallest primitive root of Fr* via exact algebraic factorization of r - 1
    r_minus_1_factors = (
        ZZ(abs(U)).factor() ** 8
        * ZZ(abs(U - 1)).factor()
        * ZZ(abs(U + 1)).factor()
        * ZZ(U**2 + 1).factor()
        * ZZ(U**4 + 1).factor()
    )
    r_primes = [q for q, _ in r_minus_1_factors]
    Fr = GF(r)
    fr_gen = None
    for g in range(2, 1000):
        fg = Fr(g)
        if all(fg**((r - 1) // q) != 1 for q in r_primes):
            fr_gen = g
            break
    assert fr_gen is not None and legendre_symbol(fr_gen, r) == -1

    # 2) Smallest quadratic non-residue mod p (MontConfig requirement for Fq)
    fq_gen = next(g for g in range(2, 1000) if legendre_symbol(g, p) == -1)
    log(f"[OK] Generators: fq_gen={fq_gen}, fr_gen={fr_gen}")

    # --- Construct absolute Fp8 and Fp48 ---
    Fp = GF(p)
    Rx = PolynomialRing(Fp, "x")
    x = Rx.gen()

    mod8 = x**8 - 2 * x**4 + 2
    mod48 = x**48 - 2 * x**24 + 2
    assert mod8.is_irreducible() and mod48.is_irreducible()

    Fp8 = GF(p**8, name="w", modulus=mod8)
    w = Fp8.gen()
    v = w**2
    i_fp8 = w**4 - 1
    assert i_fp8**2 == Fp8(-1) and v**2 == 1 + i_fp8 and w**2 == v

    Fp48 = GF(p**48, name="z", modulus=mod48)
    z = Fp48.gen()

    # --- Compute all Frobenius coefficient arrays via fast recurrence ---
    def power_frob_array(c1_elem, length):
        arr = [Fp8(1)]
        cur = Fp8(1)
        for _ in range(1, length):
            cur = (cur**p) * c1_elem
            arr.append(cur)
        assert (cur**p) * c1_elem == Fp8(1), f"Frobenius cycle did not close at len={length}"
        return arr

    frob2 = [ZZ(1), ZZ(p - 1)]

    # Fq4: v^(p^k - 1) in Fq2
    frob4_raw = power_frob_array(v**(p - 1), 4)
    assert all(fp8_is_in_fp2(c) for c in frob4_raw)
    frob4 = [fp8_to_tower(c)[0][0] for c in frob4_raw]

    # Fq8: w^(p^k - 1) in Fq4
    frob8_raw = power_frob_array(w**(p - 1), 8)
    assert all(fp8_is_in_fp4(c) for c in frob8_raw)
    frob8 = [fp8_to_tower(c)[0] for c in frob8_raw]

    # Fq24: y^(p^k - 1) = w^((p^k - 1)/3) in Fq8, and C2 = C1^2
    frob24_c1_raw = power_frob_array(w**((p - 1) // 3), 24)
    frob24_c2_raw = [c**2 for c in frob24_c1_raw]
    frob24_c1 = [fp8_to_tower(c) for c in frob24_c1_raw]
    frob24_c2 = [fp8_to_tower(c) for c in frob24_c2_raw]

    # Fq48: z^(p^k - 1) = w^((p^k - 1)/6) in Fq8
    frob48_c1_raw = power_frob_array(w**((p - 1) // 6), 48)
    frob48_c1 = [fp8_to_tower(c) for c in frob48_c1_raw]

    log("[OK] Computed all Frobenius arrays; running full tower verification...")
    verify_tower_frobenius(p, Fp48, frob2, frob4, frob8, frob24_c1, frob24_c2, frob48_c1)

    # --- G1 generator & GLV endomorphism beta ---
    E1 = EllipticCurve(Fp, [0, B_G1])
    h1 = ((U - 1)**2) // 3
    G1 = None
    for x_try in range(1, 1000):
        rhs = Fp(x_try)**3 + Fp(B_G1)
        if rhs.is_square():
            y_try = rhs.sqrt()
            if ZZ(y_try) > p // 2:
                y_try = -y_try
            cand = h1 * E1(Fp(x_try), y_try)
            if not cand.is_zero() and (r * cand).is_zero():
                G1 = cand
                break
    assert G1 is not None

    # Find cube root of unity beta in Fp such that (beta * x, y) == (-u^8) * G1
    beta_roots = [rt for rt in (x**2 + x + 1).roots(multiplicities=False)]
    neg_u8_G1 = (-U**8) * G1
    glv_beta = None
    for rt in beta_roots:
        if E1(rt * G1[0], G1[1]) == neg_u8_G1:
            glv_beta = ZZ(rt)
            break
    assert glv_beta is not None
    log(f"[OK] G1 generator and GLV beta verified (phi(G1) == [-u^8]G1).")

    # --- G2 generator & untwisted Frobenius subgroup check ---
    T_tr = U + 1
    Y_tr = ((U - 1) * (2 * U**8 - 1)) // 3
    for _ in range(3):
        T_tr, Y_tr = (T_tr**2 - 3 * Y_tr**2) // 2, T_tr * Y_tr
    n_g2 = p**8 + 1 - (T_tr + 3 * Y_tr) // 2
    if n_g2 % r != 0:
        n_g2 = p**8 + 1 - (T_tr - 3 * Y_tr) // 2
    assert n_g2 % r == 0
    h2 = n_g2 // r

    b_g2 = Fp8(B_G1) / w
    E2 = EllipticCurve(Fp8, [0, b_g2])
    G2 = None
    for k_try in range(1, 1000):
        x_try = Fp8(k_try) + w
        rhs = x_try**3 + b_g2
        if rhs.is_square():
            y_try = rhs.sqrt()
            cand = h2 * E2(x_try, y_try)
            if not cand.is_zero() and (r * cand).is_zero():
                G2 = cand
                break
    assert G2 is not None

    # Untwisted p-Frobenius psi(x', y') = (x'^p * cx, y'^p * cy)
    g2_frob_x = w**((p - 1) // 3)
    g2_frob_y = w**((p - 1) // 2)
    psi_G2 = E2((G2[0]**p) * g2_frob_x, (G2[1]**p) * g2_frob_y)
    assert psi_G2 == U * G2, "G2 Frobenius endomorphism check psi(G2) == [u]G2 failed!"
    log("[OK] G2 generator and Frobenius check psi(G2) == [u]G2 verified.")

    # --- Verify HHT exponent identity & compute pairing test vectors ---
    hht_exp_exact = 3 * (p**16 - p**8 + 1) // r
    hht_exp_poly = (U - 1)**2 * (U + p) * (U**2 + p**2) * (U**4 + p**4) * (U**8 + p**8 - 1) + 3
    assert hht_exp_exact == hht_exp_poly, "HHT polynomial identity mismatch!"

    abs_u_naf = naf_digits(abs(U))
    assert sum(d * (2**idx) for idx, d in enumerate(abs_u_naf)) == abs(U)

    log("Computing Optimal Ate pairing reference test vectors...")
    ml_pq = miller_loop_bls48(G1, G2, abs_u_naf, Fp48)
    e_hht_pq = final_exp_hht(ml_pq, p, U, Fp48)
    assert e_hht_pq != Fp48(1) and e_hht_pq**r == Fp48(1)

    inv3 = ZZ(inverse_mod(3, r))
    e_raw_pq = e_hht_pq**inv3
    assert e_raw_pq**3 == e_hht_pq and e_raw_pq**r == Fp48(1)

    # Bilinearity check: e(a*P, b*Q) == e(P, Q)^(a*b)
    ml_ab = miller_loop_bls48(TEST_A * G1, TEST_B * G2, abs_u_naf, Fp48)
    e_hht_ab = final_exp_hht(ml_ab, p, U, Fp48)
    assert e_hht_ab == e_hht_pq**(TEST_A * TEST_B), "Bilinearity check failed!"
    log("[OK] Pairing non-degeneracy, order-r, HHT/raw relation, and bilinearity verified.")

    # =========================================================================
    # 7. Emit Rust Constants to stdout
    # =========================================================================
    out = []
    out.append("// Auto-generated by gen_bls48_607_constants.sage")
    out.append(f"// BLS48-607: u = {U}, b = {B_G1}, xi = 1 + i, D-type sextic twist (b' = 6/w)")
    out.append(f"// |p| = {p.nbits()} bits (10 limbs), |r| = {r.nbits()} bits (9 limbs), 2-adicity = 2^{(r-1).valuation(2)}")
    out.append("")
    out.append("use ark_ff::{Fp576, Fp640, MontBackend, MontConfig, MontFp};")
    out.append("// Assumes Fq2, Fq4, Fq8, Fq24, Fq48 type aliases over QuadExtField / CubicExtField.")
    out.append("")

    # Prime fields
    out.append("#[derive(MontConfig)]")
    out.append(f'#[modulus = "{p}"]')
    out.append(f'#[generator = "{fq_gen}"]')
    out.append("pub struct FqConfig;")
    out.append("pub type Fq = Fp640<MontBackend<FqConfig, 10>>;")
    out.append("")
    out.append("#[derive(MontConfig)]")
    out.append(f'#[modulus = "{r}"]')
    out.append(f'#[generator = "{fr_gen}"]')
    out.append("pub struct FrConfig;")
    out.append("pub type Fr = Fp576<MontBackend<FrConfig, 9>>;")
    out.append("")

    # Seed & NAF
    out.append(f"pub const X_IS_NEGATIVE: bool = true;")
    out.append(f"pub const ABS_X: u64 = {abs(U)};")
    out.append(f"// LSB-first signed NAF of |u| (len = {len(abs_u_naf)}, weight = {sum(1 for d in abs_u_naf if d != 0)})")
    out.append(f"pub const ABS_X_NAF: [i8; {len(abs_u_naf)}] = {abs_u_naf};")
    out.append("")

    # Frobenius tables
    out.append("pub const FROBENIUS_COEFF_FQ2_C1: &[Fq] = &[")
    for c in frob2:
        out.append(f"    {fmt_fq(c)},")
    out.append("];\n")

    out.append("pub const FROBENIUS_COEFF_FQ4_C1: &[Fq2] = &[")
    for c in frob4:
        out.append(f"{fmt_fq2(c, '    ')},")
    out.append("];\n")

    out.append("pub const FROBENIUS_COEFF_FQ8_C1: &[Fq4] = &[")
    for c in frob8:
        out.append(f"{fmt_fq4(c, '    ')},")
    out.append("];\n")

    out.append("pub const FROBENIUS_COEFF_FQ24_C1: &[Fq8] = &[")
    for c in frob24_c1:
        out.append(f"{fmt_fq8(c, '    ')},")
    out.append("];\n")

    out.append("pub const FROBENIUS_COEFF_FQ24_C2: &[Fq8] = &[")
    for c in frob24_c2:
        out.append(f"{fmt_fq8(c, '    ')},")
    out.append("];\n")

    out.append("pub const FROBENIUS_COEFF_FQ48_C1: &[Fq8] = &[")
    for c in frob48_c1:
        out.append(f"{fmt_fq8(c, '    ')},")
    out.append("];\n")

    # G1 / G2 curve constants & generators
    out.append(f"pub const G1_COEFF_B: Fq = {fmt_fq(B_G1)};")
    out.append(f"// Endomorphism phi(x, y) = (G1_GLV_BETA * x, y) satisfies phi(P) == [-u^8]P on G1")
    out.append(f"pub const G1_GLV_BETA: Fq = {fmt_fq(glv_beta)};")
    out.append(f"pub const G1_GENERATOR_X: Fq = {fmt_fq(G1[0])};")
    out.append(f"pub const G1_GENERATOR_Y: Fq = {fmt_fq(G1[1])};")
    out.append("")

    out.append("// G2 twist equation: y'^2 = x'^3 + 6/w over Fq8")
    out.append(f"pub const G2_COEFF_B: Fq8 =\n{fmt_fq8(fp8_to_tower(b_g2), '    ')};\n")
    out.append(f"pub const G2_GENERATOR_X: Fq8 =\n{fmt_fq8(fp8_to_tower(G2[0]), '    ')};\n")
    out.append(f"pub const G2_GENERATOR_Y: Fq8 =\n{fmt_fq8(fp8_to_tower(G2[1]), '    ')};\n")

    out.append("// G2 untwisted p-Frobenius: psi(x', y') = (x'^p * G2_FROB_X, y'^p * G2_FROB_Y) == [u]Q on G2")
    out.append(f"pub const G2_FROB_X: Fq8 =\n{fmt_fq8(fp8_to_tower(g2_frob_x), '    ')};\n")
    out.append(f"pub const G2_FROB_Y: Fq8 =\n{fmt_fq8(fp8_to_tower(g2_frob_y), '    ')};\n")

    # Reference pairing test vectors
    out.append("// ============================================================================")
    out.append("// Reference Optimal Ate Pairing Test Vectors (P = G1_GENERATOR, Q = G2_GENERATOR)")
    out.append("// Note: MILLER_LOOP_P_Q uses unnormalized affine line eval + conjugation (u < 0).")
    out.append("//       Projective line evals may differ before final_exponentiation, but")
    out.append("//       PAIRING_HHT_P_Q and PAIRING_RAW_P_Q are coordinate-independent invariants.")
    out.append("// ============================================================================")
    out.append(f"pub const TEST_SCALAR_A: u64 = {TEST_A};")
    out.append(f"pub const TEST_SCALAR_B: u64 = {TEST_B};")
    out.append("")
    out.append(f"pub const MILLER_LOOP_P_Q: Fq48 =\n{fmt_fq48(fp48_to_tower(ml_pq), '    ')};\n")
    out.append(f"pub const PAIRING_HHT_P_Q: Fq48 =\n{fmt_fq48(fp48_to_tower(e_hht_pq), '    ')};\n")
    out.append(f"pub const PAIRING_RAW_P_Q: Fq48 =\n{fmt_fq48(fp48_to_tower(e_raw_pq), '    ')};\n")

    print("\n".join(out))


if __name__ == "__main__":
    main()
