# Run with: python3 -u find_bls48_embedded.sage | tee embedded_search.log
import sys
import time
from multiprocessing import Pool, cpu_count
from sage.all import ZZ, GF, EllipticCurve, legendre_symbol, pari

# =============================================================================
# Configuration
# =============================================================================
BLS48_SEEDS = {
    "BLS48-607": -15033040640,
}
TARGET_CURVE          = "BLS48-607"
RUN_TWISTED_EDWARDS   = True
RUN_SHORT_WEIERSTRASS = False       # Flip to True if you also want y^2 = x^3 - 3x + b (h=1, h'=1)
MAX_K_CHECK           = 10000
WORKERS               = max(1, cpu_count() - 1)


def bls48_params(u):
    u = ZZ(u)
    assert (u - 1) % 3 == 0, "BLS48 requires u == 1 (mod 3)"
    r = u**16 - u**8 + 1
    p = ((u - 1)**2 * r) // 3 + u
    assert p.is_prime() and r.is_prime()
    return p, r


def _worker_init():
    # Give each worker a 16 MB initial / 256 MB max PARI stack for 541-bit SEA
    pari.allocatemem(16 * 1024 * 1024, 2**30)


def preflight_check(r):
    """Verify 541-bit seadata and confirm whether tors=-8 accepts (h=8, h'=4)."""
    _worker_init()
    try:
        E_test = pari.ellinit([0, 10, 0, 1, 0], r)
        _ = int(pari.ellsea(E_test, 8))
    except Exception as e:
        print(f"\n[FATAL] PARI ellsea failed on {r.nbits()}-bit prime:\n  {e}")
        print("Install full seadata: conda install -c conda-forge pari-seadata")
        sys.exit(1)

    # Self-test tors=-8 on Jubjub (BLS12-381 scalar field, A=40962, h=8, h'=4)
    r_jub = ZZ(0x73eda753299d7d483339d80809a1d80553bda402fffe5bfeffffffff00000001)
    E_jub = pari.ellinit([0, 40962, 0, 1, 0], r_jub)
    ed_tors = -8 if int(pari.ellsea(E_jub, -8)) != 0 else 8
    print(f"[Preflight OK] 541-bit seadata works. Using ellsea tors={ed_tors} for Twisted Edwards.")
    return ed_tors


# =============================================================================
# Security Checks (No 541-bit Factorization)
# =============================================================================
def has_safe_embedding_degree(q, l, max_k=MAX_K_CHECK):
    if l == q:
        return False
    q_mod = ZZ(q) % l
    cur = q_mod
    for _ in range(1, max_k + 1):
        if cur == 1:
            return False
        cur = (cur * q_mod) % l
    return True


def has_large_cm_discriminant(q, t, min_abs_d=10000):
    delta = 4 * ZZ(q) - ZZ(t)**2
    if delta <= 0:
        return False
    for c in range(1, min_abs_d):
        if delta % c == 0 and (delta // c).is_square():
            return False
    return True


# =============================================================================
# 1. Complete Twisted Edwards Search (a = -1, h = 8, twist h' = 4)
# =============================================================================
def _search_edwards_chunk(args):
    r_int, start_k, end_k, tors = args
    try:
        r = ZZ(r_int)
        Fr = GF(r)
        tested_curves = 0

        for k in range(start_k, end_k):
            A = 4 * k + 2
            if legendre_symbol(A + 2, r) != 1 or legendre_symbol(A - 2, r) != -1:
                continue

            tested_curves += 1
            E_pari = pari.ellinit([0, A, 0, 1, 0], r)
            card = ZZ(pari.ellsea(E_pari, tors))
            if card == 0 or card % 8 != 0:
                continue

            l = card // 8
            if not l.is_prime():
                continue

            twist_card = 2 * r + 2 - card
            if twist_card % 4 != 0:
                continue
            l_twist = twist_card // 4
            if not l_twist.is_prime():
                continue

            t = r + 1 - card
            if not (has_safe_embedding_degree(r, l) and has_safe_embedding_degree(r, l_twist)):
                continue
            if not has_large_cm_discriminant(r, t):
                continue

            d = Fr(2 - A) / Fr(2 + A)
            s = Fr(-(A + 2)).sqrt()
            E_M = EllipticCurve(Fr, [0, A, 0, 1, 0])
            while True:
                P = E_M.random_point()
                G_M = 8 * P
                if not G_M.is_zero() and (l * G_M).is_zero():
                    x, y = G_M[0], G_M[1]
                    if y != 0 and x != Fr(-1):
                        u_g = s * x / y
                        v_g = (x - 1) / (x + 1)
                        assert (-u_g**2 + v_g**2) == (1 + d * u_g**2 * v_g**2)
                        # Return ONLY plain Python ints/strs across multiprocessing pipe
                        return ("found", {
                            "A": int(A),
                            "a": -1,
                            "d": int(d),
                            "l": int(l),
                            "l_bits": int(l.nbits()),
                            "l_twist": int(l_twist),
                            "l_twist_bits": int(l_twist.nbits()),
                            "gen_edwards": (int(u_g), int(v_g)),
                        })
        return ("none", (end_k - start_k, tested_curves))
    except Exception as e:
        return ("error", f"{type(e).__name__}: {e}")


def find_twisted_edwards(r, ed_tors, chunk_size=100, max_k=2_000_000):
    print(f"\n=== Searching Complete Twisted Edwards (a=-1, h=8, h'=4, tors={ed_tors}) on {WORKERS} cores ===")
    tasks = ((int(r), k, k + chunk_size, ed_tors) for k in range(1, max_k, chunk_size))
    t0 = time.time()
    done_k = 0
    done_sea = 0

    with Pool(WORKERS, initializer=_worker_init) as pool:
        for status, payload in pool.imap_unordered(_search_edwards_chunk, tasks):
            if status == "error":
                pool.terminate()
                raise RuntimeError(f"Worker failed: {payload}")
            if status == "found":
                pool.terminate()
                return payload

            dk, dsea = payload
            done_k += dk
            done_sea += dsea
            if done_k % 2000 == 0:
                dt = time.time() - t0
                rate = done_sea / max(dt, 1e-6)
                est_min = (100000 / max(rate, 1e-6)) / 60.0
                print(f"  k={done_k:,} | SEA calls={done_sea:,} | {rate:.1f} curves/s | avg ETA ~{est_min:.1f} min", flush=True)
    return None


# =============================================================================
# 2. Prime-Order Short Weierstrass Search (y^2 = x^3 - 3x + b, h = 1, h' = 1)
# =============================================================================
def _search_sw_chunk(args):
    r_int, start_b, end_b = args
    try:
        r = ZZ(r_int)
        Fr = GF(r)
        tested = 0

        for b in range(start_b, end_b):
            if (-108 + 27 * b * b) % r == 0:
                continue
            tested += 1
            E_pari = pari.ellinit([0, 0, 0, -3, b], r)
            card = ZZ(pari.ellsea(E_pari, -1))
            if card == 0 or not card.is_prime():
                continue

            twist_card = 2 * r + 2 - card
            if not twist_card.is_prime():
                continue

            t = r + 1 - card
            if not (has_safe_embedding_degree(r, card) and has_safe_embedding_degree(r, twist_card)):
                continue
            if not has_large_cm_discriminant(r, t):
                continue

            E = EllipticCurve(Fr, [-3, b])
            G = E.random_point()
            while G.is_zero():
                G = E.random_point()
            return ("found", {
                "a": -3,
                "b": int(b),
                "l": int(card),
                "l_bits": int(card.nbits()),
                "l_twist": int(twist_card),
                "l_twist_bits": int(twist_card.nbits()),
                "gen_sw": (int(G[0]), int(G[1])),
            })
        return ("none", (end_b - start_b, tested))
    except Exception as e:
        return ("error", f"{type(e).__name__}: {e}")


def find_prime_short_weierstrass(r, chunk_size=100, max_b=2_000_000):
    print(f"\n=== Searching Prime-Order Short Weierstrass (y^2=x^3-3x+b, h=1, h'=1) on {WORKERS} cores ===")
    tasks = ((int(r), b, b + chunk_size) for b in range(1, max_b, chunk_size))
    t0 = time.time()
    done_b = 0

    with Pool(WORKERS, initializer=_worker_init) as pool:
        for status, payload in pool.imap_unordered(_search_sw_chunk, tasks):
            if status == "error":
                pool.terminate()
                raise RuntimeError(f"Worker failed: {payload}")
            if status == "found":
                pool.terminate()
                return payload

            db, _ = payload
            done_b += db
            if done_b % 1000 == 0:
                dt = time.time() - t0
                rate = done_b / max(dt, 1e-6)
                est_min = (150000 / max(rate, 1e-6)) / 60.0
                print(f"  b={done_b:,} | {rate:.1f} curves/s | avg ETA ~{est_min:.1f} min", flush=True)
    return None


# =============================================================================
# Main
# =============================================================================
if __name__ == "__main__":
    u = BLS48_SEEDS[TARGET_CURVE]
    p, r = bls48_params(u)
    print(f"Curve: {TARGET_CURVE}")
    print(f"  seed u    = {u} (hex: {hex(int(u))})")
    print(f"  |p|       = {p.nbits()} bits")
    print(f"  |r|       = {r.nbits()} bits")
    print(f"  2-adicity = 2^{(r - 1).valuation(2)}")

    ed_tors = preflight_check(r)

    if RUN_TWISTED_EDWARDS:
        ed = find_twisted_edwards(r, ed_tors)
        if ed:
            print("\n[FOUND] Complete Twisted Edwards Curve:")
            print(f"  Montgomery: y^2 = x^3 + {ed['A']}*x^2 + x   ((A+2)/4 = {(ed['A']+2)//4})")
            print(f"  Edwards:    -u^2 + v^2 = 1 + d*u^2*v^2")
            print(f"  d         = {ed['d']}")
            print(f"  subgroup l  ({ed['l_bits']} bits) = {ed['l']}")
            print(f"  twist l'    ({ed['l_twist_bits']} bits) = {ed['l_twist']}")
            print(f"  G (u, v)  = {ed['gen_edwards']}")

    if RUN_SHORT_WEIERSTRASS:
        sw = find_prime_short_weierstrass(r)
        if sw:
            print("\n[FOUND] Prime-Order Short Weierstrass Curve:")
            print(f"  Equation:   y^2 = x^3 - 3*x + {sw['b']}")
            print(f"  order l     ({sw['l_bits']} bits) = {sw['l']}")
            print(f"  twist l'    ({sw['l_twist_bits']} bits) = {sw['l_twist']}")
            print(f"  G (x, y)  = {sw['gen_sw']}")
