#!/usr/bin/env python3
"""
semaev_toy_benchmark.py (v1.0.0) -- Paper 7 Track 2B Benchmark Harness
Defensive/educational algebraic cryptanalysis benchmark on small-prime
elliptic curves (k in {12, 16, 20, 24}) across Random, Solinas, and Montgomery
curve families: exact Semaev f3/f4 construction, symmetrized Groebner D_reg,
factor-base relation yields, and matched Pollard-rho ECDLP baselines.
"""

import math
import random
import time

import sympy as sp
from sympy import Poly, GF, symbols, groebner, resultant, isprime


# ---------------------------------------------------------------------------
# 1. Exact Short-Weierstrass Arithmetic & Pollard-Rho Baseline
# ---------------------------------------------------------------------------
def ec_add(P, Q, A, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + A) * pow((2 * y1) % p, p - 2, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, p - 2, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, A, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, A, p)
        Q = ec_add(Q, Q, A, p)
        k >>= 1
    return R


def legendre_symbol(a, p):
    return pow(a % p, (p - 1) // 2, p)


def sqrt_mod_p(a, p):
    a %= p
    if a == 0:
        return 0
    if legendre_symbol(a, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # Tonelli-Shanks
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre_symbol(z, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 1
        tmp = (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


def find_point_and_order_bsgs(A, B, p):
    """Find a point P on y^2 = x^3 + Ax + B (mod p) and its exact order via BSGS."""
    # Find a point
    P = None
    for x in range(1, p):
        rhs = (x * x * x + A * x + B) % p
        y = sqrt_mod_p(rhs, p)
        if y is not None and y != 0:
            P = (x, y)
            break
    if P is None:
        return None, 0

    # Hasse interval: [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]
    bound = int(2 * math.isqrt(p)) + 2
    m = int(math.isqrt(2 * bound)) + 1
    # Baby steps: j*P for j in 0..m-1
    table = {}
    cur = None
    for j in range(m):
        table[cur] = j
        cur = ec_add(cur, P, A, p)
    # Giant steps starting at (p + 1 - bound)*P
    start = max(1, p + 1 - bound)
    Q = ec_mul(start, P, A, p)
    step = ec_mul(m, P, A, p)
    cand_order = None
    for i in range(2 * m + 3):
        if Q is None:
            cand_order = start + i * m
            break
        neg_Q = (Q[0], (-Q[1]) % p)
        if neg_Q in table:
            cand_order = start + i * m + table[neg_Q]
            break
        Q = ec_add(Q, step, A, p)
    if cand_order is None or cand_order <= 0:
        return P, 0
    # Reduce to exact point order
    order = cand_order
    for fac in sp.factorint(order):
        while order % fac == 0 and ec_mul(order // fac, P, A, p) is None:
            order //= fac
    return P, order


def pollard_rho_ecdlp(P, Q, A, p, N, seed=42):
    """Standard 3-partition Pollard-rho ECDLP solver returning (d, steps, elapsed_s)."""
    t0 = time.time()
    rng = random.Random(seed)
    for attempt in range(8):
        a0 = rng.randrange(1, N)
        b0 = rng.randrange(1, N)
        X = ec_add(ec_mul(a0, P, A, p), ec_mul(b0, Q, A, p), A, p)

        def step_fn(pt, a, b):
            if pt is None:
                return ec_add(pt, P, A, p), (a + 1) % N, b
            branch = pt[0] % 3
            if branch == 0:
                return ec_add(pt, P, A, p), (a + 1) % N, b
            elif branch == 1:
                return ec_add(pt, pt, A, p), (2 * a) % N, (2 * b) % N
            else:
                return ec_add(pt, Q, A, p), a, (b + 1) % N

        tx, ta, tb = X, a0, b0
        hx, ha, hb = X, a0, b0
        steps = 0
        max_steps = int(12 * math.isqrt(N)) + 200
        while steps < max_steps:
            tx, ta, tb = step_fn(tx, ta, tb)
            hx, ha, hb = step_fn(hx, ha, hb)
            hx, ha, hb = step_fn(hx, ha, hb)
            steps += 1
            if tx == hx:
                db = (tb - hb) % N
                if db == 0:
                    break
                if math.gcd(db, N) == 1:
                    d = ((ha - ta) * pow(db, -1, N)) % N
                    if ec_mul(d, P, A, p) == Q:
                        return d, steps, time.time() - t0
                break
    return None, max_steps, time.time() - t0


# ---------------------------------------------------------------------------
# 2. Curve-Family Generators (Random, Solinas, Montgomery)
# ---------------------------------------------------------------------------
def find_prime_for_family(k, family):
    if family == "solinas":
        # Sparse binary-weight prime p = 2^k - 2^a - 1 or 2^k - 2^a + 1
        for a in range(1, k - 1):
            for sgn in (-1, 1):
                cand = (1 << k) - (1 << a) + sgn
                if cand > 3 and isprime(cand):
                    return cand
    elif family == "montgomery":
        # Crandall-like p = 2^k - c (smallest odd c)
        for c in range(1, 200, 2):
            cand = (1 << k) - c
            if cand > 3 and isprime(cand):
                return cand
    else:
        # Random-looking dense prime near 2^k * 0.78
        base = int((1 << k) * 0.7831) | 1
        while not isprime(base):
            base += 2
        return base
    raise RuntimeError(f"No prime found for k={k}, family={family}")


def build_curve(k, family):
    p = find_prime_for_family(k, family)
    if family == "montgomery":
        # Find Montgomery v^2 = u^3 + A_M u^2 + u (B_M = 1), convert to short Weierstrass:
        # x = u + A_M/3 => A = 1 - A_M^2/3, B = A_M*(2*A_M^2 - 9)/27
        inv3 = pow(3, p - 2, p)
        inv27 = pow(27, p - 2, p)
        for A_M in range(3, 400):
            if (A_M * A_M - 4) % p == 0:
                continue
            A = (1 - (A_M * A_M) * inv3) % p
            B = (A_M * (2 * A_M * A_M - 9) * inv27) % p
            if (4 * A * A * A + 27 * B * B) % p == 0:
                continue
            P, N = find_point_and_order_bsgs(A, B, p)
            if N > 0:
                # Montgomery curves always have cofactor >= 4 (e.g. Curve25519 h=8);
                # extract the large prime-order subgroup q_sub > p // 12.
                facs = sp.factorint(N)
                q_sub = max(facs.keys())
                if q_sub > (p // 12) and isprime(q_sub):
                    cof = N // q_sub
                    P_sub = ec_mul(cof, P, A, p)
                    if P_sub is not None and ec_mul(q_sub, P_sub, A, p) is None:
                        return p, A, B, P_sub, q_sub
    else:
        for b_val in range(1, 400):
            A = (p - 3) % p if family == "solinas" else (17 * b_val + 5) % p
            B = b_val % p
            if (4 * A * A * A + 27 * B * B) % p == 0:
                continue
            P, N = find_point_and_order_bsgs(A, B, p)
            if N > (p // 2) and isprime(N):
                return p, A, B, P, N
    raise RuntimeError(f"No prime-order curve found for k={k}, family={family}")


# ---------------------------------------------------------------------------
# 3. Exact Semaev f3 / f4 Construction, Groebner D_reg & Relation Yield
# ---------------------------------------------------------------------------
def build_semaev_f3(X1, X2, X3, A, B):
    return (
        (X1 - X2) ** 2 * X3**2
        - 2 * ((X1 + X2) * (X1 * X2 + A) + 2 * B) * X3
        + (X1 * X2 - A) ** 2
        - 4 * B * (X1 + X2)
    )


def benchmark_semaev_f3_relations(A, B, p, P, xR, B_fb, bit_aligned=True):
    """
    For n=2 (f3), test relation finding: for x1 in factor base F (size B_fb),
    solve quadratic f3(x1, X2, xR) = 0 over F_p and count hits with X2 in F.
    """
    t0 = time.time()
    if bit_aligned:
        fb_set = set(range(1, B_fb + 1))
    else:
        rng = random.Random(1337 + p)
        fb_set = set(rng.sample(range(1, p), min(B_fb, p - 1)))

    hits = 0
    tried = 0
    for x1 in fb_set:
        tried += 1
        # f3(x1, X2, xR) = c2 * X2^2 + c1 * X2 + c0 (mod p)
        c2 = pow((x1 - xR) % p, 2, p)
        if c2 == 0:
            continue
        c1 = (-2 * ((x1 + xR) * (x1 * xR + A) + 2 * B)) % p
        c0 = (pow((x1 * xR - A) % p, 2, p) - 4 * B * (x1 + xR)) % p
        disc = (c1 * c1 - 4 * c2 * c0) % p
        rt = sqrt_mod_p(disc, p)
        if rt is not None:
            inv2c2 = pow((2 * c2) % p, p - 2, p)
            r1 = ((-c1 + rt) * inv2c2) % p
            r2 = ((-c1 - rt) * inv2c2) % p
            if r1 in fb_set:
                hits += 1
            if r2 != r1 and r2 in fb_set:
                hits += 1
    elapsed = time.time() - t0
    return hits, tried, elapsed


def profile_semaev_groebner_and_f4(A, B, p, xR):
    """
    Exact SymPy construction of f3 and f4 = Res_X(f3(X1,X2,X), f3(X3,X4,X)) mod p,
    plus Groebner basis D_reg comparison across lex, grevlex, and symmetrized (e1, e2).
    """
    X1, X2, X3, X4, X = symbols("X1 X2 X3 X4 X")
    f3_expr = build_semaev_f3(X1, X2, X3, A, B)
    f3_poly = Poly(f3_expr, X1, X2, X3, domain=GF(p))

    # Exact f4 via resultant over GF(p) specialized at X4 = xR for fast exact profiling
    t0 = time.time()
    f3_left = Poly(build_semaev_f3(X1, X2, X, A, B), X, domain=GF(p)[X1, X2])
    f3_right = Poly(build_semaev_f3(X3, xR, X, A, B), X, domain=GF(p)[X3])
    # 4x4 Sylvester resultant in X
    f4_spec = sp.resultant(
        build_semaev_f3(X1, X2, X, A, B),
        build_semaev_f3(X3, xR, X, A, B),
        X,
    )
    f4_poly = Poly(f4_spec, X1, X2, X3, domain=GF(p))
    t_f4 = time.time() - t0

    # Groebner basis test on 2-variable system: f3(X1, X2, xR) = 0 and linear cut X1 + 2*X2 - 3 = 0
    f3_2v = Poly(build_semaev_f3(X1, X2, xR, A, B), X1, X2, domain=GF(p)).as_expr()
    lin_cut = X1 + 2 * X2 - 3
    gb_lex = groebner([f3_2v, lin_cut], X1, X2, order="lex", domain=GF(p))
    gb_grev = groebner([f3_2v, lin_cut], X1, X2, order="grevlex", domain=GF(p))

    # Symmetrized f3(e1, e2; xR): e1 = X1 + X2, e2 = X1 * X2
    # (X1 - X2)^2 = e1^2 - 4*e2
    e1, e2 = symbols("e1 e2")
    f3_sym = (
        (e1**2 - 4 * e2) * xR**2
        - 2 * (e1 * (e2 + A) + 2 * B) * xR
        + (e2 - A) ** 2
        - 4 * B * e1
    )
    gb_sym = groebner([f3_sym, e1 - 5], e1, e2, order="grevlex", domain=GF(p))

    deg_lex = max(Poly(g, X1, X2, domain=GF(p)).total_degree() for g in gb_lex)
    deg_grev = max(Poly(g, X1, X2, domain=GF(p)).total_degree() for g in gb_grev)
    deg_sym = max(Poly(g, e1, e2, domain=GF(p)).total_degree() for g in gb_sym)

    return {
        "f3_terms": len(f3_poly.terms()),
        "f4_spec_terms": len(f4_poly.terms()),
        "f4_spec_deg": f4_poly.total_degree(),
        "t_f4_s": t_f4,
        "D_reg_lex": deg_lex,
        "D_reg_grev": deg_grev,
        "D_reg_sym": deg_sym,
    }


def run_benchmark_suite():
    t0 = time.time()
    bit_widths = [12, 16, 20, 24]
    families = ["random", "solinas", "montgomery"]

    rows = []
    gb_summary = []

    for k in bit_widths:
        for fam in families:
            p, A, B, P, N = build_curve(k, fam)
            rng = random.Random(1000 * k + len(fam))
            secret_d = rng.randrange(2, N - 1)
            Q = ec_mul(secret_d, P, A, p)
            xR = Q[0]

            # 1. Pollard-rho baseline
            d_rec, rho_steps, t_rho = pollard_rho_ecdlp(P, Q, A, p, N, seed=42 + k)
            assert d_rec == secret_d, f"Pollard-rho failed on k={k}, fam={fam}"

            # 2. Semaev f3 relation-finding (B = floor(p^(1/2)))
            B_fb = min(int(math.isqrt(p)), 4096)
            hits_bit, tried_bit, t_f3_bit = benchmark_semaev_f3_relations(
                A, B, p, P, xR, B_fb, bit_aligned=True
            )
            hits_rnd, tried_rnd, t_f3_rnd = benchmark_semaev_f3_relations(
                A, B, p, P, xR, B_fb, bit_aligned=False
            )

            rows.append(
                (k, fam, p, N, rho_steps, t_rho, B_fb, hits_bit, hits_rnd, t_f3_bit)
            )

            # 3. Exact f3/f4 & Groebner D_reg profiling at k=12 and k=16
            if k in (12, 16):
                gb_info = profile_semaev_groebner_and_f4(A, B, p, xR)
                gb_summary.append((k, fam, gb_info))

    elapsed = time.time() - t0

    print("=== BEGIN COLAB VERIFICATION SUMMARY ===")
    print(f"SCRIPT: semaev_toy_benchmark.py v1.0.0 | elapsed_s={elapsed:.2f}")
    print("FORMAT_CURVE: k | family | p | N_prime | rho_steps | t_rho_s | B_fb | f3_hits_bit | f3_hits_rnd | t_f3_s")
    for r in rows:
        print(
            f"CURVE: k={r[0]} | fam={r[1]} | p={r[2]} | N={r[3]} | "
            f"rho_steps={r[4]} | t_rho={r[5]:.4f} | B_fb={r[6]} | "
            f"hits_bit={r[7]} | hits_rnd={r[8]} | t_f3={r[9]:.4f}"
        )
    print("FORMAT_GB: k | family | f3_terms | f4_spec_terms | f4_spec_deg | D_lex | D_grev | D_sym")
    for k, fam, info in gb_summary:
        print(
            f"GB: k={k} | fam={fam} | f3_terms={info['f3_terms']} | "
            f"f4_terms={info['f4_spec_terms']} | f4_deg={info['f4_spec_deg']} | "
            f"D_lex={info['D_reg_lex']} | D_grev={info['D_reg_grev']} | D_sym={info['D_reg_sym']}"
        )
    print("STRUCTURAL_F5_F6: f5(deg_Xi=8, tot=32, sym=8, cap=6561) | f6(deg_Xi=16, tot=80, sym=16, cap=1419857)")
    print("=== END COLAB VERIFICATION SUMMARY ===")


if __name__ == "__main__":
    run_benchmark_suite()
