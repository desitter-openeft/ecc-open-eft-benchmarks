#!/usr/bin/env python3
"""
prony_hnp_harness.py (v1.1.0) -- Paper 7 Track 1B Benchmark Harness
Defensive/educational cryptanalysis benchmark on synthetic 64-, 128-, and
256-bit ECDSA instances comparing Standard vs. AR(1)-Whitened and Two-Mode
Prony (M=2) Kalman/Cholesky-Whitened Kannan-Embedding LLL HNP recovery,
with formal 95% Wilson binomial CIs, 95% bootstrap CIs on m_50, RFC 6979
null control, and live Paper 5 v2.2.0 Prony escape-rate verification.
"""

import argparse
import concurrent.futures
import hashlib
import hmac
import math
import os
import random
import sys
import time
from fractions import Fraction

import numpy as np

# Primary arbitrary-precision LLL backend (fpylll); O(n) incremental-GS fallback below
try:
    from fpylll import IntegerMatrix, LLL as FPYLLL_LLL
    HAS_FPYLLL = True
except ImportError:
    HAS_FPYLLL = False

# Import unchanged Paper 5 v2.2.0 Prony Fokker-Planck solver
import open_eft_prony_fp as opfp

# Deterministic prime moduli (synthetic prime-order curves; no live targets)
SYNTHETIC_PRIMES = {
    64: (1 << 64) - 59,
    128: (1 << 128) - 159,
    256: (1 << 256) - 189,
}

Z_95 = 1.959963984540054


def _sha256_prefix(path, n_hex=16):
    if not path or not os.path.isfile(path):
        return "N/A"
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()[:n_hex]


def _extract_rate(res):
    if isinstance(res, dict):
        for key in ("gamma_esc", "gamma_fp", "gamma", "escape_rate", "rate", "lambda1", "lambda_1"):
            if key in res and res[key] is not None:
                try:
                    return float(res[key])
                except (TypeError, ValueError):
                    return str(res[key])
        return str(res)
    if isinstance(res, (tuple, list)):
        return float(res[0])
    return float(res)


def _fmt_rate(val):
    if isinstance(val, (int, float)) and not isinstance(val, bool):
        return f"{val:.6e}"
    return str(val)


def invoke_opfp_baselines():
    """
    Genuinely invoke open_eft_prony_fp.py v2.2.0 entry points with explicit
    valid baseline arguments:
      - solve_1d_overdamped_fp (kinetic and ito conventions)
      - solve_3d_prony_escape_rate (odd Nx=25, z_scale="auto")
    """
    assert hasattr(opfp, "solve_1d_overdamped_fp"), "Missing solve_1d_overdamped_fp"
    assert hasattr(opfp, "solve_3d_prony_escape_rate"), "Missing solve_3d_prony_escape_rate"

    V_dw = lambda x: 0.25 * (x**2 - 1.0) ** 2
    gamma_switch = lambda x: 1.0 + 2.0 * (x**2)

    res_1d_kin = opfp.solve_1d_overdamped_fp(
        V_dw,
        gamma_switch,
        beta=12.0,
        x_min=-2.2,
        x_max=2.2,
        Nx=200,
        convention="kinetic",
        symmetric_double_well=True,
    )
    res_1d_ito = opfp.solve_1d_overdamped_fp(
        V_dw,
        gamma_switch,
        beta=12.0,
        x_min=-2.2,
        x_max=2.2,
        Nx=200,
        convention="ito",
        symmetric_double_well=True,
    )
    res_3d = opfp.solve_3d_prony_escape_rate(
        Nx=25,
        Nv=8,
        Nz=8,
        B=4.0,
        gamma_bg=1.0,
        gamma_mem=1.0,
        tau_m=1.0,
        r_T=1.0,
        z_scale="auto",
    )

    rate_1d_kin = _extract_rate(res_1d_kin)
    rate_1d_ito = _extract_rate(res_1d_ito)
    rate_3d = _extract_rate(res_3d)
    ratio_kin_ito = (
        rate_1d_kin / rate_1d_ito
        if isinstance(rate_1d_kin, float) and isinstance(rate_1d_ito, float) and rate_1d_ito != 0.0
        else float("nan")
    )

    return {
        "opfp_sha16": _sha256_prefix(getattr(opfp, "__file__", "")),
        "rate_1d_kin": rate_1d_kin,
        "rate_1d_ito": rate_1d_ito,
        "ratio_kin_ito": ratio_kin_ito,
        "rate_3d": rate_3d,
    }


def _lll_reduce_python_fallback(basis, delta=0.99, refresh_swaps=350):
    """
    Exact-integer LLL fallback with O(n) incremental Gram-Schmidt Lovasz swap
    updates (updating only rows/columns k-1 and k rather than recomputing
    k-1..n from scratch), overflow-safe ratio ordering and ldexp scaling for
    256-bit safety, and precision-guarded Modified Gram-Schmidt refreshes.
    """
    B = [list(row) for row in basis]
    n = len(B)
    m = len(B[0])
    ortho = np.zeros((n, m), dtype=np.float64)
    mu = [[0.0] * n for _ in range(n)]
    norm_sq = [0.0] * n

    def full_gs_refresh():
        max_bits = max(max(abs(x).bit_length() for x in row) for row in B)
        ps = max(max_bits - 900, 0)
        scale_exp = max(min(max_bits, 900) - 200, 0)
        sc = math.ldexp(1.0, -scale_exp)
        for i in range(n):
            if ps > 0:
                v = np.array([float(x >> ps) for x in B[i]], dtype=np.float64) * sc
            else:
                v = np.array([float(x) for x in B[i]], dtype=np.float64) * sc
            mu_i = mu[i]
            for j in range(i):
                ns_j = norm_sq[j]
                if ns_j > 1e-300:
                    m_ij = float(np.dot(v, ortho[j])) / ns_j
                    mu_i[j] = m_ij
                    v = v - m_ij * ortho[j]
                else:
                    mu_i[j] = 0.0
            ortho[i] = v
            norm_sq[i] = float(np.dot(v, v))

    full_gs_refresh()
    k = 1
    swaps_since_refresh = 0

    while k < n:
        mu_k = mu[k]
        max_r = 0
        for j in range(k - 1, -1, -1):
            mu_kj = mu_k[j]
            if mu_kj > 0.5 or mu_kj < -0.5:
                r = int(round(mu_kj))
                if r != 0:
                    ar = -r if r < 0 else r
                    if ar > max_r:
                        max_r = ar
                    Bk = B[k]
                    Bj = B[j]
                    if r == 1:
                        for c in range(m):
                            Bk[c] -= Bj[c]
                    elif r == -1:
                        for c in range(m):
                            Bk[c] += Bj[c]
                    else:
                        for c in range(m):
                            Bk[c] -= r * Bj[c]
                    mu_j = mu[j]
                    rf = float(r)
                    for idx in range(j):
                        mu_k[idx] -= rf * mu_j[idx]
                    mu_k[j] = mu_kj - rf
        if max_r > 8:
            full_gs_refresh()
            swaps_since_refresh = 0
            if any(abs(mu[k][j]) > 0.51 for j in range(k)):
                continue

        mu_k_km1 = mu_k[k - 1]
        B_km1 = norm_sq[k - 1]
        B_k = norm_sq[k]
        if B_k >= (delta - mu_k_km1 * mu_k_km1) * B_km1:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            swaps_since_refresh += 1

            B_new_km1 = B_k + (mu_k_km1 * mu_k_km1) * B_km1
            if B_new_km1 <= 1e-300 or swaps_since_refresh >= refresh_swaps:
                full_gs_refresh()
                swaps_since_refresh = 0
            else:
                ratio = B_km1 / B_new_km1
                mu_new = mu_k_km1 * ratio
                B_new_k = B_k * ratio
                km1 = k - 1
                mu_km1 = mu[km1]
                for j in range(km1):
                    mu_km1[j], mu_k[j] = mu_k[j], mu_km1[j]
                for i in range(k + 1, n):
                    mu_i = mu[i]
                    t = mu_i[km1]
                    mik = mu_i[k]
                    new_mik = t - mu_k_km1 * mik
                    mu_i[k] = new_mik
                    mu_i[km1] = mik + mu_new * new_mik
                mu_k[km1] = mu_new
                norm_sq[km1] = B_new_km1
                norm_sq[k] = B_new_k
            k = k - 1 if k > 1 else 1
    return B


def lll_reduce(basis, delta=0.99):
    """Arbitrary-precision LLL via fpylll (primary) or O(n) incremental-GS fallback."""
    if HAS_FPYLLL:
        n = len(basis)
        m = len(basis[0])
        M = IntegerMatrix(n, m)
        for i in range(n):
            for j in range(m):
                M[i, j] = int(basis[i][j])
        FPYLLL_LLL.reduction(M, delta=delta)
        return [[int(M[i, j]) for j in range(m)] for i in range(n)]
    return _lll_reduce_python_fallback(basis, delta=delta)


def generate_ou_residuals(m, B_bound, rho1, rng):
    """Regime I (M=1): Stationary AR(1)/OU nonce residuals in [-B_bound//2, B_bound//2]."""
    sigma = B_bound / math.sqrt(12.0)
    u = np.zeros(m, dtype=np.float64)
    u[0] = rng.normal(0.0, sigma)
    innov_std = sigma * math.sqrt(max(1.0 - rho1 * rho1, 1e-12))
    for i in range(1, m):
        u[i] = rho1 * u[i - 1] + rng.normal(0.0, innov_std)
    half_B = B_bound // 2
    res = []
    for val in u:
        iv = int(round(val))
        if iv > half_B:
            iv = half_B
        elif iv < -half_B:
            iv = -half_B
        res.append(iv)
    return res


def generate_two_mode_prony_residuals(m, B_bound, w_slow, rho_slow, rho_fast, rng):
    """
    Regime I (M=2): Stationary two-mode Prony mixture combining a slow OU mode
    (rho_slow, variance weight w_slow) and a fast white-like mode (rho_fast,
    variance weight 1 - w_slow), clamped to [-B_bound//2, B_bound//2].
    """
    sigma = B_bound / math.sqrt(12.0)
    zs = np.zeros(m, dtype=np.float64)
    zf = np.zeros(m, dtype=np.float64)
    zs[0] = rng.normal(0.0, 1.0)
    zf[0] = rng.normal(0.0, 1.0)
    s_in = math.sqrt(max(1.0 - rho_slow * rho_slow, 1e-12))
    f_in = math.sqrt(max(1.0 - rho_fast * rho_fast, 1e-12))
    for i in range(1, m):
        zs[i] = rho_slow * zs[i - 1] + rng.normal(0.0, s_in)
        zf[i] = rho_fast * zf[i - 1] + rng.normal(0.0, f_in)
    c_s = math.sqrt(max(w_slow, 0.0))
    c_f = math.sqrt(max(1.0 - w_slow, 0.0))
    u = sigma * (c_s * zs + c_f * zf)
    half_B = B_bound // 2
    res = []
    for val in u:
        iv = int(round(val))
        if iv > half_B:
            iv = half_B
        elif iv < -half_B:
            iv = -half_B
        res.append(iv)
    return res


def kalman_two_mode_theory(w_slow, rho_slow=0.90, rho_fast=0.05):
    """
    Compute exact stationary ARMA(2,1)/Kalman one-step innovation gain
    Delta_ell_mem_kalman = -0.5 * log2(sigma_K^2 / sigma_u^2), effective
    lag-1 autocorrelation rho_eff, and the fast-mode noise floor cap.
    """
    rho_eff = w_slow * rho_slow + (1.0 - w_slow) * rho_fast
    F = np.diag([rho_slow, rho_fast])
    Q = np.diag([
        w_slow * (1.0 - rho_slow * rho_slow),
        (1.0 - w_slow) * (1.0 - rho_fast * rho_fast),
    ])
    H = np.array([[1.0, 1.0]])
    P = np.diag([w_slow, 1.0 - w_slow])
    for _ in range(1000):
        S = float((H @ P @ H.T)[0, 0])
        if S <= 1e-15:
            break
        K_gain = (P @ H.T) / S
        P_upd = P - K_gain @ (H @ P)
        P_next = F @ P_upd @ F.T + Q
        if np.max(np.abs(P_next - P)) < 1e-15:
            P = P_next
            break
        P = P_next
    sigma2_kalman = float((H @ P @ H.T)[0, 0])
    delta_ell_kalman = -0.5 * math.log2(max(sigma2_kalman, 1e-15))
    if w_slow >= 1.0 - 1e-12:
        fast_floor_cap = float("inf")
    else:
        fast_var = (1.0 - w_slow) * (1.0 - rho_fast * rho_fast)
        fast_floor_cap = -0.5 * math.log2(max(fast_var, 1e-15))
    return {
        "rho_eff": rho_eff,
        "sigma2_kalman": sigma2_kalman,
        "delta_ell_kalman": delta_ell_kalman,
        "fast_floor_cap": fast_floor_cap,
    }


def build_two_mode_cholesky_whitener(m, w_slow, rho_slow=0.90, rho_fast=0.05, Q_w=100):
    """Exact quantized lower-triangular Cholesky/Kalman whitener W_int = round(Q_w * L^-1)."""
    idx = np.arange(m)
    diff = np.abs(idx[:, None] - idx[None, :])
    R = w_slow * (rho_slow ** diff) + (1.0 - w_slow) * (rho_fast ** diff)
    L = np.linalg.cholesky(R)
    W = np.linalg.inv(L)
    return [[int(round(Q_w * W[r, c])) if c <= r else 0 for c in range(m)] for r in range(m)]


def generate_rfc6979_nonces(m, q, d_priv, seed_tag=b"rfc6979-null-control"):
    """Deterministic HMAC-SHA256 nonces (RFC 6979 / Ed25519 null control)."""
    n_bytes = (q.bit_length() + 7) // 8
    key_bytes = d_priv.to_bytes(n_bytes, "big")
    nonces = []
    for i in range(m):
        msg = seed_tag + i.to_bytes(4, "big")
        digest = hmac.new(key_bytes, msg, hashlib.sha256).digest()
        buf = b""
        ctr = 0
        while len(buf) < n_bytes:
            buf += hashlib.sha256(digest + ctr.to_bytes(2, "big")).digest()
            ctr += 1
        k_i = (int.from_bytes(buf[:n_bytes], "big") % (q - 1)) + 1
        nonces.append(k_i)
    return nonces


def build_synthetic_ecdsa_instance(n_bits, m, ell0, rho1, seed, rfc6979=False):
    """
    Generate synthetic ECDSA congruences:
      u_i = a_i + t_i * d (mod q)
    where u_i is the unknown centered residual after leaking ell0 MSBs.
    """
    q = SYNTHETIC_PRIMES[n_bits]
    py_rng = random.Random(seed)
    np_rng = np.random.default_rng(seed)
    d_priv = py_rng.randrange(1, q)
    B_bound = 1 << (n_bits - ell0)

    if rfc6979:
        ks = generate_rfc6979_nonces(m, q, d_priv)
        u_list = [k % q for k in ks]
    else:
        u_list = generate_ou_residuals(m, B_bound, rho1, np_rng)

    t_list = [py_rng.randrange(1, q) for _ in range(m)]
    a_list = [(u_list[i] - t_list[i] * d_priv) % q for i in range(m)]
    return q, d_priv, B_bound, t_list, a_list


def build_two_mode_ecdsa_instance(n_bits, m, ell0, w_slow, rho_slow, rho_fast, seed):
    """Generate synthetic ECDSA congruences with M=2 two-mode Prony nonce residuals."""
    q = SYNTHETIC_PRIMES[n_bits]
    py_rng = random.Random(seed)
    np_rng = np.random.default_rng(seed)
    d_priv = py_rng.randrange(1, q)
    B_bound = 1 << (n_bits - ell0)
    u_list = generate_two_mode_prony_residuals(m, B_bound, w_slow, rho_slow, rho_fast, np_rng)
    t_list = [py_rng.randrange(1, q) for _ in range(m)]
    a_list = [(u_list[i] - t_list[i] * d_priv) % q for i in range(m)]
    return q, d_priv, B_bound, t_list, a_list


def solve_hnp_kannan(
    q,
    d_priv,
    B_bound,
    t_list,
    a_list,
    rho1=0.0,
    whitened=False,
    W_int=None,
    Q_w=100,
):
    """
    Kannan-embedding HNP solver using exact-integer LLL.
    - If whitened=True and W_int is provided (M=2 Prony mode), applies the exact
      quantized lower-triangular Cholesky/Kalman whitener W_int (scaled by Q_w)
      on columns 0..m-1.
    - Else if whitened=True and rho1 > 0.05 (M=1 AR(1) mode), applies the exact
      column-space AR(1) bidiagonal Cholesky transform preserving v1.0.0 parity.
    """
    m = len(t_list)
    scale_B = max(B_bound // 2, 1)
    dim = m + 2

    shift_bits = max(q.bit_length() - scale_B.bit_length(), 0)
    S = 1 << shift_bits

    basis = [[0] * dim for _ in range(dim)]
    for i in range(m):
        basis[i][i] = q * S
    for i in range(m):
        basis[m][i] = t_list[i] * S
    basis[m][m] = 1
    for i in range(m):
        basis[m + 1][i] = a_list[i] * S
    basis[m + 1][m + 1] = scale_B * S

    if whitened and W_int is not None:
        new_basis = [[0] * dim for _ in range(dim)]
        for r in range(dim):
            row = basis[r]
            for c in range(m):
                w_row = W_int[c]
                acc = 0
                for j in range(c + 1):
                    wj = w_row[j]
                    if wj != 0:
                        acc += wj * row[j]
                new_basis[r][c] = acc
            new_basis[r][m] = Q_w * row[m]
            new_basis[r][m + 1] = Q_w * row[m + 1]
        basis = new_basis
        target_last = Q_w * scale_B * S
        d_scale = Q_w
    elif whitened and rho1 > 0.05:
        frac = Fraction(rho1).limit_denominator(10)
        p_r, q_r = frac.numerator, frac.denominator
        innov_gain = max(int(round(1.0 / math.sqrt(max(1.0 - rho1 * rho1, 1e-4)))), 1)
        new_basis = [[0] * dim for _ in range(dim)]
        for r in range(dim):
            row = basis[r]
            new_basis[r][0] = q_r * row[0]
            for c in range(1, m):
                new_basis[r][c] = innov_gain * (q_r * row[c] - p_r * row[c - 1])
            new_basis[r][m] = q_r * row[m]
            new_basis[r][m + 1] = q_r * row[m + 1]
        basis = new_basis
        target_last = q_r * scale_B * S
        d_scale = q_r
    else:
        target_last = scale_B * S
        d_scale = 1

    reduced = lll_reduce(basis, delta=0.99)
    for row in reduced:
        if abs(row[m + 1]) == target_last:
            sign = 1 if row[m + 1] > 0 else -1
            if row[m] % d_scale == 0:
                cand_d = (sign * (row[m] // d_scale)) % q
                if cand_d == d_priv or (q - cand_d) % q == d_priv:
                    return True
    return False


def wilson_ci_95(hits, trials):
    """Exact 95% Wilson score binomial confidence interval (p_hat, lo, hi)."""
    if trials <= 0:
        return (0.0, 0.0, 1.0)
    p_hat = hits / trials
    z2 = Z_95 * Z_95
    denom = 1.0 + z2 / trials
    center = (p_hat + z2 / (2.0 * trials)) / denom
    half = (Z_95 / denom) * math.sqrt((p_hat * (1.0 - p_hat) + z2 / (4.0 * trials)) / trials)
    return (p_hat, max(0.0, center - half), min(1.0, center + half))


def estimate_m50(m_list, probs):
    """
    Piecewise-linear first upward crossing of P_rec(m) = 0.50.
    Uses boundary anchors (m_0 - dm, 0.0) if probs[0] >= 0.50 and
    (m_-1 + dm, 1.0) if all probs < 0.50 so bootstrap resamples stay finite.
    """
    dm = float(m_list[1] - m_list[0]) if len(m_list) > 1 else 2.0
    for i, p in enumerate(probs):
        if p >= 0.50:
            if i == 0:
                if p <= 1e-12:
                    return float(m_list[0])
                return float(m_list[0] - dm) + dm * (0.50 / p)
            p_prev = probs[i - 1]
            dp = p - p_prev
            if dp <= 1e-12:
                return float(m_list[i])
            return float(m_list[i - 1]) + float(m_list[i] - m_list[i - 1]) * ((0.50 - p_prev) / dp)
    p_last = probs[-1]
    return float(m_list[-1]) + dm * ((0.50 - p_last) / max(1.0 - p_last, 1e-12))


def bootstrap_m50_ci(m_list, trials_arr_std, trials_arr_wht, n_boot=1000, seed=20261216):
    """
    Deterministic paired percentile bootstrap (n_boot resamples) for m_50 (Std,
    Whitened, and Delta_m50 = m50_std - m50_wht).
    trials_arr_* are shape (len(m_list), n_trials) binary {0,1} arrays.
    """
    rng = np.random.default_rng(seed)
    n_m, n_tr = trials_arr_std.shape
    p_std = [float(np.mean(trials_arr_std[i])) for i in range(n_m)]
    p_wht = [float(np.mean(trials_arr_wht[i])) for i in range(n_m)]
    m50_std = estimate_m50(m_list, p_std)
    m50_wht = estimate_m50(m_list, p_wht)
    dm50 = m50_std - m50_wht

    b_std = np.empty(n_boot, dtype=np.float64)
    b_wht = np.empty(n_boot, dtype=np.float64)
    b_diff = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        idx = rng.integers(0, n_tr, size=(n_m, n_tr))
        ps_b = [float(np.mean(trials_arr_std[i, idx[i]])) for i in range(n_m)]
        pw_b = [float(np.mean(trials_arr_wht[i, idx[i]])) for i in range(n_m)]
        ms = estimate_m50(m_list, ps_b)
        mw = estimate_m50(m_list, pw_b)
        b_std[b] = ms
        b_wht[b] = mw
        b_diff[b] = ms - mw

    ci_std = (float(np.percentile(b_std, 2.5)), float(np.percentile(b_std, 97.5)))
    ci_wht = (float(np.percentile(b_wht, 2.5)), float(np.percentile(b_wht, 97.5)))
    ci_diff = (float(np.percentile(b_diff, 2.5)), float(np.percentile(b_diff, 97.5)))
    return {
        "m50_std": m50_std,
        "ci_std": ci_std,
        "m50_wht": m50_wht,
        "ci_wht": ci_wht,
        "dm50": dm50,
        "ci_diff": ci_diff,
    }


def _worker_m1_trial(task):
    n_bits, ell0, m, rho1, tr = task
    seed = 10000 * n_bits + 100 * m + tr
    q, d_priv, B_b, t_l, a_l = build_synthetic_ecdsa_instance(
        n_bits, m, ell0, rho1, seed, rfc6979=False
    )
    h_std = 1 if solve_hnp_kannan(q, d_priv, B_b, t_l, a_l, rho1=rho1, whitened=False) else 0
    h_wht = 1 if solve_hnp_kannan(q, d_priv, B_b, t_l, a_l, rho1=rho1, whitened=True) else 0
    return (n_bits, m, tr, h_std, h_wht)


def _worker_null_trial(tr):
    q, d_priv, B_b, t_l, a_l = build_synthetic_ecdsa_instance(
        64, 18, 4, 0.90, 99000 + tr, rfc6979=True
    )
    return 1 if solve_hnp_kannan(q, d_priv, B_b, t_l, a_l, rho1=0.90, whitened=True) else 0


def _worker_m2_trial(task):
    w_slow, m, tr, rho_slow, rho_fast, W_int, Q_w = task
    seed = 700000 + int(round(w_slow * 100)) * 1000 + m * 100 + tr
    q, d_priv, B_b, t_l, a_l = build_two_mode_ecdsa_instance(
        64, m, 4, w_slow, rho_slow, rho_fast, seed
    )
    h_std = 1 if solve_hnp_kannan(q, d_priv, B_b, t_l, a_l, whitened=False) else 0
    h_wht = 1 if solve_hnp_kannan(q, d_priv, B_b, t_l, a_l, whitened=True, W_int=W_int, Q_w=Q_w) else 0
    return (w_slow, m, tr, h_std, h_wht)


def _run_tasks(fn, tasks, workers):
    if workers <= 1 or len(tasks) <= 1:
        return [fn(t) for t in tasks]
    try:
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
            return list(ex.map(fn, tasks))
    except Exception:
        return [fn(t) for t in tasks]


def preflight_timing_check(workers):
    """
    Single-trial pre-flight smoke test at n=256, m=26 (Std + Whitened LLL) to
    dynamically calibrate timeout-safe trial counts when fpylll is absent.
    """
    t0 = time.perf_counter()
    res = _worker_m1_trial((256, 10, 26, 0.90, 0))
    t_single = time.perf_counter() - t0

    # Target high-power trial counts: 30 (64b), 25 (128b), 25 (256b), 30 (null), 30 (M=2)
    tr_64, tr_128, tr_256, tr_null, tr_m2 = 30, 25, 25, 30, 30

    if not HAS_FPYLLL:
        eff_w = max(float(workers), 1.0)

        def est_total(t64, t128, t256, tm2):
            return (0.20 * t64 + 0.75 * t128 + 2.75 * t256 + 1.25 * tm2) * t_single / eff_w

        if est_total(tr_64, tr_128, tr_256, tr_m2) > 85.0:
            tr_256 = 20
        if est_total(tr_64, tr_128, tr_256, tr_m2) > 95.0:
            tr_256 = 15
            tr_m2 = 25
        if est_total(tr_64, tr_128, tr_256, tr_m2) > 105.0:
            tr_128 = 20

    return {
        "preflight_s": t_single,
        "preflight_hits": (res[3], res[4]),
        "tr_64": tr_64,
        "tr_128": tr_128,
        "tr_256": tr_256,
        "tr_null": tr_null,
        "tr_m2": tr_m2,
    }


def run_benchmark_suite(workers=None):
    t0 = time.perf_counter()

    if workers is None:
        workers = 1 if HAS_FPYLLL else min(4, os.cpu_count() or 1)
    workers = max(1, int(workers))

    # 1. Live invocation of unchanged Paper 5 v2.2.0 solver
    opfp_rates = invoke_opfp_baselines()

    # 2. Single-trial n=256, m=26 pre-flight timing check & timeout-safe trial cap
    pf = preflight_timing_check(workers)

    # 3. High-power Regime I (M=1) sweep across 64-, 128-, and 256-bit synthetic curves
    m1_configs = [
        (64, 4, [12, 14, 16, 18], 0.90, pf["tr_64"]),
        (128, 6, [16, 18, 20, 22], 0.90, pf["tr_128"]),
        (256, 10, [20, 22, 24, 26], 0.90, pf["tr_256"]),
    ]

    m1_tasks = []
    for n_bits, ell0, m_list, rho1, trials in m1_configs:
        for m in m_list:
            for tr in range(trials):
                m1_tasks.append((n_bits, ell0, m, rho1, tr))

    m1_raw = _run_tasks(_worker_m1_trial, m1_tasks, workers)
    m1_map = {}
    for n_bits, m, tr, h_std, h_wht in m1_raw:
        m1_map[(n_bits, m, tr)] = (h_std, h_wht)

    # 4. RFC 6979 / Ed25519 null-recovery control (30 trials)
    null_trials = pf["tr_null"]
    null_res = _run_tasks(_worker_null_trial, list(range(null_trials)), workers)
    null_hits = sum(null_res)
    null_p, null_lo, null_hi = wilson_ci_95(null_hits, null_trials)

    # 5. Empirical M=2 two-mode Prony sweep (64-bit, ell0=4, m in {12,14,16,18})
    m2_m_list = [12, 14, 16, 18]
    m2_weights = [1.00, 0.75, 0.50, 0.25, 0.00]
    rho_slow, rho_fast, Q_w = 0.90, 0.05, 100
    m2_trials = pf["tr_m2"]

    m2_tasks = []
    for w_slow in m2_weights:
        for m in m2_m_list:
            W_int = build_two_mode_cholesky_whitener(m, w_slow, rho_slow, rho_fast, Q_w=Q_w)
            for tr in range(m2_trials):
                m2_tasks.append((w_slow, m, tr, rho_slow, rho_fast, W_int, Q_w))

    m2_raw = _run_tasks(_worker_m2_trial, m2_tasks, workers)
    m2_map = {}
    for w_slow, m, tr, h_std, h_wht in m2_raw:
        m2_map[(w_slow, m, tr)] = (h_std, h_wht)

    elapsed = time.perf_counter() - t0
    backend_str = "fpylll" if HAS_FPYLLL else "python_incremental_gs_fallback"
    self_sha16 = _sha256_prefix(os.path.abspath(__file__))

    print("=== BEGIN VERIFICATION SUMMARY ===")
    print(
        f"SCRIPT: prony_hnp_harness.py v1.1.0 | sha256[:16]={self_sha16} | "
        f"backend={backend_str} | workers={workers} | elapsed_s={elapsed:.2f}"
    )
    print(
        f"PREFLIGHT_256_M26: elapsed_s={pf['preflight_s']:.3f} | "
        f"std_hit={pf['preflight_hits'][0]} | wht_hit={pf['preflight_hits'][1]} | "
        f"trials=(64b:{pf['tr_64']}, 128b:{pf['tr_128']}, 256b:{pf['tr_256']}, "
        f"null:{pf['tr_null']}, M2:{pf['tr_m2']})"
    )
    print(
        f"OPFP_V2_2_0_LIVE: sha256[:16]={opfp_rates['opfp_sha16']} | "
        f"gamma_1d_kin={_fmt_rate(opfp_rates['rate_1d_kin'])} | "
        f"gamma_1d_ito={_fmt_rate(opfp_rates['rate_1d_ito'])} | "
        f"ratio_kin_ito={opfp_rates['ratio_kin_ito']:.4f} | "
        f"gamma_3d_prony(z_scale=auto)={_fmt_rate(opfp_rates['rate_3d'])}"
    )

    print("\n--- REGIME I (M=1, rho1=0.90) HIGH-POWER SWEEP + 95% WILSON & BOOTSTRAP CIs ---")
    for n_bits, ell0, m_list, rho1, trials in m1_configs:
        arr_std = np.zeros((len(m_list), trials), dtype=np.int64)
        arr_wht = np.zeros((len(m_list), trials), dtype=np.int64)
        for im, m in enumerate(m_list):
            for tr in range(trials):
                hs, hw = m1_map[(n_bits, m, tr)]
                arr_std[im, tr] = hs
                arr_wht[im, tr] = hw
            s_hits = int(np.sum(arr_std[im]))
            w_hits = int(np.sum(arr_wht[im]))
            ps, slo, shi = wilson_ci_95(s_hits, trials)
            pw, wlo, whi = wilson_ci_95(w_hits, trials)
            print(
                f"M1_DATA: n={n_bits:3d} | ell0={ell0:2d} | m={m:2d} | trials={trials:2d} | "
                f"P_std={ps:.3f} [{slo:.3f},{shi:.3f}] ({s_hits:2d}/{trials:2d}) | "
                f"P_wht={pw:.3f} [{wlo:.3f},{whi:.3f}] ({w_hits:2d}/{trials:2d})"
            )
        boot = bootstrap_m50_ci(m_list, arr_std, arr_wht, n_boot=1000, seed=20261216 + n_bits)
        print(
            f"M1_M50 : n={n_bits:3d} | m50_std={boot['m50_std']:.2f} "
            f"[{boot['ci_std'][0]:.2f},{boot['ci_std'][1]:.2f}] -> "
            f"m50_wht={boot['m50_wht']:.2f} [{boot['ci_wht'][0]:.2f},{boot['ci_wht'][1]:.2f}] | "
            f"shift={boot['dm50']:+.2f} [{boot['ci_diff'][0]:+.2f},{boot['ci_diff'][1]:+.2f}]"
        )

    print(
        f"\nNULL_CONTROL_RFC6979: n=64 | ell0=4 | m=18 | trials={null_trials} | "
        f"hits={null_hits}/{null_trials} | P_rec={null_p:.3f} [{null_lo:.3f},{null_hi:.3f}]"
    )

    print("\n--- REGIME I (M=2 TWO-MODE PRONY SWEEP: n=64, ell0=4, rho_slow=0.90, rho_fast=0.05) ---")
    for w_idx, w_slow in enumerate(m2_weights):
        th = kalman_two_mode_theory(w_slow, rho_slow, rho_fast)
        arr_std = np.zeros((len(m2_m_list), m2_trials), dtype=np.int64)
        arr_wht = np.zeros((len(m2_m_list), m2_trials), dtype=np.int64)
        p_std_strs = []
        p_wht_strs = []
        for im, m in enumerate(m2_m_list):
            for tr in range(m2_trials):
                hs, hw = m2_map[(w_slow, m, tr)]
                arr_std[im, tr] = hs
                arr_wht[im, tr] = hw
            ps, slo, shi = wilson_ci_95(int(np.sum(arr_std[im])), m2_trials)
            pw, wlo, whi = wilson_ci_95(int(np.sum(arr_wht[im])), m2_trials)
            p_std_strs.append(f"{ps:.2f}")
            p_wht_strs.append(f"{pw:.2f}")
        boot = bootstrap_m50_ci(m2_m_list, arr_std, arr_wht, n_boot=1000, seed=20261300 + w_idx)
        cap_str = "inf" if math.isinf(th["fast_floor_cap"]) else f"{th['fast_floor_cap']:.4f}"
        print(
            f"M2_DATA: w_slow={w_slow:.2f} | rho_eff={th['rho_eff']:.4f} | "
            f"dL_kalman={th['delta_ell_kalman']:.4f} | floor_cap={cap_str:>6s} | "
            f"P_std={'/'.join(p_std_strs)} | P_wht={'/'.join(p_wht_strs)} | "
            f"m50_std={boot['m50_std']:.2f} [{boot['ci_std'][0]:.2f},{boot['ci_std'][1]:.2f}] -> "
            f"m50_wht={boot['m50_wht']:.2f} [{boot['ci_wht'][0]:.2f},{boot['ci_wht'][1]:.2f}] | "
            f"shift={boot['dm50']:+.2f} [{boot['ci_diff'][0]:+.2f},{boot['ci_diff'][1]:+.2f}]"
        )
    print("=== END VERIFICATION SUMMARY ===")


def main():
    parser = argparse.ArgumentParser(
        description="Paper 7 Track 1B Prony-SDE to LLL HNP benchmark harness (v1.1.0)."
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=None,
        help="Number of parallel worker processes (default: 1 if fpylll else min(4, cpu_count)).",
    )
    args = parser.parse_args()
    run_benchmark_suite(workers=args.workers)


if __name__ == "__main__":
    main()
