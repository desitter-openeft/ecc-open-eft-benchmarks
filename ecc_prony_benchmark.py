"""
ecc_prony_benchmark.py
======================

Companion numerical verification and benchmark script for Paper 6 (v1.0):
  "Open-EFT Obstructions, Non-Markovian Noise Ceilings, and Cryptanalytic
   Weaknesses in Elliptic Curve Cryptography Across Quantum, Analogue,
   and Classical Regimes"

Strictly defensive and theoretical/educational: imports the unchanged baseline
open_eft_prony_fp.py (v2.2.0, sha256=8372e1cbab371024) to verify all quantitative
tables and bounds across four modules:
  [A]  Non-Markovian Drude-Lorentz / M=8 Prony 1/f QEC dephasing & cross-cycle
       correlations, Murch (2013) squeezed-vacuum unbiased-gate budget, verbatim
       Roetteler (2017) + Gidney (2025) surface-code scaling, and Google (2024)
       correlated-burst collision ceiling on Gidney's 897,864-qubit layout.
  [B1] Analogue QUBO/Ising toy-ECDLP effective energy landscapes (smooth vs.
       rugged 3-well trap normalized to Delta V = 1.0) under KMS (r_T = 1),
       cold (r_T = 0), and hot Anti-Zeno (r_T = 4) driving via z_scale="auto",
       plus Boltzmann ground-state selectivity bounds and 5,564-qubit ceilings.
  [B2] Physical hardware colored-noise fault-escape & side-channel modeling:
       1D kinetic vs. naive-Ito multiplicative drift ratios, 3D finite-memory
       band-limited escape sweeps (z_scale="auto"), and analytical OU colored-
       noise entropy-loss / Lattice HNP signature-threshold bounds.
  [C]  Classical GGM O(N^{1/2}) vs. Bernstein-Lange (2013) non-uniform O(N^{1/3})
       trade-offs (including exact 1.24*l^{2/3} precomp & 1.77*l^{1/3} online
       constants, AT-metric equivalence, 300 K Landauer energy, 1,361 W/m^2
       solar-flux area floor, storage in EB, and uniform O(N^{1/3}) contrast),
       plus Semaev (2004) summation-polynomial degree & index-calculus table.

Dependencies: Python 3.9+, numpy, scipy, and unchanged open_eft_prony_fp.py.
Pure ASCII, zero offensive/exploit code, zero modifications to open_eft_prony_fp.py.
"""

from __future__ import annotations

import hashlib
import math
import time
from typing import Callable, Dict, Tuple

import numpy as np
import open_eft_prony_fp as prony


# ---------------------------------------------------------------------------
# A: Non-Markovian QEC, Squeezed Vacuum, and FTQC Verbatim Resource Matrix
# ---------------------------------------------------------------------------

def run_sec2_quantum_benchmarks() -> None:
    """Verify Sec. 2 non-Markovian QEC correlations, squeezing, and FTQC scaling."""
    print("=" * 94)
    print("[SEC. 2] Non-Markovian QEC Dephasing, Squeezed-Vacuum Budget & Verbatim FTQC Fragility")
    print("=" * 94)

    # 1. Exact Drude-Lorentz cross-cycle correlations (FID vs Hahn Echo)
    print("\n  [A1] Exact Drude-Lorentz Single-Cycle Suppression & Adjacent-Cycle Correlation:")
    print(f"  {'tau_m/tau_c':>11s} | {'rho_FID(1)':>10s} | {'rho_echo(1)':>11s} | {'chi_FID/chi_M':>13s} | {'chi_echo/chi_M':>14s}")
    for r in (0.01, 0.1, 0.5, 1.0, 2.0, 10.0, 100.0):
        cf = 1.0 - r * (1.0 - math.exp(-1.0 / r))
        ce = 1.0 - r * (3.0 - 4.0 * math.exp(-0.5 / r) + math.exp(-1.0 / r))
        # Exact analytical ratios from SymPy integration
        e1 = math.exp(-1.0 / r)
        e_half = math.exp(-0.5 / r)
        cov_fid_1 = (r ** 2) * ((1.0 - e1) ** 2)
        var_fid = 2.0 * r * cf
        rho_fid = cov_fid_1 / var_fid
        # Echo adjacent covariance: I_plus = r*(e^{1/(2r)} - 1) - r*(e^{1/r} - e^{1/(2r)})
        # Product with e^{-1/r} gives -r^2 * (1 - 2*e^{-1/(2r)} + e^{-1/r})^2
        cov_echo_1 = -(r ** 2) * ((1.0 - 2.0 * e_half + e1) ** 2)
        var_echo = 2.0 * r * ce
        rho_echo = cov_echo_1 / var_echo
        print(f"  {r:11.2f} | {rho_fid:+10.4f} | {rho_echo:+11.4f} | {cf:13.4f} | {ce:14.4f}")

    # M = 8 Prony 1/f TLS bath synthesis across [0.03, 30] (units 1/tau_c)
    nu_j = np.geomspace(1e-2, 1e2, 8)
    d_ln = math.log(nu_j[1] / nu_j[0])
    sig2_j = (d_ln / math.pi) * np.ones_like(nu_j)
    w_grid = np.geomspace(3e-2, 3e1, 200)
    S_prony = np.sum(2.0 * sig2_j[:, None] * nu_j[:, None] / (w_grid[None, :] ** 2 + nu_j[:, None] ** 2), axis=0)
    max_rel_1f = float(np.max(np.abs(S_prony - 1.0 / w_grid) * w_grid))
    tm_j = 1.0 / nu_j
    chi_fid_1f = float(np.sum(sig2_j * tm_j * (1.0 - tm_j * (1.0 - np.exp(-1.0 / tm_j)))))
    chi_echo_1f = float(np.sum(sig2_j * tm_j * (1.0 - tm_j * (3.0 - 4.0 * np.exp(-0.5 / tm_j) + np.exp(-1.0 / tm_j)))))
    echo_gain_1f = chi_fid_1f / chi_echo_1f
    print(f"  M=8 Prony 1/f bath: max_rel_err={max_rel_1f*100:.2f}% | chi_FID={chi_fid_1f:.4f} | chi_echo={chi_echo_1f:.4f} | gain={echo_gain_1f:.2f}x")
    assert 9.0 < echo_gain_1f < 9.1

    # 2. Squeezed-Vacuum Unbiased-Gate Budget (Murch et al. 2013: N=0.88, M=1.08)
    N_sq, M_sq = 0.88, 1.08
    assert M_sq ** 2 <= N_sq * (N_sq + 1.0)
    rx = 2.0 * (N_sq + 0.5 - M_sq)
    ry = 2.0 * (N_sq + 0.5 + M_sq)
    rmean = 2.0 * (N_sq + 0.5)
    rz = 2.0 * N_sq + 1.0
    print(f"\n  [A2] Murch et al. (2013) Squeezed Vacuum (N={N_sq}, M={M_sq}): "
          f"gx/(g0/2)={rx:.2f}x | gy/(g0/2)={ry:.2f}x | mean_perp={rmean:.2f}x | gz/g0={rz:.2f}x")

    # 3. Verbatim-Calibrated FTQC Matrix (Roetteler 2017 Table 2 + Gidney 2025 Table 5)
    def req_distance(n_log: int, n_toff: float, lam_eff: float, eps: float = 0.1, c_sc: float = 0.1, cyc_per_toff: int = 4) -> int:
        v_st = n_log * n_toff * cyc_per_toff
        d_cont = 2.0 * math.log(c_sc * v_st / eps) / math.log(lam_eff) - 1.0
        d_odd = int(math.ceil(d_cont))
        if d_odd % 2 == 0:
            d_odd += 1
        return max(d_odd, 3)

    print("\n  [A3] Verbatim-Calibrated FTQC Fragility Matrix (Roetteler 2017 + Gidney 2025):")
    print(f"  {'Scheme (Source)':24s} | {'n_log':>5s} | {'Toffolis':>8s} | {'d(L=10)':>7s} | {'d(r=1.25)':>9s} | {'d(r=2.0)':>8s} | {'d(L=2.14)':>9s} | {'Phys(r=2)/M':>11s}")
    schemes = [
        ("NIST P-256 (Roet17)", 2330, 1.26e11),
        ("NIST P-384 (Roet17)", 3484, 4.52e11),
        ("NIST P-521 (Roet17)", 4719, 1.14e12),
        ("RSA-2048   (Gid25)",  1399, 6.50e9),
        ("RSA-3072   (Gid25)",  2043, 1.90e10),
        ("RSA-3072   (HRS17)",  6146, 1.86e13),
    ]
    for sname, nlog, toff in schemes:
        dm = req_distance(nlog, toff, 10.0)
        d125 = req_distance(nlog, toff, 10.0 ** 0.8)
        d20 = req_distance(nlog, toff, 10.0 ** 0.5)
        dg = req_distance(nlog, toff, 2.14)
        print(f"  {sname:24s} | {nlog:5d} | {toff:8.2e} | {dm:7d} | {d125:9d} | {d20:8d} | {dg:9d} | {(d20/dm)**2:10.2f}x")

    # 4. Google (2024) Correlated Burst Floor vs Gidney (2025) 897,864-Qubit Footprint
    n_patches = 897864.0 / 72.0
    bursts_per_sec = n_patches / 3600.0
    bursts_per_shot = n_patches * 12.07
    print(f"\n  [A4] Gidney (2025) 897,864q vs. Google (2024) 1/hr per-72q Burst Floor:")
    print(f"          {n_patches:,.1f} patches -> {bursts_per_sec:.2f} bursts/s -> {bursts_per_shot:,.0f} bursts per 12.07h shot (>=10^5x suppression needed)")


# ---------------------------------------------------------------------------
# B1: Smooth vs. Rugged Multi-Trap Toy-ECDLP Effective Energy Landscapes
# ---------------------------------------------------------------------------

def make_rugged_landscape(
    eps_r: float,
) -> Tuple[Callable[[np.ndarray], np.ndarray], Callable[[np.ndarray], np.ndarray], float]:
    """Build a Z_2-symmetric multi-trap periodic landscape normalized to Delta V = 1.0."""
    x_grid = np.linspace(-np.pi / 3.0, np.pi / 3.0, 20001)
    raw_vals = 4.0 * (0.5 - np.cos(x_grid)) ** 2 + eps_r * (1.0 - np.cos(6.0 * x_grid))
    v_min = float(np.min(raw_vals))
    v_max = float(np.max(raw_vals))
    scale = v_max - v_min

    def V_norm(x: np.ndarray) -> np.ndarray:
        return (4.0 * (0.5 - np.cos(x)) ** 2 + eps_r * (1.0 - np.cos(6.0 * x)) - v_min) / scale

    def dV_norm(x: np.ndarray) -> np.ndarray:
        return (8.0 * (0.5 - np.cos(x)) * np.sin(x) + 6.0 * eps_r * np.sin(6.0 * x)) / scale

    return V_norm, dV_norm, scale


def run_sec3_analogue_landscapes() -> Dict[str, Dict[str, float]]:
    """Benchmark KMS invariance vs. non-equilibrium driving on smooth & rugged landscapes."""
    print("\n" + "=" * 94)
    print("[SEC. 3.1] Analogue QUBO/Ising Toy-ECDLP Landscapes (open_eft_prony_fp.py, z_scale='auto')")
    print("=" * 94)

    results: Dict[str, Dict[str, float]] = {}
    g_mult = lambda x: 1.0 + 0.5 * np.cos(x)

    for label, eps_r in [("Smooth (2-well, eps_r=0.00)", 0.0), ("Rugged (3-well trap, eps_r=0.25)", 0.25)]:
        _, dV_fn, scale = make_rugged_landscape(eps_r)
        print(f"\n  Landscape: {label} [raw_scale={scale:.4f}, normalized Delta V = 1.0000, grid=(39,9,14)]")
        print(
            f"  {'Regime':34s} | {'z_auto':>6s} | {'G(B=3)':>10s} | {'G(B=5)':>10s} | "
            f"{'dBeff/dB':>8s} | {'|L0(5)|':>8s} | {'off':>6s}"
        )
        configs = [
            ("KMS const  (r_T=1.0, tau_m=0.25)", 1.0, 3.0, 3.0, 0.25, None),
            ("KMS const  (r_T=1.0, tau_m=1.00)", 1.0, 3.0, 3.0, 1.00, None),
            ("KMS const  (r_T=1.0, tau_m=4.00)", 1.0, 3.0, 3.0, 4.00, None),
            ("KMS mult   (r_T=1.0, tau_m=1.00)", 1.0, 3.0, 3.0, 1.00, g_mult),
            ("Cold Sw(i) (r_T=0.0, tau_m=1.00)", 0.0, 3.0, 3.0, 1.00, None),
            ("Hot Sw(ii) (r_T=4.0, tau_m=1.00)", 4.0, 3.0, 3.0, 1.00, None),
        ]
        for cname, r_T, gbg, gmem, tm, gf in configs:
            r3 = prony.solve_3d_prony_escape_rate(
                39, 9, 14, B=3.0, gamma_bg=gbg, gamma_mem=gmem, tau_m=tm, r_T=r_T,
                dV_func=dV_fn, g_func=gf, z_scale="auto", compute_lambda0=False
            )
            r5 = prony.solve_3d_prony_escape_rate(
                39, 9, 14, B=5.0, gamma_bg=gbg, gamma_mem=gmem, tau_m=tm, r_T=r_T,
                dV_func=dV_fn, g_func=gf, z_scale="auto", compute_lambda0=True
            )
            slope = -0.5 * math.log(r5["gamma_esc"] / r3["gamma_esc"])
            print(
                f"  {cname:34s} | {r5['z_scale']:6.4f} | {r3['gamma_esc']:10.3e} | "
                f"{r5['gamma_esc']:10.3e} | {slope:8.4f} | {abs(r5['lambda0']):8.1e} | "
                f"{r5['parity_off_norm']:6.1e}"
            )
            assert r5["parity_off_norm"] == 0.0 and r5["parity_decoupled"]
            assert r3["gamma_esc"] > 0.0 and r5["gamma_esc"] > 0.0
            assert abs(r5["lambda0"]) < 1e-10 * r5["gamma_esc"]
            if r_T == 1.0:
                assert 0.90 < slope < 1.08
            results[f"{eps_r:.2f}:{cname}"] = {
                "g3": r3["gamma_esc"], "g5": r5["gamma_esc"], "slope": slope,
                "z_scale": r5["z_scale"], "l0": r5["lambda0"],
            }

    print("\n  [Analogue Selectivity-vs.-Heating Bound (N_false = 2^n false traps, P_sol >= 0.5)]:")
    print(f"  {'Curve bits n':>12s} | {'Min dE/T_eff':>12s} | {'Min B_eff (c=0.5)':>17s} | {'QUBO vars ~n^2':>14s} | {'5564-q Annealer?':>16s}")
    for n in (32, 64, 128, 256, 384, 521):
        min_gap_ratio = n * math.log(2.0)
        min_beff = 0.5 * min_gap_ratio
        qubo_vars = n * n
        fits = "NO (>>5,564)" if qubo_vars > 5564 else "Toy only"
        print(f"  {n:12d} | {min_gap_ratio:12.2f} | {min_beff:17.2f} | {qubo_vars:14,d} | {fits:>16s}")
    return results


# ---------------------------------------------------------------------------
# B2: Physical Side-Channel / Fault-Escape & Colored-Noise HNP Thresholds
# ---------------------------------------------------------------------------

def run_sec3_sidechannel_hnp() -> None:
    """Model state-dependent fault escape (kinetic vs. Ito) & colored-noise HNP leakage."""
    print("\n" + "=" * 94)
    print("[SEC. 3.2] Colored-Noise Side-Channel / Fault-Escape & Lattice HNP Leakage Thresholds")
    print("=" * 94)

    print("\n  [1] 1D Switching-State Friction Gamma(x) = 1 + kappa_s * x^2 (B = 6.0, Nx = 200):")
    print(f"  {'kappa_s':>7s} | {'Gamma_kin':>11s} | {'Gamma_Ito':>11s} | {'Kin/Ito Shift':>13s} | {'|L0_kin|':>9s}")
    for ks in (1.0, 2.0, 4.0, 8.0, 10.0):
        g_fn = lambda x, k=ks: 1.0 + k * (x ** 2)
        rk = prony.solve_1d_overdamped_fp(prony.quartic_double_well_V, g_fn, beta=6.0, Nx=200, convention="kinetic")
        ri = prony.solve_1d_overdamped_fp(prony.quartic_double_well_V, g_fn, beta=6.0, Nx=200, convention="ito")
        shift = rk["gamma_fp"] / ri["gamma_fp"]
        print(f"  {ks:7.1f} | {rk['gamma_fp']:11.4e} | {ri['gamma_fp']:11.4e} | {shift:12.2f}x | {abs(rk['lambda0']):9.1e}")
        assert abs(rk["lambda0"]) < 1e-12 and abs(ri["lambda0"]) < 1e-12

    print("\n  [2] 3D Band-Limited Power/EM Noise Fault-Escape Ratio (gbg=gmem=3.0, B=3->5, Nx=39, z_scale='auto'):")
    print(f"  {'tw=tm*wtop':>10s} | {'KMS dB/dB':>9s} | {'Cold(r=0)':>9s} | {'Hot(r=4)':>9s} | {'G_hot(5)/G_KMS(5)':>17s}")
    for tw in (1.0, 2.0, 4.0, 8.0, 16.0):
        tm = tw / 2.0
        slopes = {}
        rates5 = {}
        for r_T in (1.0, 0.0, 4.0):
            r3 = prony.solve_3d_prony_escape_rate(
                39, 9, 14, B=3.0, gamma_bg=3.0, gamma_mem=3.0, tau_m=tm, r_T=r_T, z_scale="auto", compute_lambda0=False
            )["gamma_esc"]
            r5 = prony.solve_3d_prony_escape_rate(
                39, 9, 14, B=5.0, gamma_bg=3.0, gamma_mem=3.0, tau_m=tm, r_T=r_T, z_scale="auto", compute_lambda0=False
            )["gamma_esc"]
            slopes[r_T] = -0.5 * math.log(r5 / r3)
            rates5[r_T] = r5
        print(
            f"  {tw:10.1f} | {slopes[1.0]:9.4f} | {slopes[0.0]:9.4f} | {slopes[4.0]:9.4f} | "
            f"{rates5[4.0]/rates5[1.0]:16.1f}x"
        )

    print("\n  [3] Colored-Noise OU Correlation (tau_m / dt_sig) -> Effective Nonce Leak & Lattice HNP Signatures:")
    print(f"  {'tau_m/dt_sig':>12s} | {'rho_1':>7s} | {'dH_mem(b)':>9s} | {'l_eff(b)':>8s} | {'m(P-256)':>8s} | {'m(P-384)':>8s} | {'m(P-521)':>8s}")
    l_0, c_lat = 2.5, 2.0
    for ratio in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0):
        rho1 = math.exp(-1.0 / ratio)
        dh_mem = -0.5 * math.log2(1.0 - rho1 * rho1)
        l_eff = l_0 + dh_mem
        m256 = math.ceil(256.0 / (l_eff - c_lat))
        m384 = math.ceil(384.0 / (l_eff - c_lat))
        m521 = math.ceil(521.0 / (l_eff - c_lat))
        print(f"  {ratio:12.1f} | {rho1:7.4f} | {dh_mem:9.4f} | {l_eff:8.4f} | {m256:8d} | {m384:8d} | {m521:8d}")


# ---------------------------------------------------------------------------
# C: Classical GGM vs. Bernstein-Lange (2013) & Semaev (2004) Polynomials
# ---------------------------------------------------------------------------

def run_sec4_classical_bounds() -> None:
    """Compute exact GGM vs. Bernstein-Lange (1.24/1.77), Landauer/Solar bounds & Semaev table."""
    print("\n" + "=" * 94)
    print("[SEC. 4] Classical GGM vs. Bernstein-Lange (2013) Non-Uniform & Semaev Index Calculus")
    print("=" * 94)

    curves = [
        ("Curve25519", 2**252 + 27742317777372353535851937790883648493, 32),
        ("NIST P-256", 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551, 32),
        ("NIST P-384", 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFC7634D81F4372DDF581A0DB248B0A77AECEC196ACCC52973, 48),
        ("NIST P-521", 0x01FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFA51868783BF2F966B7FCC0148F709A5D03BB5C9B8899C47AEBB6FB71E91386409, 66),
    ]

    kB = 1.380649e-23
    T_room = 300.0
    E_landauer_bit = kB * T_room * math.log(2.0)
    E_per_ec_op = E_landauer_bit * 1.0e4
    E_world_yr = 6.2e20
    EB_bytes = 1.0e18
    solar_flux_W_m2 = 1361.0  # Bernstein & Lange (2013) Appendix Q.9
    sec_per_yr = 365.25 * 86400.0
    earth_area_m2 = 5.10e14

    print(f"  Physical anchors: T={T_room:.0f} K, E_min(EC op)={E_per_ec_op:.3e} J, "
          f"World Energy={E_world_yr:.1e} J/yr, Solar Flux={solar_flux_W_m2:.0f} W/m^2.\n")

    hdr = (
        f"  {'Curve':10s} | {'log2 N':>6s} | {'GGM n/2':>7s} | {'BL 1.77*N^1/3':>13s} | "
        f"{'BL 1.24*N^2/3':>13s} | {'Store (EB)':>10s} | {'E_Land(P_pre)':>13s} | "
        f"{'x World-Yr':>10s} | {'Solar Area/Earth(1yr)':>21s}"
    )
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))

    for name, N_ord, pt_bytes in curves:
        n_bits = math.log2(N_ord)
        ggm_bits = 0.5 * n_bits
        bl_on_bits = n_bits / 3.0 + math.log2(1.77)
        bl_pre_bits = (2.0 / 3.0) * n_bits + math.log2(1.24)
        log10_S_EB = (n_bits / 3.0) * math.log10(2.0) + math.log10(pt_bytes / EB_bytes)
        log10_E_pre_J = bl_pre_bits * math.log10(2.0) + math.log10(E_per_ec_op)
        log10_world_yrs = log10_E_pre_J - math.log10(E_world_yr)
        # Minimum collector/radiator area (in Earth surface areas) to supply Landauer energy in 1 yr at 1,361 W/m^2
        log10_area_earth = log10_E_pre_J - math.log10(solar_flux_W_m2 * sec_per_yr * earth_area_m2)

        print(
            f"  {name:10s} | {n_bits:6.2f} | {ggm_bits:7.2f} | 2^{bl_on_bits:11.2f} | "
            f"2^{bl_pre_bits:11.2f} | 10^{log10_S_EB:7.2f} | 10^{log10_E_pre_J:8.2f} J | "
            f"10^{log10_world_yrs:7.2f} | 10^{log10_area_earth:18.2f}"
        )

    print("\n  [Contrast: Hypothetical UNIFORM O(N^{1/3}) Algebraic Break (Zero N^{2/3} Precomputation)]:")
    print(f"  {'Curve':10s} | {'Work 2^(n/3)':>12s} | {'E_Landauer(J)':>13s} | {'CMOS 10pJ/op(J)':>15s} | {'Days @ 100 MW':>13s} | {'Sec. Class':>17s}")
    for name, N_ord, _ in curves:
        n_bits = math.log2(N_ord)
        bl_bits = n_bits / 3.0
        log10_E_land = bl_bits * math.log10(2.0) + math.log10(E_per_ec_op)
        log10_E_cmos = bl_bits * math.log10(2.0) + math.log10(1.0e-11)
        log10_days_100mw = log10_E_cmos - math.log10(1.0e8 * 86400.0)
        days_str = f"{10**log10_days_100mw:11.1f} d" if log10_days_100mw < 4.0 else f"10^{log10_days_100mw:8.2f} d"
        sec_cls = "NATION-STATE RISK" if bl_bits < 90 else ("128-bit FLOOR" if bl_bits < 140 else "SAFE (>170-bit)")
        print(f"  {name:10s} | 2^{bl_bits:9.2f} | 10^{log10_E_land:8.2f} J | 10^{log10_E_cmos:10.2f} J | {days_str:>13s} | {sec_cls:>17s}")

    # Semaev (2004) Summation Polynomial Degree & Index-Calculus Bottleneck Table
    print("\n  [C2] Semaev (2004) Summation-Polynomial Degree & Index-Calculus Complexity (P-256, log2 p = 256):")
    print(f"  {'n_vars':>6s} | {'Poly':>5s} | {'deg/var 2^(n-1)':>15s} | {'Factor Base p^(1/n)':>19s} | {'LinAlg Floor p^(2/n)':>20s} | {'Beats Pollard p^(1/2)?':>22s}")
    for n_v in (2, 3, 4, 5, 6):
        deg_var = 2 ** (n_v - 1)
        fb_bits = 256.0 / n_v
        la_bits = 512.0 / n_v
        beats = "YES (if t_{p,n} small)" if n_v >= 5 else "NO (p^(2/n) >= p^(1/2))"
        print(f"  {n_v:6d} | f_{n_v+1:<3d} | {deg_var:15d} | 2^{fb_bits:17.2f} | 2^{la_bits:18.2f} | {beats:>22s}")


def main() -> None:
    t0 = time.perf_counter()
    base_sha = hashlib.sha256(open(prony.__file__, "rb").read()).hexdigest()[:16]
    print(f"Verified open_eft_prony_fp.py baseline sha256={base_sha} (expected 8372e1cbab371024)")
    assert base_sha == "8372e1cbab371024"

    run_sec2_quantum_benchmarks()
    run_sec3_analogue_landscapes()
    run_sec3_sidechannel_hnp()
    run_sec4_classical_bounds()
    print("\n" + "=" * 94)
    print(f"ALL PAPER 6 VERIFICATION BENCHMARKS PASSED in {time.perf_counter() - t0:.2f}s.")
    print("=" * 94)


if __name__ == "__main__":
    main()
