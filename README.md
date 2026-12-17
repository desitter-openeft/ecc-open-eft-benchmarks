# ecc-open-eft-benchmarks (v2.1.0)

Companion defensive and educational cryptanalysis benchmark repository for the Open-EFT Research Series ECC papers:

- **Paper 6:** *Open-EFT Obstructions, Non-Markovian Noise Ceilings, and Cryptanalytic Weaknesses in Elliptic Curve Cryptography Across Quantum, Analogue, and Classical Regimes* (`aiXiv:261209.000003`, v1.0)
- **Paper 7:** *Practical Exploitability of Colored-Noise Side-Channel Leakage and Representation-Dependent Algebraic Attacks on Elliptic Curve Cryptography: Four-Track Analytical and Prony Benchmark Architecture* (`aiXiv:261211.000005`, v1.1)

## Defensive & Educational Scope

All scripts in this repository are strictly defensive and educational. Every cryptanalytic benchmark operates exclusively on synthetic moduli (64-, 128-, and 256-bit synthetic prime-order groups) and small-prime toy elliptic curves (`p <= 2^24`). No live systems, production keys, or physical hardware targets are tested, and no claim is made of breaking standardized ECC.

## Pinned Reproducibility & Hash Manifest (v2.1.0)

| File | Version | Role / Scope | SHA-256 Prefix (`[:16]`) | Status |
| :--- | :---: | :--- | :---: | :--- |
| `ecc_prony_benchmark.py` | `v1.0.0` | Paper 6 ECC Open-EFT noise-ceiling & fault-escape benchmark | `30e846e4627c386b` | Read-only baseline (untouched) |
| `prony_hnp_harness.py` | `v1.1.0` | Paper 7 Track 1B: `O(n)` incremental-GS LLL HNP sweep (`M=1` 64/128/256-bit, `M=2` two-mode Prony, 95% Wilson & bootstrap CIs, RFC 6979 null control) | `30d27e1b02eb3d70` | Synchronized Paper 7 v1.1 |
| `semaev_toy_benchmark.py` | `v1.0.0` | Paper 7 Track 2B: Small-prime (`k <= 24`) Semaev `f_3`/`f_4`, Groebner invariance, and Pollard-rho diagnostic benchmark | `66511be6cda1e6d0` | Read-only baseline (untouched) |
| `open_eft_prony_fp.py` | `v2.2.0` | Upstream Paper 5 (`aiXiv:261204.000006`) Prony Fokker-Planck solver imported live by Track 1B | `8372e1cbab371024` | External read-only dependency |

Synchronized manuscript artifacts (Paper 7 v1.1, `aiXiv:261211.000005`):
- `paper7_v1_1.tex`: `sha256[:16] = 2dfd7f14637d46cc` (pure ASCII, 68,072 bytes)
- `paper7_v1_1.pdf`: `sha256[:16] = 68ddaa77bf222f54` (15 pages, 610,765 bytes)

## Quickstart & Upstream Dependency Fetch

1. Install Python dependencies (Python 3.10+ recommended):

```bash
pip install -r requirements.txt
```

2. Fetch the pinned upstream Paper 5 solver (`open_eft_prony_fp.py` v2.2.0) into the repository root and verify its SHA-256 prefix (`8372e1cbab371024`):

```bash
curl -fsSL https://raw.githubusercontent.com/desitter-openeft/open-eft-prony-fp/main/open_eft_prony_fp.py -o open_eft_prony_fp.py
sha256sum open_eft_prony_fp.py
```

3. Run the benchmark scripts:

```bash
# Paper 6 baseline (unchanged)
python3 ecc_prony_benchmark.py

# Paper 7 Track 1B: Regime I (M=1 & M=2) Prony-SDE to LLL HNP harness (v1.1.0)
# Uses fpylll if installed, otherwise falls back to the O(n) incremental-GS exact-integer LLL solver.
python3 prony_hnp_harness.py

# Paper 7 Track 2B: Small-prime Semaev f_3/f_4 & representation-invariance diagnostics (v1.0.0)
python3 semaev_toy_benchmark.py
```

## Locked Verification Highlights (Paper 7 v1.1)

- **Paper 5 v2.2.0 Live Escape-Rate Check:** `gamma_1d_kin = 8.437057e-03`, `gamma_1d_ito = 3.503009e-03`, `ratio_kin_ito = 2.4085x`, `gamma_3d_prony(Nx=25, z_scale="auto") = 4.750314e-03`.
- **Track 1B High-Power `M=1` LLL Sweep (`rho_1 = 0.90`, 25--30 trials/point, 95% bootstrap CIs):**
  - 64-bit (`ell_0 = 4`, 30 trials): `m_50 = 15.41 [15.04, 16.00] -> 12.33 [11.67, 12.70]` (`shift = +3.08 [+2.55, +3.89]`)
  - 128-bit (`ell_0 = 6`, 25 trials): `m_50 = 21.07 [20.60, 21.58] -> 18.08 [17.56, 18.61]` (`shift = +2.99 [+2.32, +3.75]`)
  - 256-bit (`ell_0 = 10`, 25 trials): `m_50 = 25.53 [25.17, 26.21] -> 23.09 [23.00, 23.25]` (`shift = +2.45 [+2.06, +3.17]`)
  - RFC 6979 Null Control (`n = 64, m = 18`, 30 trials): `0/30` (`P_rec = 0.000`, 95% Wilson CI `[0.000, 0.114]`)
- **Track 1B Empirical `M=2` Two-Mode Prony Sweep (`n = 64, ell_0 = 4`, `rho_slow = 0.90`, `rho_fast = 0.05`, 30 trials/point):** Adding 25% fast white-like variance (`w_slow = 0.75`) cuts both `Delta ell_mem_kalman` (`1.1980 -> 0.5245` bits/sig) and empirical `Delta m_50` (`+3.98 -> +1.25`) by more than half; by `w_slow = 0.25`, empirical compression vanishes (`-0.04 [-0.25, +0.14]`).
- **Track 2B Small-Prime Semaev Diagnostics (`k in {12, 16, 20, 24}`):** Pooled single-relation scaling exponent `alpha = 0.5117 >= 0.50`; identical ideal invariants across Random, Solinas, and Montgomery families (`13` unspecialized `f_3` terms, `125/125` dense specialized `f_4` terms, reduced Groebner output degrees `4/4/2`); bit-aligned vs. random hits `8` vs. `14`.

## Citation

If you use these benchmarks, please cite this repository via `CITATION.cff` along with Paper 6 (`aiXiv:261209.000003`) and Paper 7 (`aiXiv:261211.000005`, v1.1).
