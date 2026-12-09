# ecc-open-eft-benchmarks

Reproducible Python benchmark and verification suite for Paper 6 (v1.0) of the Open-EFT Series:

> **Open-EFT Obstructions, Non-Markovian Noise Ceilings, and Cryptanalytic Weaknesses in Elliptic Curve Cryptography Across Quantum, Analogue, and Classical Regimes**
> aiXiv: [aixiv.261209.000003](https://aixiv.science/abs/aixiv.261209.000003) (v1.0, December 2026)

This repository is strictly defensive, theoretical, and educational. It evaluates physical, analogue, side-channel, and classical complexity bounds on Elliptic Curve Cryptography (ECC) using the unchanged Prony Fokker-Planck solver (`open_eft_prony_fp.py`, `v2.2.0`) from Paper 5 without targeting any live infrastructure or production keys.

## Repository Contents

- `ecc_prony_benchmark.py` (SHA-256 prefix `30e846e4627c386b`): Standalone pure-ASCII verification script reproducing every quantitative table and bound in Sections 2--4 of Paper 6 (v1.0):
  - **Sec. 2 (Quantum QEC & FTQC):** Exact Drude-Lorentz FID vs. Hahn-echo dephasing and cross-cycle correlations, `M = 8` Prony `1/f` TLS bath synthesis (`9.05x` echo gain), Murch et al. (2013) squeezed-vacuum unbiased-gate budget (`2.76x` mean degradation), verbatim Roetteler et al. (2017) + Gidney (2025) surface-code fragility matrix, and Google Quantum AI (2024) correlated-burst collision count (`150,517` bursts per `12.07 h` shot).
  - **Sec. 3.1 (Analogue QUBO/Ising Landscapes):** 3D rescaled-`z` Prony Fokker-Planck escape rates (`z_scale="auto"`) across smooth 2-well and rugged 3-well toy-ECDLP potentials (`KMS`, `Cold Switch (i)`, `Hot Switch (ii)`), plus Boltzmann ground-state selectivity and 5,564-qubit flux-annealer embedding ceilings.
  - **Sec. 3.2 (Physical Hardware Side Channels):** 1D kinetic vs. naive-Ito switching-state friction ratios (`1.86x`--`7.06x`), 3D band-limited power/EM rail glitch roll-off (`17.4x` -> `3.7x`), and Ornstein-Uhlenbeck TRNG correlation compression of Lattice HNP signature thresholds (`512` -> `148` on P-256).
  - **Sec. 4 (Classical Non-Uniform & Algebraic Bounds):** Bernstein-Lange (2013) `1.24 l^(2/3)` precomputation and `1.77 l^(1/3)` online constants, `300 K` Landauer energy, `1,361 W/m^2` solar-flux area floors, uniform `O(N^(1/3))` CMOS contrast, and Semaev (2004) summation-polynomial degree/complexity scaling.
- `requirements.txt`: Minimal Python dependencies (`numpy`, `scipy`).

## Pinning the Upstream Solver (`open_eft_prony_fp.py` `v2.2.0`)

`ecc_prony_benchmark.py` imports the unmodified baseline solver from the Paper 5 repository (`v2.2.0` release) and asserts its exact SHA-256 prefix (`8372e1cbab371024`) before executing.

### Local Setup & Execution (Linux / macOS / WSL)

```bash
git clone [https://github.com/desitter-openeft/ecc-open-eft-benchmarks.git](https://github.com/desitter-openeft/ecc-open-eft-benchmarks.git)
cd ecc-open-eft-benchmarks
python3 -m pip install -r requirements.txt

# Fetch and verify the pinned v2.2.0 Prony solver from Paper 5
curl -fsSL -o open_eft_prony_fp.py \
  [https://raw.githubusercontent.com/desitter-openeft/open-eft-prony-fp/v2.2.0/open_eft_prony_fp.py](https://raw.githubusercontent.com/desitter-openeft/open-eft-prony-fp/v2.2.0/open_eft_prony_fp.py)
python3 -c 'import hashlib; h=hashlib.sha256(open("open_eft_prony_fp.py","rb").read()).hexdigest()[:16]; print(h); assert h=="8372e1cbab371024"'

# Run the complete Paper 6 verification suite (~45-55 seconds on a standard CPU)
python3 ecc_prony_benchmark.py
```

### Optional: One-Cell Google Colab Execution

Users who want to verify the benchmarks without a local Python environment can paste and run this single cell in Google Colab:

```python
import hashlib, subprocess, sys, urllib.request

urls = {
    "open_eft_prony_fp.py": "[https://raw.githubusercontent.com/desitter-openeft/open-eft-prony-fp/v2.2.0/open_eft_prony_fp.py](https://raw.githubusercontent.com/desitter-openeft/open-eft-prony-fp/v2.2.0/open_eft_prony_fp.py)",
    "ecc_prony_benchmark.py": "[https://raw.githubusercontent.com/desitter-openeft/ecc-open-eft-benchmarks/main/ecc_prony_benchmark.py](https://raw.githubusercontent.com/desitter-openeft/ecc-open-eft-benchmarks/main/ecc_prony_benchmark.py)",
}
expected = {
    "open_eft_prony_fp.py": "8372e1cbab371024",
    "ecc_prony_benchmark.py": "30e846e4627c386b",
}
for fn, url in urls.items():
    urllib.request.urlretrieve(url, fn)
    sha = hashlib.sha256(open(fn, "rb").read()).hexdigest()[:16]
    print(f"{fn}: sha256={sha}")
    assert sha == expected[fn], f"Hash mismatch for {fn}: {sha}"

subprocess.run([sys.executable, "ecc_prony_benchmark.py"], check=True)
```

## Upstream Solver & Related Series Papers

- **Upstream Prony Solver (`v2.2.0`):** https://github.com/desitter-openeft/open-eft-prony-fp/releases/tag/v2.2.0
- **Open-EFT Series:** Paper 1 (`aixiv.261201.000001`) | Paper 2 (`aixiv.261201.000004`) | Paper 3 (`aixiv.261202.000001`) | Paper 4 (`aixiv.261202.000002`) | Paper 5 (`aixiv.261204.000006`) | Paper 6 (`aixiv.261209.000003`)

## License

Code released under the MIT License; accompanying manuscript under CC-BY-4.0.
