# Technical Audit & Fixed Numerical Analysis — PC-1342

**Problem:** `PC-1342` — *Agreement of experimental and simulated hard-sphere nucleation barriers up to the critical nucleus size*  
**Claim:** `partial result` (computational forensic audit, bug-fixed solver, equilibrated finite-size scaling and protocol ablations, and bidirectional NVT umbrella-sampling diagnostics — **no experimental confocal microscopy data are included**, and **the umbrella-sampling curves are non-equilibrated and withdrawn as nucleation-barrier or critical-size estimates**, so agreement between real colloidal experiments and ideal hard-sphere simulations all the way to $n^*$ remains open).

---

## 1. Honest Scope Boundary

`PC-1342` asks whether the experimental formation free-energy curve $\Delta G_{\mathrm{obs}}(n) = -k_B T \ln(N_n/N)$ in weakly polydisperse ($\sim 4\%$) hard-sphere colloids over $0.495 \le \varphi \le 0.540$ remains consistent with ideal 4%-polydisperse hard-sphere simulations all the way to the critical nucleus size $n^*$, or whether the modest $\sim k_B T$ offset observed at $\varphi = 0.530\text{–}0.540$ in Kürten et al. (2025/2026) grows with $n$.

This repository establishes a **partial result**:
- It performs a line-by-line forensic audit of the original `PC-1342` simulation code (`data/solve.cpp.gz`) and all four archived production shards (`data/original_results_shard{0..3}.json.gz`, 512/512 replicas prepared).
- It identifies and quantifies (i) a `prep()` quench-aging defect via 12 exact-seed replays, (ii) a severe small-box periodic boundary condition (PBC) finite-size crystallization artifact at $N = 192$ (and $N = 256$), (iii) protocol mismatches relative to the source paper (binary vs. Gaussian 4% polydispersity, fixed $r_c = 1.4$ vs. SANN, $m \ge 7$ vs. $m \ge 5$, tracking noise/loss, imaging-volume cropping, and absence of umbrella sampling), and (iv) significant large-sphere precursor enrichment in precritical clusters.
- It supplies a differentially verified fixed solver (`data/solve_fixed.cpp.gz`), a 32-job / 1,504-replica equilibrated finite-size scaling and ablation dataset (`data/fixed_fss_prod.json.gz`), and an 8-case / 128-chain bidirectional NVT umbrella-sampling dataset (`data/fixed_us_v2_prod.json.gz`).
- **What this does not resolve:** Without experimental coordinate data, it cannot determine whether residual colloid softness/charge, hydrodynamic coupling, wall/sedimentation effects, or environment-correlated tracking errors alter $\Delta G_{\mathrm{obs}}(n)$ near $n^*$. Moreover, in the bidirectional NVT umbrella-sampling dataset ($k_{\mathrm{bias}} = 0.05$, 16,000 sweeps per branch per window), persistent kinetic hysteresis produces `UP`/`DN` free-energy branch splits of $15\text{–}33\,k_B T$ ($\langle n_{\mathrm{dn}}\rangle - \langle n_{\mathrm{up}}\rangle \approx 4.6\text{–}8.6$ particles, up to $15.8$), falling `DN` curves hit the $n = 15\text{–}16$ lower search bound, and rising curves hit poorly sampled upper endpoints ($H = 1\text{–}3$). **Accordingly, this revision withdraws all umbrella-sampling values previously reported as nucleation barriers or critical nucleus sizes** and presents them only as separate, non-equilibrated `UP` and `DN` diagnostic curves compared against the published 4% barriers in `arXiv:2503.17270` (Fig. 3b) and `arXiv:2512.20300` (Fig. S1a).

---

## 2. Source-Code Audit of `solve.cpp` (`fam30`)

`data/solve.cpp.gz` has MD5 `dd2e96a846bd87f140d476fa79baff51`, byte-identical to the shared `fam30` source audited in `PC-1877` (issue `#7340`).

| Component | Audit result for `pc == 1342` |
|---|---|
| Geometry & binary diameters | $d = 3$, $a_i = 1 \pm 0.04$ (50/50 binary, $\langle a^3\rangle = 1.0048$, size ratio $\alpha = 0.96/1.04 = 0.9231$, substitutional solid-solution miscible below the $\sim 5.7\text{–}6\%$ limit of Kofke & Bolhuis 1999). `Box::set(phi)` computes the exact cubic box length $L = (N \frac{\pi}{6}\langle a^3\rangle/\varphi)^{1/3} \in [5.719, 7.418]$, so $L/2 \ge 2.86 > r_c = 1.4$. |
| `Box::dist()` | `shear == 0` in `pc == 1342`, so minimum-image torus distance is exact. (The $n_1 = \pm 1$ oblique-lattice corner omission for $r \ge L/2$ documented in `PC-1877` affects only `shear != 0` at large $r$.) |
| `measure_q6()` Legendre polynomial | Uses `((231*c - 315)*c + 105)*c - 5` with $c = \cos^2\theta$, which equals $16\,P_6(\cos\theta)$. Constant factors $1/16$, $13/(4\pi)$, and $1/N_b$ cancel identically in `inner(i,j) / (norms[i] * norms[j])`. Verified against exact polynomial spherical harmonics $Y_{6m}$ to `2.16e-15`. |
| Cluster connectivity | Marks $i$ crystalline if $\ge 7$ neighbors ($r < 1.4$) satisfy $\mathbf{q}_6(i)\cdot\mathbf{q}_6(j) > 0.7$, then builds BFS connected components among adjacent ($r < 1.4$) crystalline particles. |
| Tracking degradation | Applies per-axis Gaussian error $\sigma = 0.025$ (3D RMS $0.0433$) and independent deletion probability `loss = 0.03`. Reports counts without dividing by $N_{\mathrm{kept}} \approx 0.97 N$ (a constant $\ln 0.97 = -0.0305\,k_B T$ shift). |
| **Defect #1: `prep()` quench aging** | Compresses to $\varphi + 0.002$, runs soft-core descent, decompresses by $0.002$, and executes only 5,000 short fixed-step sweeps ($h = 0.0002, 0.001, 0.005, 0.02, 0.04$, no swaps). |
| **Defect #2: Small-box PBC** | Only $N \in \{192, 384\}$ are simulated — far smaller than the $N = 10^5$ ($N_{\mathrm{sub}} \approx 5000$) protocol in Kürten et al. (2025) and comparable to or smaller than bulk critical nuclei ($n^* \approx 72\text{–}212$ over $\eta = 0.5214\text{–}0.5352$, Filion et al. 2010). |
| **Defect #3: Protocol gaps** | Binary polydispersity (kurtosis 1) without swap MC vs. Gaussian 4% (kurtosis 3); fixed $r_c = 1.4$ and $m \ge 7$ vs. SANN (van Meel et al. 2012) and $m \ge 5$ in `arXiv:2503.17270`; `noise=0.025, loss=0.03` vs. `noise=0.05, loss<0.02`; no umbrella sampling. |

---

## 3. Forensic Audit of the Four Original Shards (512 Replicas, Unmodified)

All four shards (`data/original_results_shard{0..3}.json.gz`) pass integrity checks: 128/128 prepared per shard (512/512 total), 512 unique seeds, 0 `NaN`/`Inf`, 150 frames per replica (500 MC sweeps/frame = 75,000 production sweeps), and valid cluster bounds ($\sum n\,c_n \le 150 N$).

| Shard | $\varphi$ | $N$ | `reps_ge15` | `reps_ge20` | $\max n$ | $\langle N_1/N\rangle \pm \mathrm{SE}$ | $\Delta G_{\mathrm{true}}(1)$ | $\Delta G_{\mathrm{true}}(3)$ | $\Delta G_{\mathrm{true}}(5)$ | $\Delta G_{\mathrm{true}}(10)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.495 | 192 | 0/64 | 0/64 | 5 | $(1.92\pm 0.11)\times 10^{-4}$ | 8.558 | 11.654 | 14.427 | — |
| 0 | 0.495 | 384 | 0/64 | 0/64 | 6 | $(1.81\pm 0.07)\times 10^{-4}$ | 8.617 | 12.230 | 13.734 | — |
| 1 | 0.510 | 192 | 0/64 | 0/64 | 12 | $(3.44\pm 0.18)\times 10^{-4}$ | 7.975 | 10.931 | 12.635 | 14.427 |
| 1 | 0.510 | 384 | 0/64 | 0/64 | 10 | $(2.86\pm 0.11)\times 10^{-4}$ | 8.160 | 11.113 | 13.174 | 15.120 |
| 2 | 0.525 | 192 | 4/64 | 2/64 | 34 | $(7.12\pm 0.36)\times 10^{-4}$ | 7.247 | 9.691 | 10.515 | 11.942 |
| 2 | 0.525 | 384 | 0/64 | 0/64 | 12 | $(4.87\pm 0.16)\times 10^{-4}$ | 7.627 | 10.333 | 12.076 | — |
| 3 | 0.540 | 192 | **18/64** | **11/64** | **158** | $(1.10\pm 0.06)\times 10^{-3}$ | 6.815 | 8.870 | 10.020 | 11.026 |
| 3 | 0.540 | 384 | **3/64** | **2/64** | 46 | $(8.43\pm 0.41)\times 10^{-4}$ | 7.078 | 9.212 | 10.429 | 12.635 |

Under homogeneous bulk nucleation, doubling $N$ from $192$ to $384$ doubles the nucleation probability per replica ($P_{192} = 1 - \sqrt{1 - P_{384}}$). Instead, at $\varphi = 0.540$, `N = 192` shows **5.5× more** replicas reaching $n \ge 20$ (`11/64` vs. `2/64`; exact two-sided Fisher **$p = 0.0163$**, expected $1.01$ under bulk scaling — an **$11.88\times$ inverted nucleation hazard per particle**) and **6.0× more** reaching $n \ge 15$ (`18/64` vs. `3/64`; Fisher **$p = 5.49\times 10^{-4}$**), with largest clusters reaching $n = 158$ ($82\%$ of the box).

---

## 4. Exact-Seed Replays & `prep()` Quench-Aging Audit

Twelve original seeds (`data/orig_replay_audit.json.gz`, 6 crystallized/transient and 6 fluid across $N \in \{192, 384\}$ and $\varphi \in \{0.525, 0.540\}$) were replayed using `solve_fixed.cpp`:
- **0 overlaps** after `prep_relax()` (`ov0 = 0` on all 12 seeds).
- Immediately after soft-core descent, contact compressibility is $Z_{\mathrm{desc}} = 47.6\text{–}54.6$ (**3.1×–3.2×** equilibrium BMCSL $Z = 15.40$ at $\varphi=0.525$ and $17.14$ at $\varphi=0.540$; max $Z_{\mathrm{desc}}/Z_{\mathrm{late}} = 3.702$ where late-time crystallization depresses $Z$).
- After the 5,000-sweep `prep()` schedule, $Z_{\mathrm{prep}} = 17.9\text{–}24.8$ remains elevated and frame-1 acceptance (`step = 0.06`) is suppressed to `0.427–0.459` at $\varphi = 0.540$ (vs. late-time fluid `0.504–0.510`, **10–16% suppressed**) and `0.482–0.494` at $\varphi = 0.525$ (vs. `0.547–0.549`). Relaxation completes within roughly 10–15 frames (5,000–7,500 sweeps) — far milder than the persistent amorphous jamming seen in $d = 4, 5, 6$ in `PC-1877`, yet still requiring a proper burn-in.

---

## 5. Differential Verification of `solve_fixed.cpp`

Recorded in `data/verification_checks.json.gz`:

| Test | Result |
|---|---|
| Exact polynomial $Y_{6m}$ vs. `solve.cpp` Legendre double-sum ($N=192, \varphi=0.525$) | `max|d6_Y6m - d6_Legendre| = 2.1649e-15` |
| Brute-force vs. Verlet MC parity ($N=192$, no swaps) | `acc = 470 == 470`, `max_dx = 0`, `overlaps = 0` |
| Brute-force vs. Verlet MC parity ($N=192$, swaps) | `acc = 1370 == 1370`, `max_dx = 0`, `diam_diffs = 0`, `overlaps = 0` |
| Brute-force vs. cell-list MC parity ($N=500$, swaps) | `acc = 563 == 563`, `max_dx = 0`, `diam_diffs = 0` |
| Symmetric diameter-swap detailed balance ($a \in \{0.8, 1.2\}$) | $P(a_0 = 1.2) = 0.502$ vs. exact $0.500$ |
| Exact binary BMCSL contact-virial EOS ($\varphi = 0.35, 0.45, 0.495$) | `5.181±0.041` vs `5.192` ($-0.26\sigma$); `9.333±0.052` vs `9.356` ($-0.44\sigma$); `12.443±0.064` vs `12.528` ($-1.34\sigma$) |
| Ideal FCC lattice ($N = 256$) | $Q_6 = 0.574524259714$ (exact `0.574524`), `256/256` crystal under both fixed $r_c = 1.4$ and SANN ($m \ge 5$) |

---

## 6. Equilibrated Finite-Size Scaling & Protocol Ablations (32 Jobs, 1,504 Replicas)

All 32 jobs in `data/fixed_fss_prod.json.gz` (20,000-sweep burn-in at `step = 0.06`, then 80–150 frames spaced by 300–500 sweeps) achieve **1,504/1,504 prepared**, **0 overlaps**, **`max|Δacc| = 0.00549`**, and **`max|ΔZ|/Z = 0.01508`** between windows $W_1$ and $W_2$. All $N \ge 384$ fluid contact pressures agree with BMCSL (binary) or Carnahan–Starling (monodisperse) within $<3\%$.

### 6.1 Finite-size scaling (`N = 192, 256, 384, 500, 864, 1000, 2000`, binary 4%)

At **$\varphi = 0.525$** (matching `solve.cpp`'s 75,000 sweeps for $N \le 500$):

| $N$ | `reps` | `ge15` | `ge20` | $\max n$ | $\langle N_1/N\rangle \pm \mathrm{SE}$ | $\Delta G(1)$ | $\Delta G(3)$ | $\Delta G(5)$ | $\Delta G(10)$ | `rep_mean f_large` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 192 | 96 | 5 (5.2%) | 5 (5.2%) | 111 | $(6.56\pm 0.29)\times 10^{-4}$ | 7.33 | 9.58 | 10.72 | 12.64 | 0.556 |
| 256 | 96 | 0 (0.0%) | 0 (0.0%) | 14 | $(5.70\pm 0.21)\times 10^{-4}$ | 7.47 | 9.83 | 11.65 | 15.12 | 0.560 |
| 384 | 64 | 1 (1.6%) | 1 (1.6%) | 20 | $(5.08\pm 0.20)\times 10^{-4}$ | 7.58 | 10.22 | 12.35 | 14.02 | 0.565 |
| 500 | 48 | 0 (0.0%) | 0 (0.0%) | 10 | $(4.70\pm 0.18)\times 10^{-4}$ | 7.66 | 10.73 | 12.61 | 15.10 | 0.545 |
| 864 | 32 | 0 (0.0%) | 0 (0.0%) | 10 | $(5.42\pm 0.26)\times 10^{-4}$ | 7.52 | 10.15 | 11.50 | 14.83 | 0.558 |
| 1000 | 32 | 0 (0.0%) | 0 (0.0%) | 12 | $(4.94\pm 0.20)\times 10^{-4}$ | 7.61 | 10.33 | 11.89 | 14.98 | 0.544 |
| 2000 | 16 | 0 (0.0%) | 0 (0.0%) | 8 | $(4.34\pm 0.15)\times 10^{-4}$ | 7.74 | 10.27 | 11.87 | — | 0.557 |

At **$\varphi = 0.540$** (matching `solve.cpp`'s 75,000 sweeps for $N \le 500$):

| $N$ | `reps` | `ge15` | `ge20` | $\max n$ | $\langle N_1/N\rangle \pm \mathrm{SE}$ | $\Delta G(1)$ | $\Delta G(3)$ | $\Delta G(5)$ | $\Delta G(10)$ | `rep_mean f_large` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 192 | 96 | 31 (32.3%) | **23 (24.0%)** | 188 | $(1.18\pm 0.06)\times 10^{-3}$ | 6.74 | 8.60 | 9.46 | 10.86 | 0.562 |
| 256 | 96 | 13 (13.5%) | **10 (10.4%)** | 215 | $(1.02\pm 0.05)\times 10^{-3}$ | 6.89 | 8.92 | 10.31 | 11.79 | 0.558 |
| 384 | 64 | 4 (6.3%) | 1 (1.6%) | 21 | $(8.83\pm 0.38)\times 10^{-4}$ | 7.03 | 9.27 | 10.57 | 12.72 | 0.563 |
| 500 | 48 | 2 (4.2%) | 1 (2.1%) | 23 | $(8.43\pm 0.35)\times 10^{-4}$ | 7.08 | 9.45 | 10.61 | 13.71 | 0.555 |
| 864 | 32 | 0 (0.0%) | 0 (0.0%) | 13 | $(7.65\pm 0.47)\times 10^{-4}$ | 7.18 | 9.55 | 10.77 | 13.45 | 0.564 |
| 1000 | 32 | 6 (18.8%) | 1 (3.1%) | 31 | $(7.64\pm 0.45)\times 10^{-4}$ | 7.18 | 9.46 | 10.99 | 12.68 | $0.5655\pm 0.0153$ |
| 2000 | 16 | 1 (6.3%) | 0 (0.0%) | 19 | $(8.24\pm 0.48)\times 10^{-4}$ | 7.10 | 9.34 | 10.55 | 12.96 | $0.5574\pm 0.0155$ |

Key statistical tests (`summary.json`):
- **Clear excess at `N=192` over all boxes with `N>=384`:**
  - **$\varphi = 0.525$:** `N=192` vs. `N=384..2000` gives $\langle N_1/N\rangle$ ratios **$1.211\text{–}1.511\times$** ($z = +2.92$ to $+6.73$; specifically `N=192` vs. `N=2000`: **$1.511\times$, $z = +6.73$**; clean subset $\max n < 15$: **$1.427\times$, $z = +6.32$**).
  - **$\varphi = 0.540$:** `N=192` vs. `N=384..2000` gives ratios **$1.339\text{–}1.548\times$** ($z = +4.03$ to $+5.38$; specifically `N=192` vs. `N=2000`: **$1.435\times$, $z = +4.50$**; clean subset $\max n < 15$: **$1.270\times$, $z = +2.73$**).
  - **$\varphi = 0.540$, `reps_ge20`:** `N=192` (`23/96`) vs. `N=500` (`1/48`, Fisher **$p = 5.95\times 10^{-4}$**), vs. `N=864` (`0/32`, **$p = 9.57\times 10^{-4}$**), vs. `N=2000` (`0/16`, **$p = 0.0392$**).
- **Non-monotonic behavior for `N>=384` (no claim of clean convergence above `N=500`):** At $\varphi = 0.525$, $\langle N_1/N\rangle$ for `N = 500, 864, 1000, 2000` is `4.70, 5.42, 4.94, 4.34 × 10^-4` (and `5.08 × 10^-4` at `N=384`), which is **not monotonic** and exhibits significant scatter across `N>=384` ($\chi^2 = 17.70$, $\mathrm{df} = 4$, $p = 0.00141$): **`N=864` vs. `N=2000` differs by $1.247\times$ ($z = +3.58$)**, `N=384` vs. `N=2000` by $z = +2.98$, `N=1000` vs. `N=2000` by $z = +2.41$, and `N=500` vs. `N=864` by $z = -2.29$. At $\varphi = 0.540$, `N>=384` spans `7.64–8.83 × 10^-4` ($\chi^2 = 6.08$, $\mathrm{df} = 4$, $p = 0.193$), likewise not strictly monotonic (`N=2000` is `8.24 × 10^-4` vs. `7.65` and `7.64 × 10^-4` at `N=864, 1000`). Note that `N=256` is also elevated above most `N>=384` runs ($z = +2.14$ to $+5.26$ at $\varphi=0.525$ except vs. `N=864` where $z=+0.84$; $z = +2.31$ to $+4.03$ at $\varphi=0.540$). Thus what the data establish robustly is a **clear excess at `N=192` over the boxes with `N>=384`** (and an elevated `N=256` box), not a strictly monotonic asymptotic convergence curve up to `N=2000`.
- **Not solely an FCC magic-number artifact:** Non-magic `N=192` has an even larger excess than FCC-commensurate `N=256 = 4×4³` (`24.0%` vs `10.4%` at $\varphi=0.540$).
- **Persists under swap MC:** At $\varphi=0.540$ with swaps enabled, `N=192` vs `N=1000` gives ratio **$1.593\times$ ($z = +5.67$)** and `reps_ge20 = 12/64` vs `0/24` (Fisher **$p = 0.0314$**).

### 6.2 Swap MC, polydispersity shape, and monodisperse comparison ($N = 1000$)

| Comparison | $\varphi = 0.525$ (ratio, $z$, $\Delta\Delta G_1$) | $\varphi = 0.540$ (ratio, $z$, $\Delta\Delta G_1$) |
|---|---|---|
| Binary 4% no-swap vs. swap | $1.083$, $z=+1.10$, $-0.079\,k_B T$ | $0.938$, $z=-0.75$, $+0.064\,k_B T$ |
| Binary 4% vs. Gaussian 4% (both swap) | $0.913$, $z=-1.12$, $+0.092\,k_B T$ | $1.065$, $z=+0.83$, $-0.063\,k_B T$ |
| Binary 4% vs. monodisperse | **$0.712$, $z=-4.89$, $+0.340\,k_B T$** | **$0.571$, $z=-8.38$, $+0.561\,k_B T$** |

After 20,000 sweeps of equilibration, binary composition relaxation is complete without swaps, and binary vs. Gaussian 4% polydispersity are statistically indistinguishable for precritical clusters $n = 1\text{–}5$. By contrast, 4% polydispersity strongly suppresses precritical crystal clusters relative to monodisperse hard spheres even at identical effective packing fraction $\varphi$.

### 6.3 Order-parameter, tracking-error, and imaging-volume ablations

Shifts $\Delta G_{\mathrm{variant}}(n) - \Delta G_{\mathrm{orig}}(n)$ (in $k_B T$) evaluated on identical frames at $N = 1000, 2000$:

| Variant | $\varphi=0.525, N=2000$ ($n=1,3,5$) | $\varphi=0.540, N=2000$ ($n=1,3,5$) |
|---|---|---|
| `obs_per_N` (`noise=0.025, loss=0.03`) | `+0.29, +0.73, +0.94` | `+0.25, +0.43, +0.18` |
| `obs_per_Nkept` (dividing by $0.97N$) | `+0.26, +0.70, +0.91` | `+0.22, +0.40, +0.15` |
| `noise_only` (`0.025, 0`) | `+0.11, +0.39, +0.81` | `+0.15, +0.13, +0.02` |
| `loss_only` (`0, 0.03`) | `+0.19, +0.46, +0.12` | `+0.12, +0.11, +0.18` |
| `scaled_rc` ($r_c = 1.4\,\sigma_{ij}$) | `+0.01, +0.20, +0.59` | `+0.03, +0.11, +0.02` |
| `m5_rc14` ($r_c = 1.4, m \ge 5$) | `-1.43, -1.84, -2.13` | `-1.06, -1.43, -1.57` |
| `sann_m5` (SANN, $m \ge 5$) | `-1.46, -1.89, -2.32` | `-1.09, -1.51, -1.65` |
| `kurten_sann` (SANN, $m\ge 5$, `0.05, 0.02`) | `-1.05, -1.21, -1.12` | `-0.75, -0.94, -0.98` |
| **`subbox_N500` (confocal volume crop)** | **`+0.37, +0.70, +1.50`** | **`+0.48, +0.53, +0.74`** |

Three takeaways: (1) fixed $r_c = 1.4$ agrees closely with both scaled $1.4\,\sigma_{ij}$ and SANN (at matched $m \ge 5$); (2) changing $m \ge 7$ to $m \ge 5$ produces a large uniform shift ($-1.06$ to $-2.32\,k_B T$, mirroring Filion et al. 2010's $\alpha(\xi_c)$ interface-definition shift); and (3) finite imaging-volume cropping ($N_{\mathrm{sub}} = 500$ inside $N = 2000$) produces a **larger** upward shift in $\Delta G(n)$ than tracking noise and 3% missed detections combined.

### 6.4 Large-sphere precursor enrichment (`arXiv:2512.20300` confirmation)

Every binary 4% ensemble shows highly significant enrichment of large particles ($a = 1.04$) inside crystalline clusters relative to bulk $0.500$:
- `fss_0525_bin_N1000`: replica-mean `f_large = 0.5440 ± 0.0130` ($z = +3.38$)
- `fss_0525_bin_sw_N1000`: `0.5704 ± 0.0107` ($z = +6.59$)
- `fss_0540_bin_N1000`: `0.5655 ± 0.0153` ($z = +4.27$), rising to `0.643` for $n \in [10, 19]$ and $n \ge 20$
- `fss_0540_bin_sw_N1000`: `0.5539 ± 0.0080` ($z = +6.72$)
- `fss_0540_bin_N2000`: `0.5574 ± 0.0155` ($z = +3.71$)

In the bidirectional US windows at $N = 1000$ (`n0 = 0..104`), enrichment remains $4.8\sigma\text{–}13.9\sigma$ above $0.500$ across all sampled windows ($7.1\sigma\text{–}13.9\sigma$ for $n_0 \ge 16$) in both binary (`0.543–0.575`) and Gaussian (`0.542–0.552`) systems, while in `N = 192` ($\varphi = 0.540$) it declines from `0.5811 ± 0.0185` ($n_0 = 0$) to `0.5259 ± 0.0058` ($n_0 = 88$) as the growing crystal consumes the finite box — qualitatively matching de Jager, Castagnède, Smallenburg, & Filion (2025, `arXiv:2512.20300`), though note the US windows themselves are not equilibrated along $n$ (§7).

---

## 7. Non-Equilibrated Bidirectional NVT Umbrella Sampling (`fixed_us_v2_prod.json.gz`)

> **Withdrawal Notice (Revision 1):** All umbrella-sampling values previously presented as **nucleation barrier heights $\Delta G^*$ or critical nucleus sizes $n^*$**, together with the three conclusions drawn from them — (i) that `N=192` is depressed across all branches, (ii) that barrier ordering is consistent across `UP`/`DN`/`ALL` branches, and (iii) that the combined `us_0540_mono_N1000` curve agrees with Filion et al. (2010) — **are formally withdrawn**. Across all 8 cases, `UP` and `DN` branches diverge by **$15\text{–}33\,k_B T$**; the `N=1000` maxima at $\varphi=0.540$ and all three $\varphi=0.525$ maxima occur at poorly sampled upper endpoints ($H=1\text{–}3$); and the `DN` maxima at $n=15\text{–}16$ (`N=192`, `N=384`, and monodisperse `N=1000`) are merely the lower edge of the peak search on monotonically falling curves. The apparent `ALL` rollover of `us_0540_mono_N1000` at $n=69$ averages a rising `UP` curve ($\sim 28\text{–}30\,k_B T$) with a falling `DN` curve ($\sim 3\text{–}9\,k_B T$) of opposite slope and is therefore a hysteresis artifact, not a critical barrier.

An initial upward-only US run ($k_{\mathrm{bias}} = 0.12$, `block_sw = 5`, `eq_blk = 400`) revealed positive within-window drift and 4 frozen monodisperse chains (`acc_blk = 0`). It was replaced by a softer-spring bidirectional UP-then-DOWN sweep (`k_bias = 0.05`, `block_sw = 10`, `eq_blk = 600`, `prod_blk = 1000`; 8 cases × 16 independent chains = 128 chains), analyzed separately on `UP` and `DN` branches via exact log-space WHAM (Kumar et al. 1992).

### 7.1 Diagnostics, separate `UP`/`DN` curve maxima, and corrected `rel10` vs. anchored columns

Because `fss_0525_bin_N384` and `fss_0525_bin_sw_N1000` had zero bins with count $\ge 15$ over $n \in [6, 15]$, the earlier table mixed relative values (`rel10`, setting $\Delta G(10)=0$) into an absolute column. Below, **relative-to-`n=10` offsets (`rel10`)** and **unbiased-anchored curves** (weighted average over $n \in [1, 8]$ with count $\ge 15$ in the matching `fss` job) are strictly separated. None of the maxima listed below are converged barriers or critical sizes.

| Case | $n_0$ range | Sampled $n$ (`UP` / `DN`) | Mean hyst. ($\langle n_{\mathrm{dn}}-n_{\mathrm{up}}\rangle$) | $Z(n_{0,\min}) \to Z(n_{0,\max})$ | Anchor (abs. col.) | `rel10` max $\Delta G(n)-\Delta G(10)$ (`UP` / `DN`) | Anchored `UP` max `[n, ΔG, H]` | Anchored `DN` max `[n, ΔG, H]` | `UP−DN` gap ($k_B T$) | Failure mode |
|---|---|---|---:|---:|---|---|---|---|---:|---|
| `us_0540_bin_N192` | `0..88` | `0..106` / `0..105` | $+6.19$ (max $15.29$) | $16.56 \to 14.92$ (`-9.9%`) | `fss[6..15]` | — | `[59, 25.27, 1823]` | `[15, 10.13, 1805]` | `15.1` (max); `20.6` at $n=88$ | `DN` falls from $n=15$ bound; `UP` flat plateau $n=48\text{–}80$ |
| `us_0540_bin_N384` | `0..88` | `0..104` / `0..107` | $+7.84$ (max $15.79$) | $16.68 \to 15.85$ (`-5.0%`) | `fss[6..15]` | — | `[101, 38.63, 16]` | `[15, 10.57, 2087]` | `28.1` (max); `32.2` at $n=88$ | `DN` falls from $n=15$ bound; `UP` near upper end |
| `us_0540_bin_N1000` | `0..104` | `0..121` / `0..119` | $+4.85$ (max $8.03$) | $16.95 \to 16.42$ (`-3.1%`) | `fss_sw[6..15]` | — | `[116, 52.99, 1]` | `[117, 26.53, 3]` | `26.5` (max); `25.4` at $n=112$ | Both rise to sparse upper end (`H=1,3`) |
| `us_0540_gau_N1000` | `0..104` | `0..118` / `0..117` | $+6.05$ (max $10.47$) | $16.91 \to 16.47$ (`-2.6%`) | `fss_sw[6..15]` | — | `[118, 56.97, 1]` | `[116, 23.60, 11]` | `33.4` (max); `32.5` at $n=104$ | `UP` hits endpoint (`H=1`); `DN` still rising |
| `us_0540_mono_N1000` | `0..104` | `0..120` / `0..121` | $+5.85$ (max $10.28$) | $16.85 \to 16.30$ (`-3.3%`) | `fss[6..15]` | — | `[115, 30.19, 29]` | `[16, 8.89, 2048]` | `21.3` (max); `29.1` at $n=112$ | `DN` falls from $n=16$ bound; `UP` plateau $n=88\text{–}115$ |
| `us_0525_bin_N192` | `0..56` | `0..75` / `0..71` | $+8.62$ (max $15.71$) | $14.92 \to 13.82$ (`-7.3%`) | `fss[6..15]` | — | `[72, 35.37, 1]` | `[71, 14.55, 1]` | `20.8` (max); `21.7` at $n=64$ | Both peak at sparse upper end (`H=1,1`) |
| `us_0525_bin_N384` | `0..56` | `0..71` / `0..71` | $+7.07$ (max $13.29$) | $15.15 \to 14.58$ (`-3.7%`) | `fss[1..8]`* | `+32.63` / `+16.18` (ALL `+23.87`) | `[67, 49.94, 3]` | `[65, 27.96, 8]` | `22.0` (max); `22.0` at $n=64$ | Upper end; far below bulk $\varphi=0.525$ $n^*$ |
| `us_0525_bin_N1000` | `0..64` | `0..75` / `0..80` | $+4.60$ (max $9.81$) | $15.19 \to 14.98$ (`-1.4%`) | `fss_sw[1..8]`* | `+34.61` / `+20.01` (ALL `+28.35`) | `[75, 50.59, 1]` | `[76, 33.70, 1]` | `16.9` (max); `17.4` at $n=72$ | Endpoint (`H=1,1`); far below bulk $\varphi=0.525$ $n^*$ |

*\*Anchor sensitivity for the two previously `rel10`-only rows (combined `ALL` upper-end maximum, shown solely to verify the absolute energy scale vs. the withdrawn `23.87` and `28.35` entries):*
- `us_0525_bin_N384`: `fss[1..8, c>=15]` (5 bins `n=1..5`) gives $\Delta G_{\mathrm{ALL}}(10) = 14.55$ and `ALL` max **`38.42 k_B T`** (`UP` `49.94`, `DN` `27.96`); `fss[3..6, c>=15]` (3 bins `n=3..5`) gives **`38.76 k_B T`** (`UP` `49.68`, `DN` `28.90`); `rel10 + fss_dG(10)` (`14.02` from $h_{10}=3$) gives **`37.89 k_B T`**.
- `us_0525_bin_N1000`: `fss_sw[1..8, c>=15]` (4 bins `n=1..4`) gives $\Delta G_{\mathrm{ALL}}(10) = 14.87$ and `ALL` max **`43.22 k_B T`** (`UP` `50.59`, `DN` `33.70`); `fss_sw[3..6, c>=15]` (2 bins `n=3..4`) gives **`43.72 k_B T`**; no-swap `fss_0525_bin_N1000[6..15, c>=15]` (`n=6`) gives **`43.00 k_B T`**, and `rel10 + noswap fss_dG(10)` (`14.98`, $h_{10}=1$) gives **`43.33 k_B T`**.

### 7.2 Separate non-equilibrated `UP` and `DN` profiles ($\beta\Delta G(n)$ in $k_B T$)

At **$\varphi = 0.540$** (separate `UP` / `DN` values from `summary.json`, **not equilibrated**):

| Case | $n=10$ | $n=16$ | $n=32$ | $n=48$ | $n=64$ | $n=72$ | $n=88$ | $n=104$ | $n=112$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `us_0540_bin_N192` | 11.21 / 10.48 | 15.15 / 10.02 | 21.94 / 8.43 | 25.02 / 6.87 | 25.25 / 5.38 | 25.14 / 4.89 | 24.62 / 3.99 | 23.09 / — | — |
| `us_0540_bin_N384` | 14.17 / 10.95 | 18.33 / 10.35 | 26.94 / 9.58 | 32.39 / 8.63 | 36.43 / 7.52 | 37.38 / 7.02 | 38.53 / 6.30 | 36.93 / 5.45 | — |
| `us_0540_bin_N1000` | 13.25 / 12.04 | 17.06 / 13.60 | 24.06 / 16.06 | 32.65 / 17.21 | 39.20 / 19.61 | 41.97 / 21.00 | 46.44 / 22.76 | 49.77 / 24.76 | 50.98 / 25.59 |
| `us_0540_gau_N1000` | 13.68 / 11.80 | 17.03 / 12.68 | 26.02 / 14.36 | 33.03 / 15.03 | 40.48 / 15.71 | 44.29 / 16.92 | 51.01 / 19.84 | 55.08 / 22.57 | 55.43 / 23.54 |
| `us_0540_mono_N1000` | 11.70 / 9.76 | 13.74 / 8.89 | 19.49 / 7.42 | 24.29 / 5.71 | 27.04 / 4.03 | 28.20 / 3.09 | 29.30 / 1.58 | 29.31 / 0.70 | 29.40 / 0.36 |

At **$\varphi = 0.525$** (anchored to `fss[1..8, c>=15]` for `N=384, 1000`; `rel10` values in `summary.json`):

| Case | $n=10$ | $n=16$ | $n=32$ | $n=48$ | $n=56$ | $n=64$ | $n=72$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `us_0525_bin_N192` | 14.00 / 11.58 | 18.97 / 11.68 | 28.02 / 11.64 | 33.56 / 12.21 | 34.80 / 13.08 | 35.00 / 13.26 | 35.37 / — |
| `us_0525_bin_N384` | 17.32 / 11.78 | 23.00 / 13.11 | 36.23 / 17.21 | 45.59 / 23.38 | 47.89 / 25.62 | 49.00 / 27.00 | — |
| `us_0525_bin_N1000` | 15.99 / 13.69 | 20.62 / 15.25 | 31.74 / 20.02 | 41.11 / 25.80 | 44.83 / 28.59 | 47.80 / 31.06 | 50.41 / 33.00 |

### 7.3 Comparison with published 4%-polydisperse umbrella-sampling barriers

To place our non-equilibrated curves in quantitative context, we read the published 4% Gaussian-polydisperse hard-sphere US barriers directly from the vector graphics of the two arXiv preprint PDFs (`figBarriers.pdf` in `arXiv:2503.17270v5`, Fig. 3b; `USbarriers.pdf` in `arXiv:2512.20300`, Supplementary Material Fig. S1a):

| Source & method | State point | $n^*$ | $\beta\Delta G^*$ ($k_B T$) | Representative points `[n: βΔG]` |
|---|---|---:|---:|---|
| `arXiv:2503.17270` Fig. 3b (NPT US, SANN, $m \ge 5$, $d_6 > 0.7$, 4% Gaussian) | $\varphi = 0.540$ | $\approx 167\text{–}175$ | $\approx 25.6$ | `1:5.9, 5:8.9, 10:10.8, 59:18.6, 103:23.0, 150:25.1, 400:11.2` |
| `arXiv:2503.17270` Fig. 3b (same) | $\varphi = 0.530$ | $\approx 387$ | $\approx 46.7$ | `10:11.5, 62:23.5, 119:32.6, 165:37.9, 237:42.9, 349:46.3` |
| `arXiv:2503.17270` Fig. 3b (same) | $\varphi = 0.520$ | $> 406$ (rising) | $> 79.6$ | `10:12.8, 61:28.7, 121:42.5, 168:51.9, 301:69.6, 406:79.6` |
| `arXiv:2512.20300` Fig. S1a ($N=10^4$, swap MC, $\alpha=0.2\,k_B T$, SANN, $m \ge 7$, $d_6 > 0.7$, 4% Gaussian; SE $\sim 1\,k_B T$ at peak) | $\eta = 0.544$ | $\approx 96$ | $\approx 21.5$ | `10:12.0, 20:14.5, 40:17.8, 60:19.9, 80:21.0, 125:21.1` |
| `arXiv:2512.20300` Fig. S1a (same) | $\eta = 0.547$ | $\approx 86$ | $\approx 18.1$ | `10:11.6, 20:13.6, 40:16.2, 60:17.5, 80:18.0, 115:17.0` |
| `arXiv:2512.20300` Fig. S1a (same) | $\eta = 0.550$ | $\approx 77$ | $\approx 15.7$ | `10:11.1, 20:13.0, 40:14.8, 60:15.5, 80:15.6, 115:13.1` |

*(Values digitized from preprint PDF vector coordinates: $\sim \pm 0.5\,k_B T$ digitization accuracy for `arXiv:2503.17270` Fig. 3b, with a flat peak over $n=167\text{–}175$ at $\varphi=0.540$; `arXiv:2512.20300` reports SE $\sim 1\,k_B T$ at the top of the barrier.)*

Three concrete comparisons stand out:
1. **Unbiased precritical baseline matches `arXiv:2503.17270` closely:** Applying our `sann_m5` ablation shift (`-1.09, -1.51, -1.65 k_B T` at $\varphi=0.540, N=2000$, §6.3) to `fss_0540_bin_N2000` (`7.10, 9.34, 10.55`) gives $\Delta G_{\mathrm{SANN},m\ge 5}(1,3,5) \approx 6.01, 7.83, 8.90\,k_B T$ — closely matching `arXiv:2503.17270` Fig. 3b (`5.93, 7.97, 8.92 k_B T` at $\varphi=0.540$).
2. **Why our `UP`/`DN` US curves are clearly non-equilibrated:** At $\varphi=0.540$, `arXiv:2503.17270` Fig. 3b ($m \ge 5$) peaks at $\Delta G^* \approx 25.6\,k_B T$ ($n^* \approx 167\text{–}175$), and `arXiv:2512.20300` Fig. S1a ($m \ge 7$, which yields smaller $n$ for the same physical cluster) peaks at $\beta\Delta G^* \approx 21.5\,k_B T$ ($n^* \approx 96$) at the slightly higher packing fraction $\eta = 0.544$. Our `us_0540_bin_N1000` and `us_0540_gau_N1000` `UP` curves instead overshoot wildly to $53.0\text{–}57.0\,k_B T$ (still rising at $n=116\text{–}118$, $H=1$) — more than $2\times$ the published $\varphi=0.540$ barrier — while their `DN` curves lag near $23.6\text{–}26.5\,k_B T$. Similarly, at $\varphi=0.525$, `arXiv:2503.17270` Fig. 3b brackets the true bulk barrier between $\varphi=0.530$ ($\approx 46.7\,k_B T$ at $n^* \approx 387$) and $\varphi=0.520$ ($> 79.6\,k_B T$ past $n=406$), proving our `n_0 = 0..64` windows never approach the bulk critical nucleus.
3. **Retained valid finding — severe NVT pressure depletion (Wedekind, Reguera, & Strey 2006):** Even without equilibrium along $n$, measuring contact compressibility $Z$ across the US windows cleanly documents finite-volume fluid depletion: at $\varphi = 0.540$, increasing $n_0$ from `0` to `88`/`104` reduces $Z$ by **`-9.9%`** in `N = 192` (depressing the surrounding fluid below $\varphi = 0.525$), **`-5.0%`** in `N = 384`, and **`-3.1%`** in `N = 1000` (and by `-7.3%`, `-3.7%`, `-1.4%` at $\varphi = 0.525$). Obtaining hysteresis-free bulk barriers for 4%-polydisperse hard spheres requires much longer equilibration with swap MC and/or replica-exchange window mixing (cf. $10^6$ MC cycles/window in `arXiv:2512.20300`), larger boxes ($N \gtrsim 10^4$), and constant-pressure (NPT) sampling or barostatted fluid reservoirs.

---

## 8. Verified References

1. L. Kürten, A. Castagnède, F. Smallenburg, and C. P. Royall, *"The Free-Energy Barrier of Precritical Nuclei in Hard Spheres is Consistent with Predictions"*, `arXiv:2503.17270` (2025); *Science Advances* **12**(17), eaec8906 (2026), DOI: `10.1126/sciadv.aec8906`.
2. M. de Jager, A. Castagnède, F. Smallenburg, and L. Filion, *"Local composition fluctuations act as precursors for crystal nucleation in polydisperse hard spheres"*, `arXiv:2512.20300` (2025).
3. S. Auer and D. Frenkel, *"Prediction of absolute crystal-nucleation rate in hard-sphere colloids"*, *Nature* **409**, 1020–1023 (2001), DOI: `10.1038/35059035`.
4. S. Auer and D. Frenkel, *"Numerical prediction of absolute crystallization rates in hard-sphere colloids"*, *J. Chem. Phys.* **120**(6), 3015–3029 (2004), DOI: `10.1063/1.1638740`.
5. L. Filion, M. Hermes, R. Ni, and M. Dijkstra, *"Crystal nucleation of hard spheres using molecular dynamics, umbrella sampling and forward flux sampling: A comparison of simulation techniques"*, *J. Chem. Phys.* **133**(24), 244115 (2010), DOI: `10.1063/1.3506838`, `arXiv:1006.2925`.
6. L. Filion, R. Ni, D. Frenkel, and M. Dijkstra, *"Simulation of nucleation in almost hard-sphere colloids: The discrepancy between experiment and simulation persists"*, *J. Chem. Phys.* **134**, 134901 (2011), DOI: `10.1063/1.3572059`.
7. D. Richard and T. Speck, *"Crystallization of hard spheres revisited. II. Thermodynamic modeling, nucleation work, and the surface of tension"*, *J. Chem. Phys.* **148**, 224102 (2018), DOI: `10.1063/1.5025394`, `arXiv:1805.05689`.
8. J. R. Espinosa, C. Vega, C. Valeriani, D. Frenkel, and E. Sanz, *"Heterogeneous versus homogeneous crystal nucleation in hard spheres"*, *Soft Matter* (2019), DOI: `10.1039/C9SM01142K`, `arXiv:2104.13116`.
9. C. P. Royall, P. Charbonneau, M. Dijkstra, J. Russo, F. Smallenburg, T. Speck, and C. Valeriani, *"Colloidal Hard Spheres: Triumphs, Challenges and Mysteries"*, *Rev. Mod. Phys.* **96**, 045003 (2024), DOI: `10.1103/RevModPhys.96.045003`, `arXiv:2305.02452`.
10. P. R. ten Wolde, M. J. Ruiz-Montero, and D. Frenkel, *"Numerical calculation of the rate of crystal nucleation in a Lennard-Jones system at moderate undercooling"*, *J. Chem. Phys.* **104**(24), 9932–9947 (1996), DOI: `10.1063/1.471721`.
11. W. Lechner and C. Dellago, *"Accurate determination of crystal structures based on averaged local bond order parameters"*, *J. Chem. Phys.* (2008), DOI: `10.1063/1.2977970`, `arXiv:0806.3345`.
12. J. A. van Meel, L. Filion, C. Valeriani, and D. Frenkel, *"A parameter-free, solid-angle based, nearest-neighbor algorithm"*, *J. Chem. Phys.* **136**(23), 234107 (2012), DOI: `10.1063/1.4729313`.
13. J. Wedekind, D. Reguera, and R. Strey, *"Finite-size effects in simulations of nucleation"*, *J. Chem. Phys.* **125**(21), 214505 (2006), DOI: `10.1063/1.2402167`.
14. D. A. Kofke and P. G. Bolhuis, *"Freezing of polydisperse hard spheres"*, *Phys. Rev. E* **59**(1), 618–622 (1999), DOI: `10.1103/PhysRevE.59.618`.
15. T. Boublík, *"Hard-Sphere Equation of State"*, *J. Chem. Phys.* **53**(1), 471–472 (1970), DOI: `10.1063/1.1673824`; G. A. Mansoori, N. F. Carnahan, K. E. Starling, and T. W. Leland Jr., *"Equilibrium Thermodynamic Properties of the Mixture of Hard Spheres"*, *J. Chem. Phys.* **54**(4), 1523–1525 (1971), DOI: `10.1063/1.1675048`.
16. S. Kumar, J. M. Rosenberg, D. Bouzida, R. H. Swendsen, and P. A. Kollman, *"The weighted histogram analysis method for free-energy calculations on biomolecules. I. The method"*, *J. Comput. Chem.* **13**(8), 1011–1021 (1992), DOI: `10.1002/jcc.540130812`.
