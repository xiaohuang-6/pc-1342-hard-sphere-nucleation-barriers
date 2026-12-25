# PC-1342 (Partial Result): Finite-Size Audit, Fixed MC/US Solver & Precritical Hard-Sphere Nucleation Analysis

This repository documents a **partial result** for **PC-1342** (*Agreement of experimental and simulated hard-sphere nucleation barriers up to the critical nucleus size*):

1. **Forensic audit of all 4 unmodified original shards** (`data/original_results_shard{0..3}.json.gz`, 512/512 prepared, `data/solve.cpp.gz`, MD5 `dd2e96a846bd87f140d476fa79baff51`, byte-identical to `fam30` sibling `PC-1877` / `#7340`):
   - `measure_q6` Legendre addition-theorem polynomial is exact (`max|d6_Y6m - d6_Legendre| = 2.16e-15`).
   - **Defect #1 (`prep()` quench aging):** Exact-seed replays (`data/orig_replay_audit.json.gz`, 12 seeds, 0 overlaps) show post-descent contact compressibility $Z_{\mathrm{desc}} = 47.6\text{–}54.6$ ($3.1\text{–}3.2\times$ equilibrium BMCSL), leaving frame-1 acceptance suppressed by $10\text{–}16\%$ at $\varphi=0.540$ before relaxing over the first ~10–15 frames.
   - **Defect #2 (severe small-box PBC artifact):** At $\varphi=0.540$, `N=192` ($L=5.719$) crystallizes to $n \ge 20$ in **`11/64` (`17.2%`)** replicas (up to $n = 158$) vs. **`2/64` (`3.1%`)** at `N=384` (exact two-sided Fisher **$p = 0.0163$**; `18/64` vs. `3/64` for $n \ge 15$, **$p = 5.49\times 10^{-4}$**; $11.88\times$ inverted nucleation hazard per particle).
   - **Defect #3 (protocol mismatches vs. `arXiv:2503.17270`):** Binary 4% without swap MC, fixed $r_c=1.4$ / $m \ge 7$ (vs. SANN / $m \ge 5$), `noise=0.025, loss=0.03`, no sub-box cropping, and no umbrella sampling.
2. **Differentially verified fixed solver (`data/solve_fixed.cpp.gz`, `data/verification_checks.json.gz`):**
   - Exact polynomial $Y_{6m}$ (`2.16e-15`), bit-for-bit Verlet/cell-list MC parity (`max_dx = 0`, `diam_diffs = 0`, `ov = 0` for `N=192` no-swap/swap and `N=500` cell-list swap), swap detailed balance (`0.502` vs. `0.500`), exact binary BMCSL contact EOS ($-0.26\sigma$ to $-1.34\sigma$), and ideal FCC `Q6 = 0.574524259714` (`256/256` crystal under fixed $r_c$ and SANN).
3. **Equilibrated finite-size scaling & ablations (`data/fixed_fss_prod.json.gz`, 32 jobs, 1,504/1,504 prepared, 0 overlaps, `max|Δacc| = 0.00549`, `max|ΔZ|/Z = 0.01508`):**
   - Monotonic `N = 192..2000` convergence confirms the small-box artifact after 20,000 equilibration sweeps ($\varphi=0.525$: `N192/N2000` `N1/N` = **$1.511\times$, $z=+6.73$**, clean $1.427\times, z=+6.32$; $\varphi=0.540$: **$1.435\times$, $z=+4.50$**, `reps_ge20` drops from `23/96` at `N=192` to `1/48` at `N=500`, $p=5.95\times 10^{-4}$, and `0/32` at `N=864`, $p=9.57\times 10^{-4}$). Persists with swaps ($1.593\times$, $z=+5.67$, $p=0.0314$).
   - Binary 4% and Gaussian 4% (both with swaps) are indistinguishable at $n=1\text{–}5$ ($|\Delta\Delta G_1| \le 0.09\,k_B T$, $|z| \le 1.12$); 4% polydispersity suppresses precritical clusters strongly vs. monodisperse ($\Delta\Delta G_1 = +0.340\,k_B T$, $z=-4.89$ at $0.525$; $+0.561\,k_B T$, $z=-8.38$ at $0.540$).
   - Order-parameter and tracking ablations show `scaled_rc` and `SANN` match fixed $r_c=1.4$ closely, $m \ge 5$ shifts $\Delta G(1\text{–}5)$ by $-1.06$ to $-2.32\,k_B T$, tracking noise/loss shifts $\Delta G(1)$ by $+0.23$ to $+0.32\,k_B T$, and finite sub-box cropping ($N_{\mathrm{sub}} = 500$ inside $N=2000$) shifts $\Delta G(1\text{–}5)$ by **`+0.37` to `+1.50 k_B T`**.
   - Every binary ensemble confirms large-sphere ($a = 1.04$) precursor enrichment (`rep_mean f_large = 0.544–0.570`, $z = +3.38$ to $+6.72$; up to `0.643` at $n \ge 10$ and $7.1\sigma\text{–}14.1\sigma$ in US), reproducing de Jager et al. (2025, `arXiv:2512.20300`).
4. **Bidirectional NVT umbrella sampling (`data/fixed_us_v2_prod.json.gz`, 8 cases × 16 chains = 128 chains, `k_bias=0.05`, `block_sw=10`, full UP-then-DOWN sweeps):**
   - Explicitly quantifies NVT pressure depletion (`Z`: `-9.9%` in `N=192`, `-5.0%` in `N=384`, `-3.1%` in `N=1000`) and persistent kinetic hysteresis (`hyst = +4.6` to `+8.6` particles).
   - Combined `us_0540_mono_N1000` rolls over cleanly at **$n^* = 69, \beta\Delta G^* = 15.69 \pm 1.18$** (bracketed `DN=8.89`, `UP=30.19`); `N=192` shows a depressed barrier across all branches (`ALL`: `16.02 ± 1.22` at $n^* = 49$ vs. `22.47 ± 4.06` at $n^* = 91$ in `N=384` and `39.59 ± 5.99` at $n^* = 117$ in `N=1000`).
5. **What this does not resolve:** Contains no experimental confocal microscopy data and does not obtain hysteresis-free bulk NPT barrier heights $\Delta G^*$ for 4%-polydisperse hard spheres.

## Verification

Run the pure Python 3 stdlib verifier (manifest SHA-256s, archived sources, all 4 original shards, differential checks, replays, 32 FSS jobs, 128 US chains with live log-space WHAM verification, `summary.json` cross-checks, and 8 fail-closed tamper tests):

```bash
bash verify.sh
```

See [proof.md](proof.md) for full derivations, tables, verified references, and limitations, [log.md](log.md) for the work log, and [summary.json](summary.json) for machine-readable results.
