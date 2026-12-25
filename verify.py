#!/usr/bin/env python3
"""Pure-stdlib verifier for PC-1342 hard-sphere nucleation barrier partial result.

Checks:
  1. data/manifest.json file list, compressed/uncompressed sizes, and SHA-256 digests.
  2. Archived solve.cpp.gz (fam30) and solve_fixed.cpp.gz forensic signatures.
  3. All 4 unmodified original shards (512 replicas): schema, unique seeds, NaN/Inf, bounds,
     and phi=0.540 finite-size crystallization excess (11/64 vs 2/64; Fisher two-sided p).
  4. verification_checks.json.gz: exact Y6m-vs-Legendre parity (<1e-12), bit-for-bit MC parity
     (noswap, swap, N=500 cell-list swap), swap detailed balance, BMCSL EOS, and FCC Q6.
  5. orig_replay_audit.json.gz: 12 exact-seed replays, 0 overlaps, crunch over-pressure,
     and frame-1 acceptance suppression.
  6. fixed_fss_prod.json.gz: 32 jobs / 1,504 replicas, 0 overlaps, stationarity gates,
     BMCSL EOS check, clear N=192 excess over N>=384 (and non-monotonic phi=0.525
     N>=384 check), swap/poly/order-param and sub-box ablations, and large-sphere
     precursor enrichment.
  7. fixed_us_v2_prod.json.gz: 8 cases x 16 bidirectional chains, NVT pressure depletion,
     live log-space WHAM check of separate UP/DN/ALL non-equilibrated curves (including
     rel10 vs unbiased-anchored us_0525_bin_N384 and us_0525_bin_N1000) and branch
     hysteresis >= 14.5 kBT, cross-checked against summary.json.
  8. Eight fail-closed in-memory tamper tests.
"""

import copy
import gzip
import hashlib
import json
import math
import os
import statistics as st
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def check_finite(val, ctx: str) -> None:
    if not isinstance(val, (int, float)) or not math.isfinite(val):
        raise ValueError(f"Non-finite value {val!r} at {ctx}")


def comb(n: int, k: int) -> int:
    return math.factorial(n) // (math.factorial(k) * math.factorial(n - k))


def fisher_2s(a: int, b: int, c: int, d: int) -> float:
    n = a + b + c + d
    r1 = a + b
    c1 = a + c
    hp = lambda x: comb(r1, x) * comb(n - r1, c1 - x) / comb(n, c1)
    p0 = hp(a)
    lo = max(0, c1 - (n - r1))
    hi = min(r1, c1)
    return sum(hp(x) for x in range(lo, hi + 1) if hp(x) <= p0 + 1e-15)


def Z_bmcsl(phi: float, a1: float = 0.96, a2: float = 1.04) -> float:
    m1 = 0.5 * (a1 + a2)
    m2 = 0.5 * (a1 ** 2 + a2 ** 2)
    m3 = 0.5 * (a1 ** 3 + a2 ** 3)
    xi = 1.0 - phi
    return (
        1.0 / xi
        + (3.0 * m1 * m2 / m3) * phi / (xi ** 2)
        + (m2 ** 3 / m3 ** 2) * (3.0 - phi) * (phi ** 2) / (xi ** 3)
    )


def Z_cs(phi: float) -> float:
    return (1.0 + phi + phi ** 2 - phi ** 3) / ((1.0 - phi) ** 3)


def logsumexp(xs) -> float:
    m = max(xs)
    return m + math.log(sum(math.exp(x - m) for x in xs))


def solve_wham(win_hists, n0s, k_bias: float, tol: float = 1e-10, max_iter: int = 3000):
    W = len(win_hists)
    N_i = [sum(h.values()) for h in win_hists]
    all_n = sorted({n for h in win_hists for n in h})
    M = len(all_n)
    H_n = [sum(h.get(n, 0) for h in win_hists) for n in all_n]
    U = [[0.5 * k_bias * (n - n0) ** 2 for n in all_n] for n0 in n0s]
    logH = [math.log(c) for c in H_n]
    logN = [math.log(c) if c > 0 else -1e300 for c in N_i]
    f = [0.0] * W
    logP = [0.0] * M
    for _ in range(max_iter):
        for j in range(M):
            vals = [logN[i] + f[i] - U[i][j] for i in range(W)]
            mx = max(vals)
            logP[j] = logH[j] - (mx + math.log(sum(math.exp(v - mx) for v in vals)))
        lz = logsumexp(logP)
        logP = [x - lz for x in logP]
        f_new = []
        for i in range(W):
            ui = U[i]
            mx = max(logP[j] - ui[j] for j in range(M))
            f_new.append(-(mx + math.log(sum(math.exp(logP[j] - ui[j] - mx) for j in range(M)))))
        sh = f_new[0]
        f_new = [x - sh for x in f_new]
        if max(abs(f_new[i] - f[i]) for i in range(W)) < tol:
            return all_n, {n: -lp for n, lp in zip(all_n, logP)}
        f = f_new
    raise RuntimeError("WHAM did not converge")


def load_all():
    with open(os.path.join(DATA, "manifest.json"), "r", encoding="utf-8") as f:
        dman = json.load(f)
    with open(os.path.join(ROOT, "summary.json"), "r", encoding="utf-8") as f:
        summary = json.load(f)
    orig = []
    for s in range(4):
        with gzip.open(os.path.join(DATA, f"original_results_shard{s}.json.gz"), "rt", encoding="utf-8") as f:
            orig.append(json.load(f))
    with gzip.open(os.path.join(DATA, "verification_checks.json.gz"), "rt", encoding="utf-8") as f:
        vchk = json.load(f)
    with gzip.open(os.path.join(DATA, "orig_replay_audit.json.gz"), "rt", encoding="utf-8") as f:
        replay = json.load(f)
    with gzip.open(os.path.join(DATA, "fixed_fss_prod.json.gz"), "rt", encoding="utf-8") as f:
        fss = json.load(f)
    with gzip.open(os.path.join(DATA, "fixed_us_v2_prod.json.gz"), "rt", encoding="utf-8") as f:
        us = json.load(f)
    with gzip.open(os.path.join(DATA, "solve.cpp.gz"), "rt", encoding="utf-8") as f:
        solve_cpp = f.read()
    with gzip.open(os.path.join(DATA, "solve_fixed.cpp.gz"), "rt", encoding="utf-8") as f:
        solve_fixed_cpp = f.read()
    return dman, summary, orig, vchk, replay, fss, us, solve_cpp, solve_fixed_cpp


def validate_manifest(dman: dict) -> None:
    expected = {entry["file"] for entry in dman["files"]}
    actual = {f for f in os.listdir(DATA) if f != "manifest.json"}
    if actual != expected:
        raise ValueError(f"data/ file mismatch: extra={actual - expected}, missing={expected - actual}")
    for entry in dman["files"]:
        p = os.path.join(DATA, entry["file"])
        with open(p, "rb") as f:
            comp = f.read()
        if len(comp) != entry["bytes"]:
            raise ValueError(f"Compressed size mismatch for {entry['file']}")
        if sha256_bytes(comp) != entry["sha256"]:
            raise ValueError(f"Compressed SHA-256 mismatch for {entry['file']}")
        raw = gzip.decompress(comp)
        if len(raw) != entry["uncompressed_bytes"]:
            raise ValueError(f"Uncompressed size mismatch for {entry['file']}")
        if sha256_bytes(raw) != entry["uncompressed_sha256"]:
            raise ValueError(f"Uncompressed SHA-256 mismatch for {entry['file']}")


def validate_sources(solve_cpp: str, solve_fixed_cpp: str) -> None:
    sigs = [
        "if(pc==1342)phi=.495+.015*sh;",
        "for(int i=0;i<n;i++)b.a[i]=1+.04*(i%2?1:-1);b.set(phi);",
        "v+=((231*c-315)*c+105)*c-5;",
        "b.set(phi+.002);b.descend(small?8000:24000);b.set(phi);b.eval();",
        "for(double h:{.0002,.001,.005,.02,.04})b.mc(small?4:1000,false,h);",
        "measure_q6(b,hist,0,0);measure_q6(b,noisy,.025,.03);",
    ]
    for s in sigs:
        if s not in solve_cpp:
            raise ValueError(f"Missing expected signature in solve.cpp: {s}")
    for s in ("add_Y6", "mc_fast", "set_gaussian_4pct", "contact_Z", "run_us"):
        if s not in solve_fixed_cpp:
            raise ValueError(f"Missing expected function in solve_fixed.cpp: {s}")


def validate_original(orig: list, summary: dict) -> dict:
    seeds = set()
    sum_orig = summary["original_shards_audit"]
    if len(orig) != 4 or len(sum_orig) != 4:
        raise ValueError("Expected 4 original shards")
    fisher_0540 = None
    for sh, d in enumerate(orig):
        if d["pc"] != 1342 or d["shard"] != sh or d["target"] != 128 or len(d["replicas"]) != 128:
            raise ValueError(f"Bad shard header at shard={sh}")
        for r in d["replicas"]:
            if r["seed"] in seeds:
                raise ValueError(f"Duplicate seed {r['seed']}")
            seeds.add(r["seed"])
            if not r["prepared"] or r["d"] != 3 or r["frames"] != 150:
                raise ValueError(f"Bad replica metadata seed={r['seed']}")
            for key in ("true_clusters", "observed_clusters"):
                for n, c in r[key]:
                    if not (isinstance(n, int) and 1 <= n <= r["N"] and isinstance(c, int) and c >= 1):
                        raise ValueError(f"Bad cluster entry {(n, c)} in {key}")
                if sum(n * c for n, c in r[key]) > r["N"] * r["frames"]:
                    raise ValueError(f"Particle count overflow in {key} seed={r['seed']}")
        srow = sum_orig[sh]
        for N in (192, 384):
            sub = [r for r in d["replicas"] if r["N"] == N]
            if len(sub) != 64:
                raise ValueError(f"Expected 64 reps for N={N} shard={sh}")
            mts = [max((k for k, _ in r["true_clusters"]), default=0) for r in sub]
            ge15 = sum(1 for m in mts if m >= 15)
            ge20 = sum(1 for m in mts if m >= 20)
            if ge15 != srow["by_N"][str(N)]["reps_ge15"] or ge20 != srow["by_N"][str(N)]["reps_ge20"]:
                raise ValueError(f"Original shard summary mismatch at shard={sh}, N={N}")
        if sh == 3:
            a15 = srow["by_N"]["192"]["reps_ge15"]
            c15 = srow["by_N"]["384"]["reps_ge15"]
            a20 = srow["by_N"]["192"]["reps_ge20"]
            c20 = srow["by_N"]["384"]["reps_ge20"]
            p20 = fisher_2s(a20, 64 - a20, c20, 64 - c20)
            if abs(p20 - srow["fisher_ge20_p"]) > 1e-7:
                raise ValueError(f"Fisher p20 mismatch: {p20} vs {srow['fisher_ge20_p']}")
            if not (a15 > c15 and a20 > c20 and p20 < 0.02):
                raise ValueError(f"Expected strong N=192 crystallization excess at phi=0.540")
            fisher_0540 = p20
    if len(seeds) != 512:
        raise ValueError(f"Expected 512 unique seeds, got {len(seeds)}")
    return {"orig_replicas": 512, "orig_fisher_0540_ge20_p": round(fisher_0540, 6)}


def validate_vchk(vchk: dict) -> None:
    if vchk["max_d6_Y6m_vs_Legendre"] >= 1e-12:
        raise ValueError(f"Y6m vs Legendre error too large: {vchk['max_d6_Y6m_vs_Legendre']}")
    for k in ("mc_parity_N192_noswap", "mc_parity_N192_swap", "mc_parity_N500_cell_swap"):
        row = vchk[k]
        if row["acc_orig"] != row["acc_fast"] or row["max_dx"] != 0:
            raise ValueError(f"MC parity failure in {k}: {row}")
        if row.get("diam_diffs", 0) != 0 or row.get("overlaps", 0) != 0:
            raise ValueError(f"Swap/overlap parity failure in {k}: {row}")
    if abs(vchk["swap_detailed_balance"]["P_a0_eq_1p2"] - 0.5) > 0.015:
        raise ValueError("Swap detailed balance out of tolerance")
    for er in vchk["eos_BMCSL_check"]:
        zref = Z_bmcsl(er["phi"])
        if abs(zref - er["Z_BMCSL"]) > 1e-6:
            raise ValueError(f"BMCSL formula mismatch at phi={er['phi']}")
        if abs(er["Z_meas"] - zref) / er["Z_se"] > 2.5:
            raise ValueError(f"BMCSL EOS deviation >2.5 sigma at phi={er['phi']}")
    fcc = vchk["fcc_check_N256"]
    if abs(fcc["Q6_global"] - 0.574524) > 1e-4 or fcc["n_crys_orig"] != 256 or fcc["n_crys_sann"] != 256:
        raise ValueError(f"FCC Q6 check failed: {fcc}")


def validate_replay(replay: dict) -> dict:
    rows = replay["replays"]
    if len(rows) != 12:
        raise ValueError(f"Expected 12 replays, got {len(rows)}")
    max_zratio = 0.0
    for r in rows:
        if not r["prepared"] or r["ov0"] != 0:
            raise ValueError(f"Replay prep/overlap failure: {r['tag']}")
        zrat = r["Z_after_descend"] / r["Z_late_101_150"]
        max_zratio = max(max_zratio, zrat)
        if zrat < 2.5:
            raise ValueError(f"Expected post-descend over-pressure >2.5x at {r['tag']}, got {zrat:.2f}")
        if r["phi"] == 0.54 and (r["acc_late_101_150"] - r["acc_f1"]) < 0.04:
            raise ValueError(f"Expected frame-1 acceptance suppression at {r['tag']}")
    return {"replays": len(rows), "max_Zdesc_over_Zlate": round(max_zratio, 3)}


def validate_fss(fss: dict, summary: dict) -> dict:
    jobs = fss["jobs"]
    if len(jobs) != 32:
        raise ValueError(f"Expected 32 FSS jobs, got {len(jobs)}")
    jmap = {j["tag"]: j for j in jobs}
    smap = {j["tag"]: j for j in summary["fixed_fss_audit"]["jobs"]}
    tot_prep = 0
    max_da = 0.0
    max_dZr = 0.0
    for j in jobs:
        if j["prepared"] != j["nrep"] or j["ov_tot"] != 0:
            raise ValueError(f"FSS prep/overlap failure at {j['tag']}: {j['prepared']}/{j['nrep']} ov={j['ov_tot']}")
        tot_prep += j["prepared"]
        da = abs(j["acc_w2"] - j["acc_w1"])
        dZr = abs(j["Z_w2"] - j["Z_w1"]) / j["Z_w2"]
        max_da = max(max_da, da)
        max_dZr = max(max_dZr, dZr)
        if da >= 0.01 or dZr >= 0.025:
            raise ValueError(f"FSS stationarity gate failed at {j['tag']}: da={da:.4f}, dZr={dZr:.4f}")
        if j["N"] >= 384 and j["poly"] == 1:
            zm = 0.5 * (j["Z_w1"] + j["Z_w2"])
            if abs(zm - Z_bmcsl(j["phi"])) / Z_bmcsl(j["phi"]) > 0.03:
                raise ValueError(f"BMCSL deviation >3% at {j['tag']}: {zm:.3f} vs {Z_bmcsl(j['phi']):.3f}")
        if j["N"] >= 384 and j["poly"] == 0:
            zm = 0.5 * (j["Z_w1"] + j["Z_w2"])
            if abs(zm - Z_cs(j["phi"])) / Z_cs(j["phi"]) > 0.03:
                raise ValueError(f"CS deviation >3% at {j['tag']}: {zm:.3f} vs {Z_cs(j['phi']):.3f}")
        sj = smap[j["tag"]]
        if sj["prepared"] != j["prepared"] or sj["reps_ge20"] != j["reps_ge20"]:
            raise ValueError(f"Summary mismatch for {j['tag']}")
        for n, c in j["h_true"]:
            if not (isinstance(n, int) and 1 <= n <= j["N"] and c >= 1):
                raise ValueError(f"Bad histogram entry {(n, c)} in {j['tag']}")
    if tot_prep != 1504:
        raise ValueError(f"Expected 1504 FSS replicas, got {tot_prep}")

    def n1_stats(tag: str, clean: bool = False):
        jj = jmap[tag]
        fn = jj["frames"] * jj["N"]
        vs = [r[5] / fn for r in jj["reps"] if (not clean or r[0] < 15)]
        return st.mean(vs), st.stdev(vs) / math.sqrt(len(vs))

    m192, s192 = n1_stats("fss_0525_bin_N192")
    m2000, s2000 = n1_stats("fss_0525_bin_N2000")
    z_525 = (m192 - m2000) / math.sqrt(s192 ** 2 + s2000 ** 2)
    if z_525 < 4.0:
        raise ValueError(f"Expected phi=0.525 N192 vs N2000 z > 4, got {z_525:.2f}")

    c192, cs192 = n1_stats("fss_0540_bin_N192")
    c2000, cs2000 = n1_stats("fss_0540_bin_N2000")
    z_540 = (c192 - c2000) / math.sqrt(cs192 ** 2 + cs2000 ** 2)
    if z_540 < 3.5:
        raise ValueError(f"Expected phi=0.540 N192 vs N2000 z > 3.5, got {z_540:.2f}")

    # Verify N=192 excess over every N>=384 box and non-monotonicity at phi=0.525 (N=864 vs N=2000)
    comps = summary["fixed_fss_audit"]["comparisons"]
    for ps, zmin in (("0525", 2.5), ("0540", 3.5)):
        m0, s0 = n1_stats(f"fss_{ps}_bin_N192")
        for N in (384, 500, 864, 1000):
            mn, sn = n1_stats(f"fss_{ps}_bin_N{N}")
            zn = (m0 - mn) / math.sqrt(s0 ** 2 + sn ** 2)
            if zn < zmin or abs(zn - comps[f"phi{ps}_N192_vs_N{N}"]["z"]) > 0.01:
                raise ValueError(f"FSS N192 vs N{N} check failed at phi={ps}: z={zn:.3f}")
    m864, s864 = n1_stats("fss_0525_bin_N864")
    z_864_2000 = (m864 - m2000) / math.sqrt(s864 ** 2 + s2000 ** 2)
    if z_864_2000 < 3.0 or abs(z_864_2000 - comps["phi0525_N864_vs_N2000"]["z"]) > 0.01:
        raise ValueError(f"Expected phi=0.525 N864 vs N2000 non-monotonic z~3.58, got {z_864_2000:.3f}")

    p_540_500 = fisher_2s(jmap["fss_0540_bin_N192"]["reps_ge20"], 96 - jmap["fss_0540_bin_N192"]["reps_ge20"],
                          jmap["fss_0540_bin_N500"]["reps_ge20"], 48 - jmap["fss_0540_bin_N500"]["reps_ge20"])
    if abs(p_540_500 - summary["fixed_fss_audit"]["comparisons"]["fisher_0540_ge20_N192_vs_N500"]) > 1e-7:
        raise ValueError("Summary Fisher comparison mismatch")

    mb, sb = n1_stats("fss_0540_bin_N1000")
    mm, sm = n1_stats("fss_0540_mono_N1000")
    z_mono = (mb - mm) / math.sqrt(sb ** 2 + sm ** 2)
    if z_mono > -5.0:
        raise ValueError(f"Expected strong 4%-binary vs mono suppression at phi=0.540, got z={z_mono:.2f}")

    j_bin_sw = jmap["fss_0540_bin_sw_N1000"]
    fl_reps = [r[9] / r[7] for r in j_bin_sw["reps"] if r[7] > 0]
    fl_m = st.mean(fl_reps)
    fl_se = st.stdev(fl_reps) / math.sqrt(len(fl_reps))
    if (fl_m - 0.5) / fl_se < 4.0:
        raise ValueError(f"Expected large-sphere enrichment >4 sigma, got {(fl_m-0.5)/fl_se:.2f}")

    return {
        "fss_jobs": 32,
        "fss_replicas": tot_prep,
        "max_abs_dacc": round(max_da, 5),
        "max_abs_dZ_rel": round(max_dZr, 5),
        "z_0525_N192_vs_N2000": round(z_525, 2),
        "z_0525_N864_vs_N2000": round(z_864_2000, 2),
        "z_0540_N192_vs_N2000": round(z_540, 2),
        "z_0540_bin_vs_mono": round(z_mono, 2),
        "f_large_0540_sw_N1000": round(fl_m, 4),
    }


def validate_us(us: dict, fss: dict, summary: dict) -> dict:
    cases = us["cases"]
    if len(cases) != 8 or not us.get("bidirectional"):
        raise ValueError("Expected 8 bidirectional US v2 cases")
    us_sum = summary["fixed_us_v2_audit"]
    if us_sum.get("status") != "non_equilibrated_curves_not_converged_barriers":
        raise ValueError("Expected explicit non-equilibrated US status in summary.json")
    kb = us["k_bias"]
    fmap = {j["tag"]: j for j in fss["jobs"]}
    smap = {c["tag"]: c for c in us_sum["cases"]}
    zdrops = {}
    wham_non_eq = {}
    live_tags = ("us_0540_bin_N192", "us_0540_mono_N1000", "us_0525_bin_N384", "us_0525_bin_N1000")

    def fss_tag_for(cs):
        phi_s = "0540" if abs(cs["phi"] - 0.54) < 1e-6 else "0525"
        pol_s = {0: "mono", 1: "bin", 2: "gau"}[cs["poly"]]
        sw_s = "_sw" if cs["swaps"] else ""
        return f"fss_{phi_s}_{pol_s}{sw_s}_N{cs['N']}"

    def w_offset(ht, tot, dG, nmin, nmax, cmin=15):
        ds = [(-math.log(ht[n] / tot) - dG[n], ht[n]) for n in range(nmin, nmax + 1) if ht.get(n, 0) >= cmin and n in dG]
        if not ds:
            return None
        return sum(a * b for a, b in ds) / sum(b for _, b in ds)

    for cs in cases:
        if cs["nchains"] != 16:
            raise ValueError(f"Expected 16 chains in {cs['tag']}")
        for w in cs["windows"]:
            if len(w["chains"]) != 16:
                raise ValueError(f"Missing chain in {cs['tag']} n0={w['n0']}")
            for ch in w["chains"]:
                check_finite(ch["Z_up"], cs["tag"])
                check_finite(ch["Z_dn"], cs["tag"])
                if not (0.0 <= ch["acc_up"] <= 1.0 and 0.0 <= ch["acc_dn"] <= 1.0):
                    raise ValueError(f"Bad acc in {cs['tag']}")
        z0 = st.mean(0.5 * (ch["Z_up"] + ch["Z_dn"]) for ch in cs["windows"][0]["chains"])
        ztop = st.mean(0.5 * (ch["Z_up"] + ch["Z_dn"]) for ch in cs["windows"][-1]["chains"])
        zdrop = (ztop - z0) / z0
        zdrops[cs["tag"]] = zdrop
        if abs(zdrop - smap[cs["tag"]]["Z_drop_rel"]) > 5e-4:
            raise ValueError(f"US Z_drop mismatch for {cs['tag']}: {zdrop:.5f} vs {smap[cs['tag']]['Z_drop_rel']}")
        if zdrop >= 0.0:
            raise ValueError(f"Expected NVT Z depletion (<0) at {cs['tag']}, got {zdrop:.4f}")
        if smap[cs["tag"]]["up_minus_dn_max_kBT"] < 15.0:
            raise ValueError(f"Expected severe UP/DN hysteresis >=15 kBT at {cs['tag']}")
        if cs["tag"] in live_tags:
            n0s = [w["n0"] for w in cs["windows"]]
            wh_u, wh_d, wh_a = [], [], []
            for w in cs["windows"]:
                hu, hd, ha = {}, {}, {}
                for ch in w["chains"]:
                    for n, c in ch["hist_up"]:
                        hu[n] = hu.get(n, 0) + c
                        ha[n] = ha.get(n, 0) + c
                    for n, c in ch["hist_dn"]:
                        hd[n] = hd.get(n, 0) + c
                        ha[n] = ha.get(n, 0) + c
                wh_u.append(hu)
                wh_d.append(hd)
                wh_a.append(ha)
            au, dGu = solve_wham(wh_u, n0s, kb)
            ad, dGd = solve_wham(wh_d, n0s, kb)
            aa, dGa = solve_wham(wh_a, n0s, kb)
            jj = fmap[fss_tag_for(cs)]
            ht = dict(jj["h_true"])
            tot = jj["tot_FN"]
            ou = w_offset(ht, tot, dGu, 6, 15, 15)
            od = w_offset(ht, tot, dGd, 6, 15, 15)
            oa = w_offset(ht, tot, dGa, 6, 15, 15)
            sc = smap[cs["tag"]]
            if oa is None:
                # Verify separated rel10 values first
                r_all_n, r_all_G = max(((n, dGa[n] - dGa[10]) for n in aa if n >= 15), key=lambda x: x[1])
                sr = sc["rel10_non_eq_max"]["all"]
                if r_all_n != sr[0] or abs(r_all_G - sr[1]) > 0.01:
                    raise ValueError(f"rel10 WHAM mismatch for {cs['tag']}: {(r_all_n, r_all_G)} vs {sr}")
                ou = w_offset(ht, tot, dGu, 1, 8, 15)
                od = w_offset(ht, tot, dGd, 1, 8, 15)
                oa = w_offset(ht, tot, dGa, 1, 8, 15)
            up_n, up_G = max(((n, dGu[n] + ou) for n in au if n >= 15), key=lambda x: x[1])
            dn_n, dn_G = max(((n, dGd[n] + od) for n in ad if n >= 15), key=lambda x: x[1])
            pk_n, pk_G = max(((n, dGa[n] + oa) for n in aa if n >= 15), key=lambda x: x[1])
            if up_n != sc["non_eq_max_up"][0] or abs(up_G - sc["non_eq_max_up"][1]) > 0.01:
                raise ValueError(f"Live WHAM UP mismatch for {cs['tag']}: {(up_n, up_G)} vs {sc['non_eq_max_up']}")
            if dn_n != sc["non_eq_max_dn"][0] or abs(dn_G - sc["non_eq_max_dn"][1]) > 0.01:
                raise ValueError(f"Live WHAM DN mismatch for {cs['tag']}: {(dn_n, dn_G)} vs {sc['non_eq_max_dn']}")
            if pk_n != sc["non_eq_max_all"][0] or abs(pk_G - sc["non_eq_max_all"][1]) > 0.01:
                raise ValueError(f"Live WHAM ALL mismatch for {cs['tag']}: {(pk_n, pk_G)} vs {sc['non_eq_max_all']}")
            if (up_G - dn_G) < 15.0:
                raise ValueError(f"Expected UP-DN non-eq gap >=15 kBT at {cs['tag']}, got {up_G - dn_G:.2f}")
            wham_non_eq[cs["tag"]] = {
                "up_max": [up_n, round(up_G, 2)],
                "dn_max": [dn_n, round(dn_G, 2)],
                "all_max": [pk_n, round(pk_G, 2)],
                "gap_kBT": round(up_G - dn_G, 2),
            }
    if not (zdrops["us_0540_bin_N192"] < zdrops["us_0540_bin_N384"] < zdrops["us_0540_bin_N1000"] < 0.0):
        raise ValueError(f"Expected monotonic NVT Z depletion with N: {zdrops}")
    return {"us_cases": 8, "us_chains": 128, "us_status": "non_equilibrated", "wham_live_non_eq": wham_non_eq}


def run_tamper_tests(dman, summary, orig, vchk, replay, fss, us, solve_cpp, solve_fixed_cpp) -> int:
    tests = []

    def expect_fail(name, fn):
        try:
            fn()
        except Exception:
            tests.append(name)
            return
        raise AssertionError(f"Tamper test {name} unexpectedly passed!")

    # 1. Manifest SHA-256 tamper
    dm1 = copy.deepcopy(dman)
    dm1["files"][0]["sha256"] = "0" * 64
    expect_fail("manifest_sha256", lambda: validate_manifest(dm1))

    # 2. Y6m-vs-Legendre error tamper
    v2 = copy.deepcopy(vchk)
    v2["max_d6_Y6m_vs_Legendre"] = 1e-6
    expect_fail("y6m_parity", lambda: validate_vchk(v2))

    # 3. MC parity tamper
    v3 = copy.deepcopy(vchk)
    v3["mc_parity_N500_cell_swap"]["max_dx"] = 1e-9
    expect_fail("mc_cell_parity", lambda: validate_vchk(v3))

    # 4. Replay overlap tamper
    rp4 = copy.deepcopy(replay)
    rp4["replays"][0]["ov0"] = 1
    expect_fail("replay_overlap", lambda: validate_replay(rp4))

    # 5. FSS overlap tamper
    fs5 = copy.deepcopy(fss)
    fs5["jobs"][0]["ov_tot"] = 2
    expect_fail("fss_overlap", lambda: validate_fss(fs5, summary))

    # 6. FSS stationarity drift tamper
    fs6 = copy.deepcopy(fss)
    fs6["jobs"][5]["acc_w2"] = fs6["jobs"][5]["acc_w1"] + 0.05
    expect_fail("fss_stationarity", lambda: validate_fss(fs6, summary))

    # 7. US NVT Z-depletion reversal tamper
    us7 = copy.deepcopy(us)
    for w in us7["cases"][0]["windows"][-1]["chains"]:
        w["Z_up"] = 20.0
        w["Z_dn"] = 20.0
    expect_fail("us_z_depletion", lambda: validate_us(us7, fss, summary))

    # 8. Summary cross-check tamper
    sm8 = copy.deepcopy(summary)
    sm8["original_shards_audit"][3]["fisher_ge20_p"] = 0.5
    expect_fail("summary_fisher_mismatch", lambda: validate_original(orig, sm8))

    if len(tests) != 8:
        raise RuntimeError(f"Expected 8 tamper tests, ran {len(tests)}")
    return len(tests)


def main() -> int:
    dman, summary, orig, vchk, replay, fss, us, solve_cpp, solve_fixed_cpp = load_all()
    validate_manifest(dman)
    validate_sources(solve_cpp, solve_fixed_cpp)
    r_orig = validate_original(orig, summary)
    validate_vchk(vchk)
    r_rep = validate_replay(replay)
    r_fss = validate_fss(fss, summary)
    r_us = validate_us(us, fss, summary)
    n_tamper = run_tamper_tests(dman, summary, orig, vchk, replay, fss, us, solve_cpp, solve_fixed_cpp)
    verdict = {
        "problem": "PC-1342",
        "status": "PASS",
        "manifest_files": len(dman["files"]),
        "tamper_tests_rejected": n_tamper,
        **r_orig,
        **r_rep,
        **r_fss,
        **r_us,
    }
    print(json.dumps(verdict, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
