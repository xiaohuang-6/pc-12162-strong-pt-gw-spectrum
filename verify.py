#!/usr/bin/env python3
"""Pure-stdlib verifier for PC-12162 partial computational result."""
import copy
import gzip
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")

EXPECTED_GRID = [
    (0.25, 0.50, 0.0),
    (0.25, 0.50, 0.4),
    (0.25, 0.68, 0.0),
    (0.25, 0.68, 0.4),
    (0.40, 0.50, 0.0),
    (0.40, 0.50, 0.4),
    (0.40, 0.68, 0.0),
    (0.40, 0.68, 0.4),
]


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def load_gz_json(fn):
    with gzip.open(os.path.join(DATA, fn), "rb") as f:
        return json.load(f)


def scan_nonfinite(obj, path=""):
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise AssertionError(f"Non-finite value at {path}: {obj}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            scan_nonfinite(v, f"{path}[{i}]")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            scan_nonfinite(v, f"{path}.{k}")


def integrate_trap(xs, ys, t_lo=None, t_hi=None):
    tot = 0.0
    for i in range(len(xs) - 1):
        a, b = xs[i], xs[i + 1]
        ya, yb = ys[i], ys[i + 1]
        lo = a if t_lo is None else max(a, t_lo)
        hi = b if t_hi is None else min(b, t_hi)
        if hi > lo and b > a:
            wa = (lo - a) / (b - a)
            wb = (hi - a) / (b - a)
            ylo = ya * (1.0 - wa) + yb * wa
            yhi = ya * (1.0 - wb) + yb * wb
            tot += 0.5 * (ylo + yhi) * (hi - lo)
    return tot


def r2_linear(xs, ys):
    n = len(xs)
    if n < 2:
        return float("nan")
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    if sxx == 0.0:
        return float("nan")
    sl = sxy / sxx
    ic = my - sl * mx
    ss_res = sum((y - (sl * x + ic)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    return 1.0 - ss_res / ss_tot if ss_tot > 0.0 else float("nan")


def check_data_manifest():
    with open(os.path.join(DATA, "manifest.json"), "r", encoding="utf-8") as f:
        dman = json.load(f)
    expected = {f"results_{i}.json.gz" for i in range(8)} | {
        "problem.json.gz",
        "solve.cpp.gz",
        "solve_fixed.cpp.gz",
        "sph1d_fv.cpp.gz",
        "auxiliary_checks.json.gz",
    }
    if set(dman["files"].keys()) != expected:
        raise AssertionError(f"data/manifest.json keys mismatch: {sorted(dman['files'].keys())}")
    for fn, meta in sorted(dman["files"].items()):
        raw = open(os.path.join(DATA, fn), "rb").read()
        if len(raw) != meta["bytes"]:
            raise AssertionError(f"Byte count mismatch for {fn}: {len(raw)} != {meta['bytes']}")
        digest = sha256_bytes(raw)
        if digest != meta["sha256"]:
            raise AssertionError(f"SHA-256 mismatch for {fn}")
    return len(dman["files"])


def verify_shards(shards):
    if len(shards) != 8:
        raise AssertionError(f"Expected 8 shards, got {len(shards)}")

    b0 = shards[0]["bubbles"]
    vw0 = shards[0]["vw"]
    tc_ref = {}
    metrics = {}

    for i, r in enumerate(shards):
        scan_nonfinite(r, f"shard_{i}")
        if r["problem"] != "PC-12162":
            raise AssertionError(f"Shard {i}: wrong problem {r['problem']}")
        if not r["final"]:
            raise AssertionError(f"Shard {i}: final != True")
        if r["N"] != 192 or abs(r["cs2"] - 1.0 / 3.0) > 1e-6:
            raise AssertionError(f"Shard {i}: unexpected N/cs2 ({r['N']}, {r['cs2']})")
        if r["slow"] != 0.0 or r["HR"] != 0.0 or r["wall_width"] != 1.0:
            raise AssertionError(f"Shard {i}: unexpected slow/HR/wall_width")
        if r["Nbubbles"] != 115 or len(r["bubbles"]) != 115:
            raise AssertionError(f"Shard {i}: unexpected Nbubbles")
        exp_R = 192.0 / (115.0 ** (1.0 / 3.0))
        if abs(r["Rstar"] - exp_R) > 1e-3:
            raise AssertionError(f"Shard {i}: Rstar mismatch")
        if r["t_now"] < r["t_end"] - 1e-9:
            raise AssertionError(f"Shard {i}: incomplete t_now < t_end")
        tup = (round(r["alpha"], 6), round(r["vw"], 6), round(r["growth"], 6))
        if tup != EXPECTED_GRID[i]:
            raise AssertionError(f"Shard {i}: parameter mismatch {tup} != {EXPECTED_GRID[i]}")

        # Bubble geometry consistency & nucleation time scaling bt_i * vw_i == const
        for j, b in enumerate(r["bubbles"]):
            if b[:3] != b0[j][:3]:
                raise AssertionError(f"Shard {i}: bubble {j} position differs from shard 0")
            if abs(b[3] * r["vw"] - b0[j][3] * vw0) > 1e-3:
                raise AssertionError(f"Shard {i}: bubble {j} vw*t_n scaling mismatch")

        # C1 & C2: energy & momentum conservation
        ts = r["timeseries"]
        t_arr = [x[0] for x in ts]
        fv_arr = [x[1] for x in ts]
        K_arr = [x[2] for x in ts]
        E_arr = [x[3] for x in ts]
        Px_arr = [x[4] for x in ts]
        E0 = E_arr[0]
        E_exact = 1.0 + r["alpha"]
        max_dE_rel = max(abs(e - E0) / E0 for e in E_arr)
        max_dE_exact = max(abs(e - E_exact) / E_exact for e in E_arr)
        if max_dE_rel > 1e-10:
            raise AssertionError(f"Shard {i}: energy drift {max_dE_rel:.3e} > 1e-10")
        if max_dE_exact > 1e-8:
            raise AssertionError(f"Shard {i}: energy offset from 1+alpha {max_dE_exact:.3e} > 1e-8")
        max_Px = max(abs(p) for p in Px_arr)
        if max_Px > 1e-14:
            raise AssertionError(f"Shard {i}: momentum drift |<Sx>|={max_Px:.3e} > 1e-14")

        # C3: false-vacuum fraction bounds & monotonicity
        if fv_arr[0] < 0.9999 or fv_arr[-1] != 0.0:
            raise AssertionError(f"Shard {i}: unexpected fv endpoints {fv_arr[0]}, {fv_arr[-1]}")
        for j in range(len(fv_arr)):
            if fv_arr[j] < 0.0 or fv_arr[j] > 1.0:
                raise AssertionError(f"Shard {i}: fv out of [0,1]")
            if j > 0 and fv_arr[j] > fv_arr[j - 1] + 1e-12:
                raise AssertionError(f"Shard {i}: fv non-monotone at index {j}")

        # C4: Parseval & fT consistency on all snapshots
        snaps = r["snapshots"]
        max_pgap = 0.0
        for s in snaps:
            row = min(ts, key=lambda x: abs(x[0] - s["t"]))
            if abs(row[0] - s["t"]) > 1e-6:
                raise AssertionError(f"Shard {i}: snapshot t={s['t']} missing from timeseries")
            sum_q = sum(s["PL_q"]) + sum(s["PT_q"])
            K_val = row[2]
            if K_val > 1e-10:
                if sum_q > K_val * (1.0 + 1e-9):
                    raise AssertionError(f"Shard {i}: Parseval violated sum_q={sum_q} > K={K_val}")
                gap = (K_val - sum_q) / K_val
                if gap > 1e-3:
                    raise AssertionError(f"Shard {i}: Parseval k=0 gap {gap:.3e} > 1e-3")
                max_pgap = max(max_pgap, gap)
            if sum_q > 0.0:
                fTq_calc = sum(s["PT_q"]) / sum_q
                if abs(fTq_calc - s["fT_q"]) > 1e-6:
                    raise AssertionError(f"Shard {i}: fT_q mismatch {fTq_calc} vs {s['fT_q']}")
            sum_v = sum(s["PL_v"]) + sum(s["PT_v"])
            if sum_v > 0.0:
                fTv_calc = sum(s["PT_v"]) / sum_v
                if abs(fTv_calc - s["fT_v"]) > 1e-6:
                    raise AssertionError(f"Shard {i}: fT_v mismatch {fTv_calc} vs {s['fT_v']}")

        # C5: GW spectral integrity, Nyquist cutoff, Cauchy-Schwarz, gw_history sync
        gw = r["gw"]
        kb = r["k_bins"]
        for j in range(len(kb)):
            L, T, M, F = gw["LL"][j], gw["TT"][j], gw["MIX_LT"][j], gw["FULL"][j]
            if min(L, T, M, F) < 0.0:
                raise AssertionError(f"Shard {i}: negative GW power at bin {j}")
            if kb[j] > math.pi and (L != 0.0 or T != 0.0 or M != 0.0 or F != 0.0):
                raise AssertionError(f"Shard {i}: nonzero GW power above k=pi at bin {j}")
            rhs = (math.sqrt(L) + math.sqrt(T) + math.sqrt(M)) ** 2
            if F > rhs * (1.0 + 1e-12) + 1e-30:
                raise AssertionError(f"Shard {i}: Cauchy-Schwarz violated at bin {j}")

        hist = r["gw_history"]
        if len(hist) != len(set(h["t"] for h in hist)):
            raise AssertionError(f"Shard {i}: duplicate t in gw_history")
        for j in range(len(kb)):
            if abs(hist[-1]["FULL"][j] - gw["FULL"][j]) > 1e-12 * max(1.0, gw["FULL"][j]):
                raise AssertionError(f"Shard {i}: gw_history[-1] != gw.FULL at bin {j}")
        if sum(hist[-1]["FULL"]) <= sum(hist[0]["FULL"]):
            raise AssertionError(f"Shard {i}: gw_history did not grow")
        # Duplicate final snapshot check (disclosed quirk of unmodified solve.cpp)
        if len(snaps) - len(set(s["t"] for s in snaps)) != 1:
            raise AssertionError(f"Shard {i}: expected 1 duplicate final snapshot from original solve.cpp")

        # Analytic t_complete check for advance(t_c) = D_max
        if r["growth"] == 0.0:
            tc_ref[(r["alpha"], r["vw"])] = r["t_complete"]
        else:
            u_tc = (-1.0 + math.sqrt(1.0 + 2.0 * r["growth"])) / r["growth"]
            expected_tc = tc_ref[(r["alpha"], r["vw"])] * u_tc
            if abs(r["t_complete"] - expected_tc) / expected_tc > 1e-4:
                raise AssertionError(f"Shard {i}: t_complete acceleration ratio mismatch")

        # K^2 scaling and vorticity rate integral
        int_K2 = integrate_trap(t_arr, [k * k for k in K_arr])
        S_norm = sum(gw["FULL"]) / (r["Rstar"] * int_K2)
        if not (0.07 <= S_norm <= 0.13):
            raise AssertionError(f"Shard {i}: S_norm={S_norm:.5f} outside [0.07, 0.13]")
        h_post = [(h["t"], sum(h["FULL"])) for h in hist if h["t"] >= r["t_complete"] - 1e-6]
        g_tc = h_post[0][1]
        xs_k2 = [integrate_trap(t_arr, [k * k for k in K_arr], r["t_complete"], ht) for ht, _ in h_post]
        ys_g = [hg - g_tc for _, hg in h_post]
        r2_k2 = r2_linear(xs_k2, ys_g)
        if r2_k2 < 0.98:
            raise AssertionError(f"Shard {i}: R2(dGW vs int K^2 dt) = {r2_k2:.5f} < 0.98")

        int_sym = integrate_trap(t_arr, [x[10] for x in ts])
        metrics[i] = {
            "K_max": max(K_arr),
            "K_end": K_arr[-1],
            "fTv_end": ts[-1][5],
            "GW_FULL": sum(gw["FULL"]),
            "GW_LL": sum(gw["LL"]),
            "GW_TT": sum(gw["TT"]),
            "GW_MIX": sum(gw["MIX_LT"]),
            "S_norm": S_norm,
            "r2_k2": r2_k2,
            "int_sym": int_sym,
            "max_dE_rel": max_dE_rel,
            "max_Px": max_Px,
            "max_pgap": max_pgap,
        }

    # C6: Physical ordering and Jouguet-crossing regime signature
    for base in (0, 2, 4, 6):
        if not (metrics[base + 1]["GW_FULL"] < metrics[base]["GW_FULL"]):
            raise AssertionError(f"Pair ({base},{base+1}): growth=0.4 did not reduce GW_FULL")
        if not (metrics[base + 1]["GW_TT"] < metrics[base]["GW_TT"]):
            raise AssertionError(f"Pair ({base},{base+1}): growth=0.4 did not reduce GW_TT")
        if not (metrics[base + 1]["fTv_end"] < metrics[base]["fTv_end"]):
            raise AssertionError(f"Pair ({base},{base+1}): growth=0.4 did not reduce fTv_end")
    for low, high in ((0, 4), (1, 5), (2, 6), (3, 7)):
        if not (metrics[high]["K_max"] > metrics[low]["K_max"] and metrics[high]["GW_FULL"] > metrics[low]["GW_FULL"]):
            raise AssertionError(f"Alpha ordering violated for ({low},{high})")
    # Crossing v_J in shards 3 and 7 suppresses symmetric-phase vorticity generation > 1e4x
    if metrics[2]["int_sym"] / max(metrics[3]["int_sym"], 1e-30) < 1e4:
        raise AssertionError("Shard 3 failed v_J-crossing symmetric-phase vorticity suppression check")
    if metrics[6]["int_sym"] / max(metrics[7]["int_sym"], 1e-30) < 1e4:
        raise AssertionError("Shard 7 failed v_J-crossing symmetric-phase vorticity suppression check")

    return metrics


def verify_auxiliary(aux):
    scan_nonfinite(aux, "auxiliary_checks")
    # 1D FV convergence to Espinosa at dr=0.125
    thin = [x for x in aux["sph1d_fv"] if x["dr"] == 0.125 and x["growth"] == 0.0]
    if len(thin) != 4 or any(not (0.95 <= x["ratio_to_esp"] <= 1.01) for x in thin):
        raise AssertionError("1D thin-wall Espinosa convergence check failed")
    # Nyquist differential bounds
    nyq = aux["nyquist_differential_N64"]
    if len(nyq) != 4:
        raise AssertionError("Expected 4 Nyquist differential checks")
    for x in nyq:
        if abs(x["rel_FULL"]) > 1e-9 or abs(x["rel_TT"]) > 1e-3 or abs(x["rel_fTv_end"]) > 1e-4:
            raise AssertionError(f"Nyquist differential bound exceeded: {x}")
        if x["clamp_ep"] != 0 or x["clamp_v"] != 0:
            raise AssertionError(f"Unexpected clamp hit at alpha<=0.4: {x}")
    # Latent gw_history bug proof
    lh = aux["latent_gw_history_push_N48"]
    if not (lh["orig"]["hist_last_over_FULL"] < 0.99 and abs(lh["fixed"]["hist_last_over_FULL"] - 1.0) < 1e-5):
        raise AssertionError("Latent gw_history push fix check failed")
    # dt/gw_every convergence < 2%
    dtc = aux["dt_gw_every_convergence_N64"]
    ref_gw = dtc[0]["GW_FULL"]
    if any(abs(x["GW_FULL"] - ref_gw) / ref_gw > 0.02 for x in dtc):
        raise AssertionError("dt/gw_every convergence exceeded 2%")
    # Matched constant-<veff> reproduces growth=0.4 GW_FULL within 7%
    mv = {x["label"]: x for x in aux["matched_constant_vw_N64"]}
    r50 = (mv["vw=0.50 g=0.4"]["GW_FULL"] - mv["const vw=<veff>=0.5854"]["GW_FULL"]) / mv["const vw=<veff>=0.5854"]["GW_FULL"]
    r68 = (mv["vw=0.68 g=0.4"]["GW_FULL"] - mv["const vw=<veff>=0.7962"]["GW_FULL"]) / mv["const vw=<veff>=0.7962"]["GW_FULL"]
    if abs(r50) > 0.07 or abs(r68) > 0.07:
        raise AssertionError(f"Matched constant-<veff> residual unexpected: {r50}, {r68}")
    # alpha=1.0 subsonic breakdown documented
    a1 = aux["alpha_stability_probes"]["N64_alpha1"]
    if not (a1[0]["nonfinite"] and a1[0]["clamp_ep"] > 0 and a1[1]["nonfinite"] and not a1[2]["nonfinite"]):
        raise AssertionError("alpha=1.0 breakdown probe inconsistent")


def run_tamper_tests(shards):
    tests = []

    def tamper_energy(s):
        s[0]["timeseries"][-1][3] += 1e-7

    def tamper_momentum(s):
        s[2]["timeseries"][10][4] = 1e-10

    def tamper_fv_nonmono(s):
        s[1]["timeseries"][50][1] = min(1.0, s[1]["timeseries"][49][1] + 0.05)

    def tamper_parseval(s):
        s[4]["snapshots"][-1]["PT_q"][2] *= 2.0

    def tamper_fTv(s):
        s[5]["snapshots"][-1]["fT_v"] += 0.01

    def tamper_gw_cs(s):
        s[6]["gw"]["FULL"][4] *= 2.0
        s[6]["gw_history"][-1]["FULL"][4] = s[6]["gw"]["FULL"][4]

    def tamper_above_pi(s):
        s[7]["gw"]["FULL"][100] = 1e-12
        s[7]["gw_history"][-1]["FULL"][100] = 1e-12

    def tamper_hist_sync(s):
        s[0]["gw_history"][-1]["FULL"][4] *= 0.95

    def tamper_sym_regime(s):
        for j in range(min(len(s[3]["timeseries"]), len(s[2]["timeseries"]))):
            s[3]["timeseries"][j][10] = s[2]["timeseries"][j][10]

    specs = [
        ("T1_energy_drift", tamper_energy),
        ("T2_momentum_drift", tamper_momentum),
        ("T3_fv_non_monotone", tamper_fv_nonmono),
        ("T4_parseval_exceed_K", tamper_parseval),
        ("T5_snapshot_fTv_mismatch", tamper_fTv),
        ("T6_gw_cauchy_schwarz", tamper_gw_cs),
        ("T7_gw_above_nyquist_pi", tamper_above_pi),
        ("T8_gw_history_mismatch", tamper_hist_sync),
        ("T9_sym_vorticity_regime_inversion", tamper_sym_regime),
    ]
    for name, fn in specs:
        mut = copy.deepcopy(shards)
        fn(mut)
        caught = False
        try:
            verify_shards(mut)
        except AssertionError:
            caught = True
        if not caught:
            raise AssertionError(f"Tamper test {name} was NOT caught!")
        tests.append(name)
    return tests


def main():
    n_files = check_data_manifest()
    shards = [load_gz_json(f"results_{i}.json.gz") for i in range(8)]
    aux = load_gz_json("auxiliary_checks.json.gz")
    metrics = verify_shards(shards)
    verify_auxiliary(aux)
    caught = run_tamper_tests(shards)

    max_dE = max(m["max_dE_rel"] for m in metrics.values())
    max_Px = max(m["max_Px"] for m in metrics.values())
    max_pgap = max(m["max_pgap"] for m in metrics.values())
    min_r2 = min(m["r2_k2"] for m in metrics.values())
    sn_vals = [m["S_norm"] for m in metrics.values()]
    nyq_tt = max(abs(x["rel_TT"]) for x in aux["nyquist_differential_N64"])
    nyq_full = max(abs(x["rel_FULL"]) for x in aux["nyquist_differential_N64"])

    print("PC-12162 VERIFICATION: PASS")
    print(f"data_manifest_files={n_files}")
    print(f"shards_verified=8 N=192 Nbubbles=115 cs2=0.333333(1/3_6sf) HR=0 slow=0")
    print(f"max_energy_drift_rel={max_dE:.3e}")
    print(f"max_abs_Sx={max_Px:.3e}")
    print(f"max_parseval_k0_gap={max_pgap:.3e}")
    print(f"S_norm_range=[{min(sn_vals):.5f},{max(sn_vals):.5f}]")
    print(f"min_R2_dGW_vs_intK2={min_r2:.5f}")
    print(f"vJ_sym_suppression_a025={metrics[2]['int_sym']/metrics[3]['int_sym']:.3e}")
    print(f"vJ_sym_suppression_a040={metrics[6]['int_sym']/metrics[7]['int_sym']:.3e}")
    print(f"nyquist_max_rel_FULL={nyq_full:.3e} nyquist_max_rel_TT={nyq_tt:.3e}")
    print(f"gw_ratio_g04_over_g0=" + ",".join(f"{metrics[b+1]['GW_FULL']/metrics[b]['GW_FULL']:.4f}" for b in (0,2,4,6)))
    print(f"tamper_tests_caught={len(caught)}/{len(caught)}: {','.join(caught)}")


if __name__ == "__main__":
    main()
