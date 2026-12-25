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


def cum_trap(xs, ys):
    out = [0.0]
    for i in range(len(xs) - 1):
        out.append(out[-1] + 0.5 * (ys[i] + ys[i + 1]) * (xs[i + 1] - xs[i]))
    return out


def interp_by_t(t_arr, val_arr, t_target):
    for i in range(len(t_arr) - 1):
        if t_arr[i] <= t_target <= t_arr[i + 1]:
            if t_arr[i + 1] == t_arr[i]:
                return val_arr[i]
            w = (t_target - t_arr[i]) / (t_arr[i + 1] - t_arr[i])
            return val_arr[i] * (1.0 - w) + val_arr[i + 1] * w
    return val_arr[-1]


def interp_by_fv(fv_arr, val_arr, fv_target):
    for i in range(len(fv_arr) - 1):
        f0, f1 = fv_arr[i], fv_arr[i + 1]
        if f0 >= fv_target >= f1:
            if f0 == f1:
                return val_arr[i]
            w = (f0 - fv_target) / (f0 - f1)
            return val_arr[i] * (1.0 - w) + val_arr[i + 1] * w
    return val_arr[-1]


def vJ_bag(alpha):
    return (math.sqrt(1.0 / 3.0) + math.sqrt(alpha * alpha + 2.0 * alpha / 3.0)) / (1.0 + alpha)


def integrate_bag_alpha_max(vw, vp_frac=1e-6, ds=0.001):
    cs2 = 1.0 / 3.0
    cs = math.sqrt(cs2)
    vm = min(vw, cs)
    vp = vp_frac * vm
    r = (vp / (1.0 - vp * vp)) / (vm / (1.0 - vm * vm))
    ap = (4.0 / 3.0) * ((vp * vp / (1.0 - vp * vp) + 0.25) - r * (vm * vm / (1.0 - vm * vm) + 0.25))

    def mu(a, b):
        return (a - b) / (1.0 - a * b)

    def rhs(xi, v):
        m = mu(xi, v)
        dxi_ds = xi * (1.0 - v * xi) * (cs2 - m * m) / (2.0 * (1.0 - v * v) * cs2)
        dlnw_ds = -4.0 * v * m / (1.0 - v * v)
        return dxi_ds, dlnw_ds

    xi, v, lnw = vw, mu(vw, vp), 0.0
    prev_S = mu(xi, v) * xi - cs2
    for _ in range(int(30.0 / ds)):
        k1x, k1w = rhs(xi, v)
        vmid = v * math.exp(-0.5 * ds)
        k2x, k2w = rhs(xi + 0.5 * ds * k1x, vmid)
        k3x, k3w = rhs(xi + 0.5 * ds * k2x, vmid)
        vn = v * math.exp(-ds)
        k4x, k4w = rhs(xi + ds * k3x, vn)
        xi_n = xi + (ds / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
        lnw_n = lnw + (ds / 6.0) * (k1w + 2.0 * k2w + 2.0 * k3w + k4w)
        if xi_n >= 0.999999:
            raise AssertionError(f"alpha_max integration hit xi>=1 for vw={vw}")
        S = mu(xi_n, vn) * xi_n - cs2
        if S >= 0.0:
            frac = -prev_S / (S - prev_S)
            xis = xi + frac * (xi_n - xi)
            vs = v + frac * (vn - v)
            lnws = lnw + frac * (lnw_n - lnw)
            vs_m = mu(xis, vs)
            w_sh_wN = (xis / (1.0 - xis * xis)) / (vs_m / (1.0 - vs_m * vs_m))
            return ap * w_sh_wN * math.exp(-lnws)
        xi, v, lnw, prev_S = xi_n, vn, lnw_n, S
    raise AssertionError(f"alpha_max integration did not hit shock for vw={vw}")


def solve_hybrid_or_deflag_shell(alpha_target, vw, ds=0.001):
    cs2 = 1.0 / 3.0
    cs = math.sqrt(cs2)
    vm = min(vw, cs)

    def mu(a, b):
        return (a - b) / (1.0 - a * b)

    def integrate(vp):
        r = (vp / (1.0 - vp * vp)) / (vm / (1.0 - vm * vm))
        ap = (4.0 / 3.0) * ((vp * vp / (1.0 - vp * vp) + 0.25) - r * (vm * vm / (1.0 - vm * vm) + 0.25))
        if ap <= 0.0 or ap > 1.0 / 3.0:
            return None

        def rhs(xi, v):
            m = mu(xi, v)
            dxi_ds = xi * (1.0 - v * xi) * (cs2 - m * m) / (2.0 * (1.0 - v * v) * cs2)
            dlnw_ds = -4.0 * v * m / (1.0 - v * v)
            return dxi_ds, dlnw_ds

        xi, v, lnw = vw, mu(vw, vp), 0.0
        prev_S = mu(xi, v) * xi - cs2
        for _ in range(int(30.0 / ds)):
            k1x, k1w = rhs(xi, v)
            vmid = v * math.exp(-0.5 * ds)
            k2x, k2w = rhs(xi + 0.5 * ds * k1x, vmid)
            k3x, k3w = rhs(xi + 0.5 * ds * k2x, vmid)
            vn = v * math.exp(-ds)
            k4x, k4w = rhs(xi + ds * k3x, vn)
            xi_n = xi + (ds / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
            lnw_n = lnw + (ds / 6.0) * (k1w + 2.0 * k2w + 2.0 * k4w)
            if xi_n >= 0.999999:
                return None
            S = mu(xi_n, vn) * xi_n - cs2
            if S >= 0.0:
                frac = -prev_S / (S - prev_S)
                xis = xi + frac * (xi_n - xi)
                vs = v + frac * (vn - v)
                lnws = lnw + frac * (lnw_n - lnw)
                vs_m = mu(xis, vs)
                w_sh_wN = (xis / (1.0 - xis * xis)) / (vs_m / (1.0 - vs_m * vs_m))
                alpha_N = ap * w_sh_wN * math.exp(-lnws)
                return alpha_N, xis
            xi, v, lnw, prev_S = xi_n, vn, lnw_n, S
        return None

    lo, hi = 1e-6 * vm, vm * 0.99999
    for _ in range(45):
        mid = math.sqrt(lo * hi)
        res = integrate(mid)
        if res is None or res[0] > alpha_target:
            lo = mid
        else:
            hi = mid
    res = integrate(hi)
    if res is None:
        raise AssertionError(f"shell integration failed for alpha={alpha_target}, vw={vw}")
    return res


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
        int_wall = integrate_trap(t_arr, [x[8] for x in ts])
        int_brk = integrate_trap(t_arr, [x[9] for x in ts])
        st2_end = ts[-1][11]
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
            "int_wall": int_wall,
            "int_brk": int_brk,
            "sum_int_rates": int_sym + int_wall + int_brk,
            "half_ST2_end": 0.5 * st2_end,
            "max_dE_rel": max_dE_rel,
            "max_Px": max_Px,
            "max_pgap": max_pgap,
        }

    # C6: Physical ordering and cut-independent total transverse-momentum generation budget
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
    # Cut-independent budget: sum of all 3 regions (wall + broken + sym) exceeds 0.5*<S_T^2>_end
    # due to Rusanov numerical dissipation (2.62x-8.64x across the 8 shards).
    # Note: rate_sym alone is NOT enforced as a physical wall-speed law because it is dominated
    # by the numerical wall width and the eps/eps0 > 0.999 cut (withdrawn in Revision 2).
    for i in range(8):
        if metrics[i]["sum_int_rates"] <= metrics[i]["half_ST2_end"]:
            raise AssertionError(f"Shard {i}: total transverse rate integral <= 0.5*<S_T^2>_end")

    return metrics


def compute_sym_at_vJ_equal_fv(shards):
    out = {}
    for sc, sa in ((2, 3), (6, 7)):
        rc, ra = shards[sc], shards[sa]
        alpha, vw, g = ra["alpha"], ra["vw"], ra["growth"]
        vJ = vJ_bag(alpha)
        u_tc = (-1.0 + math.sqrt(1.0 + 2.0 * g)) / g
        span = ra["t_complete"] / u_tc
        t_vJ = span * (vJ / vw - 1.0) / g

        ta = [x[0] for x in ra["timeseries"]]
        fva = [x[1] for x in ra["timeseries"]]
        ca = cum_trap(ta, [x[10] for x in ra["timeseries"]])
        tc = [x[0] for x in rc["timeseries"]]
        fvc = [x[1] for x in rc["timeseries"]]
        cc = cum_trap(tc, [x[10] for x in rc["timeseries"]])

        fv_vJ = interp_by_t(ta, fva, t_vJ)
        ca_vJ = interp_by_t(ta, ca, t_vJ)
        cc_vJ = interp_by_fv(fvc, cc, fv_vJ)
        pre_snaps = [sn for sn in ra["snapshots"] if sn["t"] < t_vJ and 0.01 <= sn["fv"] <= 0.6]
        sn_pre = max(pre_snaps, key=lambda s: s["t"])
        i_sn = min(range(len(ta)), key=lambda k: abs(ta[k] - sn_pre["t"]))
        j_sn = min(range(len(fvc)), key=lambda k: abs(fvc[k] - sn_pre["fv"]))
        out[(sc, sa)] = {
            "fv_at_t_vJ": fv_vJ,
            "acc_frac_before_vJ": ca_vJ / ca[-1],
            "ratio_const_over_acc_at_fv_vJ": cc_vJ / ca_vJ,
            "nearest_pre_vJ_snap_ratio": cc[j_sn] / ca[i_sn],
        }
    return out


def verify_auxiliary(aux, shards, metrics):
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
    # Archived equal-fv cumulative rate_sym diagnostics (WITHDRAWN as a converged wall-speed dependence;
    # verified strictly for archive consistency with stored fixed-d_wall, cut=0.999 time series)
    recomp = compute_sym_at_vJ_equal_fv(shards)
    eq_rows = {tuple(x["pair"]): x for x in aux["sym_vorticity_at_vJ_equal_fv"]}
    for pair in ((2, 3), (6, 7)):
        if pair not in eq_rows:
            raise AssertionError(f"Missing sym_vorticity_at_vJ_equal_fv for {pair}")
        row = eq_rows[pair]
        rc = recomp[pair]
        if abs(row["ratio_const_over_acc_at_fv_vJ"] - rc["ratio_const_over_acc_at_fv_vJ"]) / rc["ratio_const_over_acc_at_fv_vJ"] > 1e-6:
            raise AssertionError(f"Equal-fv rate_sym archive mismatch for {pair}")
        if abs(row["nearest_pre_vJ_snap_ratio"] - rc["nearest_pre_vJ_snap_ratio"]) / rc["nearest_pre_vJ_snap_ratio"] > 1e-6:
            raise AssertionError(f"Nearest pre-vJ snapshot archive mismatch for {pair}")
    # Archived N=48 constant-vw alpha=0.40 sweep (WITHDRAWN as a converged wall-speed dependence;
    # retained strictly as a fixed-d_wall, eps/eps0 > 0.999 cut-dominated diagnostic artifact)
    vws = aux["vw_sweep_alpha040_N48"]
    if len(vws) != 11:
        raise AssertionError(f"Expected 11 constant-vw sweep rows, got {len(vws)}")
    for idx, x in enumerate(vws):
        if x["clamp_ep"] != 0 or x["clamp_v"] != 0 or x["dE_rel"] > 1e-10:
            raise AssertionError(f"Unexpected clamp/drift in vw sweep row {x}")
        if idx > 0 and not (x["vw"] > vws[idx - 1]["vw"]):
            raise AssertionError(f"vw sweep not sorted at {x['vw']}")
    by_vw = {round(x["vw"], 3): x for x in vws}
    # Revision 2: verify cut distance, self-similar shell thickness vs cut, N=192 vs N=48 ratio shift,
    # and N=48 cut sensitivity (proving integrated rate_sym ratios are cut-/wall-width-dominated artifacts)
    scd = aux["sym_cut_and_shell_diagnostics"]
    if scd["status"] != "withdrawn_as_converged_wall_speed_dependence":
        raise AssertionError("sym_cut_and_shell_diagnostics status mismatch")
    cut_d_calc = math.atanh(2.0 * scd["sym_cut_threshold"] - 1.0)
    if abs(cut_d_calc - scd["sym_cut_distance_dwall"]) > 1e-3:
        raise AssertionError(f"sym_cut_distance_dwall mismatch: {cut_d_calc} vs {scd['sym_cut_distance_dwall']}")
    for cd in scd["cut_distances_dwall"]:
        if abs(math.atanh(2.0 * cd["cut"] - 1.0) - cd["distance_dwall"]) > 1e-3:
            raise AssertionError(f"cut_distances_dwall mismatch at cut={cd['cut']}")
    R192 = 192.0 / (115.0 ** (1.0 / 3.0))
    R48 = 48.0 / (11.0 ** (1.0 / 3.0))
    shell_map = {}
    for row in scd["self_similar_compression_shells_at_Rstar"]:
        aN, xis = solve_hybrid_or_deflag_shell(row["alpha"], row["vw"], ds=0.001)
        L192 = (xis / row["vw"] - 1.0) * R192
        L48 = (xis / row["vw"] - 1.0) * R48
        if abs(aN - row["alpha"]) > 1e-3 or abs(L192 - row["L_sh_N192_dwall"]) > 1e-2 or abs(L48 - row["L_sh_N48_dwall"]) > 1e-2:
            raise AssertionError(f"Self-similar shell thickness mismatch for {row}: calc L192={L192:.4f}, L48={L48:.4f}")
        shell_map[(row["alpha"], row["vw"])] = (L192, L48)
    for pair_av in ((0.40, 0.68), (0.25, 0.68)):
        L192, L48 = shell_map[pair_av]
        if not (L192 < cut_d_calc and L48 < cut_d_calc):
            raise AssertionError(f"Expected shell thinner than cut={cut_d_calc:.3f} d_wall at {pair_av}")
    rc_res = scd["resolution_comparison_a040_g0"]
    n192_r = metrics[6]["int_sym"] / metrics[4]["int_sym"]
    n48_r = by_vw[0.680]["int_rate_sym"] / by_vw[0.500]["int_rate_sym"]
    if abs(n192_r - rc_res["N192_ratio_068_over_050"]) / n192_r > 1e-6:
        raise AssertionError("N=192 ratio 0.68/0.50 mismatch")
    if abs(n48_r - rc_res["N48_ratio_068_over_050"]) / n48_r > 1e-6:
        raise AssertionError("N=48 ratio 0.68/0.50 mismatch")
    if not (n192_r / n48_r > 400.0):
        raise AssertionError("Expected >400x N=192 vs N=48 discrepancy on int_rate_sym(0.68)/int_rate_sym(0.50)")
    cs_rows = {r["cut"]: r for r in scd["cut_sensitivity_N48_a040_g0"]["rows"]}
    for vw_key, col in ((0.500, "int_rate_sym_vw050"), (0.680, "int_rate_sym_vw068"), (0.800, "int_rate_sym_vw080")):
        ref = by_vw[vw_key]["int_rate_sym"]
        if abs(cs_rows[0.999][col] - ref) / ref > 1e-4:
            raise AssertionError(f"cut=0.999 multicut mismatch vs vw_sweep at vw={vw_key}: {cs_rows[0.999][col]} vs {ref}")
    if cs_rows[0.99]["int_rate_sym_vw068"] / cs_rows[0.9999]["int_rate_sym_vw068"] < 1e6:
        raise AssertionError("Expected >1e6x cut sensitivity for N=48 vw=0.68 across 0.99->0.9999")
    if cs_rows[0.90]["ratio_068_over_050"] / cs_rows[0.9999]["ratio_068_over_050"] < 1e6:
        raise AssertionError("Expected >1e6x shift in 0.68/0.50 ratio across cut 0.90->0.9999")
    # N=48 constant-detonation checks: clean at (alpha=2, vw=0.98), fails at (alpha=3, vw=0.985)
    det = {(x["alpha"], x["vw"]): x for x in aux["detonation_checks_N48"]}
    if det[(1.0, 0.98)]["nonfinite"] or det[(2.0, 0.98)]["nonfinite"] or det[(2.0, 0.98)]["clamp_ep"] != 0:
        raise AssertionError("Expected clean constant-detonation N=48 runs at alpha=1,2 vw=0.98")
    if not (det[(2.5, 0.985)]["nonfinite"] and det[(3.0, 0.985)]["nonfinite"] and det[(3.0, 0.985)]["clamp_ep"] > 0):
        raise AssertionError("Expected non-finite constant-detonation N=48 runs at alpha=2.5,3 vw=0.985")
    # Direct Espinosa bag-EoS alpha_max(vw) integration vs failure brackets
    amax_rows = {x["vw"]: x for x in aux["bag_eos_alpha_max_steady"]}
    for vw, lo, hi in ((0.50, 0.7, 0.8), (0.68, 1.0, 1.5)):
        calc = integrate_bag_alpha_max(vw)
        if abs(calc - amax_rows[vw]["alpha_max_direct"]) / calc > 1e-4:
            raise AssertionError(f"alpha_max direct integration mismatch at vw={vw}: {calc} vs {amax_rows[vw]['alpha_max_direct']}")
        if not (lo < calc < hi):
            raise AssertionError(f"alpha_max({vw})={calc} outside failure bracket ({lo}, {hi})")
    # alpha=1.0 subsonic breakdown vs accelerating run documented
    a1 = aux["alpha_stability_probes"]["N64_alpha1"]
    if not (a1[0]["nonfinite"] and a1[0]["clamp_ep"] > 0 and a1[1]["nonfinite"] and not a1[2]["nonfinite"]):
        raise AssertionError("alpha=1.0 breakdown probe inconsistent")
    return recomp, by_vw, amax_rows, det, scd


def run_tamper_tests(shards, aux, metrics):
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

    def tamper_total_rate_budget(s):
        for row in s[0]["timeseries"]:
            row[8] = 0.0
            row[9] = 0.0
            row[10] = 0.0

    specs = [
        ("T1_energy_drift", tamper_energy),
        ("T2_momentum_drift", tamper_momentum),
        ("T3_fv_non_monotone", tamper_fv_nonmono),
        ("T4_parseval_exceed_K", tamper_parseval),
        ("T5_snapshot_fTv_mismatch", tamper_fTv),
        ("T6_gw_cauchy_schwarz", tamper_gw_cs),
        ("T7_gw_above_nyquist_pi", tamper_above_pi),
        ("T8_gw_history_mismatch", tamper_hist_sync),
        ("T9_total_transverse_rate_budget", tamper_total_rate_budget),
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

    mut_aux = copy.deepcopy(aux)
    mut_aux["sym_cut_and_shell_diagnostics"]["self_similar_compression_shells_at_Rstar"][3]["L_sh_N192_dwall"] += 1.0
    caught = False
    try:
        verify_auxiliary(mut_aux, shards, metrics)
    except AssertionError:
        caught = True
    if not caught:
        raise AssertionError("Tamper test T10_sym_cut_shell_mismatch was NOT caught!")
    tests.append("T10_sym_cut_shell_mismatch")
    return tests


def main():
    n_files = check_data_manifest()
    shards = [load_gz_json(f"results_{i}.json.gz") for i in range(8)]
    aux = load_gz_json("auxiliary_checks.json.gz")
    metrics = verify_shards(shards)
    recomp, by_vw, amax_rows, det, scd = verify_auxiliary(aux, shards, metrics)
    caught = run_tamper_tests(shards, aux, metrics)

    max_dE = max(m["max_dE_rel"] for m in metrics.values())
    max_Px = max(m["max_Px"] for m in metrics.values())
    max_pgap = max(m["max_pgap"] for m in metrics.values())
    min_r2 = min(m["r2_k2"] for m in metrics.values())
    sn_vals = [m["S_norm"] for m in metrics.values()]
    nyq_tt = max(abs(x["rel_TT"]) for x in aux["nyquist_differential_N64"])
    nyq_full = max(abs(x["rel_FULL"]) for x in aux["nyquist_differential_N64"])

    sh_map = {(r["alpha"], r["vw"]): r for r in scd["self_similar_compression_shells_at_Rstar"]}
    rc_res = scd["resolution_comparison_a040_g0"]
    cs_rows = {r["cut"]: r for r in scd["cut_sensitivity_N48_a040_g0"]["rows"]}

    print("PC-12162 VERIFICATION: PASS")
    print(f"data_manifest_files={n_files}")
    print(f"shards_verified=8 N=192 Nbubbles=115 cs2=0.333333(1/3_6sf) HR=0 slow=0")
    print(f"max_energy_drift_rel={max_dE:.3e}")
    print(f"max_abs_Sx={max_Px:.3e}")
    print(f"max_parseval_k0_gap={max_pgap:.3e}")
    print(f"S_norm_range=[{min(sn_vals):.5f},{max(sn_vals):.5f}]")
    print(f"min_R2_dGW_vs_intK2={min_r2:.5f}")
    print(f"rate_sym_status=WITHDRAWN_AS_CONVERGED_WALL_SPEED_DEPENDENCE (cut_dwall_0999={scd['sym_cut_distance_dwall']:.4f} vs shell_a040_vw068_N192={sh_map[(0.40,0.68)]['L_sh_N192_dwall']:.3f} N48={sh_map[(0.40,0.68)]['L_sh_N48_dwall']:.3f})")
    print(f"rate_sym_artifact_a040_068_over_050: N192={rc_res['N192_ratio_068_over_050']:.4f} N48={rc_res['N48_ratio_068_over_050']:.6f} shift={rc_res['ratio_discrepancy_N192_over_N48']:.1f}x")
    print(f"rate_sym_cut_sens_N48_a040_vw068: cut099={cs_rows[0.99]['int_rate_sym_vw068']:.3e} cut0999={cs_rows[0.999]['int_rate_sym_vw068']:.3e} cut09999={cs_rows[0.9999]['int_rate_sym_vw068']:.3e} factor_099_to_09999={scd['cut_sensitivity_N48_a040_g0']['vw068_factor_099_over_09999']:.3e}")
    print(f"rate_sym_archive_artifact_g0_over_g04_a025={metrics[2]['int_sym']/metrics[3]['int_sym']:.3e} a040={metrics[6]['int_sym']/metrics[7]['int_sym']:.3e}")
    print(f"bag_eos_alpha_max_050={amax_rows[0.50]['alpha_max_direct']:.4f}(approx={amax_rows[0.50]['alpha_max_approx_13_10']:.4f}) bag_eos_alpha_max_068={amax_rows[0.68]['alpha_max_direct']:.4f}(approx={amax_rows[0.68]['alpha_max_approx_13_10']:.4f})")
    print(f"detonation_N48_a2_vw098={'nonfinite' if det[(2.0,0.98)]['nonfinite'] else 'clean'} detonation_N48_a3_vw0985={'nonfinite' if det[(3.0,0.985)]['nonfinite'] else 'clean'}")
    print(f"nyquist_max_rel_FULL={nyq_full:.3e} nyquist_max_rel_TT={nyq_tt:.3e}")
    print(f"gw_ratio_g04_over_g0=" + ",".join(f"{metrics[b+1]['GW_FULL']/metrics[b]['GW_FULL']:.4f}" for b in (0,2,4,6)))
    print(f"tamper_tests_caught={len(caught)}/{len(caught)}: {','.join(caught)}")


if __name__ == "__main__":
    main()
