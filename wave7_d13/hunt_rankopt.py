#!/usr/bin/env python3
"""
QEC Wave 7 Rank-Optimized Sniper (m in {15, 11, 9, 7}).
Fixes the CRT rank-assignment bug where deg=1 eigenspaces got tiny rank (trapping
logicals in low-weight x-1 subspaces). Strictly maximizes deg=1 ranks first, then
avoids self-dual high-degree units!
"""
import os, sys, json, time, subprocess, re

sys.path.insert(0, "/Users/ntiruviluamala/math-wave/physics_qec_codetables")
import gen_universal_cfg_v2 as guc

BASE = "/Users/ntiruviluamala/math-wave/qec-wave7"
BIN = os.path.join(BASE, "qec_wave7_isd")
OUT = os.path.join(BASE, "hits_wave7.jsonl")

with open("/Users/ntiruviluamala/math-wave/qec-wave6/codetables_56_64.json") as f:
    CT56 = json.load(f)
with open("/Users/ntiruviluamala/math-wave/flagship-qec-wave5/codetables_26_55.json") as f:
    CT55 = json.load(f)
CT = {**CT55, **CT56}

def find_rank_assignment_opt(m, ell, b, lam, target_s):
    """Maximize deg=1 ranks (minimize trapped linear logicals), then minimize self-dual & zero units."""
    factors, idems, adj_map, units = guc.get_units_v2(m, lam)
    has_border_unit = any(u[0] == 0 and u[4] > 0 for u in units)
    if b > 0 and not has_border_unit:
        return None

    # DP state: s -> (linear_k_trapped, n_zero, n_selfdual, path)
    dp = {0: (0, 0, 0, [])}
    for kind, idx_i, idx_j, deg, be in units:
        bu = b if (b > 0 and be > 0) else 0
        opts = []
        if kind == 0:
            max_r = (ell + bu) // 2
            min_r = bu
            if min_r > max_r:
                return None
            for r in range(min_r, max_r + 1):
                k_trap = (ell + bu - 2 * r) if deg == 1 else 0
                is_sd = 1 if (deg > 1 and 2 * r == ell + bu) else 0
                opts.append((r * deg, k_trap, 1 if r == 0 else 0, is_sd, (r, 0)))
        else:
            for tot in range(0, ell + 1):
                ri = (tot + 1) // 2
                rj = tot - ri
                is_sd = 1 if (tot == ell) else 0
                opts.append((tot * deg, 0, 1 if tot == 0 else 0, is_sd, (ri, rj)))
        ndp = {}
        for s_cur, (kt, nz, nsd, path) in dp.items():
            for ds, dkt, dnz, dnsd, rpair in opts:
                ns = s_cur + ds
                if ns > target_s:
                    continue
                score = (nz + dnz, kt + dkt, nsd + dnsd)
                if ns not in ndp or score < ndp[ns][:3]:
                    ndp[ns] = (*score, path + [rpair])
        dp = ndp
    if target_s not in dp:
        return None
    return factors, idems, adj_map, units, dp[target_s][3]

# Monkey-patch guc.find_rank_assignment_v2 so write_universal_cfg_v2 uses our optimal ranker!
guc.find_rank_assignment_v2 = find_rank_assignment_opt

def load_existing():
    existing = set()
    for root in ["qec_codetables", "optimal_closures_pg44", "wave5_d11", "wave6_d12"]:
        p = f"/Users/ntiruviluamala/math-wave/quantum-certs-2026-12/{root}"
        for fn in os.listdir(p):
            m = re.match(r".*?(\d+)_(\d+)_(\d+)\.json$", fn)
            if m:
                existing.add((int(m.group(1)), int(m.group(2)), int(m.group(3))))
    return existing

def get_valid_configs(n, s, max_cfgs=4):
    cfgs = []
    for m in [15, 11, 9, 7]:
        for b in range(0, 6):
            if (n - b) <= 0 or (n - b) % m != 0:
                continue
            ell = (n - b) // m
            if ell < 2 or ell > 12:
                continue
            for lam in [1, 2]:
                res = find_rank_assignment_opt(m, ell, b, lam, s)
                if res is None:
                    continue
                max_deg = max(u[3] for u in res[3])
                if max_deg > 5:
                    continue
                cfgs.append((-m, b, lam, m, ell, b, lam, res[4]))
    cfgs.sort()
    return [(x[3], x[4], x[5], x[6], x[7]) for x in cfgs[:max_cfgs]]

# High-value unclaimed d=12 + d=13 targets with m in {15, 11, 9, 7}
TARGETS = [
    # === SUPER-HIGH-PROBABILITY d=12 (gap=6 & 5) ===
    (59, 11, 12, 30),  # E=63.4, ct=[11,17] gap=6, m=11/9/7 (JUST HIT IN 12.8s!)
    (53,  7, 12, 30),  # E=69.9, ct=[11,17] gap=6, m=7
    (60, 12, 12, 30),  # E=77.5, ct=[11,17] gap=6, m=15/7
    (55,  9, 12, 30),  # E=109.2, ct=[11,17] gap=6, m=9
    (56, 10, 12, 30),  # E=135.7, ct=[11,17] gap=6, m=11/9/7
    (57, 11, 12, 30),  # E=167.8, ct=[11,17] gap=6, m=11/9/7
    (48,  4, 12, 25),  # E=83.8, ct=[11,16] gap=5, m=15
    (50,  6, 12, 25),  # E=137.9, ct=[11,16] gap=5, m=7
    (51,  7, 12, 25),  # E=175.4, ct=[11,16] gap=5, m=7
    (54, 10, 12, 25),  # ct=[11,16] gap=5, m=9
    (53,  9, 12, 25),  # ct=[11,16] gap=5, m=7
    (52,  8, 12, 25),  # ct=[11,16] gap=5, m=7

    # === FIRST-EVER d=13 WORLD-FIRSTS (gap=7 & 6, RANK-OPTIMIZED + ISD!) ===
    (62,  8, 13, 45),  # E=23.0, ct=[12,19] gap=7, m=15
    (58,  6, 13, 45),  # E=38.3, ct=[12,19] gap=7, m=7 (r0=5, (4,3)!) & m=9
    (59,  7, 13, 45),  # E=48.0, ct=[12,19] gap=7, m=7 (r0=5, (4,3)!) & m=9
    (60,  8, 13, 45),  # E=59.9, ct=[12,19] gap=7, m=15 & m=7
    (54,  4, 13, 45),  # E=59.4, ct=[12,18] gap=6, m=9
    (61,  9, 13, 45),  # E=74.4, ct=[12,19] gap=7, m=15 & m=7
    (55,  5, 13, 45),  # E=75.9, ct=[12,18] gap=6, m=9
    (56,  6, 13, 45),  # E=96.3, ct=[12,18] gap=6, m=9 & m=7
    (57,  7, 13, 45),  # E=121.8, ct=[12,18] gap=6, m=9 & m=7
    (62, 10, 13, 45),  # E=92.1, ct=[12,19] gap=7, m=15
]

existing = load_existing()
found = set()
if os.path.exists(OUT):
    with open(OUT) as f:
        for line in f:
            if line.strip():
                r = json.loads(line)
                found.add((r["n"], r["k"], r["d"]))

cfg_path = os.path.join(BASE, "_tmp_opt.txt")
for tidx, (n, k, d, to_s) in enumerate(TARGETS):
    if (n, k, d) in found or any(en == n and ek == k and ed >= d for (en, ek, ed) in existing):
        continue
    val = CT.get(f"{n},{k}", [d - 1, d + 5])
    lb, ub = (val["lb"], val["ub"]) if isinstance(val, dict) else (val[0], val[1])
    s = (n - k) // 2
    cfgs = get_valid_configs(n, s, max_cfgs=4)
    if not cfgs:
        print(f"[NOCFG] [[{n},{k},{d}]]", flush=True)
        continue
    for cidx, (m, ell, b, lam, ranks) in enumerate(cfgs):
        if (n, k, d) in found:
            break
        if not guc.write_universal_cfg_v2(cfg_path, m, ell, b, lam, s, d):
            continue
        seed = 97900001 + tidx * 31337 + cidx * 7919
        t0 = time.time()
        try:
            proc = subprocess.run([BIN, cfg_path, "500000", str(seed), "10", "0"],
                                  capture_output=True, text=True, timeout=to_s)
            out = proc.stdout.strip()
        except subprocess.TimeoutExpired:
            print(f"[TIME] [[{n},{k},{d}]] ct=[{lb},{ub}] m={m} ell={ell} b={b} lam={lam} ranks={ranks} ({time.time()-t0:.1f}s)", flush=True)
            continue
        dt = time.time() - t0
        lines = out.splitlines()
        if any(l.startswith("FOUND ") for l in lines):
            rows = []
            header = ""
            for line in lines:
                if line.startswith("FOUND "):
                    header = line
                elif line.startswith("ROW "):
                    rows.append([int(x) for x in line.split(":")[1].split()])
            rec = {"n": n, "k": k, "d": d, "s": s, "m": m, "ell": ell, "b": b, "lam": lam, "dih": 0,
                   "ranks": ranks, "ct_lb": lb, "ct_ub": ub, "header": header, "rows": rows, "sec": round(dt, 3)}
            with open(OUT, "a") as f:
                f.write(json.dumps(rec) + "\n")
            found.add((n, k, d))
            print(f"[HIT!!] {header} ct=[{lb},{ub}] ranks={ranks} ({dt:.2f}s)", flush=True)
            break
        else:
            first = lines[0] if lines else "EMPTY"
            print(f"[MISS] {first} m={m} ell={ell} b={b} lam={lam} ranks={ranks} ({dt:.1f}s)", flush=True)

if os.path.exists(cfg_path):
    os.remove(cfg_path)
print(f"\nRANK-OPT SNIPER DONE! Total wave7 hits: {len(found)}", flush=True)
