#!/usr/bin/env python3
"""
Phase 2E-Null [EXPLORATORY]: Familywise Max-Statistic Null Calibration (N = 500)
================================================================================
Calibrates the entire Phase 2E unrestricted-lag Smith-Waterman sweep on OKR v2.1.0
against N = 500 full-corpus shuffled nulls:

- In each null replicate (seed=20261203), every khipu's non-zero pendant sequence
  is independently permuted (preserving exact khipu lengths and exact value
  multisets, including rare-number frequencies, while destroying internal order).
- The exact Phase 2E seed-and-extend band-clustering + Smith-Waterman pipeline
  is run across all eligible pairs (pre-computed permutation-invariant rare-set
  candidate pairs).
- Records per replicate:
    * `max_sw_all`: maximum SW score anywhere in the shuffled corpus (no r/pct filter)
    * `max_sw_filtered`: maximum SW score passing Phase 2E thresholds
      (`r >= 0.55`, `exact_rare >= 7`, `exact_pct >= 40%`)
    * `n_hits_filtered`: number of false-positive pairs passing Phase 2E thresholds
    * `n_disjoint_hubs`: number of false-positive disjoint multi-source hubs
- Computes exact familywise error rate p-values:
    p_FWER = (1 + #{null_max >= SW_obs}) / (N + 1)
  for every observed Phase 2E hit (including Berlin Triptych Part 1 SW=226 and
  Part 3 SW=106).

Outputs:
- results/phase2e_familywise_null_500.csv
- results/phase2e_familywise_pvalues.csv
"""

import concurrent.futures
import csv
import math
import os
import sqlite3
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

OKR_DB = Path(
    r"C:\Users\maria\.gemini\antigravity\scratch\Khipu-ML\data\open-khipu-repository-2.1.0\data\khipu.db"
)
REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results"
RESULTS_DIR.mkdir(exist_ok=True)

N_REPS = 500
BASE_SEED = 20261203


def decode_base10_cords(con: sqlite3.Connection) -> dict[int, int]:
    cur = con.cursor()
    rows = cur.execute(
        """
        SELECT kc.CORD_ID, kc.CLUSTER_ID, kc.START_POS, k.TYPE_CODE, k.NUM_TURNS
        FROM knot_cluster kc
        JOIN knot k ON kc.CLUSTER_ID = k.CLUSTER_ID
        WHERE kc.CORD_ID IS NOT NULL
        """
    ).fetchall()
    clusters = defaultdict(lambda: {"pos": 0.0, "types": [], "turns": []})
    for cid, clid, pos, tcode, turns in rows:
        d = clusters[(int(cid), int(clid))]
        d["pos"] = float(pos) if pos is not None else 0.0
        d["types"].append((tcode or "").strip().upper())
        d["turns"].append(int(turns) if turns is not None else 1)

    by_cord = defaultdict(list)
    for (cid, clid), d in clusters.items():
        tset = set(d["types"])
        if "E" in tset:
            digit, is_units = 1, True
        elif "L" in tset:
            digit = sum(t for tp, t in zip(d["types"], d["turns"]) if tp == "L")
            is_units = True
        else:
            digit = sum(1 for tp in d["types"] if tp == "S")
            is_units = False
        by_cord[cid].append((d["pos"], digit, is_units))

    vals = {}
    for cid, cl_list in by_cord.items():
        cl_list.sort(key=lambda x: x[0])
        if not cl_list:
            continue
        has_units = cl_list[-1][2]
        total = 0
        if has_units:
            for idx, (_, digit, _) in enumerate(reversed(cl_list)):
                total += digit * (10**idx)
        else:
            for idx, (_, digit, _) in enumerate(reversed(cl_list)):
                total += digit * (10 ** (idx + 1))
        vals[cid] = total
    return vals


def pearson_r(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 4:
        return float("nan")
    sx, sy = float(np.std(x)), float(np.std(y))
    if sx == 0.0 or sy == 0.0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def sw_max_score_antidiag(S: np.ndarray) -> int:
    """Exact Smith-Waterman max score via NumPy anti-diagonals (zero inner Python loop)."""
    la, lb = S.shape
    # Pad S so anti-diagonal indexing is clean; flip columns to extract anti-diagonals via diagonal()
    # Actually simplest vectorized anti-diag: iterate d = 1 .. la+lb-1
    # Maintain prev2 (diag d-2) and prev1 (diag d-1) as 1D arrays indexed by row i (0..la)
    h_prev2 = np.zeros(la + 1, dtype=np.int32)
    h_prev1 = np.zeros(la + 1, dtype=np.int32)
    max_sc = 0
    # Pre-reverse S along axis 1 so diagonal(offset) gives anti-diagonal!
    S_flip = S[:, ::-1]
    for d in range(2, la + lb + 1):
        # Valid i in [max(1, d - lb), min(la, d - 1)]
        i_lo = 1 if d - lb < 1 else d - lb
        i_hi = la if d - 1 > la else d - 1
        # Corresponding j = d - i goes from d - i_lo down to d - i_hi
        # In S_flip, col = lb - 1 - (j - 1) = lb - j = lb - d + i -> offset = lb - d + 1
        s_diag = S_flip.diagonal(offset=lb - d + 1)
        # Note: diagonal(offset=k) for k>=0 starts at i=0, col=k -> i_idx = 0.. ; we want i-1 in [i_lo-1, i_hi-1]
        # Exact slice length is i_hi - i_lo + 1, which equals len(s_diag)!
        # Dependencies:
        #   diag (i-1, j-1) is at h_prev2[i-1]
        #   up   (i-1, j)   is at h_prev1[i-1]
        #   left (i, j-1)   is at h_prev1[i]
        cand = np.maximum(0, h_prev2[i_lo - 1 : i_hi] + s_diag)
        cand = np.maximum(cand, h_prev1[i_lo - 1 : i_hi] - 2)
        cand = np.maximum(cand, h_prev1[i_lo : i_hi + 1] - 2)
        cur_max = int(cand.max())
        if cur_max > max_sc:
            max_sc = cur_max
        h_curr = np.zeros(la + 1, dtype=np.int32)
        h_curr[i_lo : i_hi + 1] = cand
        h_prev2 = h_prev1
        h_prev1 = h_curr
    return max_sc


def local_gap_align_fast(za: np.ndarray, zb: np.ndarray):
    """Exact same scoring as phase2e_subsequence_and_split_ledger_sweep.py, fast 2-pass."""
    la, lb = len(za), len(zb)
    best = None
    rare_a = (za >= 11) & ((za % 10) != 0)
    za_list = za.tolist()

    for orient, zb_cur in (("fwd", zb), ("rev", zb[::-1])):
        eq = za[:, None] == zb_cur[None, :]
        S_np = np.where(eq & rare_a[:, None], 5, np.where(eq, 2, -2)).astype(np.int32)

        # Fast vectorized pass: skip full traceback if score < 30 (cannot have 7 rare matches)
        # Note: 7 rare matches alone give at least 35 unless heavily penalized; threshold 25 matches Phase 2E
        fast_max = sw_max_score_antidiag(S_np)
        if fast_max < 25:
            continue
        if best is not None and fast_max <= best[0]:
            continue

        # Full traceback only for pairs reaching >= 25
        S = S_np.tolist()
        h_prev = [0] * (lb + 1)
        H_rows = [h_prev]
        T_rows = [None]
        max_score = 0
        max_i = 0
        max_j = 0
        for i in range(1, la + 1):
            s_row = S[i - 1]
            h_curr = [0] * (lb + 1)
            t_curr = bytearray(lb + 1)
            left_v = 0
            for j in range(1, lb + 1):
                d = h_prev[j - 1] + s_row[j - 1]
                u = h_prev[j] - 2
                l = left_v - 2
                v = 0
                tr = 0
                if d > v:
                    v = d
                    tr = 1
                if u > v:
                    v = u
                    tr = 2
                if l > v:
                    v = l
                    tr = 3
                h_curr[j] = v
                t_curr[j] = tr
                left_v = v
                if v > max_score:
                    max_score = v
                    max_i = i
                    max_j = j
            H_rows.append(h_curr)
            T_rows.append(t_curr)
            h_prev = h_curr

        if max_score < 25:
            continue

        # Traceback
        zb_list = zb_cur.tolist()
        i, j = max_i, max_j
        pa_vals, pb_vals, a_indices = [], [], []
        exact_all = exact_rare = n_diag = 0
        while i > 0 and j > 0 and H_rows[i][j] > 0:
            tr = T_rows[i][j]
            if tr == 1:
                va = za_list[i - 1]
                vb = zb_list[j - 1]
                pa_vals.append(va)
                pb_vals.append(vb)
                a_indices.append(i - 1)
                n_diag += 1
                if va == vb:
                    exact_all += 1
                    if va >= 11 and va % 10 != 0:
                        exact_rare += 1
                i -= 1
                j -= 1
            elif tr == 2:
                i -= 1
            else:
                j -= 1

        if n_diag < 8:
            continue
        r = pearson_r(np.array(pa_vals, dtype=float), np.array(pb_vals, dtype=float))
        cand = (
            max_score,
            exact_rare,
            exact_all,
            n_diag,
            100.0 * exact_all / n_diag,
            r,
            min(a_indices),
            max(a_indices),
        )
        if best is None or cand[0] > best[0]:
            best = cand
    return best


# Worker globals for ProcessPoolExecutor
_G_KIDS = None
_G_KNZ = None
_G_CAND_BASE = None


def _init_worker(kids, k_nz, cand_base):
    global _G_KIDS, _G_KNZ, _G_CAND_BASE
    _G_KIDS = kids
    _G_KNZ = k_nz
    _G_CAND_BASE = cand_base


def _run_one_replicate(rep_idx: int):
    rng = np.random.default_rng(BASE_SEED + rep_idx)
    # Permute every khipu's non-zero pendant sequence independently
    perm_nz = {}
    perm_rpos = {}
    for kid in _G_KIDS:
        arr = rng.permutation(_G_KNZ[kid])
        perm_nz[kid] = arr
        rp = defaultdict(list)
        for idx, v in enumerate(arr.tolist()):
            if v >= 11 and (v % 10) != 0:
                rp[v].append(idx)
        perm_rpos[kid] = dict(rp)

    # Exact Phase 2E band-clustering filter + Smith-Waterman
    n_band = 0
    max_sw_all = 0
    max_sw_filt = 0
    filt_hits = []

    for a, b, inter_vals in _G_CAND_BASE:
        rpa = perm_rpos[a]
        rpb = perm_rpos[b]
        lb = len(perm_nz[b])
        bins_f = Counter()
        bins_r = Counter()
        for v in inter_vals:
            pa = rpa[v]
            pb = rpb[v]
            if len(pa) * len(pb) > 40:
                continue
            for ia in pa:
                for ib in pb:
                    bins_f[(ia - ib) // 5] += 1
                    bins_r[(ia - (lb - 1 - ib)) // 5] += 1
        best_bin = max(
            (bins_f.most_common(1)[0][1] if bins_f else 0),
            (bins_r.most_common(1)[0][1] if bins_r else 0),
        )
        if best_bin < 7:
            continue
        n_band += 1
        za, zb = perm_nz[a], perm_nz[b]
        ma, mb = (a, b) if len(za) >= len(zb) else (b, a)
        res = local_gap_align_fast(perm_nz[ma], perm_nz[mb])
        if res is None:
            continue
        sw, ex_rare, ex_all, n_diag, ex_pct, r_val, a0, a1 = res
        if sw > max_sw_all:
            max_sw_all = sw
        if not math.isnan(r_val) and r_val >= 0.55 and ex_rare >= 7 and ex_pct >= 40.0:
            if sw > max_sw_filt:
                max_sw_filt = sw
            filt_hits.append((ma, mb, sw, a0, a1))

    # Count disjoint multi-source hubs among filtered hits
    by_m = defaultdict(list)
    for ma, mb, sw, a0, a1 in filt_hits:
        by_m[ma].append((mb, sw, a0, a1))
    n_hubs = 0
    for ma, lst in by_m.items():
        if len(lst) < 2:
            continue
        for i in range(len(lst)):
            _, _, a0, a1 = lst[i]
            for j in range(i + 1, len(lst)):
                _, _, b0, b1 = lst[j]
                ov = max(0, min(a1, b1) - max(a0, b0) + 1)
                if ov / max(1, min(a1 - a0 + 1, b1 - b0 + 1)) <= 0.20:
                    n_hubs += 1

    return {
        "replicate": rep_idx + 1,
        "n_band_cands": n_band,
        "max_sw_all": max_sw_all,
        "max_sw_filtered": max_sw_filt,
        "n_hits_filtered": len(filt_hits),
        "n_disjoint_hubs": n_hubs,
    }


def main():
    t0 = time.time()
    con = sqlite3.connect(str(OKR_DB))
    cur = con.cursor()
    cord_vals = decode_base10_cords(con)

    by_khipu_nz = defaultdict(list)
    for cid, kid, cord_ord in cur.execute(
        """
        SELECT CORD_ID, KHIPU_ID, CORD_ORDINAL
        FROM cord
        WHERE CORD_LEVEL = 1 AND COALESCE(CORD_CLASSIFICATION, '') != 'T'
        ORDER BY KHIPU_ID, CORD_ORDINAL, CORD_ID
        """
    ):
        v = cord_vals.get(int(cid), 0)
        if v > 0:
            by_khipu_nz[int(kid)].append(v)
    con.close()

    k_nz = {}
    k_rare = {}
    for kid, seq in by_khipu_nz.items():
        if len(seq) < 8 or len(seq) > 600:
            continue
        arr = np.array(seq, dtype=int)
        rc = Counter(int(x) for x in arr if x >= 11 and x % 10 != 0)
        if sum(rc.values()) >= 5:
            k_nz[kid] = arr
            k_rare[kid] = rc

    kids = sorted(k_nz.keys())
    # Permutation-invariant base candidate pairs
    cand_base = []
    for i in range(len(kids)):
        a = kids[i]
        ca = k_rare[a]
        na = sum(ca.values())
        for j in range(i + 1, len(kids)):
            b = kids[j]
            cb = k_rare[b]
            nb = sum(cb.values())
            inter = ca & cb
            n_dist = len(inter)
            if n_dist < 6:
                continue
            inter_sum = sum(inter.values())
            cont = inter_sum / min(na, nb)
            if cont >= 0.30 or n_dist >= 10:
                cand_base.append((a, b, tuple(inter.keys())))

    n_workers = max(1, min(8, (os.cpu_count() or 4)))
    print(
        f"Running N={N_REPS} full-corpus shuffled nulls across {len(kids)} khipus "
        f"({len(cand_base)} invariant rare-set pairs) on {n_workers} workers...",
        flush=True,
    )

    null_rows = []
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=n_workers,
        initializer=_init_worker,
        initargs=(kids, k_nz, cand_base),
    ) as ex:
        for res in ex.map(_run_one_replicate, range(N_REPS), chunksize=4):
            null_rows.append(res)
            if len(null_rows) % 50 == 0:
                print(f"  Completed {len(null_rows)}/{N_REPS} replicates ({time.time()-t0:.1f}s)...", flush=True)

    null_rows.sort(key=lambda x: x["replicate"])
    with open(RESULTS_DIR / "phase2e_familywise_null_500.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(null_rows[0].keys()))
        w.writeheader()
        w.writerows(null_rows)

    max_all = np.array([r["max_sw_all"] for r in null_rows])
    max_filt = np.array([r["max_sw_filtered"] for r in null_rows])
    n_hits = np.array([r["n_hits_filtered"] for r in null_rows])
    n_hubs = np.array([r["n_disjoint_hubs"] for r in null_rows])

    print(f"\n=== FAMILYWISE NULL SUMMARY (N = {N_REPS} shuffled corpora, elapsed {time.time()-t0:.1f}s) ===")
    print(
        f"  Max SW (unfiltered) : med={np.median(max_all):.1f}, p95={np.percentile(max_all,95):.1f}, "
        f"p99={np.percentile(max_all,99):.1f}, max={np.max(max_all)}"
    )
    print(
        f"  Max SW (filtered)   : med={np.median(max_filt):.1f}, p95={np.percentile(max_filt,95):.1f}, "
        f"p99={np.percentile(max_filt,99):.1f}, max={np.max(max_filt)}"
    )
    print(
        f"  False-positive pairs/corpus (filtered): mean={np.mean(n_hits):.3f}, "
        f"corpora with >=1 hit={int(np.sum(n_hits >= 1))}/{N_REPS} ({100*np.mean(n_hits>=1):.1f}%)"
    )
    print(
        f"  False-positive disjoint hubs/corpus   : {int(np.sum(n_hubs >= 1))}/{N_REPS} "
        f"(p_FWER < {1/(N_REPS+1):.4f})"
    )

    # Calibrate the 9 observed Phase 2E hits
    obs_path = RESULTS_DIR / "phase2e_unrestricted_subsequence_sweep.csv"
    pval_rows = []
    if obs_path.exists():
        print("\n=== FAMILYWISE P-VALUES FOR OBSERVED PHASE 2E HITS ===")
        with open(obs_path, encoding="utf-8") as f:
            for idx, r in enumerate(csv.DictReader(f), start=1):
                sw = int(r["sw_score"])
                ge_all = int(np.sum(max_all >= sw))
                ge_filt = int(np.sum(max_filt >= sw))
                p_all = (1 + ge_all) / (N_REPS + 1)
                p_filt = (1 + ge_filt) / (N_REPS + 1)
                print(
                    f"  #{idx:2d} | {r['master_okr']} <-> {r['query_okr']} | SW={sw:3d} | "
                    f"p_FWER(filtered)={p_filt:.4f} ({ge_filt}/{N_REPS}) | "
                    f"p_FWER(unfiltered)={p_all:.4f} ({ge_all}/{N_REPS})"
                )
                pval_rows.append(
                    {
                        "rank": idx,
                        "master_okr": r["master_okr"],
                        "query_okr": r["query_okr"],
                        "sw_score": sw,
                        "exact_rare": r["exact_rare"],
                        "exact_pct": r["exact_pct"],
                        "pearson_r": r["pearson_r"],
                        "null_ge_filtered": ge_filt,
                        "p_fwer_filtered": round(p_filt, 5),
                        "null_ge_unfiltered": ge_all,
                        "p_fwer_unfiltered": round(p_all, 5),
                    }
                )
        with open(RESULTS_DIR / "phase2e_familywise_pvalues.csv", "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(pval_rows[0].keys()))
            w.writeheader()
            w.writerows(pval_rows)


if __name__ == "__main__":
    main()
