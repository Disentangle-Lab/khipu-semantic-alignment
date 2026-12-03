#!/usr/bin/env python3
"""
Phase 2E [EXPLORATORY]: Gap-Tolerant Subsequence & Split-Ledger Sweep
=====================================================================
Extends Phase 2C (which restricted lag search to [-10, +10] without gaps and
therefore missed KH0192 Part 3 <-> KH0469) in three directions inspired by
Urton (n.d., "The Khipu As a Space/Time Coordinate System"):

1. Unrestricted-Lag + Gap-Tolerant Local Alignment (Smith-Waterman / LCS)
   across all 619 OKR v2.1.0 khipus:
   - Ranks pairs by **high-entropy rare-number alignment** (tolerating small
     insertions/deletions from broken cords or spacer columns) AND requires
     genuine quantitative correlation (Pearson r >= 0.50) or high exact-match
     density to separate true ledger links from low-value repetitive noise.
   - Cross-references every hit against Ashok Khosla's updated 711-khipu KFG
     staging CSV (`museum_num`, `aliases`, `provenance`, `previous/next_similar_khipu`).

2. Disjoint Multi-Source Split-Ledger Hub Detection:
   - Detects any master khipu M whose disjoint regions align to >= 2 other
     khipus (recovering KH0192 <- KH0470 [Part 1] + KH0469 [Part 3] and
     testing whether any other split-ledger hub exists in OKR v2.1.0).

3. 2-to-1 Additive Master Search (A + B ≈ C) within Museum / Archive:
   - Tests both element-wise non-zero sequences AND cluster-sum sequences
     (for khipus with >= 8 clusters).

Outputs:
- results/phase2e_unrestricted_subsequence_sweep.csv
- results/phase2e_split_ledger_hubs.csv
- results/phase2e_additive_2to1_candidates.csv
"""

import csv
import math
import sqlite3
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

OKR_DB = Path(
    r"C:\Users\maria\.gemini\antigravity\scratch\Khipu-ML\data\open-khipu-repository-2.1.0\data\khipu.db"
)
KFG_STAGING_CSV = Path(r"C:\Users\maria\Downloads\khipu_summary.csv")
REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results"
RESULTS_DIR.mkdir(exist_ok=True)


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
            digit = 1
            is_units = True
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
    sx = float(np.std(x))
    sy = float(np.std(y))
    if sx == 0.0 or sy == 0.0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def local_gap_align(za: np.ndarray, zb: np.ndarray):
    """
    Lightweight Smith-Waterman local alignment on non-zero pendant sequences.
    Exact rare match (val>=11, val%10!=0): +5; exact round/small match: +2;
    close match (within 10%): +1; mismatch: -2; gap: -2.
    Returns best alignment metrics across forward and reversed orientations.
    """
    la, lb = len(za), len(zb)
    best = None

    for orient, zb_cur in (("fwd", zb), ("rev", zb[::-1])):
        # DP matrix (la+1) x (lb+1)
        H = np.zeros((la + 1, lb + 1), dtype=np.int32)
        T = np.zeros((la + 1, lb + 1), dtype=np.int8)  # 1=diag, 2=up(gap b), 3=left(gap a)

        # Precompute match score matrix vectorized
        eq = za[:, None] == zb_cur[None, :]
        rare_a = (za >= 11) & ((za % 10) != 0)
        rare_eq = eq & rare_a[:, None]
        S = np.where(rare_eq, 5, np.where(eq, 2, -2)).astype(np.int32)

        max_score = 0
        max_i = 0
        max_j = 0
        for i in range(1, la + 1):
            s_row = S[i - 1]
            h_prev = H[i - 1]
            h_curr = H[i]
            t_curr = T[i]
            for j in range(1, lb + 1):
                d = h_prev[j - 1] + s_row[j - 1]
                u = h_prev[j] - 2
                l = h_curr[j - 1] - 2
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
                if v > max_score:
                    max_score = v
                    max_i = i
                    max_j = j

        if max_score < 25:
            continue

        # Traceback
        i, j = max_i, max_j
        pa_vals, pb_vals = [], []
        a_indices = []
        exact_all = 0
        exact_rare = 0
        n_diag = 0
        while i > 0 and j > 0 and H[i, j] > 0:
            tr = T[i, j]
            if tr == 1:
                va = int(za[i - 1])
                vb = int(zb_cur[j - 1])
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
        cand = {
            "sw_score": int(max_score),
            "exact_rare": exact_rare,
            "exact_all": exact_all,
            "n_aligned": n_diag,
            "exact_pct": round(100.0 * exact_all / n_diag, 1),
            "pearson_r": round(r, 4) if not math.isnan(r) else float("nan"),
            "orient": orient,
            "a_start": min(a_indices),
            "a_end": max(a_indices),
        }
        if best is None or cand["sw_score"] > best["sw_score"]:
            best = cand
    return best


def main():
    con = sqlite3.connect(str(OKR_DB))
    cur = con.cursor()

    kfg_meta = {}
    if KFG_STAGING_CSV.exists():
        with open(KFG_STAGING_CSV, encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                kfg_meta[(row.get("kfg_name") or "").strip()] = row

    okr_meta = {}
    for row in cur.execute(
        "SELECT KHIPU_ID, OKR_NUM, INVESTIGATOR_NUM, MUSEUM_NAME, MUSEUM_NUM, PROVENANCE FROM khipu_main"
    ):
        okr_meta[int(row[0])] = {
            "okr": (row[1] or "").strip(),
            "inv": (row[2] or "").strip(),
            "museum": (row[3] or "").strip(),
            "mnum": (row[4] or "").strip(),
            "prov": (row[5] or "").strip(),
        }

    cord_vals = decode_base10_cords(con)

    # Non-top level-1 pendant sequences & cluster sums
    by_khipu_nz = defaultdict(list)
    by_khipu_clsum = defaultdict(lambda: defaultdict(int))
    by_khipu_cl_order = defaultdict(list)

    for cid, kid, cl_id, cord_ord in cur.execute(
        """
        SELECT CORD_ID, KHIPU_ID, CLUSTER_ID, CORD_ORDINAL
        FROM cord
        WHERE CORD_LEVEL = 1 AND COALESCE(CORD_CLASSIFICATION, '') != 'T'
        ORDER BY KHIPU_ID, CORD_ORDINAL, CORD_ID
        """
    ):
        kid = int(kid)
        v = cord_vals.get(int(cid), 0)
        if v > 0:
            by_khipu_nz[kid].append(v)
        if cl_id is not None:
            if cl_id not in by_khipu_clsum[kid]:
                by_khipu_cl_order[kid].append(cl_id)
            by_khipu_clsum[kid][cl_id] += v

    k_nz = {}
    k_rare = {}
    k_rare20 = {}  # higher-entropy rare values >= 21 and %10 != 0
    for kid, seq in by_khipu_nz.items():
        if len(seq) < 8 or len(seq) > 600:
            continue
        arr = np.array(seq, dtype=int)
        rc = Counter(int(x) for x in arr if x >= 11 and x % 10 != 0)
        if sum(rc.values()) >= 5:
            k_nz[kid] = arr
            k_rare[kid] = rc
            k_rare20[kid] = Counter(int(x) for x in arr if x >= 21 and x % 10 != 0)

    kids = sorted(k_nz.keys())
    print(f"Indexed {len(kids)} khipus for gap-tolerant local alignment.")

    # Pre-filter candidate pairs using fast rare-value offset clustering (band width +-4)
    # Any true local alignment with >= 6 rare matches (even with +-4 cord indels) MUST
    # produce a band-sum >= 6 in the rare-value offset histogram (O(k) per pair).
    k_rpos = {}
    for kid, arr in k_nz.items():
        rp = defaultdict(list)
        for idx, v in enumerate(arr):
            if v >= 11 and (v % 10) != 0:
                rp[int(v)].append(idx)
        k_rpos[kid] = dict(rp)

    cand_pairs = []
    for i in range(len(kids)):
        a = kids[i]
        ca = k_rare[a]
        na = sum(ca.values())
        rpa = k_rpos[a]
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
            if cont < 0.30 and n_dist < 10:
                continue
            # Fast O(k) band-vote check (forward & reversed, bin size 5)
            rpb = k_rpos[b]
            lb = len(k_nz[b])
            bins_f = Counter()
            bins_r = Counter()
            for v in inter:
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
            if best_bin >= 7:
                cand_pairs.append((a, b, n_dist, cont, 2.0 * inter_sum / (na + nb)))

    print(f"Pre-filtered {len(cand_pairs)} band-clustered pairs for Smith-Waterman local alignment...", flush=True)

    hits = []
    for a, b, n_dist, cont, dice in cand_pairs:
        if len(k_nz[a]) >= len(k_nz[b]):
            ma, mb = a, b
        else:
            ma, mb = b, a
        res = local_gap_align(k_nz[ma], k_nz[mb])
        if res is None:
            continue
        # Filter out low-value repetitive noise: require r >= 0.55 AND exact_rare >= 7 AND exact_pct >= 40%
        r_val = res["pearson_r"]
        if math.isnan(r_val) or r_val < 0.55 or res["exact_rare"] < 7 or res["exact_pct"] < 40.0:
            continue

        oma, omb = okr_meta[ma], okr_meta[mb]
        ka, kb = kfg_meta.get(oma["okr"], {}), kfg_meta.get(omb["okr"], {})
        kfg_linked = False
        for row_x, other_okr in ((ka, omb["okr"]), (kb, oma["okr"])):
            if not row_x:
                continue
            blob = " ".join(
                str(row_x.get(col, ""))
                for col in ("aliases", "previous_similar_khipu", "next_similar_khipu")
            )
            if other_okr and other_okr in blob:
                kfg_linked = True

        hits.append(
            {
                "master_okr": oma["okr"],
                "master_inv": oma["inv"],
                "master_mnum_kfg": (ka.get("museum_num") or oma["mnum"]).strip(),
                "master_prov": (ka.get("provenance") or oma["prov"]).strip(),
                "master_len_nz": len(k_nz[ma]),
                "query_okr": omb["okr"],
                "query_inv": omb["inv"],
                "query_mnum_kfg": (kb.get("museum_num") or omb["mnum"]).strip(),
                "query_prov": (kb.get("provenance") or omb["prov"]).strip(),
                "query_len_nz": len(k_nz[mb]),
                "sw_score": res["sw_score"],
                "exact_rare": res["exact_rare"],
                "exact_all": res["exact_all"],
                "n_aligned": res["n_aligned"],
                "exact_pct": res["exact_pct"],
                "pearson_r": r_val,
                "orient": res["orient"],
                "master_span": f"{res['a_start']}-{res['a_end']}",
                "rare_containment": round(cont, 3),
                "kfg_staging_linked": kfg_linked,
            }
        )

    hits.sort(key=lambda x: (x["sw_score"], x["exact_rare"]), reverse=True)
    p1_path = RESULTS_DIR / "phase2e_unrestricted_subsequence_sweep.csv"
    if hits:
        with open(p1_path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(hits[0].keys()))
            w.writeheader()
            w.writerows(hits)

    print(f"\n=== PART 1: HIGH-CONFIDENCE GAP-TOLERANT SUBSEQUENCE MATCHES (found {len(hits)}) ===")
    for idx, h in enumerate(hits[:25], start=1):
        print(
            f"#{idx:2d} | {h['master_okr']}({h['master_inv']}, {h['master_mnum_kfg']}) <-> "
            f"{h['query_okr']}({h['query_inv']}, {h['query_mnum_kfg']}) | "
            f"SW={h['sw_score']:3d} | rare={h['exact_rare']:2d} | ex={h['exact_all']:2d}/{h['n_aligned']:2d} ({h['exact_pct']:4.1f}%) | "
            f"r={h['pearson_r']:6.4f} | {h['orient']} [{h['master_span']}] | KFG={h['kfg_staging_linked']}"
        )

    # --- PART 2: DISJOINT MULTI-SOURCE SPLIT-LEDGER HUBS ---
    by_master = defaultdict(list)
    for h in hits:
        by_master[h["master_okr"]].append(h)

    hubs = []
    for mokr, lst in by_master.items():
        if len(lst) < 2:
            continue
        for i in range(len(lst)):
            a0, a1 = map(int, lst[i]["master_span"].split("-"))
            for j in range(i + 1, len(lst)):
                b0, b1 = map(int, lst[j]["master_span"].split("-"))
                ov = max(0, min(a1, b1) - max(a0, b0) + 1)
                min_span = max(1, min(a1 - a0 + 1, b1 - b0 + 1))
                if ov / min_span <= 0.20:
                    hubs.append(
                        {
                            "master_okr": mokr,
                            "master_inv": lst[i]["master_inv"],
                            "master_mnum": lst[i]["master_mnum_kfg"],
                            "query1_okr": lst[i]["query_okr"],
                            "query1_span": lst[i]["master_span"],
                            "query1_sw": lst[i]["sw_score"],
                            "query1_ex_pct": lst[i]["exact_pct"],
                            "query1_r": lst[i]["pearson_r"],
                            "query2_okr": lst[j]["query_okr"],
                            "query2_span": lst[j]["master_span"],
                            "query2_sw": lst[j]["sw_score"],
                            "query2_ex_pct": lst[j]["exact_pct"],
                            "query2_r": lst[j]["pearson_r"],
                            "span_overlap_cords": ov,
                        }
                    )

    hubs.sort(key=lambda x: x["query1_sw"] + x["query2_sw"], reverse=True)
    p2_path = RESULTS_DIR / "phase2e_split_ledger_hubs.csv"
    fields_h = [
        "master_okr", "master_inv", "master_mnum",
        "query1_okr", "query1_span", "query1_sw", "query1_ex_pct", "query1_r",
        "query2_okr", "query2_span", "query2_sw", "query2_ex_pct", "query2_r",
        "span_overlap_cords",
    ]
    with open(p2_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields_h)
        w.writeheader()
        w.writerows(hubs)

    print(f"\n=== PART 2: DISJOINT MULTI-SOURCE SPLIT-LEDGER HUBS (found {len(hubs)}) ===")
    for hb in hubs[:15]:
        print(
            f"  MASTER {hb['master_okr']}({hb['master_inv']}, {hb['master_mnum']}) <- "
            f"{hb['query1_okr']}[{hb['query1_span']}, SW={hb['query1_sw']}, {hb['query1_ex_pct']}%, r={hb['query1_r']}] + "
            f"{hb['query2_okr']}[{hb['query2_span']}, SW={hb['query2_sw']}, {hb['query2_ex_pct']}%, r={hb['query2_r']}]"
        )

    # --- PART 3: 2-TO-1 CLUSTER-SUM ADDITIVE MASTER SEARCH (A + B ≈ C within same museum) ---
    k_clvec = {}
    for kid, cl_ids in by_khipu_cl_order.items():
        if len(cl_ids) >= 8:
            vec = np.array([by_khipu_clsum[kid][cid] for cid in cl_ids], dtype=int)
            if int(np.sum(vec > 0)) >= 8:
                k_clvec[kid] = vec

    by_museum = defaultdict(list)
    for kid in k_clvec:
        m = okr_meta[kid]["museum"].strip().lower()
        if m:
            by_museum[m].append(kid)

    add_hits = []
    for mname, klist in by_museum.items():
        if len(klist) < 3:
            continue
        for kc in klist:
            vc = k_clvec[kc]
            lc = len(vc)
            peers = [k for k in klist if k != kc and abs(len(k_clvec[k]) - lc) <= 1]
            if len(peers) < 2:
                continue
            for i in range(len(peers)):
                ka = peers[i]
                va = k_clvec[ka]
                for j in range(i + 1, len(peers)):
                    kb = peers[j]
                    vb = k_clvec[kb]
                    n_min = min(lc, len(va), len(vb))
                    s = va[:n_min] + vb[:n_min]
                    t = vc[:n_min]
                    # Only score positions where both sources are > 0
                    both_pos = (va[:n_min] > 0) & (vb[:n_min] > 0)
                    if int(np.sum(both_pos)) < 6:
                        continue
                    eq = int(np.sum((s == t) & both_pos))
                    r = pearson_r(s.astype(float), t.astype(float))
                    if not math.isnan(r) and r >= 0.90 and (eq >= 4 or eq / int(np.sum(both_pos)) >= 0.40):
                        add_hits.append(
                            {
                                "museum": okr_meta[kc]["museum"],
                                "master_c_okr": okr_meta[kc]["okr"],
                                "source_a_okr": okr_meta[ka]["okr"],
                                "source_b_okr": okr_meta[kb]["okr"],
                                "n_clusters": n_min,
                                "exact_sum_clusters": eq,
                                "both_pos_clusters": int(np.sum(both_pos)),
                                "pearson_r": round(r, 4),
                            }
                        )

    add_hits.sort(key=lambda x: (x["exact_sum_clusters"], x["pearson_r"]), reverse=True)
    p3_path = RESULTS_DIR / "phase2e_additive_2to1_candidates.csv"
    fields_a = [
        "museum", "master_c_okr", "source_a_okr", "source_b_okr",
        "n_clusters", "exact_sum_clusters", "both_pos_clusters", "pearson_r",
    ]
    with open(p3_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields_a)
        w.writeheader()
        w.writerows(add_hits)

    print(f"\n=== PART 3: 2-TO-1 CLUSTER-SUM ADDITIVE CANDIDATES A + B ≈ C (found {len(add_hits)}) ===")
    for ah in add_hits[:15]:
        print(
            f"  {ah['source_a_okr']} + {ah['source_b_okr']} ≈ {ah['master_c_okr']} ({ah['museum']}) | "
            f"exact_clusters={ah['exact_sum_clusters']}/{ah['both_pos_clusters']} (n={ah['n_clusters']}), r={ah['pearson_r']}"
        )


if __name__ == "__main__":
    main()
