#!/usr/bin/env python3
"""
Phase 2F [EXPLORATORY]: Primary-Cord "Cocoon" & Subsidiary Attachment-Height Audit
==================================================================================
Tests the material-preservation hypothesis from FitzPatrick (2025, "Primary
Questions: A Survey of Inka-Style Khipu Primary Cords", BEARC) across all
subsidiary cords (`CORD_LEVEL = 2`) in OKR v2.1.0 with recorded `ATTACH_POS`
(distance from the primary cord along the parent pendant) and `TERMINATION`:

1. Corpus-wide stratification of subsidiary breakage (`TERMINATION = 'B'`),
   surviving length, knotting rate, and base-10 value across `ATTACH_POS` bins
   (proximal `0-2 cm`, `2-5 cm`, `5-10 cm`, distal `> 10 cm`) and relative
   attachment height (`ATTACH_POS / parent_length`).
2. Within-khipu paired tests (eliminating site, museum, age, and cataloger
   confounding):
   - Proximal (`ATTACH_POS <= 3.0 cm`) vs. Distal (`ATTACH_POS > 3.0 cm`),
     and within-khipu lower-half vs. upper-half `ATTACH_POS` split:
     * `ΔBroken` (breakage rate difference)
     * `ΔLength` (median surviving subsidiary length)
     * `ΔValue` (median non-zero subsidiary base-10 value — linking FitzPatrick's
       high-magnitude proximal zone to Phase 2A regularity `R5`)
     * `ΔKnotted` (fraction bearing knots)
3. Cataloger robustness check across all catalogers with >= 5 paired khipus.

Outputs:
- results/phase2f_attach_pos_bins.csv
- results/phase2f_within_khipu_cocoon_tests.csv
"""

import csv
import math
import sqlite3
from collections import defaultdict
from pathlib import Path

import numpy as np

OKR_DB = Path(
    r"C:\Users\maria\.gemini\antigravity\scratch\Khipu-ML\data\open-khipu-repository-2.1.0\data\khipu.db"
)
REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results"
RESULTS_DIR.mkdir(exist_ok=True)


def normal_two_sided_p(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def wilcoxon_signed_rank(diffs: np.ndarray):
    d = np.asarray(diffs, dtype=float)
    d = d[d != 0.0]
    n = len(d)
    if n < 5:
        return n, float("nan"), float("nan"), float("nan")
    abs_d = np.abs(d)
    order = np.argsort(abs_d)
    ranks = np.empty(n, dtype=float)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and abs_d[order[j + 1]] == abs_d[order[i]]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg_rank
        i = j + 1
    w_pos = float(np.sum(ranks[d > 0]))
    w_neg = float(np.sum(ranks[d < 0]))
    mean_w = n * (n + 1) / 4.0
    _, counts = np.unique(abs_d, return_counts=True)
    tie_corr = float(np.sum(counts * (counts**2 - 1))) / 48.0
    var_w = n * (n + 1) * (2 * n + 1) / 24.0 - tie_corr
    if var_w <= 0:
        return n, float("nan"), float("nan"), float("nan")
    z = (w_pos - mean_w) / math.sqrt(var_w)
    r_rb = (w_pos - w_neg) / (w_pos + w_neg)
    return n, z, r_rb, normal_two_sided_p(z)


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


def main():
    con = sqlite3.connect(str(OKR_DB))
    cur = con.cursor()
    cord_vals = decode_base10_cords(con)

    khipu_cat = {
        int(r[0]): (r[1] or "unknown").strip()
        for r in cur.execute("SELECT KHIPU_ID, CREATED_BY FROM khipu_main")
    }
    # Parent cord lengths & termination
    parent_info = {}
    for cid, clen, term in cur.execute("SELECT CORD_ID, CORD_LENGTH, TERMINATION FROM cord WHERE CORD_LEVEL = 1"):
        parent_info[int(cid)] = (
            float(clen) if clen is not None and clen > 0 else float("nan"),
            (term or "").strip(),
        )

    subs = []
    for row in cur.execute(
        """
        SELECT KHIPU_ID, CORD_ID, PENDANT_FROM, ATTACH_POS, TERMINATION, CORD_LENGTH
        FROM cord
        WHERE CORD_LEVEL = 2 AND ATTACH_POS IS NOT NULL
        """
    ):
        kid, cid, pfrom, ap, term, clen = row
        term_s = (term or "").strip()
        if not term_s:
            continue
        ap_f = float(ap)
        if ap_f < 0 or ap_f > 150:
            continue
        cid = int(cid)
        plen, pterm = parent_info.get(int(pfrom) if pfrom is not None else -1, (float("nan"), ""))
        rel_pos = ap_f / plen if (not math.isnan(plen) and plen > 0 and ap_f <= plen) else float("nan")
        val = cord_vals.get(cid, 0)
        subs.append(
            {
                "khipu_id": int(kid),
                "cord_id": cid,
                "attach_pos": ap_f,
                "rel_pos": rel_pos,
                "broken": 1 if term_s == "B" else 0,
                "parent_broken": 1 if pterm == "B" else 0,
                "length": float(clen) if clen is not None and clen > 0 else float("nan"),
                "val": val,
                "knotted": 1 if val > 0 else 0,
            }
        )

    aps = np.array([r["attach_pos"] for r in subs])
    print(
        f"Loaded {len(subs):,} level-2 subsidiaries with valid ATTACH_POS & TERMINATION across "
        f"{len(set(r['khipu_id'] for r in subs))} khipus."
    )
    print(
        f"ATTACH_POS quantiles (cm): p10={np.percentile(aps,10):.1f}, p25={np.percentile(aps,25):.1f}, "
        f"med={np.median(aps):.1f}, p75={np.percentile(aps,75):.1f}, p90={np.percentile(aps,90):.1f}"
    )

    # 1. Corpus-wide bins by ATTACH_POS
    print("\n=== 1. LEVEL-2 SUBSIDIARIES BY ATTACH_POS BIN ===")
    bins = [
        ("0.0-1.0 cm (very proximal)", lambda x: x <= 1.0),
        ("1.0-3.0 cm (proximal)", lambda x: 1.0 < x <= 3.0),
        ("3.0-6.0 cm (upper-mid)", lambda x: 3.0 < x <= 6.0),
        ("6.0-10.0 cm (mid)", lambda x: 6.0 < x <= 10.0),
        (">10.0 cm (distal)", lambda x: x > 10.0),
    ]
    bin_rows = []
    for label, pred in bins:
        grp = [r for r in subs if pred(r["attach_pos"])]
        n = len(grp)
        brk_pct = 100.0 * sum(r["broken"] for r in grp) / n if n else 0.0
        kn_pct = 100.0 * sum(r["knotted"] for r in grp) / n if n else 0.0
        lens = [r["length"] for r in grp if not math.isnan(r["length"])]
        med_len = float(np.median(lens)) if lens else float("nan")
        nz_vals = [r["val"] for r in grp if r["val"] > 0]
        med_val = float(np.median(nz_vals)) if nz_vals else float("nan")
        intact = [r for r in grp if not r["broken"]]
        intact_kn_pct = 100.0 * sum(r["knotted"] for r in intact) / len(intact) if intact else 0.0
        print(
            f"  {label:28s} | n={n:5d} | broken={brk_pct:5.2f}% | med_len={med_len:5.1f} cm | "
            f"knotted={kn_pct:5.2f}% (intact {intact_kn_pct:5.2f}%) | med_nz_val={med_val:5.1f}"
        )
        bin_rows.append(
            {
                "attach_pos_bin": label,
                "n_subs": n,
                "broken_pct": round(brk_pct, 3),
                "median_length_cm": round(med_len, 2),
                "knotted_pct": round(kn_pct, 3),
                "intact_knotted_pct": round(intact_kn_pct, 3),
                "median_nonzero_val": round(med_val, 2),
            }
        )

    with open(RESULTS_DIR / "phase2f_attach_pos_bins.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(bin_rows[0].keys()))
        w.writeheader()
        w.writerows(bin_rows)

    # 2. Within-khipu paired tests
    by_khipu = defaultdict(list)
    for r in subs:
        by_khipu[r["khipu_id"]].append(r)

    def run_paired(name, split_fn, subset_pred=None, min_per_side=3):
        d_brk, d_len, d_kn, d_val = [], [], [], []
        n_k = 0
        for kid, grp in by_khipu.items():
            if subset_pred is not None:
                grp = [r for r in grp if subset_pred(r)]
            prox, dist = split_fn(grp)
            if len(prox) < min_per_side or len(dist) < min_per_side:
                continue
            n_k += 1
            d_brk.append(sum(r["broken"] for r in prox) / len(prox) - sum(r["broken"] for r in dist) / len(dist))
            d_kn.append(sum(r["knotted"] for r in prox) / len(prox) - sum(r["knotted"] for r in dist) / len(dist))
            lp = [r["length"] for r in prox if not math.isnan(r["length"])]
            ld = [r["length"] for r in dist if not math.isnan(r["length"])]
            if len(lp) >= min_per_side and len(ld) >= min_per_side:
                d_len.append(float(np.median(lp)) - float(np.median(ld)))
            vp = [r["val"] for r in prox if r["val"] > 0]
            vd = [r["val"] for r in dist if r["val"] > 0]
            if len(vp) >= min_per_side and len(vd) >= min_per_side:
                d_val.append(float(np.median(vp)) - float(np.median(vd)))

        d_brk, d_len, d_kn, d_val = map(np.array, (d_brk, d_len, d_kn, d_val))
        nb, zb, rb, pb = wilcoxon_signed_rank(d_brk)
        nl, zl, rl, pl = wilcoxon_signed_rank(d_len)
        nk, zk, rk, pk = wilcoxon_signed_rank(d_kn)
        nv, zv, rv, pv = wilcoxon_signed_rank(d_val)

        print(
            f"\n[{name}] Khipus={n_k} (non-zero Δbrk={nb}: {int(np.sum(d_brk<0))} prox<dist vs {int(np.sum(d_brk>0))} prox>dist)"
        )
        print(
            f"  ΔBroken (prox-dist): mean={100*np.mean(d_brk):+6.2f} pp, med={100*np.median(d_brk):+6.2f} pp | "
            f"Z={zb:+6.2f}, r_rb={rb:+.3f}, p={pb:.3e}"
        )
        print(
            f"  ΔLength (prox-dist): mean={np.mean(d_len):+6.2f} cm, med={np.median(d_len):+6.2f} cm (n={nl}) | "
            f"Z={zl:+6.2f}, r_rb={rl:+.3f}, p={pl:.3e}"
        )
        print(
            f"  ΔKnotted(prox-dist): mean={100*np.mean(d_kn):+6.2f} pp, med={100*np.median(d_kn):+6.2f} pp (n={nk}) | "
            f"Z={zk:+6.2f}, r_rb={rk:+.3f}, p={pk:.3e}"
        )
        if len(d_val) >= 5:
            print(
                f"  ΔMedVal (prox-dist): mean={np.mean(d_val):+6.2f}, med={np.median(d_val):+6.2f} (n={nv}) | "
                f"Z={zv:+6.2f}, r_rb={rv:+.3f}, p={pv:.3e}"
            )
        return {
            "contrast": name,
            "n_khipus": n_k,
            "n_nonzero_brk": nb,
            "n_prox_less_broken": int(np.sum(d_brk < 0)),
            "n_prox_more_broken": int(np.sum(d_brk > 0)),
            "mean_delta_broken_pp": round(100 * float(np.mean(d_brk)), 3),
            "median_delta_broken_pp": round(100 * float(np.median(d_brk)), 3),
            "wilcoxon_z_broken": round(zb, 3),
            "r_rb_broken": round(rb, 4),
            "p_broken": pb,
            "mean_delta_length_cm": round(float(np.mean(d_len)), 3),
            "p_length": pl,
            "mean_delta_knotted_pp": round(100 * float(np.mean(d_kn)), 3),
            "p_knotted": pk,
            "mean_delta_nz_val": round(float(np.mean(d_val)), 3) if len(d_val) else float("nan"),
            "median_delta_nz_val": round(float(np.median(d_val)), 3) if len(d_val) else float("nan"),
            "p_nz_val": pv,
        }

    print("\n=== 2. WITHIN-KHIPU PAIRED TESTS (Proximal vs. Distal Subsidiaries) ===")
    test_rows = []
    test_rows.append(
        run_paired(
            "Fixed threshold: Proximal (<=3 cm) vs Distal (>3 cm)",
            lambda g: ([r for r in g if r["attach_pos"] <= 3.0], [r for r in g if r["attach_pos"] > 3.0]),
        )
    )
    test_rows.append(
        run_paired(
            "Strict cocoon: Very Proximal (<=2 cm) vs Distal (>6 cm)",
            lambda g: ([r for r in g if r["attach_pos"] <= 2.0], [r for r in g if r["attach_pos"] > 6.0]),
        )
    )
    test_rows.append(
        run_paired(
            "Relative height: Proximal (<=15% parent len) vs Distal (>15%)",
            lambda g: (
                [r for r in g if not math.isnan(r["rel_pos"]) and r["rel_pos"] <= 0.15],
                [r for r in g if not math.isnan(r["rel_pos"]) and r["rel_pos"] > 0.15],
            ),
        )
    )
    test_rows.append(
        run_paired(
            "Intact parents only: Proximal (<=3 cm) vs Distal (>3 cm)",
            lambda g: ([r for r in g if r["attach_pos"] <= 3.0], [r for r in g if r["attach_pos"] > 3.0]),
            subset_pred=lambda r: r["parent_broken"] == 0,
        )
    )

    with open(RESULTS_DIR / "phase2f_within_khipu_cocoon_tests.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(test_rows[0].keys()))
        w.writeheader()
        w.writerows(test_rows)

    # 3. Cataloger robustness for <=3 cm vs >3 cm
    print("\n=== 3. CATALOGER ROBUSTNESS (Proximal <=3 cm vs Distal >3 cm) ===")
    by_cat = defaultdict(list)
    for kid, grp in by_khipu.items():
        prox = [r for r in grp if r["attach_pos"] <= 3.0]
        dist = [r for r in grp if r["attach_pos"] > 3.0]
        if len(prox) >= 3 and len(dist) >= 3:
            by_cat[khipu_cat[kid]].append(
                (
                    sum(r["broken"] for r in prox) / len(prox) - sum(r["broken"] for r in dist) / len(dist),
                    sum(r["knotted"] for r in prox) / len(prox) - sum(r["knotted"] for r in dist) / len(dist),
                )
            )
    for cat, vals in sorted(by_cat.items(), key=lambda kv: -len(kv[1])):
        if len(vals) < 5:
            continue
        db = np.array([v[0] for v in vals])
        dk = np.array([v[1] for v in vals])
        nb, zb, _, pb = wilcoxon_signed_rank(db)
        nk, zk, _, pk = wilcoxon_signed_rank(dk)
        print(
            f"  {cat:15s}: n_khipus={len(db):3d} | Δbrk={100*np.mean(db):+6.2f} pp (Z={zb:+5.2f}, p={pb:.2e}) | "
            f"Δknotted={100*np.mean(dk):+6.2f} pp (Z={zk:+5.2f}, p={pk:.2e})"
        )


if __name__ == "__main__":
    main()
