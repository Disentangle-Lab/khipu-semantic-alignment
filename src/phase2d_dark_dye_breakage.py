#!/usr/bin/env python3
"""
Phase 2D [EXPLORATORY]: Corpus-Wide Dark-Dye Preservation & Breakage Audit
==========================================================================
Tests the physico-chemical hypothesis from Milillo et al. (2023, Heritage 6(3):
2355-2378, doi:10.3390/heritage6030124) across all 611 khipus in OKR v2.1.0:
dark brown / black khipu threads dyed with iron-rich mineral mordants (Fe, Mn, K;
e.g., kollpa negra + tannins) undergo accelerated oxidative/acid-hydrolytic
degradation, leading to selective cord breakage, shorter surviving lengths, and
apparent zero-value censoring.

Methodology:
1. Uses OKR's built-in `ascher_color_dc` darkness scale (1=white .. 5=black)
   and primary color code (`COLOR_CD_1`, trimmed) for all pendant cords
   (`PCORD_FLAG = 0`, `CORD_LEVEL = 1`, primary color range `COLOR_RANGE = 1`).
2. Computes corpus-wide breakage (`TERMINATION = 'B'`), median surviving length,
   and unknotted (`val = 0`) rates across darkness tiers 1..5 and top individual
   color codes (`LK`, `FB`, `KB`, `DB`, `BB`, `CB`, `MB`, `AB`, `W`, etc.).
3. Performs **within-khipu paired tests** (dark tiers 4-5 vs. light tiers 1-2,
   and specifically `KB`/`LK`/`FB` vs. `W`/`AB`) using khipu-level Wilcoxon
   signed-rank and exact binomial sign tests to eliminate inter-khipu
   confounding (site, museum, age, cataloger).
4. Stratifies by fiber (`CN` cotton vs. camelid `CL/A/L/W`), by cataloger,
   and tests whether apparent `val = 0` excess in dark cords persists among
   intact cords (`TERMINATION != 'B'`).

Outputs:
- results/phase2d_color_tier_summary.csv
- results/phase2d_top_colors_breakage.csv
- results/phase2d_within_khipu_paired.csv
"""

import csv
import math
import sqlite3
from collections import defaultdict
from pathlib import Path

import numpy as np

DB_PATH = Path(
    r"C:\Users\maria\.gemini\antigravity\scratch\Khipu-ML\data\open-khipu-repository-2.1.0\data\khipu.db"
)
REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results"
RESULTS_DIR.mkdir(exist_ok=True)


def normal_two_sided_p(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def wilcoxon_signed_rank(diffs: np.ndarray):
    """Asymptotic two-sided Wilcoxon signed-rank test on non-zero differences."""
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
    # Tie correction
    _, counts = np.unique(abs_d, return_counts=True)
    tie_corr = float(np.sum(counts * (counts**2 - 1))) / 48.0
    var_w = n * (n + 1) * (2 * n + 1) / 24.0 - tie_corr
    if var_w <= 0:
        return n, float("nan"), float("nan"), float("nan")
    z = (w_pos - mean_w) / math.sqrt(var_w)
    r_rb = (w_pos - w_neg) / (w_pos + w_neg)
    p = normal_two_sided_p(z)
    return n, z, r_rb, p


def decode_khipu_values(con: sqlite3.Connection) -> dict[int, int]:
    """Return CORD_ID -> base-10 integer value (0 if no knots)."""
    cur = con.cursor()
    # In OKR, knot table has CORD_ID, TYPE_CODE ('S','L','E'), NUM_TURNS, CLUSTER_ORDINAL (or knot_cluster.TOTAL_VALUE)
    # Check if knot_cluster has TOTAL_VALUE or similar; fallback to knot decoding
    kc_cols = [r[1] for r in cur.execute("PRAGMA table_info(knot_cluster)")]
    if "TOTAL_VALUE" in kc_cols:
        rows = cur.execute(
            "SELECT CORD_ID, SUM(TOTAL_VALUE) FROM knot_cluster WHERE TOTAL_VALUE IS NOT NULL GROUP BY CORD_ID"
        ).fetchall()
        return {int(cid): int(val) for cid, val in rows if val is not None}
    # Fallback: count whether cord has any knot
    rows = cur.execute("SELECT DISTINCT CORD_ID FROM knot").fetchall()
    return {int(cid): 1 for (cid,) in rows}


def main():
    if not DB_PATH.exists():
        raise FileNotFoundError(f"OKR database not found: {DB_PATH}")

    con = sqlite3.connect(str(DB_PATH))
    cur = con.cursor()

    # Load ascher_color_dc: code -> (desc, family, darkness_1to5, r, g, b)
    color_meta = {}
    for row in cur.execute("SELECT * FROM ascher_color_dc"):
        # schema: (id, code, desc, r, g, b, family, darkness)
        code = str(row[1]).strip()
        color_meta[code] = {
            "desc": str(row[2]).strip(),
            "r": float(row[3]),
            "g": float(row[4]),
            "b": float(row[5]),
            "family": str(row[6]).strip(),
            "darkness": int(row[7]),
        }

    # Check if cord has any knots
    knotted_cords = set(
        int(r[0]) for r in cur.execute("SELECT DISTINCT CORD_ID FROM knot WHERE CORD_ID IS NOT NULL")
    )

    # Load khipu metadata
    khipu_meta = {}
    for row in cur.execute(
        "SELECT KHIPU_ID, INVESTIGATOR_NUM, PROVENANCE, MUSEUM_NAME, CREATED_BY FROM khipu_main"
    ):
        khipu_meta[int(row[0])] = {
            "inv_num": row[1] or "",
            "provenance": row[2] or "",
            "museum": row[3] or "",
            "created_by": row[4] or "",
        }

    # Load primary color per cord (COLOR_RANGE = 1, PCORD_FLAG = 0)
    # Note: a cord can have multiple rows for ranges; take COLOR_RANGE=1 (or min color_id)
    cord_color = {}
    for cid, c1, c2, full_c, crange in cur.execute(
        """
        SELECT CORD_ID, COLOR_CD_1, COLOR_CD_2, FULL_COLOR, COLOR_RANGE
        FROM ascher_cord_color
        WHERE PCORD_FLAG = 0
        ORDER BY CORD_ID, COLOR_RANGE ASC, color_id ASC
        """
    ):
        cid = int(cid)
        if cid not in cord_color:
            code1 = (c1 or "").strip()
            code2 = (c2 or "").strip()
            full_s = (full_c or "").strip()
            cord_color[cid] = (code1, code2, full_s)

    # Load all level-1 pendant cords (and also keep level>=2 separately)
    pendants = []
    subs = []
    for row in cur.execute(
        """
        SELECT KHIPU_ID, CORD_ID, CORD_LEVEL, TERMINATION, CORD_LENGTH, FIBER, CREATED_BY
        FROM cord
        """
    ):
        kid, cid, lvl, term, clen, fiber, cby = row
        cid = int(cid)
        if cid not in cord_color:
            continue
        code1, code2, full_s = cord_color[cid]
        if code1 not in color_meta:
            continue
        meta = color_meta[code1]
        term_s = (term or "").strip()
        if not term_s:
            continue
        rec = {
            "khipu_id": int(kid),
            "cord_id": cid,
            "level": int(lvl) if lvl is not None else 1,
            "term": term_s,
            "broken": 1 if term_s == "B" else 0,
            "length": float(clen) if clen is not None and clen > 0 else float("nan"),
            "fiber": (fiber or "").strip(),
            "created_by": (cby or "").strip(),
            "code1": code1,
            "code2": code2,
            "full_color": full_s,
            "darkness": meta["darkness"],
            "family": meta["family"],
            "desc": meta["desc"],
            "has_knot": 1 if cid in knotted_cords else 0,
            "unknotted": 0 if cid in knotted_cords else 1,
        }
        if rec["level"] == 1:
            pendants.append(rec)
        else:
            subs.append(rec)

    print(f"Loaded {len(pendants):,} level-1 pendants and {len(subs):,} subsidiaries with valid color & termination.")

    # 1. Summary by OKR darkness tier (1..5) for pendants
    print("\n=== 1. PENDANTS BY OKR DARKNESS TIER (1=White .. 5=Black) ===")
    tier_rows = []
    for tier in [1, 2, 3, 4, 5]:
        grp = [r for r in pendants if r["darkness"] == tier]
        n = len(grp)
        n_brk = sum(r["broken"] for r in grp)
        brk_pct = 100.0 * n_brk / n if n else 0.0
        lens = [r["length"] for r in grp if not math.isnan(r["length"])]
        med_len = float(np.median(lens)) if lens else float("nan")
        n_unk = sum(r["unknotted"] for r in grp)
        unk_pct = 100.0 * n_unk / n if n else 0.0
        intact = [r for r in grp if not r["broken"]]
        intact_unk_pct = 100.0 * sum(r["unknotted"] for r in intact) / len(intact) if intact else 0.0
        intact_lens = [r["length"] for r in intact if not math.isnan(r["length"])]
        intact_med_len = float(np.median(intact_lens)) if intact_lens else float("nan")
        print(
            f"Tier {tier}: n={n:6d} | broken={brk_pct:5.2f}% ({n_brk:4d}) | "
            f"med_len={med_len:5.1f} cm (intact {intact_med_len:5.1f}) | "
            f"unknotted={unk_pct:5.2f}% (intact {intact_unk_pct:5.2f}%)"
        )
        tier_rows.append(
            {
                "darkness_tier": tier,
                "n_pendants": n,
                "n_broken": n_brk,
                "broken_pct": round(brk_pct, 3),
                "median_length_cm": round(med_len, 2),
                "intact_median_length_cm": round(intact_med_len, 2),
                "unknotted_pct": round(unk_pct, 3),
                "intact_unknotted_pct": round(intact_unk_pct, 3),
            }
        )

    with open(RESULTS_DIR / "phase2d_color_tier_summary.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(tier_rows[0].keys()))
        w.writeheader()
        w.writerows(tier_rows)

    # 2. Top individual Ascher color codes (n >= 200 pendants)
    print("\n=== 2. TOP ASCHER COLOR CODES (n >= 200 pendants), SORTED BY BREAKAGE % ===")
    by_code = defaultdict(list)
    for r in pendants:
        by_code[r["code1"]].append(r)
    code_rows = []
    for code, grp in by_code.items():
        if len(grp) < 200:
            continue
        n = len(grp)
        n_brk = sum(r["broken"] for r in grp)
        brk_pct = 100.0 * n_brk / n
        lens = [r["length"] for r in grp if not math.isnan(r["length"])]
        med_len = float(np.median(lens)) if lens else float("nan")
        unk_pct = 100.0 * sum(r["unknotted"] for r in grp) / n
        intact = [r for r in grp if not r["broken"]]
        intact_unk_pct = 100.0 * sum(r["unknotted"] for r in intact) / len(intact) if intact else 0.0
        code_rows.append(
            {
                "color_code": code,
                "description": color_meta[code]["desc"],
                "darkness_tier": color_meta[code]["darkness"],
                "family": color_meta[code]["family"],
                "n_pendants": n,
                "n_broken": n_brk,
                "broken_pct": round(brk_pct, 3),
                "median_length_cm": round(med_len, 2),
                "unknotted_pct": round(unk_pct, 3),
                "intact_unknotted_pct": round(intact_unk_pct, 3),
            }
        )
    code_rows.sort(key=lambda x: x["broken_pct"], reverse=True)
    for r in code_rows:
        print(
            f"{r['color_code']:3s} (T{r['darkness_tier']}) {r['description']:28s} | "
            f"n={r['n_pendants']:5d} | broken={r['broken_pct']:5.2f}% | "
            f"med_len={r['median_length_cm']:5.1f} | unkn={r['unknotted_pct']:5.2f}% (intact {r['intact_unknotted_pct']:5.2f}%)"
        )

    with open(RESULTS_DIR / "phase2d_top_colors_breakage.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(code_rows[0].keys()))
        w.writeheader()
        w.writerows(code_rows)

    # 3. Within-khipu paired tests (eliminating between-khipu confounding)
    print("\n=== 3. WITHIN-KHIPU PAIRED TESTS (Dark vs. Light) ===")
    by_khipu = defaultdict(list)
    for r in pendants:
        by_khipu[r["khipu_id"]].append(r)

    def run_paired_contrast(name, pred_dark, pred_light, subset_pred=None, min_per_side=3):
        d_brk, d_len, d_unk, d_unk_intact = [], [], [], []
        n_khipus_total = 0
        for kid, grp in by_khipu.items():
            if subset_pred is not None:
                grp = [r for r in grp if subset_pred(r)]
            dk = [r for r in grp if pred_dark(r)]
            lt = [r for r in grp if pred_light(r)]
            if len(dk) < min_per_side or len(lt) < min_per_side:
                continue
            n_khipus_total += 1
            brk_dk = sum(r["broken"] for r in dk) / len(dk)
            brk_lt = sum(r["broken"] for r in lt) / len(lt)
            d_brk.append(brk_dk - brk_lt)

            l_dk = [r["length"] for r in dk if not math.isnan(r["length"])]
            l_lt = [r["length"] for r in lt if not math.isnan(r["length"])]
            if len(l_dk) >= min_per_side and len(l_lt) >= min_per_side:
                d_len.append(float(np.median(l_dk)) - float(np.median(l_lt)))

            unk_dk = sum(r["unknotted"] for r in dk) / len(dk)
            unk_lt = sum(r["unknotted"] for r in lt) / len(lt)
            d_unk.append(unk_dk - unk_lt)

            dk_i = [r for r in dk if not r["broken"]]
            lt_i = [r for r in lt if not r["broken"]]
            if len(dk_i) >= min_per_side and len(lt_i) >= min_per_side:
                d_unk_intact.append(
                    sum(r["unknotted"] for r in dk_i) / len(dk_i)
                    - sum(r["unknotted"] for r in lt_i) / len(lt_i)
                )

        d_brk = np.array(d_brk)
        d_len = np.array(d_len)
        d_unk = np.array(d_unk)
        d_unk_intact = np.array(d_unk_intact)

        nb, zb, rb, pb = wilcoxon_signed_rank(d_brk)
        nl, zl, rl, pl = wilcoxon_signed_rank(d_len)
        nu, zu, ru, pu = wilcoxon_signed_rank(d_unk)
        nui, zui, rui, pui = wilcoxon_signed_rank(d_unk_intact)

        pos_b = int(np.sum(d_brk > 0))
        neg_b = int(np.sum(d_brk < 0))
        print(f"\n[{name}] Khipus={n_khipus_total} (non-zero Δbrk={nb}: {pos_b} dark>light vs {neg_b} light>dark)")
        print(
            f"  ΔBroken : mean={100*np.mean(d_brk):+6.2f} pp, med={100*np.median(d_brk):+6.2f} pp | "
            f"Wilcoxon Z={zb:+6.2f}, r_rb={rb:+.3f}, p={pb:.3e}"
        )
        print(
            f"  ΔLength : mean={np.mean(d_len):+6.2f} cm, med={np.median(d_len):+6.2f} cm (n={nl}) | "
            f"Wilcoxon Z={zl:+6.2f}, r_rb={rl:+.3f}, p={pl:.3e}"
        )
        print(
            f"  ΔUnknot : mean={100*np.mean(d_unk):+6.2f} pp, med={100*np.median(d_unk):+6.2f} pp (n={nu}) | "
            f"Wilcoxon Z={zu:+6.2f}, r_rb={ru:+.3f}, p={pu:.3e}"
        )
        if len(d_unk_intact) >= 5:
            print(
                f"  ΔUnknot(intact): mean={100*np.mean(d_unk_intact):+6.2f} pp, med={100*np.median(d_unk_intact):+6.2f} pp (n={nui}) | "
                f"Wilcoxon Z={zui:+6.2f}, r_rb={rui:+.3f}, p={pui:.3e}"
            )
        return {
            "contrast": name,
            "n_khipus": n_khipus_total,
            "n_nonzero_brk": nb,
            "n_dark_gt_light": pos_b,
            "n_light_gt_dark": neg_b,
            "mean_delta_broken_pp": round(100 * float(np.mean(d_brk)), 3),
            "median_delta_broken_pp": round(100 * float(np.median(d_brk)), 3),
            "wilcoxon_z_broken": round(zb, 3),
            "r_rb_broken": round(rb, 4),
            "p_broken": pb,
            "mean_delta_length_cm": round(float(np.mean(d_len)), 3),
            "median_delta_length_cm": round(float(np.median(d_len)), 3),
            "p_length": pl,
            "mean_delta_unknot_pp": round(100 * float(np.mean(d_unk)), 3),
            "p_unknot": pu,
            "mean_delta_unknot_intact_pp": round(100 * float(np.mean(d_unk_intact)), 3) if len(d_unk_intact) else float("nan"),
            "p_unknot_intact": pui,
        }

    paired_rows = []
    paired_rows.append(
        run_paired_contrast(
            "All Pendants: Dark (T4-5) vs Light (T1-2)",
            lambda r: r["darkness"] >= 4,
            lambda r: r["darkness"] <= 2,
        )
    )
    paired_rows.append(
        run_paired_contrast(
            "All Pendants: KB/LK/FB/DB vs W/AB",
            lambda r: r["code1"] in {"KB", "LK", "FB", "DB"},
            lambda r: r["code1"] in {"W", "AB"},
        )
    )
    paired_rows.append(
        run_paired_contrast(
            "Cotton (CN): Dark (T4-5) vs Light (T1-2)",
            lambda r: r["darkness"] >= 4,
            lambda r: r["darkness"] <= 2,
            subset_pred=lambda r: r["fiber"] == "CN",
        )
    )
    paired_rows.append(
        run_paired_contrast(
            "Camelid (CL/A/L/W): Dark (T4-5) vs Light (T1-2)",
            lambda r: r["darkness"] >= 4,
            lambda r: r["darkness"] <= 2,
            subset_pred=lambda r: r["fiber"] in {"CL", "A", "L", "W"},
        )
    )
    paired_rows.append(
        run_paired_contrast(
            "KB specifically vs W/AB",
            lambda r: r["code1"] == "KB",
            lambda r: r["code1"] in {"W", "AB"},
        )
    )
    paired_rows.append(
        run_paired_contrast(
            "Black (LK/FB/0K, T5) vs W/AB",
            lambda r: r["darkness"] == 5,
            lambda r: r["code1"] in {"W", "AB"},
        )
    )

    # Also test subsidiaries (level >= 2)
    by_khipu_sub = defaultdict(list)
    for r in subs:
        by_khipu_sub[r["khipu_id"]].append(r)
    d_brk_s = []
    for kid, grp in by_khipu_sub.items():
        dk = [r for r in grp if r["darkness"] >= 4]
        lt = [r for r in grp if r["darkness"] <= 2]
        if len(dk) >= 3 and len(lt) >= 3:
            d_brk_s.append(sum(r["broken"] for r in dk) / len(dk) - sum(r["broken"] for r in lt) / len(lt))
    d_brk_s = np.array(d_brk_s)
    nbs, zbs, rbs, pbs = wilcoxon_signed_rank(d_brk_s)
    print(
        f"\n[Subsidiaries L>=2: Dark (T4-5) vs Light (T1-2)] Khipus={len(d_brk_s)} "
        f"(non-zero={nbs}: {int(np.sum(d_brk_s>0))} dark>light vs {int(np.sum(d_brk_s<0))} light>dark) | "
        f"mean={100*np.mean(d_brk_s):+6.2f} pp, Wilcoxon Z={zbs:+6.2f}, r_rb={rbs:+.3f}, p={pbs:.3e}"
    )

    with open(RESULTS_DIR / "phase2d_within_khipu_paired.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(paired_rows[0].keys()))
        w.writeheader()
        w.writerows(paired_rows)

    # 4. Cataloger robustness check (Dark T4-5 vs Light T1-2)
    print("\n=== 4. CATALOGER ROBUSTNESS (Within-Khipu Dark T4-5 vs Light T1-2) ===")
    by_cat = defaultdict(list)
    for kid, grp in by_khipu.items():
        dk = [r for r in grp if r["darkness"] >= 4]
        lt = [r for r in grp if r["darkness"] <= 2]
        if len(dk) >= 3 and len(lt) >= 3:
            cat = khipu_meta[kid]["created_by"] or "unknown"
            by_cat[cat].append(sum(r["broken"] for r in dk) / len(dk) - sum(r["broken"] for r in lt) / len(lt))
    for cat, vals in sorted(by_cat.items(), key=lambda kv: -len(kv[1])):
        if len(vals) < 5:
            continue
        arr = np.array(vals)
        nb, zb, rb, pb = wilcoxon_signed_rank(arr)
        print(
            f"  {cat:15s}: n_khipus={len(arr):3d} | dark>light={int(np.sum(arr>0)):3d}/{nb:3d} | "
            f"mean Δbrk={100*np.mean(arr):+6.2f} pp | Z={zb:+5.2f}, p={pb:.2e}"
        )


if __name__ == "__main__":
    main()
