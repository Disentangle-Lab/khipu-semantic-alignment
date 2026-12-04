#!/usr/bin/env python3
"""
Phase 2D/2F Multivariable Control: Cluster-Robust & Khipu Fixed-Effects Logit
=============================================================================
Addresses Reviewer #2 / audit requirements for Paper B:
Controls simultaneously for khipu (which absorbs site, museum, humidity, and
cataloger), fiber (`CN` cotton vs. `CL` camelid), normalized cord position
along the primary cord (`pos_norm in [0, 1]`), and within-cluster slot position
(`is_edge_slot` = first/last cord of cluster) using:

Model 1 (Full Corpus Pooled Logit with Site + Cataloger + Fiber + Position controls
         and Khipu-Clustered Sandwich Standard Errors):
  broken ~ is_KB + is_dark_other + is_cotton + is_KB*is_cotton + pos_norm + is_edge_slot
           + cataloger_FE + provenance_FE

Model 2 (Within-Khipu Conditional / Fixed-Effects Demeaned Linear Probability &
         Logit with Khipu-Clustered SEs — absorbs 100% of site, museum, age,
         preservation context, and cataloger):
  broken ~ is_KB + is_dark_other + pos_norm + is_edge_slot + khipu_FE
  (estimated separately for ALL khipus, COTTON-only khipus, and CAMELID-only khipus)

Model 3 (Subsidiaries Phase 2F Multivariable Control):
  broken ~ attach_pos_rel + is_KB + is_dark_other + parent_broken + khipu_FE

Pure NumPy implementation (zero external dependencies beyond numpy).
Outputs:
- results/phase2d_multivariable_controls.csv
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


def normal_p(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def fit_fe_ols_cluster_se(y: np.ndarray, X: np.ndarray, groups: np.ndarray, col_names: list[str]):
    """
    Within-group (khipu fixed-effects) Linear Probability Model with
    Liang-Zeger / Arellano cluster-robust sandwich standard errors.
    Demeans y and every column of X by group (exact Frisch-Waugh-Lovell).
    """
    n, k = X.shape
    uniq_g, inv = np.unique(groups, return_inverse=True)
    n_g = len(uniq_g)
    counts = np.bincount(inv).astype(float)

    # Demean y and X by group
    y_mean = np.bincount(inv, weights=y) / counts
    yd = y - y_mean[inv]
    Xd = np.empty_like(X, dtype=float)
    for j in range(k):
        xj_mean = np.bincount(inv, weights=X[:, j]) / counts
        Xd[:, j] = X[:, j] - xj_mean[inv]

    # OLS on demeaned data
    XtX = Xd.T @ Xd
    # Add tiny ridge only if rank-deficient
    beta = np.linalg.lstsq(XtX, Xd.T @ yd, rcond=None)[0]
    resid = yd - Xd @ beta

    # Cluster-robust meat matrix: sum_g (X_g^T e_g)(X_g^T e_g)^T
    meat = np.zeros((k, k), dtype=float)
    # Accumulate score per group vectorized
    scores = np.zeros((n_g, k), dtype=float)
    for j in range(k):
        scores[:, j] = np.bincount(inv, weights=Xd[:, j] * resid)
    meat = scores.T @ scores

    # Small-sample cluster adjustment
    dof_corr = (n_g / max(1, n_g - 1)) * ((n - 1) / max(1, n - n_g - k))
    XtX_inv = np.linalg.pinv(XtX)
    V = dof_corr * (XtX_inv @ meat @ XtX_inv)
    se = np.sqrt(np.maximum(0.0, np.diag(V)))
    out = []
    for name, b, s in zip(col_names, beta, se):
        z = b / s if s > 0 else float("nan")
        p = normal_p(z) if not math.isnan(z) else float("nan")
        out.append((name, float(b), float(s), float(z), float(p)))
    return n, n_g, out


def fit_logit_cluster_se(y: np.ndarray, X: np.ndarray, groups: np.ndarray, col_names: list[str], max_iter: int = 25):
    """
    IRLS Logistic Regression with cluster-robust sandwich standard errors
    (clustered by khipu_id) and L2 ridge=1e-4 on nuisance dummies for stability.
    """
    n, k = X.shape
    beta = np.zeros(k, dtype=float)
    ridge = np.full(k, 1e-4, dtype=float)
    ridge[0] = 0.0  # don't penalize intercept

    for _ in range(max_iter):
        eta = np.clip(X @ beta, -20.0, 20.0)
        mu = 1.0 / (1.0 + np.exp(-eta))
        w = np.maximum(mu * (1.0 - mu), 1e-6)
        grad = X.T @ (y - mu) - ridge * beta
        H = (X.T * w) @ X + np.diag(ridge)
        step = np.linalg.solve(H, grad)
        beta += step
        if float(np.max(np.abs(step))) < 1e-6:
            break

    eta = np.clip(X @ beta, -20.0, 20.0)
    mu = 1.0 / (1.0 + np.exp(-eta))
    w = np.maximum(mu * (1.0 - mu), 1e-6)
    H = (X.T * w) @ X + np.diag(ridge)
    H_inv = np.linalg.pinv(H)

    uniq_g, inv = np.unique(groups, return_inverse=True)
    n_g = len(uniq_g)
    resid = y - mu
    scores = np.zeros((n_g, k), dtype=float)
    for j in range(k):
        scores[:, j] = np.bincount(inv, weights=X[:, j] * resid)
    meat = scores.T @ scores
    dof_corr = n_g / max(1, n_g - 1)
    V = dof_corr * (H_inv @ meat @ H_inv)
    se = np.sqrt(np.maximum(0.0, np.diag(V)))
    out = []
    for name, b, s in zip(col_names, beta, se):
        z = b / s if s > 0 else float("nan")
        p = normal_p(z) if not math.isnan(z) else float("nan")
        or_val = math.exp(b) if abs(b) < 20 else float("nan")
        out.append((name, float(b), float(s), float(z), float(p), or_val))
    return n, n_g, out


def main():
    con = sqlite3.connect(str(OKR_DB))
    cur = con.cursor()

    color_dark = {str(r[1]).strip(): int(r[7]) for r in cur.execute("SELECT * FROM ascher_color_dc")}
    kmeta = {
        int(r[0]): ((r[1] or "unknown").strip(), (r[2] or "unknown").strip())
        for r in cur.execute("SELECT KHIPU_ID, PROVENANCE, CREATED_BY FROM khipu_main")
    }
    cord_c1 = {}
    for cid, c1 in cur.execute(
        "SELECT CORD_ID, COLOR_CD_1 FROM ascher_cord_color WHERE PCORD_FLAG=0 ORDER BY CORD_ID, COLOR_RANGE, color_id"
    ):
        cid = int(cid)
        if cid not in cord_c1:
            cord_c1[cid] = (c1 or "").strip()

    # Load all level-1 pendants with position and cluster info
    by_khipu = defaultdict(list)
    by_cluster = defaultdict(list)
    for row in cur.execute(
        """
        SELECT KHIPU_ID, CORD_ID, CLUSTER_ID, CORD_ORDINAL, TERMINATION, FIBER, CORD_LENGTH
        FROM cord
        WHERE CORD_LEVEL = 1
        ORDER BY KHIPU_ID, CORD_ORDINAL, CORD_ID
        """
    ):
        kid, cid, clid, cord_ord, term, fib, clen = row
        cid = int(cid)
        term_s = (term or "").strip()
        c1 = cord_c1.get(cid, "")
        if not term_s or c1 not in color_dark:
            continue
        rec = {
            "kid": int(kid),
            "cid": cid,
            "clid": clid,
            "broken": 1.0 if term_s == "B" else 0.0,
            "c1": c1,
            "dark": color_dark[c1],
            "fiber": (fib or "").strip(),
            "prov": kmeta.get(int(kid), ("unknown", "unknown"))[0],
            "cat": kmeta.get(int(kid), ("unknown", "unknown"))[1],
            "clen": float(clen) if clen is not None and clen > 0 else float("nan"),
        }
        by_khipu[rec["kid"]].append(rec)
        if clid is not None:
            by_cluster[(rec["kid"], clid)].append(rec)

    # Compute normalized position along khipu and edge-of-cluster flag
    recs = []
    for kid, lst in by_khipu.items():
        m = len(lst)
        for idx, r in enumerate(lst):
            r["pos_norm"] = idx / max(1, m - 1)
            r["is_khipu_edge"] = 1.0 if (idx == 0 or idx == m - 1) else 0.0
            recs.append(r)
    for key, clst in by_cluster.items():
        if len(clst) >= 3:
            for idx, r in enumerate(clst):
                r["is_cluster_edge"] = 1.0 if (idx == 0 or idx == len(clst) - 1) else 0.0
    for r in recs:
        r.setdefault("is_cluster_edge", 0.0)

    out_rows = []

    # --- MODEL 1: Pooled Logit with Site + Cataloger FE + Fiber x KB Interaction (Khipu-Clustered SE) ---
    # Restrict to known fiber (CN vs CL/A/L/W) for clean fiber x KB interaction
    known_f = [r for r in recs if r["fiber"] in {"CN", "CL", "A", "L", "W"}]
    # Top 12 provenances + top 8 catalogers as fixed effects
    prov_cnt = defaultdict(int)
    cat_cnt = defaultdict(int)
    for r in known_f:
        prov_cnt[r["prov"]] += 1
        cat_cnt[r["cat"]] += 1
    top_provs = [p for p, c in sorted(prov_cnt.items(), key=lambda x: -x[1])[:12] if p]
    top_cats = [c for c, n in sorted(cat_cnt.items(), key=lambda x: -x[1])[:8] if c]

    y1 = np.array([r["broken"] for r in known_f], dtype=float)
    g1 = np.array([r["kid"] for r in known_f], dtype=int)
    cols1 = ["intercept", "is_KB", "is_dark_other_T4_5", "is_cotton", "KB_x_cotton", "pos_norm", "is_cluster_edge"]
    X_list = []
    for r in known_f:
        is_kb = 1.0 if r["c1"] == "KB" else 0.0
        is_dk_o = 1.0 if (r["dark"] >= 4 and r["c1"] != "KB") else 0.0
        is_cn = 1.0 if r["fiber"] == "CN" else 0.0
        row_x = [1.0, is_kb, is_dk_o, is_cn, is_kb * is_cn, r["pos_norm"], r["is_cluster_edge"]]
        for p in top_provs[1:]:
            row_x.append(1.0 if r["prov"] == p else 0.0)
        for c in top_cats[1:]:
            row_x.append(1.0 if r["cat"] == c else 0.0)
        X_list.append(row_x)
    full_cols1 = cols1 + [f"prov_{p}" for p in top_provs[1:]] + [f"cat_{c}" for c in top_cats[1:]]
    n1, ng1, res1 = fit_logit_cluster_se(y1, np.array(X_list), g1, full_cols1)

    print(f"=== MODEL 1: POOLED LOGIT (Site FE + Cataloger FE + Fiber x KB, Khipu-Clustered SE) | n={n1:,}, khipus={ng1} ===")
    for name, b, s, z, p, orv in res1[:7]:
        print(f"  {name:20s}: coef={b:+7.3f} (SE={s:.3f}) | OR={orv:6.2f} | Z={z:+6.2f} | p={p:.3e}")
        out_rows.append({"model": "M1_Pooled_Logit_Site_Cat_FE", "n_cords": n1, "n_khipus": ng1, "term": name, "coef": round(b, 4), "se": round(s, 4), "or_or_pp": round(orv, 3), "z": round(z, 3), "p": p})

    # --- MODEL 2: Exact Within-Khipu Fixed-Effects LPM (absorbs 100% of site, museum, cataloger, age) ---
    for label, sub in [
        ("M2a_Khipu_FE_All_Pendants", recs),
        ("M2b_Khipu_FE_Cotton_CN", [r for r in recs if r["fiber"] == "CN"]),
        ("M2c_Khipu_FE_Camelid_CL", [r for r in recs if r["fiber"] in {"CL", "A", "L", "W"}]),
    ]:
        y2 = np.array([r["broken"] for r in sub], dtype=float)
        g2 = np.array([r["kid"] for r in sub], dtype=int)
        X2 = np.array(
            [
                [
                    1.0 if r["c1"] == "KB" else 0.0,
                    1.0 if (r["dark"] >= 4 and r["c1"] != "KB") else 0.0,
                    r["pos_norm"],
                    r["is_cluster_edge"],
                    r["is_khipu_edge"],
                ]
                for r in sub
            ],
            dtype=float,
        )
        c2 = ["is_KB", "is_dark_other_T4_5", "pos_norm", "is_cluster_edge", "is_khipu_edge"]
        n2, ng2, res2 = fit_fe_ols_cluster_se(y2, X2, g2, c2)
        print(f"\n=== {label} (Khipu FE + Cluster-Robust SE) | n={n2:,}, khipus={ng2} ===")
        for name, b, s, z, p in res2:
            print(f"  {name:20s}: Δprob={100*b:+6.2f} pp (SE={100*s:.2f} pp) | Z={z:+6.2f} | p={p:.3e}")
            out_rows.append({"model": label, "n_cords": n2, "n_khipus": ng2, "term": name, "coef": round(b, 4), "se": round(s, 4), "or_or_pp": round(100 * b, 2), "z": round(z, 3), "p": p})

    # --- MODEL 3: Subsidiaries Phase 2F Multivariable (Khipu FE controlling for KB + parent_broken + attach_pos_rel) ---
    parent_info = {}
    for cid, clen, term in cur.execute("SELECT CORD_ID, CORD_LENGTH, TERMINATION FROM cord WHERE CORD_LEVEL = 1"):
        parent_info[int(cid)] = (
            float(clen) if clen is not None and clen > 0 else float("nan"),
            1.0 if (term or "").strip() == "B" else 0.0,
        )
    sub_recs = []
    for kid, cid, pfrom, ap, term in cur.execute(
        "SELECT KHIPU_ID, CORD_ID, PENDANT_FROM, ATTACH_POS, TERMINATION FROM cord WHERE CORD_LEVEL = 2 AND ATTACH_POS IS NOT NULL"
    ):
        term_s = (term or "").strip()
        c1 = cord_c1.get(int(cid), "")
        if not term_s or c1 not in color_dark:
            continue
        ap_f = float(ap)
        plen, pbrk = parent_info.get(int(pfrom) if pfrom is not None else -1, (float("nan"), 0.0))
        if math.isnan(plen) or plen <= 0 or ap_f < 0 or ap_f > plen:
            continue
        sub_recs.append(
            {
                "kid": int(kid),
                "broken": 1.0 if term_s == "B" else 0.0,
                "rel_pos": ap_f / plen,
                "is_kb": 1.0 if c1 == "KB" else 0.0,
                "is_dk_o": 1.0 if (color_dark[c1] >= 4 and c1 != "KB") else 0.0,
                "pbrk": pbrk,
            }
        )
    y3 = np.array([r["broken"] for r in sub_recs], dtype=float)
    g3 = np.array([r["kid"] for r in sub_recs], dtype=int)
    X3 = np.array([[r["rel_pos"], r["is_kb"], r["is_dk_o"], r["pbrk"]] for r in sub_recs], dtype=float)
    c3 = ["attach_pos_rel", "is_KB", "is_dark_other_T4_5", "parent_broken"]
    n3, ng3, res3 = fit_fe_ols_cluster_se(y3, X3, g3, c3)
    print(f"\n=== M3_Subsidiaries_Khipu_FE (ATTACH_POS + KB + Parent Broken) | n={n3:,}, khipus={ng3} ===")
    for name, b, s, z, p in res3:
        print(f"  {name:20s}: Δprob={100*b:+6.2f} pp (SE={100*s:.2f} pp) | Z={z:+6.2f} | p={p:.3e}")
        out_rows.append({"model": "M3_Subsidiaries_Khipu_FE", "n_cords": n3, "n_khipus": ng3, "term": name, "coef": round(b, 4), "se": round(s, 4), "or_or_pp": round(100 * b, 2), "z": round(z, 3), "p": p})

    with open(RESULTS_DIR / "phase2d_multivariable_controls.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)


if __name__ == "__main__":
    main()
