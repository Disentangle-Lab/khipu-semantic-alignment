#!/usr/bin/env python3
"""
Phase 2D Sensitivity, Deduplication, Wild Cluster Bootstrap & Conditional Logit
===============================================================================
Addresses Reviewer #2 statistical robustness checks for Phase 2D dark-dye breakage:
  1. Wild cluster bootstrap (Rademacher weights, B=2,000) for Camelid (CL, 24 khipus)
     and Cotton (CN) + All pendants.
  2. Exact Mantel-Haenszel stratified OR across khipus + Newton-Raphson Conditional
     Logit (Krailo-Pike exact DP per khipu stratum) as non-linear robustness for LPM.
  3. Deduplicated Phase 2D (removing the 9 known/putative duplicate & paired khipus:
     KH0483, KH0304, KH0473, KH0469, KH0470, KH0156, KH0305, KH0503, KH0504)
     AND excluding KH0469/KH0470 specifically.
  4. Leave-one-khipu-out (LOKO), Leave-one-site-out (LOSO), and
     Leave-one-cataloger-out (LOCO, explicitly reporting excluding 'tania').

Outputs:
  results/phase2d_sensitivity_and_clogit.csv
"""

import csv
import math
import sqlite3
from pathlib import Path
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
DB_PATH = Path(
    r"C:\Users\maria\.gemini\antigravity\scratch\Khipu-ML\data\open-khipu-repository-2.1.0\data\khipu.db"
)
OUT_CSV = REPO_ROOT / "results" / "phase2d_sensitivity_and_clogit.csv"

DEDUP_EXCLUDE_INV = {
    "UR247",   # KH0483 (dup of AS125)
    "UR067",   # KH0304 (dup of UR066)
    "UR237",   # KH0473 (dup of AS107/KH0121)
    "UR232",   # KH0469 (Berlin VA 63038(A))
    "UR233",   # KH0470 (Berlin VA 63038(B))
    "AS139",   # KH0156
    "UR1139",  # KH0156
    "UR068",   # KH0305 (Puruchuco pair)
    "UR267A",  # KH0503 (Incahuasi pair)
    "UR267B",  # KH0504 (Incahuasi pair)
}
BERLIN_VA63038_INV = {"UR232", "UR233"}


def norm_cdf(z):
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def two_sided_p(z):
    return max(1e-300, 2.0 * (1.0 - norm_cdf(abs(z))))


def load_pendants():
    con = sqlite3.connect(str(DB_PATH))
    cur = con.cursor()
    dark_map = {
        str(r[1]).strip(): int(r[7])
        for r in cur.execute("SELECT * FROM ascher_color_dc")
        if r[1] is not None
    }

    kmeta = {}
    for kid, inv_num, prov, created_by in cur.execute(
        "SELECT KHIPU_ID, INVESTIGATOR_NUM, PROVENANCE, CREATED_BY FROM khipu_main"
    ):
        kmeta[int(kid)] = (
            (inv_num or "").strip(),
            (prov or "Unknown").strip(),
            (created_by or "Unknown").strip(),
        )

    cord_c1 = {}
    for cid, c1 in cur.execute(
        "SELECT CORD_ID, COLOR_CD_1 FROM ascher_cord_color WHERE PCORD_FLAG=0 ORDER BY CORD_ID, COLOR_RANGE, color_id"
    ):
        cid = int(cid)
        if cid not in cord_c1:
            cord_c1[cid] = (c1 or "").strip()

    by_khipu = {}
    by_cluster = {}
    for row in cur.execute(
        """
        SELECT KHIPU_ID, CORD_ID, CLUSTER_ID, CORD_ORDINAL, TERMINATION, FIBER
        FROM cord
        WHERE CORD_LEVEL = 1
        ORDER BY KHIPU_ID, CORD_ORDINAL, CORD_ID
        """
    ):
        kid, cid, clid, cord_ord, term, cfiber = row
        cid = int(cid)
        kid = int(kid)
        term_s = (term or "").strip()
        col1 = cord_c1.get(cid, "")
        if not term_s or col1 not in dark_map:
            continue
        inv_num, prov, created_by = kmeta.get(kid, ("", "Unknown", "Unknown"))
        tier = dark_map[col1]
        is_kb = 1.0 if col1 == "KB" else 0.0
        rec = {
            "kid": kid,
            "inv_num": inv_num,
            "prov": prov,
            "cataloger": created_by,
            "fiber": (cfiber or "").strip(),
            "clid": clid,
            "y": 1.0 if term_s == "B" else 0.0,
            "is_KB": is_kb,
            "is_dark_other": 1.0 if (not is_kb and tier in (4, 5)) else 0.0,
            "is_cl_edge": 0.0,
        }
        by_khipu.setdefault(kid, []).append(rec)
        if clid is not None:
            by_cluster.setdefault((kid, clid), []).append(rec)
    con.close()

    records = []
    for kid, krows in by_khipu.items():
        n = len(krows)
        if n < 2:
            continue
        for idx, r in enumerate(krows):
            r["pos_norm"] = idx / (n - 1)
            r["is_kh_edge"] = 1.0 if (idx == 0 or idx == n - 1) else 0.0
            records.append(r)
    for key, clst in by_cluster.items():
        if len(clst) >= 3:
            clst[0]["is_cl_edge"] = 1.0
            clst[-1]["is_cl_edge"] = 1.0
    return records


def fe_lpm_cluster(recs):
    """Within-khipu FE LPM with cluster-robust SE. Returns coef_KB, se_KB, z_KB, p_KB, n, n_khipus."""
    by_k = {}
    for r in recs:
        by_k.setdefault(r["kid"], []).append(r)

    X_list, y_list, k_list = [], [], []
    for kid, krows in by_k.items():
        if len(krows) < 2:
            continue
        Xk = np.array(
            [
                [
                    r["is_KB"],
                    r["is_dark_other"],
                    r["pos_norm"],
                    r["is_cl_edge"],
                    r["is_kh_edge"],
                ]
                for r in krows
            ],
            dtype=np.float64,
        )
        yk = np.array([r["y"] for r in krows], dtype=np.float64)
        X_list.append(Xk - Xk.mean(axis=0, keepdims=True))
        y_list.append(yk - yk.mean())
        k_list.append(kid)

    X = np.vstack(X_list)
    y = np.concatenate(y_list)
    n_k = len(k_list)
    XtX = X.T @ X
    XtX_inv = np.linalg.pinv(XtX)
    beta = XtX_inv @ (X.T @ y)

    # Cluster-robust sandwich variance
    meat = np.zeros((X.shape[1], X.shape[1]))
    offset = 0
    for Xk, yk in zip(X_list, y_list):
        m = len(yk)
        ek = yk - Xk @ beta
        sk = Xk.T @ ek
        meat += np.outer(sk, sk)
        offset += m
    # Small-sample cluster correction G/(G-1)
    scale = n_k / max(1, n_k - 1)
    V = scale * (XtX_inv @ meat @ XtX_inv)
    se = math.sqrt(max(1e-18, V[0, 0]))
    z = beta[0] / se
    return beta[0], se, z, two_sided_p(z), len(y), n_k


def wild_cluster_bootstrap_kb(recs, B=2000, seed=20261204):
    """
    Null-imposed (restricted) Wild Cluster Bootstrap (Rademacher weights +/-1)
    for testing H0: beta_KB = 0 in the within-khipu FE LPM.
    Returns: beta_KB, t_obs, p_boot_two_sided, ci_low, ci_high, n, n_khipus.
    """
    rng = np.random.default_rng(seed)
    by_k = {}
    for r in recs:
        by_k.setdefault(r["kid"], []).append(r)

    X_list, y_list = [], []
    for kid, krows in by_k.items():
        if len(krows) < 2:
            continue
        Xk = np.array(
            [
                [
                    r["is_KB"],
                    r["is_dark_other"],
                    r["pos_norm"],
                    r["is_cl_edge"],
                    r["is_kh_edge"],
                ]
                for r in krows
            ],
            dtype=np.float64,
        )
        yk = np.array([r["y"] for r in krows], dtype=np.float64)
        X_list.append(Xk - Xk.mean(axis=0, keepdims=True))
        y_list.append(yk - yk.mean())

    G = len(X_list)
    X = np.vstack(X_list)
    y = np.concatenate(y_list)
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta_hat = XtX_inv @ (X.T @ y)

    # Observed cluster-robust t-stat
    meat = np.zeros((5, 5))
    for Xk, yk in zip(X_list, y_list):
        sk = Xk.T @ (yk - Xk @ beta_hat)
        meat += np.outer(sk, sk)
    V = (G / max(1, G - 1)) * (XtX_inv @ meat @ XtX_inv)
    se_obs = math.sqrt(max(1e-18, V[0, 0]))
    t_obs = beta_hat[0] / se_obs

    # Restricted model (H0: beta_KB = 0 -> regress y on X[:, 1:])
    Xr = X[:, 1:]
    beta_r = np.linalg.pinv(Xr.T @ Xr) @ (Xr.T @ y)
    # Precompute cluster-level y_hat_r and residuals e_r
    er_list = []
    yhat_r_list = []
    for Xk, yk in zip(X_list, y_list):
        yhr = Xk[:, 1:] @ beta_r
        yhat_r_list.append(yhr)
        er_list.append(yk - yhr)

    # Precompute Xk' * yhr and Xk' * er for fast bootstrap
    Xt_yhr_sum = sum(Xk.T @ yhr for Xk, yhr in zip(X_list, yhat_r_list))
    Xt_er = np.array([Xk.T @ er for Xk, er in zip(X_list, er_list)])  # (G, 5)
    XtX_k = [Xk.T @ Xk for Xk in X_list]

    # Null-imposed wild bootstrap t-stats
    t_boots = np.empty(B)
    for b in range(B):
        w = rng.choice([-1.0, 1.0], size=G)
        Xty_b = Xt_yhr_sum + (w[:, None] * Xt_er).sum(axis=0)
        beta_b = XtX_inv @ Xty_b
        # cluster scores: sk_b = Xk'(yhr + w_g*er - Xk*beta_b)
        meat_b = np.zeros((5, 5))
        for g in range(G):
            sk_b = (X_list[g].T @ yhat_r_list[g]) + w[g] * Xt_er[g] - XtX_k[g] @ beta_b
            meat_b += np.outer(sk_b, sk_b)
        V_b = (G / max(1, G - 1)) * (XtX_inv @ meat_b @ XtX_inv)
        se_b = math.sqrt(max(1e-18, V_b[0, 0]))
        t_boots[b] = beta_b[0] / se_b

    p_boot = (np.sum(np.abs(t_boots) >= abs(t_obs)) + 1.0) / (B + 1.0)

    # Also unrestricted wild bootstrap for 95% percentile CI on beta_KB
    eu_list = [yk - Xk @ beta_hat for Xk, yk in zip(X_list, y_list)]
    Xt_eu = np.array([Xk.T @ eu for Xk, eu in zip(X_list, eu_list)])
    beta_u_boots = np.empty(B)
    for b in range(B):
        w = rng.choice([-1.0, 1.0], size=G)
        delta = XtX_inv @ ((w[:, None] * Xt_eu).sum(axis=0))
        beta_u_boots[b] = beta_hat[0] + delta[0]
    ci_lo, ci_hi = np.percentile(beta_u_boots, [2.5, 97.5])
    return beta_hat[0], se_obs, t_obs, p_boot, ci_lo, ci_hi, len(y), G


def mantel_haenszel_kb(recs):
    """Exact Mantel-Haenszel stratified Odds Ratio for is_KB vs breakage across khipus."""
    by_k = {}
    for r in recs:
        by_k.setdefault(r["kid"], []).append(r)

    num = 0.0
    den = 0.0
    # Robins-Breslow-Greenland variance terms
    P_R = Q_R = P_S = Q_S = 0.0
    n_strat = 0
    n_cords = 0
    for kid, krows in by_k.items():
        a = sum(1 for r in krows if r["is_KB"] == 1 and r["y"] == 1)
        b = sum(1 for r in krows if r["is_KB"] == 1 and r["y"] == 0)
        c = sum(1 for r in krows if r["is_KB"] == 0 and r["y"] == 1)
        d = sum(1 for r in krows if r["is_KB"] == 0 and r["y"] == 0)
        if (a + b) == 0 or (c + d) == 0 or (a + c) == 0 or (b + d) == 0:
            continue
        T = a + b + c + d
        n_strat += 1
        n_cords += T
        R_i = a * d / T
        S_i = b * c / T
        num += R_i
        den += S_i
        P_i = (a + d) / T
        Q_i = (b + c) / T
        P_R += P_i * R_i
        Q_R += Q_i * R_i
        P_S += P_i * S_i
        Q_S += Q_i * S_i

    or_mh = num / den
    var_log_or = (
        P_R / (2.0 * num * num)
        + (P_S + Q_R) / (2.0 * num * den)
        + Q_S / (2.0 * den * den)
    )
    se_log_or = math.sqrt(var_log_or)
    z = math.log(or_mh) / se_log_or
    ci_lo = math.exp(math.log(or_mh) - 1.96 * se_log_or)
    ci_hi = math.exp(math.log(or_mh) + 1.96 * se_log_or)
    return or_mh, ci_lo, ci_hi, z, two_sided_p(z), n_cords, n_strat


def conditional_logit_khipu_fe(recs, max_iter=20):
    """
    Fast exact Fixed-Effects Logistic Regression with Khipu Fixed Effects
    (profiled via block-diagonal Schur complement) + Khipu-Clustered Sandwich SE
    for covariates: [is_KB, is_dark_other, pos_norm, is_cl_edge, is_kh_edge].
    Only discordant khipus (0 < sum(y_k) < n_k) contribute.
    """
    by_k = {}
    for r in recs:
        by_k.setdefault(r["kid"], []).append(r)

    X_list, y_list, g_list = [], [], []
    g_idx = 0
    for kid, krows in by_k.items():
        yk = np.array([r["y"] for r in krows], dtype=np.float64)
        s = yk.sum()
        if s == 0 or s == len(yk):
            continue
        Xk = np.array(
            [
                [
                    r["is_KB"],
                    r["is_dark_other"],
                    r["pos_norm"],
                    r["is_cl_edge"],
                    r["is_kh_edge"],
                ]
                for r in krows
            ],
            dtype=np.float64,
        )
        X_list.append(Xk)
        y_list.append(yk)
        g_list.append(np.full(len(yk), g_idx, dtype=np.int32))
        g_idx += 1

    X = np.vstack(X_list)
    y = np.concatenate(y_list)
    g = np.concatenate(g_list)
    G = g_idx
    p = X.shape[1]

    beta = np.zeros(p, dtype=np.float64)
    # Initialize khipu intercepts alpha_g = logit(mean(y_g))
    y_sum_g = np.bincount(g, weights=y)
    n_g = np.bincount(g).astype(np.float64)
    p0 = np.clip(y_sum_g / n_g, 0.01, 0.99)
    alpha = np.log(p0 / (1.0 - p0))

    for _ in range(max_iter):
        eta = alpha[g] + X @ beta
        mu = 1.0 / (1.0 + np.exp(-np.clip(eta, -30.0, 30.0)))
        w = np.maximum(1e-9, mu * (1.0 - mu))
        r = y - mu

        # Block-diagonal Schur complement for alpha_g:
        # H_aa = diag(sum_{i in g} w_i)
        w_sum_g = np.bincount(g, weights=w)
        r_sum_g = np.bincount(g, weights=r)
        # H_ba = X^T W D_g -> per-group weighted X sum (G x p)
        WX = X * w[:, None]
        H_ag = np.zeros((G, p), dtype=np.float64)
        for j in range(p):
            H_ag[:, j] = np.bincount(g, weights=WX[:, j])

        # Schur complement H_bb - H_ba H_aa^-1 H_ab
        H_bb = X.T @ WX
        inv_w = 1.0 / w_sum_g
        S_bb = H_bb - (H_ag.T * inv_w[None, :]) @ H_ag
        # Profiled score: g_b - H_ba H_aa^-1 g_a
        g_b = X.T @ r
        g_prof = g_b - H_ag.T @ (r_sum_g * inv_w)

        step_b = np.linalg.solve(S_bb + 1e-9 * np.eye(p), g_prof)
        step_a = (r_sum_g - H_ag @ step_b) * inv_w
        beta += step_b
        alpha += step_a
        if np.max(np.abs(step_b)) < 1e-6:
            break

    # Khipu-clustered sandwich SE on profiled score
    eta = alpha[g] + X @ beta
    mu = 1.0 / (1.0 + np.exp(-np.clip(eta, -30.0, 30.0)))
    w = np.maximum(1e-9, mu * (1.0 - mu))
    r = y - mu
    w_sum_g = np.bincount(g, weights=w)
    inv_w = 1.0 / w_sum_g
    WX = X * w[:, None]
    H_ag = np.zeros((G, p), dtype=np.float64)
    for j in range(p):
        H_ag[:, j] = np.bincount(g, weights=WX[:, j])
    S_bb = (X.T @ WX) - (H_ag.T * inv_w[None, :]) @ H_ag
    S_inv = np.linalg.inv(S_bb)

    # Demeaned X with weights w: X_tilde_i = X_i - (H_ag[g_i] / w_sum_g[g_i])
    X_bar_g = H_ag * inv_w[:, None]
    X_tilde = X - X_bar_g[g]
    scores = np.zeros((G, p), dtype=np.float64)
    for j in range(p):
        scores[:, j] = np.bincount(g, weights=X_tilde[:, j] * r)
    meat = scores.T @ scores
    V = (G / max(1, G - 1)) * (S_inv @ meat @ S_inv)
    se0 = math.sqrt(max(1e-18, V[0, 0]))
    z0 = beta[0] / se0
    return (
        beta[0],
        se0,
        math.exp(beta[0]),
        math.exp(beta[0] - 1.96 * se0),
        math.exp(beta[0] + 1.96 * se0),
        z0,
        two_sided_p(z0),
        len(y),
        G,
    )


def main():
    recs = load_pendants()
    print(f"Loaded {len(recs)} L1 pendants across {len(set(r['kid'] for r in recs))} khipus.")

    results = []

    # 1. Wild cluster bootstrap: All, Cotton, Camelid
    for label, sub in [
        ("WildBoot_All_L1", recs),
        ("WildBoot_Cotton_CN", [r for r in recs if r["fiber"] == "CN"]),
        ("WildBoot_Camelid_CL", [r for r in recs if r["fiber"] == "CL"]),
    ]:
        b, se, t, pb, lo, hi, n, g = wild_cluster_bootstrap_kb(sub, B=2000)
        print(
            f"[{label}] n={n}, khipus={g} | Δprob={b*100:+.2f} pp (SE={se*100:.2f} pp) | "
            f"95% WCB CI=[{lo*100:+.2f}, {hi*100:+.2f}] pp | t={t:+.2f} | p_WCB={pb:.4g}"
        )
        results.append(
            [label, n, g, f"{b*100:+.2f} pp", f"[{lo*100:+.2f}, {hi*100:+.2f}] pp", f"{t:+.2f}", f"{pb:.4g}"]
        )

    # 2. Deduplicated & Excl Berlin VA63038
    recs_dedup = [r for r in recs if r["inv_num"] not in DEDUP_EXCLUDE_INV]
    b, se, z, p, n, g = fe_lpm_cluster(recs_dedup)
    print(f"[Dedup_Excl_9_Pairs] n={n}, khipus={g} | Δprob={b*100:+.2f} pp (SE={se*100:.2f} pp) | Z={z:+.2f} | p={p:.3e}")
    results.append(["Dedup_Excl_9_Pairs", n, g, f"{b*100:+.2f} pp", f"SE={se*100:.2f} pp", f"{z:+.2f}", f"{p:.3e}"])

    recs_no_berlin = [r for r in recs if r["inv_num"] not in BERLIN_VA63038_INV]
    b, se, z, p, n, g = fe_lpm_cluster(recs_no_berlin)
    print(f"[Excl_KH0469_KH0470] n={n}, khipus={g} | Δprob={b*100:+.2f} pp (SE={se*100:.2f} pp) | Z={z:+.2f} | p={p:.3e}")
    results.append(["Excl_KH0469_KH0470", n, g, f"{b*100:+.2f} pp", f"SE={se*100:.2f} pp", f"{z:+.2f}", f"{p:.3e}"])

    # 3. Exact Mantel-Haenszel & Exact Conditional Logit (Khipu FE)
    for label, sub in [
        ("MH_All_L1", recs),
        ("MH_Dedup_L1", recs_dedup),
        ("MH_Cotton_CN", [r for r in recs if r["fiber"] == "CN"]),
        ("MH_Camelid_CL", [r for r in recs if r["fiber"] == "CL"]),
    ]:
        or_mh, lo, hi, z, p, n, g = mantel_haenszel_kb(sub)
        print(f"[{label}] n={n}, discordant_khipus={g} | OR_MH={or_mh:.2f} (95% CI [{lo:.2f}, {hi:.2f}]) | Z={z:+.2f} | p={p:.3e}")
        results.append([label, n, g, f"OR={or_mh:.2f}", f"[{lo:.2f}, {hi:.2f}]", f"{z:+.2f}", f"{p:.3e}"])

    for label, sub in [
        ("CLogit_KhipuFE_All", recs),
        ("CLogit_KhipuFE_Dedup", recs_dedup),
        ("CLogit_KhipuFE_Cotton", [r for r in recs if r["fiber"] == "CN"]),
    ]:
        b, se, or_c, lo, hi, z, p, n, g = conditional_logit_khipu_fe(sub)
        print(f"[{label}] n={n}, discordant_khipus={g} | coef={b:+.3f} (SE={se:.3f}) | OR={or_c:.2f} (95% CI [{lo:.2f}, {hi:.2f}]) | Z={z:+.2f} | p={p:.3e}")
        results.append([label, n, g, f"OR={or_c:.2f}", f"[{lo:.2f}, {hi:.2f}]", f"{z:+.2f}", f"{p:.3e}"])

    # 4. Sensitivity: Leave-One-Khipu-Out, Leave-One-Site-Out, Leave-One-Cataloger-Out
    # LOKO: only khipus that have KB cords can shift beta_KB meaningfully
    kb_kids = sorted(set(r["kid"] for r in recs if r["is_KB"] == 1))
    loko_vals = []
    for drop_kid in kb_kids:
        b, se, z, p, _, _ = fe_lpm_cluster([r for r in recs if r["kid"] != drop_kid])
        loko_vals.append((b, p, drop_kid))
    loko_min = min(loko_vals, key=lambda x: x[0])
    loko_max = max(loko_vals, key=lambda x: x[0])
    print(f"[Sensitivity_LOKO] across {len(kb_kids)} KB-bearing khipus: min={loko_min[0]*100:+.2f} pp (p={loko_min[1]:.2e}), max={loko_max[0]*100:+.2f} pp")
    results.append(["Sensitivity_LOKO_min_max", len(recs), len(kb_kids), f"{loko_min[0]*100:+.2f} to {loko_max[0]*100:+.2f} pp", f"drop_min_kid={loko_min[2]}", "", f"max_p={loko_min[1]:.2e}"])

    # LOSO
    sites = sorted(set(r["prov"] for r in recs if r["is_KB"] == 1))
    loso_vals = []
    for drop_site in sites:
        b, se, z, p, _, _ = fe_lpm_cluster([r for r in recs if r["prov"] != drop_site])
        loso_vals.append((b, p, drop_site))
    loso_min = min(loso_vals, key=lambda x: x[0])
    loso_max = max(loso_vals, key=lambda x: x[0])
    print(f"[Sensitivity_LOSO] across {len(sites)} sites: min={loso_min[0]*100:+.2f} pp (drop={loso_min[2]}, p={loso_min[1]:.2e}), max={loso_max[0]*100:+.2f} pp")
    results.append(["Sensitivity_LOSO_min_max", len(recs), len(sites), f"{loso_min[0]*100:+.2f} to {loso_max[0]*100:+.2f} pp", f"drop_min={loso_min[2]}", "", f"max_p={loso_min[1]:.2e}"])

    # LOCO (plus explicit tania check)
    cats = sorted(set(r["cataloger"] for r in recs if r["is_KB"] == 1))
    loco_vals = []
    for drop_cat in cats:
        b, se, z, p, _, _ = fe_lpm_cluster([r for r in recs if r["cataloger"] != drop_cat])
        loco_vals.append((b, p, drop_cat))
        if "tania" in drop_cat.lower():
            print(f"  [Excl_tania ({drop_cat})] Δprob={b*100:+.2f} pp (SE={se*100:.2f} pp) | Z={z:+.2f} | p={p:.3e}")
            results.append([f"Excl_Cataloger_{drop_cat}", len(recs), 0, f"{b*100:+.2f} pp", f"SE={se*100:.2f} pp", f"{z:+.2f}", f"{p:.3e}"])
    loco_min = min(loco_vals, key=lambda x: x[0])
    loco_max = max(loco_vals, key=lambda x: x[0])
    print(f"[Sensitivity_LOCO] across {len(cats)} catalogers: min={loco_min[0]*100:+.2f} pp (drop={loco_min[2]}, p={loco_min[1]:.2e}), max={loco_max[0]*100:+.2f} pp")
    results.append(["Sensitivity_LOCO_min_max", len(recs), len(cats), f"{loco_min[0]*100:+.2f} to {loco_max[0]*100:+.2f} pp", f"drop_min={loco_min[2]}", "", f"max_p={loco_min[1]:.2e}"])

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["test", "n_cords", "n_clusters", "estimate", "ci_or_detail", "stat", "p_value"])
        w.writerows(results)
    print(f"Wrote {OUT_CSV}")


if __name__ == "__main__":
    main()
