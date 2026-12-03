"""
phase2c_berlin_dividers.py — Structural slot, divider-cord, and subsidiary audit
for the putative Berlin triptych (KH0192 / VA 42518 <-> KH0470 / VA 63038(B) + KH0469 / VA 63038(A)).

Follow-up analysis prompted by Karen Thompson's structural observation (Dec 2026):
  - Quantifies slot-level subsidiary restriction (100% on Slots 1-2 across all 3 khipus).
  - Audits the inserted unknotted/broken divider cords in KH0470 (Slot 3) and KH0469 (Slot 4),
    including their shared KB dark-brown color signature, intact unknotted controls, and lengths.

Outputs:
  - results/phase2c_berlin_slot_summary.csv
  - results/phase2c_berlin_divider_cords.csv
"""

from __future__ import annotations

import argparse
import os
import pathlib
import sqlite3

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS_DIR = ROOT / "results"


def decode_base10_cords(con: sqlite3.Connection) -> pd.DataFrame:
    q = """
    SELECT kc.CORD_ID, kc.CLUSTER_ID, kc.ORDINAL AS cl_ord, kc.START_POS,
           COUNT(*) AS n_rows,
           SUM(CASE WHEN UPPER(TRIM(COALESCE(k.TYPE_CODE, ''))) = 'S' THEN 1 ELSE 0 END) AS n_S,
           SUM(CASE WHEN UPPER(TRIM(COALESCE(k.TYPE_CODE, ''))) = 'L' THEN 1 ELSE 0 END) AS n_L,
           SUM(CASE WHEN UPPER(TRIM(COALESCE(k.TYPE_CODE, ''))) = 'E' THEN 1 ELSE 0 END) AS n_E,
           MAX(COALESCE(k.NUM_TURNS, 0)) AS max_turns
    FROM knot_cluster kc
    JOIN knot k ON kc.CLUSTER_ID = k.CLUSTER_ID
    GROUP BY kc.CORD_ID, kc.CLUSTER_ID, kc.ORDINAL, kc.START_POS
    ORDER BY kc.CORD_ID, kc.ORDINAL, kc.START_POS
    """
    rows = con.execute(q).fetchall()
    out = []
    cur_cid = None
    buf = []

    def _flush(cid, clusters):
        n_cl = len(clusters)
        clean = True
        digits = []
        bottom_is_units = False
        for i, (_, _, _, _, n_rows, n_S, n_L, n_E, max_turns) in enumerate(clusters):
            is_bottom = i == n_cl - 1
            if n_S == n_rows and 1 <= n_S <= 9:
                digits.append(int(n_S))
            elif n_E == n_rows and n_E == 1 and is_bottom:
                digits.append(1)
                bottom_is_units = True
            elif n_L == n_rows and n_L == 1 and 2 <= max_turns <= 9 and is_bottom:
                digits.append(int(round(max_turns)))
                bottom_is_units = True
            else:
                clean = False
                if n_L > 0 and max_turns > 0:
                    digits.append(int(round(max_turns)))
                    if is_bottom:
                        bottom_is_units = True
                elif n_E > 0:
                    digits.append(int(n_E))
                    if is_bottom:
                        bottom_is_units = True
                else:
                    digits.append(int(n_rows))
        val = 0
        offset = 0 if bottom_is_units else 1
        for pos_from_bottom, d in enumerate(reversed(digits)):
            power = pos_from_bottom + offset
            if power <= 7:
                val += d * (10 ** power)
            else:
                clean = False
        out.append((cid, float(val), int(clean)))

    for r in rows:
        cid = r[0]
        if cid != cur_cid:
            if cur_cid is not None:
                _flush(cur_cid, buf)
            cur_cid = cid
            buf = [r]
        else:
            buf.append(r)
    if cur_cid is not None:
        _flush(cur_cid, buf)
    return pd.DataFrame(out, columns=["CORD_ID", "cord_val", "is_clean_decimal"])


def main():
    parser = argparse.ArgumentParser(description="Berlin triptych slot, divider-cord, and subsidiary audit.")
    parser.add_argument(
        "--okr-db",
        default=os.environ.get("KHIPU_DB_PATH", str(ROOT / "data" / "okr" / "khipu.db")),
        help="Path to OKR v2.1.0 SQLite khipu.db",
    )
    args = parser.parse_args()

    con = sqlite3.connect(args.okr_db)
    vals = decode_base10_cords(con)
    q = """
    SELECT km.OKR_NUM, c.KHIPU_ID, c.CORD_ID, c.CORD_LEVEL, c.CORD_ORDINAL,
           c.CLUSTER_ID, cc.ORDINAL AS cluster_ord, c.PENDANT_FROM,
           c.ATTACHMENT_TYPE, c.TWIST, c.CORD_LENGTH, c.TERMINATION
    FROM khipu_main km
    JOIN cord c ON km.KHIPU_ID = c.KHIPU_ID
    LEFT JOIN cord_cluster cc ON c.CLUSTER_ID = cc.CLUSTER_ID
    WHERE km.OKR_NUM IN ('KH0192', 'KH0470', 'KH0469')
    ORDER BY km.OKR_NUM, c.CORD_LEVEL, cc.ORDINAL, c.CORD_ORDINAL
    """
    df = pd.read_sql(q, con)
    col_df = pd.read_sql(
        "SELECT CORD_ID, FULL_COLOR FROM ascher_cord_color WHERE PCORD_FLAG != 1 GROUP BY CORD_ID",
        con,
    )
    con.close()

    df = df.merge(vals, on="CORD_ID", how="left").merge(col_df, on="CORD_ID", how="left")
    df["cord_val"] = df["cord_val"].fillna(0.0)
    df["TERMINATION"] = df["TERMINATION"].fillna("").astype(str).str.strip().str.upper()

    parent_map = dict(zip(df["CORD_ID"], df["PENDANT_FROM"]))
    level_map = dict(zip(df["CORD_ID"], df["CORD_LEVEL"]))

    def root_pendant(cid):
        cur = cid
        seen = set()
        while level_map.get(cur, 1) > 1 and cur not in seen:
            seen.add(cur)
            nxt = parent_map.get(cur)
            if pd.isna(nxt) or int(nxt) not in level_map:
                break
            cur = int(nxt)
        return cur

    df["root_pendant_id"] = [root_pendant(c) for c in df["CORD_ID"]]

    subs = df[df["CORD_LEVEL"] > 1].copy()
    sub_agg = subs.groupby("root_pendant_id").agg(
        n_subs=("CORD_ID", "count"),
        sub_val_sum=("cord_val", "sum"),
    ).reset_index().rename(columns={"root_pendant_id": "CORD_ID"})

    pend = df[df["CORD_LEVEL"] == 1].copy().merge(sub_agg, on="CORD_ID", how="left")
    pend["n_subs"] = pend["n_subs"].fillna(0).astype(int)
    pend["sub_val_sum"] = pend["sub_val_sum"].fillna(0.0)

    slot_rows = []
    divider_rows = []

    for okr in ["KH0192", "KH0470", "KH0469"]:
        sub_p = pend[pend["OKR_NUM"] == okr].copy()
        cl_order = sub_p.groupby("CLUSTER_ID", sort=False)["CORD_ORDINAL"].min().sort_values().index.tolist()
        cl_rank = {cid: i + 1 for i, cid in enumerate(cl_order)}
        sub_p["cl_idx"] = sub_p["CLUSTER_ID"].map(cl_rank)
        sub_p = sub_p.sort_values(["cl_idx", "CORD_ORDINAL"])
        sub_p["slot"] = sub_p.groupby("cl_idx").cumcount() + 1

        for slot, g in sub_p.groupby("slot"):
            slot_rows.append(
                {
                    "okr_num": okr,
                    "slot": int(slot),
                    "n_pendants": int(len(g)),
                    "n_zero": int((g["cord_val"] == 0).sum()),
                    "n_broken": int((g["TERMINATION"] == "B").sum()),
                    "n_knot_term": int((g["TERMINATION"] == "K").sum()),
                    "mean_len_cm": round(float(g["CORD_LENGTH"].mean()), 2),
                    "n_with_subs": int((g["n_subs"] > 0).sum()),
                    "total_subs": int(g["n_subs"].sum()),
                    "sub_val_sum": float(g["sub_val_sum"].sum()),
                    "med_val": float(g["cord_val"].median()),
                    "top_color": str(g["FULL_COLOR"].value_counts().index[0]) if len(g["FULL_COLOR"].dropna()) else "",
                }
            )

        if okr in {"KH0470", "KH0469"}:
            div_slot = 3 if okr == "KH0470" else 4
            dg = sub_p[sub_p["slot"] == div_slot]
            for r in dg.itertuples(index=False):
                divider_rows.append(
                    {
                        "okr_num": okr,
                        "divider_slot": div_slot,
                        "cluster_idx": int(r.cl_idx),
                        "cord_ordinal": int(r.CORD_ORDINAL),
                        "cord_val": float(r.cord_val),
                        "termination": str(r.TERMINATION),
                        "cord_length_cm": float(r.CORD_LENGTH) if pd.notna(r.CORD_LENGTH) else np.nan,
                        "full_color": str(r.FULL_COLOR) if pd.notna(r.FULL_COLOR) else "",
                        "n_subs": int(r.n_subs),
                    }
                )

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(slot_rows).to_csv(RESULTS_DIR / "phase2c_berlin_slot_summary.csv", index=False)
    pd.DataFrame(divider_rows).to_csv(RESULTS_DIR / "phase2c_berlin_divider_cords.csv", index=False)
    print(f"Wrote {len(slot_rows)} slot summary rows and {len(divider_rows)} divider cord rows.")


if __name__ == "__main__":
    main()
