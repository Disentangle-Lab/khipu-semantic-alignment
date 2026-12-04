#!/usr/bin/env python3
"""
Phase 2G [EXPLORATORY]: Full 711-Khipu KFG Cord-Level Sweep & Out-of-Sample KB Validation
=========================================================================================
Uses all 711 cord-level Excel workbooks from KFG (`khipufieldguide.com/databook/excel_khipus/`,
shared by Ashok Khosla, Dec 2026) via fast column-indexed XML parsing:

1. Out-of-Sample (OOS) Validation of Phase 2D (Dark-Dye Breakage & Zero Censoring)
   on the ~94 KFG-only khipus completely disjoint from OKR v2.1.0, plus full 711-khipu
   summary stratified by PrimaryCord fiber (`CN` cotton vs. `CL` camelid).
2. Full 711 x 711 (252,405 pairs) Unrestricted-Lag Gap-Tolerant Subsequence Sweep
   (Smith-Waterman using KFG's vertical-position-aware `Value` column) to test:
   - Whether any NEW paired khipus or split-ledger hubs emerge involving the ~94
     KFG-only specimens, and
   - Whether the Berlin paired set (`KH0192 <-> KH0470 + KH0469`) remains the unique
     disjoint multi-source hub across all 711 khipus.

Outputs:
- results/phase2g_kfg711_sweep.csv
- results/phase2g_kfg711_hubs.csv
- results/phase2g_kfg711_oos_kb_breakage.csv
"""

import csv
import math
import re
import sqlite3
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

KFG_711_DIR = Path(r"C:\Users\maria\.gemini\antigravity\scratch\Khipu-ML\data\kfg_711_excel")
OKR_DB = Path(
    r"C:\Users\maria\.gemini\antigravity\scratch\Khipu-ML\data\open-khipu-repository-2.1.0\data\khipu.db"
)
REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results"
RESULTS_DIR.mkdir(exist_ok=True)

NS_MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
NS = {"m": NS_MAIN}


def col_letters_to_idx(ref: str) -> int:
    m = re.match(r"([A-Z]+)", ref)
    if not m:
        return 0
    idx = 0
    for ch in m.group(1):
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return idx - 1


def parse_kfg_workbook(path: Path) -> dict:
    """Fast XML reader for KFG Excel workbook (Khipu, PrimaryCord, Cords)."""
    with zipfile.ZipFile(path) as z:
        sst = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", NS):
                sst.append("".join(t.text or "" for t in si.iter(f"{{{NS_MAIN}}}t")))

        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rid_map = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        sheet_targets = {}
        for sh in wb.findall(".//m:sheet", NS):
            name = sh.attrib["name"]
            rid = sh.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
            target = rid_map[rid].lstrip("/")
            if not target.startswith("xl/"):
                target = "xl/" + target
            sheet_targets[name] = target

        def read_rows(sheet_name: str):
            target = sheet_targets.get(sheet_name)
            if not target or target not in z.namelist():
                return []
            ws = ET.fromstring(z.read(target))
            rows = []
            for row in ws.findall(".//m:sheetData/m:row", NS):
                cells = {}
                max_c = -1
                for c in row.findall("m:c", NS):
                    ci = col_letters_to_idx(c.attrib.get("r", "A1"))
                    t = c.attrib.get("t", "")
                    v = c.find("m:v", NS)
                    if v is None:
                        is_el = c.find("m:is", NS)
                        val = (
                            "".join(x.text or "" for x in is_el.iter(f"{{{NS_MAIN}}}t"))
                            if is_el is not None
                            else ""
                        )
                    else:
                        val = sst[int(v.text)] if t == "s" else (v.text or "")
                    cells[ci] = val
                    if ci > max_c:
                        max_c = ci
                if max_c >= 0:
                    rows.append([cells.get(i, "") for i in range(max_c + 1)])
            return rows

        meta = {"name": path.stem, "aliases": "", "museum_num": "", "provenance": "", "fiber": ""}
        for r in read_rows("Khipu"):
            s = r[0] if r else ""
            if ":" in s:
                k, v = s.split(":", 1)
                kl = k.strip().lower()
                if kl == "name":
                    meta["name"] = v.strip()
                elif kl == "aliases":
                    meta["aliases"] = v.strip()
                elif kl == "museum number":
                    meta["museum_num"] = v.strip()
                elif kl == "provenance":
                    meta["provenance"] = v.strip()
        for r in read_rows("PrimaryCord"):
            s = r[0] if r else ""
            if s.lower().startswith("fiber:"):
                meta["fiber"] = s.split(":", 1)[1].strip().upper()

        cords_rows = read_rows("Cords")
        pendants = []
        subs = []
        if cords_rows:
            hdr = [h.strip().lower() for h in cords_rows[0]]
            idx_name = hdr.index("cord_name") if "cord_name" in hdr else 0
            idx_len = hdr.index("length") if "length" in hdr else 4
            idx_term = hdr.index("termination") if "termination" in hdr else 5
            idx_col = hdr.index("color") if "color" in hdr else 7
            idx_val = hdr.index("value") if "value" in hdr else 8
            for r in cords_rows[1:]:
                if len(r) <= idx_name:
                    continue
                cn = r[idx_name].strip()
                if not cn:
                    continue
                term = r[idx_term].strip().upper() if len(r) > idx_term else ""
                col = r[idx_col].strip().upper() if len(r) > idx_col else ""
                c1 = re.split(r"[:/\-\s]", col)[0] if col else ""
                try:
                    val = int(float(r[idx_val])) if len(r) > idx_val and r[idx_val] != "" else 0
                except Exception:
                    val = 0
                try:
                    clen = float(r[idx_len]) if len(r) > idx_len and r[idx_len] != "" else float("nan")
                except Exception:
                    clen = float("nan")
                rec = {"cn": cn, "term": term, "col": col, "c1": c1, "val": val, "len": clen}
                if re.match(r"^p\d+$", cn):
                    pendants.append(rec)
                elif re.match(r"^p\d+s", cn):
                    subs.append(rec)

        return {"meta": meta, "pendants": pendants, "subs": subs}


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
    var_w = n * (n + 1) * (2 * n + 1) / 24.0 - float(np.sum(counts * (counts**2 - 1))) / 48.0
    if var_w <= 0:
        return n, float("nan"), float("nan"), float("nan")
    z = (w_pos - mean_w) / math.sqrt(var_w)
    r_rb = (w_pos - w_neg) / (w_pos + w_neg)
    return n, z, r_rb, normal_two_sided_p(z)


def pearson_r(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 4:
        return float("nan")
    sx, sy = float(np.std(x)), float(np.std(y))
    if sx == 0.0 or sy == 0.0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def local_gap_align(za: np.ndarray, zb: np.ndarray):
    la, lb = len(za), len(zb)
    best = None
    for orient, zb_cur in (("fwd", zb), ("rev", zb[::-1])):
        H = np.zeros((la + 1, lb + 1), dtype=np.int32)
        T = np.zeros((la + 1, lb + 1), dtype=np.int8)
        eq = za[:, None] == zb_cur[None, :]
        rare_a = (za >= 11) & ((za % 10) != 0)
        S = np.where(eq & rare_a[:, None], 5, np.where(eq, 2, -2)).astype(np.int32)
        max_score = max_i = max_j = 0
        for i in range(1, la + 1):
            s_row = S[i - 1]
            h_prev = H[i - 1]
            h_curr = H[i]
            t_curr = T[i]
            for j in range(1, lb + 1):
                d = h_prev[j - 1] + s_row[j - 1]
                u = h_prev[j] - 2
                l = h_curr[j - 1] - 2
                v = tr = 0
                if d > v:
                    v, tr = d, 1
                if u > v:
                    v, tr = u, 2
                if l > v:
                    v, tr = l, 3
                h_curr[j] = v
                t_curr[j] = tr
                if v > max_score:
                    max_score, max_i, max_j = v, i, j
        if max_score < 25:
            continue
        i, j = max_i, max_j
        pa, pb, a_idx = [], [], []
        ex_all = ex_rare = n_diag = 0
        while i > 0 and j > 0 and H[i, j] > 0:
            tr = T[i, j]
            if tr == 1:
                va, vb = int(za[i - 1]), int(zb_cur[j - 1])
                pa.append(va)
                pb.append(vb)
                a_idx.append(i - 1)
                n_diag += 1
                if va == vb:
                    ex_all += 1
                    if va >= 11 and va % 10 != 0:
                        ex_rare += 1
                i -= 1
                j -= 1
            elif tr == 2:
                i -= 1
            else:
                j -= 1
        if n_diag < 8:
            continue
        r = pearson_r(np.array(pa, dtype=float), np.array(pb, dtype=float))
        cand = {
            "sw_score": int(max_score),
            "exact_rare": ex_rare,
            "exact_all": ex_all,
            "n_aligned": n_diag,
            "exact_pct": round(100.0 * ex_all / n_diag, 1),
            "pearson_r": round(r, 4) if not math.isnan(r) else float("nan"),
            "orient": orient,
            "a_start": min(a_idx),
            "a_end": max(a_idx),
        }
        if best is None or cand["sw_score"] > best["sw_score"]:
            best = cand
    return best


def main():
    # Identify OKR v2.1.0 OKR_NUMs to separate KFG-only OOS khipus
    con = sqlite3.connect(str(OKR_DB))
    okr_set = set(r[0].strip() for r in con.execute("SELECT OKR_NUM FROM khipu_main") if r[0])
    con.close()

    xlsx_files = sorted(KFG_711_DIR.glob("*.xlsx"))
    print(f"Parsing {len(xlsx_files)} KFG 711 Excel workbooks...", flush=True)
    khipus = {}
    for p in xlsx_files:
        data = parse_kfg_workbook(p)
        kname = data["meta"]["name"] or p.stem
        # Check if disjoint from OKR v2.1.0 (neither name nor any alias in okr_set)
        tokens = [kname] + [x.strip() for x in data["meta"]["aliases"].split(",") if x.strip()]
        is_kfg_only = not any(t in okr_set for t in tokens)
        data["is_kfg_only"] = is_kfg_only
        khipus[kname] = data

    kfg_only_names = [k for k, d in khipus.items() if d["is_kfg_only"]]
    print(f"Loaded {len(khipus)} khipus ({len(kfg_only_names)} strictly KFG-only OOS, disjoint from OKR v2.1.0).", flush=True)

    # --- PART 1: OOS KB BREAKAGE VALIDATION ON KFG-ONLY KHIPUS (+ FULL 711) ---
    oos_rows = []
    print("\n=== PART 1: DARK-DYE (KB) BREAKAGE IN KFG-ONLY OOS vs. FULL KFG 711 ===")
    for label, subset_keys in [
        ("KFG-only OOS (disjoint from OKR)", kfg_only_names),
        ("Full KFG 711 (all)", list(khipus.keys())),
        ("KFG-only OOS Cotton (PrimaryCord CN)", [k for k in kfg_only_names if khipus[k]["meta"]["fiber"] == "CN"]),
        ("Full KFG 711 Cotton (PrimaryCord CN)", [k for k in khipus if khipus[k]["meta"]["fiber"] == "CN"]),
        ("Full KFG 711 Camelid (PrimaryCord CL/A/L/W)", [k for k in khipus if khipus[k]["meta"]["fiber"] in {"CL", "A", "L", "W"}]),
    ]:
        kb_p = [c for k in subset_keys for c in khipus[k]["pendants"] if c["c1"] == "KB" and c["term"]]
        w_p = [c for k in subset_keys for c in khipus[k]["pendants"] if c["c1"] == "W" and c["term"]]
        kb_brk = 100.0 * sum(c["term"] == "B" for c in kb_p) / len(kb_p) if kb_p else float("nan")
        w_brk = 100.0 * sum(c["term"] == "B" for c in w_p) / len(w_p) if w_p else float("nan")

        # Within-khipu paired KB vs W/AB
        d_brk, d_unk, d_unk_i = [], [], []
        for k in subset_keys:
            pends = [c for c in khipus[k]["pendants"] if c["term"]]
            dk = [c for c in pends if c["c1"] == "KB"]
            lt = [c for c in pends if c["c1"] in {"W", "AB"}]
            if len(dk) >= 3 and len(lt) >= 3:
                d_brk.append(sum(c["term"] == "B" for c in dk) / len(dk) - sum(c["term"] == "B" for c in lt) / len(lt))
                d_unk.append(sum(c["val"] == 0 for c in dk) / len(dk) - sum(c["val"] == 0 for c in lt) / len(lt))
                dki = [c for c in dk if c["term"] != "B"]
                lti = [c for c in lt if c["term"] != "B"]
                if len(dki) >= 3 and len(lti) >= 3:
                    d_unk_i.append(sum(c["val"] == 0 for c in dki) / len(dki) - sum(c["val"] == 0 for c in lti) / len(lti))

        arr = np.array(d_brk)
        nb, zb, rb, pb = wilcoxon_signed_rank(arr)
        print(
            f"  [{label}]\n"
            f"    Raw: KB broken={kb_brk:5.1f}% (n={len(kb_p):4d}) vs W broken={w_brk:5.1f}% (n={len(w_p):5d})\n"
            f"    Paired KB vs W/AB: khipus={len(arr):3d} (KB>lt={int(np.sum(arr>0))}/{nb}), "
            f"mean Δbrk={100*np.mean(arr) if len(arr) else float('nan'):+6.2f} pp, Z={zb:+5.2f}, p={pb:.2e}"
        )
        oos_rows.append(
            {
                "subset": label,
                "n_kb_pendants": len(kb_p),
                "kb_broken_pct": round(kb_brk, 2) if not math.isnan(kb_brk) else "",
                "n_w_pendants": len(w_p),
                "w_broken_pct": round(w_brk, 2) if not math.isnan(w_brk) else "",
                "paired_khipus": len(arr),
                "paired_kb_gt_light": int(np.sum(arr > 0)),
                "paired_nonzero": nb,
                "mean_delta_broken_pp": round(100 * float(np.mean(arr)), 2) if len(arr) else "",
                "wilcoxon_p": pb,
            }
        )

    with open(RESULTS_DIR / "phase2g_kfg711_oos_kb_breakage.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(oos_rows[0].keys()))
        w.writeheader()
        w.writerows(oos_rows)

    # --- PART 2: FULL 711 x 711 UNRESTRICTED-LAG SMITH-WATERMAN SWEEP ---
    k_nz, k_rare, k_rpos = {}, {}, {}
    for kname, d in khipus.items():
        seq = [c["val"] for c in d["pendants"] if c["val"] > 0]
        if len(seq) < 8 or len(seq) > 600:
            continue
        arr = np.array(seq, dtype=int)
        rc = Counter(int(x) for x in arr if x >= 11 and x % 10 != 0)
        if sum(rc.values()) < 5:
            continue
        rp = defaultdict(list)
        for idx, v in enumerate(arr):
            if v >= 11 and v % 10 != 0:
                rp[int(v)].append(idx)
        k_nz[kname] = arr
        k_rare[kname] = rc
        k_rpos[kname] = dict(rp)

    names = sorted(k_nz.keys())
    cand_pairs = []
    for i in range(len(names)):
        a = names[i]
        ca = k_rare[a]
        na = sum(ca.values())
        rpa = k_rpos[a]
        for j in range(i + 1, len(names)):
            b = names[j]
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
            rpb = k_rpos[b]
            lb = len(k_nz[b])
            bins_f, bins_r = Counter(), Counter()
            for v in inter:
                pa, pb_l = rpa[v], rpb[v]
                if len(pa) * len(pb_l) > 40:
                    continue
                for ia in pa:
                    for ib in pb_l:
                        bins_f[(ia - ib) // 5] += 1
                        bins_r[(ia - (lb - 1 - ib)) // 5] += 1
            best_bin = max(
                (bins_f.most_common(1)[0][1] if bins_f else 0),
                (bins_r.most_common(1)[0][1] if bins_r else 0),
            )
            if best_bin >= 7:
                cand_pairs.append((a, b, cont))

    print(f"\n=== PART 2: 711 x 711 SWEEP ({len(names)} eligible khipus, {len(cand_pairs)} band-clustered pairs) ===", flush=True)
    hits = []
    for a, b, cont in cand_pairs:
        ma, mb = (a, b) if len(k_nz[a]) >= len(k_nz[b]) else (b, a)
        res = local_gap_align(k_nz[ma], k_nz[mb])
        if res is None:
            continue
        r_val = res["pearson_r"]
        if math.isnan(r_val) or r_val < 0.55 or res["exact_rare"] < 7 or res["exact_pct"] < 40.0:
            continue
        involve_new = khipus[ma]["is_kfg_only"] or khipus[mb]["is_kfg_only"]
        hits.append(
            {
                "master_kfg": ma,
                "master_mnum": khipus[ma]["meta"]["museum_num"],
                "master_prov": khipus[ma]["meta"]["provenance"],
                "master_kfg_only": khipus[ma]["is_kfg_only"],
                "query_kfg": mb,
                "query_mnum": khipus[mb]["meta"]["museum_num"],
                "query_prov": khipus[mb]["meta"]["provenance"],
                "query_kfg_only": khipus[mb]["is_kfg_only"],
                "involves_kfg_only": involve_new,
                "sw_score": res["sw_score"],
                "exact_rare": res["exact_rare"],
                "exact_all": res["exact_all"],
                "n_aligned": res["n_aligned"],
                "exact_pct": res["exact_pct"],
                "pearson_r": r_val,
                "orient": res["orient"],
                "master_span": f"{res['a_start']}-{res['a_end']}",
            }
        )

    hits.sort(key=lambda x: (x["sw_score"], x["exact_rare"]), reverse=True)
    with open(RESULTS_DIR / "phase2g_kfg711_sweep.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(hits[0].keys()))
        w.writeheader()
        w.writerows(hits)

    print(f"Found {len(hits)} high-confidence pairs across all 711 KFG khipus ({sum(h['involves_kfg_only'] for h in hits)} involving KFG-only khipus):")
    for idx, h in enumerate(hits[:25], start=1):
        tag = " [NEW KFG-ONLY!]" if h["involves_kfg_only"] else ""
        print(
            f"#{idx:2d} | {h['master_kfg']}({h['master_mnum']}) <-> {h['query_kfg']}({h['query_mnum']}) | "
            f"SW={h['sw_score']:3d} | rare={h['exact_rare']:2d} | ex={h['exact_all']:2d}/{h['n_aligned']:2d} ({h['exact_pct']:4.1f}%) | "
            f"r={h['pearson_r']:6.4f} | {h['orient']} [{h['master_span']}]{tag}"
        )

    # Disjoint multi-source hubs
    by_m = defaultdict(list)
    for h in hits:
        by_m[h["master_kfg"]].append(h)
    hubs = []
    for mk, lst in by_m.items():
        if len(lst) < 2:
            continue
        for i in range(len(lst)):
            a0, a1 = map(int, lst[i]["master_span"].split("-"))
            for j in range(i + 1, len(lst)):
                b0, b1 = map(int, lst[j]["master_span"].split("-"))
                ov = max(0, min(a1, b1) - max(a0, b0) + 1)
                if ov / max(1, min(a1 - a0 + 1, b1 - b0 + 1)) <= 0.20:
                    hubs.append(
                        {
                            "master_kfg": mk,
                            "query1": lst[i]["query_kfg"],
                            "span1": lst[i]["master_span"],
                            "sw1": lst[i]["sw_score"],
                            "query2": lst[j]["query_kfg"],
                            "span2": lst[j]["master_span"],
                            "sw2": lst[j]["sw_score"],
                        }
                    )
    with open(RESULTS_DIR / "phase2g_kfg711_hubs.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["master_kfg", "query1", "span1", "sw1", "query2", "span2", "sw2"])
        w.writeheader()
        w.writerows(hubs)
    print(f"\nDisjoint multi-source hubs across all 711 KFG khipus: {len(hubs)}")
    for hb in hubs:
        print(" ", hb)


if __name__ == "__main__":
    main()
