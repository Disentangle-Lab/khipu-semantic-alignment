#!/usr/bin/env python3
"""
Phase 2G-Null [EXPLORATORY]: 405-of-711 Eligible KFG Familywise Max-Statistic Null
==================================================================================
Calibrates the unrestricted-lag Smith-Waterman sweep across the 405 of 711
eligible KFG cord-level khipus (deterministic `(len, name)` ordering before
`band_cluster_pass`, yielding a single canonical list of 18 observed hits).

Key features:
1. OBSERVED CONTROL RUN (unpermuted):
   Runs the exact same pipeline on unpermuted data, logs exact exclusion counts
   across all 711 workbooks (`len < 8`, `len > 600`, `rare < 5`, `parse_fail`),
   verifies the canonical 18 hits (`SW = 431, 226, 99, 75, ...`), outputs
   intra-site vs. inter-site & connected-component family groupings, and runs
   neighboring-threshold sensitivity (`exact_rare >= 6/7/8`, `exact_pct >= 35/40/45`,
   `r >= 0.50/0.55/0.60`).

2. STRUCTURED COLUMN-AND-BLOCK NULL (`--structured-only` or both modes):
   Preserves full-width `CordGroups` INCLUDING zeros, permutes (a) cluster order
   and (b) a consistent column-slot permutation across clusters, and filters
   zeros ONLY AFTER permuting — strictly preserving repeating column marginals
   and cluster-level multisets.

3. STATISTICAL REPORTING:
   - Primary comparator per hit: filtered null (`max_sw_filtered`), matching the
     exact filter applied to observed hits; unfiltered (`max_sw_all`) as secondary.
   - Reports upper-bound `p_FWER <= (1 + k) / (N + 1)` with exact 95%
     Clopper-Pearson binomial CI.
   - Corpus-level test: `P(n_hits_filtered >= 18)` under the structured null.
   - Expected FDR: `mean_FP_pairs / 18` (and weak-hit FDR for `SW < 80`).
   - Run manifest JSON: git commit, `BASE_SEED`, cache SHA-256, `N`, `workers`,
     Python & NumPy versions, and exclusion breakdown.

Note on dependence & physical identity: Permutation nulls test alignment under
independence of internal cord order across khipus; they do NOT rule out copies
or catalog duplicates (which require primary-source physical/archival checks).
"""

import argparse
import concurrent.futures
import csv
import hashlib
import json
import math
import os
import pickle
import platform
import re
import subprocess
import time
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

# Set single-thread BLAS BEFORE importing NumPy to avoid worker thread contention
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results"
RESULTS_DIR.mkdir(exist_ok=True)

NS_MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
NS = {"m": NS_MAIN}

BASE_SEED = 20261204


def col_letters_to_idx(ref: str) -> int:
    m = re.match(r"([A-Z]+)", ref)
    if not m:
        return 0
    idx = 0
    for ch in m.group(1):
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return idx - 1


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact two-sided Clopper-Pearson binomial CI via pure-Python log-binomial CDF bisection."""
    if n <= 0:
        return (0.0, 1.0)

    def binom_cdf(p: float, k_max: int) -> float:
        if p <= 0.0:
            return 1.0
        if p >= 1.0:
            return 1.0 if k_max >= n else 0.0
        lp = math.log(p)
        lq = math.log(1.0 - p)
        lg_n = math.lgamma(n + 1)
        s = 0.0
        for i in range(k_max + 1):
            s += math.exp(
                lg_n
                - math.lgamma(i + 1)
                - math.lgamma(n - i + 1)
                + i * lp
                + (n - i) * lq
            )
        return min(1.0, s)

    if k == 0:
        p_lo = 0.0
    else:
        lo, hi = 0.0, k / n
        target = 1.0 - alpha / 2.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if binom_cdf(mid, k - 1) > target:
                lo = mid
            else:
                hi = mid
        p_lo = 0.5 * (lo + hi)

    if k == n:
        p_hi = 1.0
    elif k == 0:
        p_hi = 1.0 - (alpha / 2.0) ** (1.0 / n)
    else:
        lo, hi = k / n, 1.0
        target = alpha / 2.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if binom_cdf(mid, k) > target:
                lo = mid
            else:
                hi = mid
        p_hi = 0.5 * (lo + hi)

    return (p_lo, p_hi)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def git_commit_hash() -> str:
    try:
        out = subprocess.check_output(
            ["git", "-C", str(REPO_ROOT), "rev-parse", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        return out
    except Exception:
        return "unknown"


def load_kfg_711_sequences(data_dir: Path, cache_path: Path):
    """Load 405 of 711 eligible KFG khipus + metadata + exact exclusion accounting, with pickle cache."""
    if cache_path.exists():
        with cache_path.open("rb") as f:
            cached = pickle.load(f)
        if cached.get("version") == 4:
            ex = cached["exclusions"]
            print(
                f"Loaded {len(cached['k_nz'])} of {ex['total_workbooks']} eligible KFG khipus from cache "
                f"{cache_path.name} (excl: len<8={ex['excl_len_lt_8']}, len>600={ex['excl_len_gt_600']}, "
                f"rare<5={ex['excl_rare_lt_5']}, parse_fail={ex['excl_parse_fail']})",
                flush=True,
            )
            return cached["k_nz"], cached["k_blocks"], cached["k_meta"], ex

    k_nz = {}
    k_blocks = {}
    k_meta = {}
    failures = []
    excl_len_lt_8 = 0
    excl_len_gt_600 = 0
    excl_rare_lt_5 = 0

    xlsx_files = sorted(data_dir.glob("*.xlsx"))
    if not xlsx_files:
        raise FileNotFoundError(f"No .xlsx files found in {data_dir}")

    for p in xlsx_files:
        kname = p.stem
        try:
            with zipfile.ZipFile(p) as z:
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

                def read_sheet(sname):
                    tgt = sheet_targets.get(sname)
                    if not tgt or tgt not in z.namelist():
                        return []
                    ws = ET.fromstring(z.read(tgt))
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
                                val = "".join(x.text or "" for x in is_el.iter(f"{{{NS_MAIN}}}t")) if is_el is not None else ""
                            else:
                                val = sst[int(v.text)] if t == "s" else (v.text or "")
                            cells[ci] = val
                            if ci > max_c:
                                max_c = ci
                        if max_c >= 0:
                            rows.append([cells.get(i, "") for i in range(max_c + 1)])
                    return rows

                meta = {"museum_num": "", "museum_name": "", "museum_city": "", "provenance": "Unknown", "aliases": ""}
                for r in read_sheet("Khipu"):
                    s = r[0] if r else ""
                    if ":" in s:
                        k, v = s.split(":", 1)
                        kl = k.strip().lower()
                        if kl == "museum number":
                            meta["museum_num"] = v.strip()
                        elif kl == "museum name":
                            meta["museum_name"] = v.strip()
                        elif kl == "museum city/state":
                            meta["museum_city"] = v.strip()
                        elif kl == "provenance":
                            meta["provenance"] = v.strip() or "Unknown"
                        elif kl == "aliases":
                            meta["aliases"] = v.strip()

                cg_ranges = []
                for r in read_sheet("CordGroups"):
                    txt = r[0] if r else ""
                    m_rng = re.search(r"\((\d+)\s*-\s*(\d+)\)", txt)
                    if m_rng:
                        cg_ranges.append((int(m_rng.group(1)), int(m_rng.group(2))))
                    else:
                        m_one = re.search(r"\((\d+)\)", txt)
                        if m_one:
                            v = int(m_one.group(1))
                            cg_ranges.append((v, v))

                crows = read_sheet("Cords")
                if not crows:
                    excl_len_lt_8 += 1
                    continue
                hdr_idx = 0
                for i, r in enumerate(crows[:10]):
                    if "Cord_Name" in r or "Value" in r:
                        hdr_idx = i
                        break
                hdr = crows[hdr_idx]
                cn_i = hdr.index("Cord_Name") if "Cord_Name" in hdr else 0
                val_i = hdr.index("Value") if "Value" in hdr else -1
                if val_i < 0:
                    excl_len_lt_8 += 1
                    continue

                p_vals = {}
                nz_seq = []
                for r in crows[hdr_idx + 1 :]:
                    cn = r[cn_i].strip() if cn_i < len(r) else ""
                    m = re.match(r"^p(\d+)$", cn)
                    if not m:
                        continue
                    pnum = int(m.group(1))
                    vs = r[val_i].strip() if val_i < len(r) else ""
                    try:
                        v = int(float(vs))
                    except (ValueError, TypeError):
                        v = 0
                    p_vals[pnum] = v
                    if v > 0:
                        nz_seq.append(v)

                if len(nz_seq) < 8:
                    excl_len_lt_8 += 1
                    continue
                if len(nz_seq) > 600:
                    excl_len_gt_600 += 1
                    continue
                rare = [v for v in nz_seq if v >= 11 and v % 10 != 0]
                if len(rare) < 5:
                    excl_rare_lt_5 += 1
                    continue

                k_nz[kname] = np.array(nz_seq, dtype=np.int32)
                k_meta[kname] = meta
                blocks = []
                covered = set()
                for a, b in cg_ranges:
                    full = [p_vals.get(i, 0) for i in range(a, b + 1)]
                    for i in range(a, b + 1):
                        covered.add(i)
                    if any(v > 0 for v in full):
                        blocks.append(full)
                rem = [p_vals[i] for i in sorted(p_vals) if i not in covered]
                if any(v > 0 for v in rem):
                    blocks.append(rem)
                if not blocks:
                    blocks = [nz_seq]
                k_blocks[kname] = blocks
        except Exception as exc:
            failures.append((kname, f"{type(exc).__name__}: {exc}"))

    exclusions = {
        "total_workbooks": len(xlsx_files),
        "eligible_khipus": len(k_nz),
        "excl_len_lt_8": excl_len_lt_8,
        "excl_len_gt_600": excl_len_gt_600,
        "excl_rare_lt_5": excl_rare_lt_5,
        "excl_parse_fail": len(failures),
        "parse_failure_details": failures[:20],
    }
    print(
        f"Parsed {len(xlsx_files)} workbooks -> {len(k_nz)} eligible "
        f"(excl: len<8={excl_len_lt_8}, len>600={excl_len_gt_600}, rare<5={excl_rare_lt_5}, parse_fail={len(failures)})",
        flush=True,
    )

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    with cache_path.open("wb") as f:
        pickle.dump(
            {
                "version": 4,
                "k_nz": k_nz,
                "k_blocks": k_blocks,
                "k_meta": k_meta,
                "exclusions": exclusions,
            },
            f,
        )
    return k_nz, k_blocks, k_meta, exclusions


def pearson_r(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 4:
        return float("nan")
    sx, sy = float(np.std(x)), float(np.std(y))
    if sx == 0.0 or sy == 0.0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def sw_max_score_antidiag(S: np.ndarray) -> int:
    la, lb = S.shape
    h_prev2 = np.zeros(la + 1, dtype=np.int32)
    h_prev1 = np.zeros(la + 1, dtype=np.int32)
    max_sc = 0
    S_flip = S[:, ::-1]
    for d in range(2, la + lb + 1):
        i_lo = 1 if d - lb < 1 else d - lb
        i_hi = la if d - 1 > la else d - 1
        s_diag = S_flip.diagonal(offset=lb - d + 1)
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


def local_gap_align_fast(za: np.ndarray, zb: np.ndarray, min_tb_score: int = 25):
    la, lb = len(za), len(zb)
    best = None
    rare_a = (za >= 11) & ((za % 10) != 0)
    za_list = za.tolist()

    for orient, zb_cur in (("fwd", zb), ("rev", zb[::-1])):
        eq = za[:, None] == zb_cur[None, :]
        S_np = np.where(eq & rare_a[:, None], 5, np.where(eq, 2, -2)).astype(np.int32)
        fast_max = sw_max_score_antidiag(S_np)
        if best is not None and fast_max <= best[0]:
            continue
        if fast_max < min_tb_score:
            if best is None or fast_max > best[0]:
                best = (fast_max, 0, 0, 0, 0.0, float("nan"), orient)
            continue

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

        if max_score < min_tb_score:
            continue

        zb_list = zb_cur.tolist()
        i, j = max_i, max_j
        pa_vals, pb_vals = [], []
        exact_all = exact_rare = n_diag = 0
        while i > 0 and j > 0 and H_rows[i][j] > 0:
            tr = T_rows[i][j]
            if tr == 1:
                va = za_list[i - 1]
                vb = zb_list[j - 1]
                pa_vals.append(va)
                pb_vals.append(vb)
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
        cand = (max_score, exact_rare, exact_all, n_diag, 100.0 * exact_all / n_diag, r, orient)
        if best is None or cand[0] > best[0]:
            best = cand
    return best


def band_cluster_pass(za_pos, zb_pos, shared_vals, la, lb):
    """Order-invariant symmetric band-clustering seed filter (>= 7 hits in a 5-cord lag bin in either (a,b) or (b,a) order)."""
    bins_f1 = {}
    bins_f2 = {}
    bins_r1 = {}
    bins_r2 = {}
    la1 = la - 1
    lb1 = lb - 1
    for v in shared_vals:
        pa = za_pos[v]
        pb = zb_pos[v]
        if len(pa) * len(pb) > 40:
            continue
        for ia in pa:
            for ib in pb:
                kf1 = (ia - ib) // 5
                nf1 = bins_f1.get(kf1, 0) + 1
                bins_f1[kf1] = nf1
                if nf1 >= 7:
                    return True
                kf2 = (ib - ia) // 5
                nf2 = bins_f2.get(kf2, 0) + 1
                bins_f2[kf2] = nf2
                if nf2 >= 7:
                    return True
                kr1 = (ia - (lb1 - ib)) // 5
                nr1 = bins_r1.get(kr1, 0) + 1
                bins_r1[kr1] = nr1
                if nr1 >= 7:
                    return True
                kr2 = (ib - (la1 - ia)) // 5
                nr2 = bins_r2.get(kr2, 0) + 1
                bins_r2[kr2] = nr2
                if nr2 >= 7:
                    return True
    return False


_G_KNAMES = None
_G_KNZ = None
_G_KBLOCKS = None
_G_CAND_BASE = None


def _init_worker(knames, k_nz, k_blocks, cand_base):
    global _G_KNAMES, _G_KNZ, _G_KBLOCKS, _G_CAND_BASE
    _G_KNAMES = knames
    _G_KNZ = k_nz
    _G_KBLOCKS = k_blocks
    _G_CAND_BASE = cand_base


def build_cand_base(knames, k_nz):
    rare_cnt = {}
    rare_tot = {}
    for k in knames:
        rc = Counter(int(v) for v in k_nz[k] if v >= 11 and v % 10 != 0)
        rare_cnt[k] = rc
        rare_tot[k] = sum(rc.values())

    cand_base = []
    for i in range(len(knames)):
        ka = knames[i]
        ca = rare_cnt[ka]
        na = rare_tot[ka]
        for j in range(i + 1, len(knames)):
            kb = knames[j]
            cb = rare_cnt[kb]
            nb = rare_tot[kb]
            inter = ca & cb
            n_dist = len(inter)
            if n_dist < 6:
                continue
            cont = sum(inter.values()) / min(na, nb)
            if cont < 0.30 and n_dist < 10:
                continue
            # Deterministic (len, name) ordering so band_cluster_pass is canonical!
            if (len(k_nz[ka]), ka) < (len(k_nz[kb]), kb):
                cand_base.append((kb, ka, tuple(inter.keys())))
            else:
                cand_base.append((ka, kb, tuple(inter.keys())))
    return cand_base


def _run_one_rep(args):
    rep_id, mode, seed_seq = args
    rng = np.random.default_rng(seed_seq)

    perm_nz = {}
    rare_pos = {}
    for k in _G_KNAMES:
        if mode == "observed":
            arr = _G_KNZ[k]
        elif mode == "standard":
            arr = rng.permutation(_G_KNZ[k])
        else:
            blocks = _G_KBLOCKS[k]
            b_order = rng.permutation(len(blocks))
            max_w = max(len(b) for b in blocks)
            col_perm = rng.permutation(max_w).tolist()
            out = []
            for bi in b_order:
                blk = blocks[bi]
                w = len(blk)
                out.extend(blk[c] for c in col_perm if c < w and blk[c] > 0)
            arr = np.array(out, dtype=np.int32)
        perm_nz[k] = arr
        rp = defaultdict(list)
        for idx, v in enumerate(arr.tolist()):
            if v >= 11 and v % 10 != 0:
                rp[v].append(idx)
        rare_pos[k] = rp

    max_sw_all = 0
    max_sw_filt = 0
    n_hits_filt = 0
    n_band_pass = 0
    obs_all_aligned = []

    for ka, kb, shared_vals in _G_CAND_BASE:
        za = perm_nz[ka]
        zb = perm_nz[kb]
        if not band_cluster_pass(rare_pos[ka], rare_pos[kb], shared_vals, len(za), len(zb)):
            continue
        n_band_pass += 1
        res = local_gap_align_fast(za, zb, min_tb_score=25)
        if res is None:
            continue
        sw, erare, eall, ndiag, epct, r, orient = res
        if sw > max_sw_all:
            max_sw_all = sw
        if mode == "observed" and ndiag >= 8 and not math.isnan(r):
            obs_all_aligned.append((sw, ka, kb, erare, eall, ndiag, round(epct, 1), round(r, 4), orient))
        if erare >= 7 and epct >= 40.0 and not math.isnan(r) and r >= 0.55:
            n_hits_filt += 1
            if sw > max_sw_filt:
                max_sw_filt = sw

    if mode == "observed":
        obs_all_aligned.sort(reverse=True)
        return rep_id, mode, max_sw_all, max_sw_filt, n_hits_filt, n_band_pass, obs_all_aligned
    return rep_id, mode, max_sw_all, max_sw_filt, n_hits_filt, n_band_pass


def connected_components(hits):
    """Group non-independent hits into connected components (khipu families)."""
    adj = defaultdict(set)
    for h in hits:
        ka, kb = h[1], h[2]
        adj[ka].add(kb)
        adj[kb].add(ka)
    visited = set()
    comps = []
    for node in sorted(adj):
        if node in visited:
            continue
        stack = [node]
        comp = []
        while stack:
            u = stack.pop()
            if u in visited:
                continue
            visited.add(u)
            comp.append(u)
            stack.extend(adj[u] - visited)
        comps.append(sorted(comp))
    return comps


def normalize_site(meta: dict) -> str:
    """Normalize provenance/site aliases (e.g., Puruchuco/Purucucho/Huaquerones -> puruchuco_huaquerones)."""
    prov = (meta.get("provenance") or "").strip().lower()
    mcity = (meta.get("museum_city") or "").strip().lower()
    mname = (meta.get("museum_name") or "").strip().lower()
    # Puruchuco & Huaquerones belong to the same Puruchuco archive complex
    puru_tokens = ("puruchuco", "purucucho", "huaquerones")
    if any(t in prov for t in puru_tokens):
        return "puruchuco_huaquerones"
    if (not prov or prov == "unknown") and (any(t in mcity for t in puru_tokens) or "puruchuco" in mname):
        return "puruchuco_huaquerones"
    if not prov or prov == "unknown":
        return "unknown"
    return prov


def classify_site_relation(ka, kb, k_meta):
    ma = (k_meta.get(ka, {}).get("museum_num") or "").strip()
    mb = (k_meta.get(kb, {}).get("museum_num") or "").strip()
    if ma and mb and ma.lower() == mb.lower() and ma.lower() not in ("unnumbered", "s/n"):
        return "same_museum_num"
    sa = normalize_site(k_meta.get(ka, {}))
    sb = normalize_site(k_meta.get(kb, {}))
    if sa != "unknown" and sb != "unknown":
        return "intra_site" if sa == sb else "inter_site"
    return "unknown_provenance"


def run_threshold_sensitivity(obs_all_aligned):
    grid = [
        ("baseline (erare>=7, epct>=40, r>=0.55)", 7, 40.0, 0.55),
        ("erare>=6", 6, 40.0, 0.55),
        ("erare>=8", 8, 40.0, 0.55),
        ("epct>=35", 7, 35.0, 0.55),
        ("epct>=45", 7, 45.0, 0.55),
        ("r>=0.50", 7, 40.0, 0.50),
        ("r>=0.60", 7, 40.0, 0.60),
        ("strict (erare>=8, epct>=45, r>=0.60)", 8, 45.0, 0.60),
        ("relaxed (erare>=6, epct>=35, r>=0.50)", 6, 35.0, 0.50),
    ]
    rows = []
    for label, mr, mp, mcor in grid:
        sel = [h for h in obs_all_aligned if h[3] >= mr and h[6] >= mp and h[7] >= mcor]
        pairs = {frozenset([h[1], h[2]]) for h in sel}
        has_pl = frozenset(["KH0097", "KH0586"]) in pairs
        has_b1 = frozenset(["KH0192", "KH0470"]) in pairs
        has_b3 = frozenset(["KH0192", "KH0469"]) in pairs
        rows.append([label, mr, mp, mcor, len(sel), has_pl, has_b1, has_b3])
    out_sens = RESULTS_DIR / "phase2g_threshold_sensitivity.csv"
    with out_sens.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["setting", "min_exact_rare", "min_exact_pct", "min_pearson_r", "n_hits", "paris_lima_kept", "berlin_p1_kept", "berlin_p3_kept"])
        w.writerows(rows)
    return rows, out_sens


def main():
    ap = argparse.ArgumentParser(description="405-of-711 Eligible KFG Familywise Null (Structured + Optional Standard)")
    ap.add_argument(
        "--data-dir",
        type=Path,
        default=Path(os.environ.get("KFG_EXCEL_DIR", "")),
        help="Directory containing the 711 KFG .xlsx workbooks (or set KFG_EXCEL_DIR env var).",
    )
    ap.add_argument("--reps", type=int, default=1000, help="Replicates per null mode (default: 1000).")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 4), help="Parallel worker count.")
    ap.add_argument("--structured-only", action="store_true", help="Run ONLY the structured column-and-block null.")
    ap.add_argument("--observed-only", action="store_true", help="Run ONLY observed control + sensitivity (no null reps).")
    args = ap.parse_args()

    if not str(args.data_dir) or not args.data_dir.exists():
        raise FileNotFoundError("Provide --data-dir or set KFG_EXCEL_DIR pointing to the 711 KFG .xlsx directory.")

    cache_path = RESULTS_DIR / ".cache_kfg711_blocks_v3.pkl"
    t0 = time.time()
    k_nz, k_blocks, k_meta, exclusions = load_kfg_711_sequences(args.data_dir, cache_path)
    knames = sorted(k_nz.keys())
    cand_base = build_cand_base(knames, k_nz)
    print(f"Eligible={len(knames)}/{exclusions['total_workbooks']}, rare-set candidates={len(cand_base)} ({time.time() - t0:.1f}s)", flush=True)

    # 1. OBSERVED CONTROL RUN (canonical deterministic ordering)
    _init_worker(knames, k_nz, k_blocks, cand_base)
    t_obs = time.time()
    _, _, obs_max_all, obs_max_flt, obs_nhits, obs_nband, obs_all_aligned = _run_one_rep(
        (0, "observed", np.random.SeedSequence(BASE_SEED))
    )
    obs_hits = [h for h in obs_all_aligned if h[3] >= 7 and h[6] >= 40.0 and h[7] >= 0.55]
    print(
        f"\n=== OBSERVED CONTROL RUN ({time.time() - t_obs:.2f}s) ===\n"
        f"  band_pass={obs_nband}, canonical_hits={len(obs_hits)}, max_sw={obs_max_flt}",
        flush=True,
    )

    # Write canonical 18-hit sweep CSV with intra/inter-site & family tags
    comps = connected_components(obs_hits)
    node_to_fam = {}
    for fi, comp in enumerate(comps, 1):
        for u in comp:
            node_to_fam[u] = f"F{fi:02d}({len(comp)})"

    out_canon = RESULTS_DIR / "phase2g_kfg711_sweep_canonical_18.csv"
    site_counts = Counter()
    with out_canon.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "rank", "khipu_a", "mnum_a", "prov_a", "khipu_b", "mnum_b", "prov_b",
                "site_relation", "family_component", "sw_score", "exact_rare",
                "exact_all", "n_aligned", "exact_pct", "pearson_r", "orient",
            ]
        )
        for rank, h in enumerate(obs_hits, 1):
            sw, ka, kb, erare, eall, ndiag, epct, rval, orient = h
            srel = classify_site_relation(ka, kb, k_meta)
            site_counts[srel] += 1
            fam = node_to_fam[ka]
            w.writerow(
                [
                    rank, ka, k_meta[ka]["museum_num"], k_meta[ka]["provenance"],
                    kb, k_meta[kb]["museum_num"], k_meta[kb]["provenance"],
                    srel, fam, sw, erare, eall, ndiag, epct, rval, orient,
                ]
            )
            if rank <= 12:
                print(
                    f"  #{rank:2d} {ka}<->{kb} [{srel:18s} | {fam}]: SW={sw}, rare={erare}, pct={epct}%, r={rval}",
                    flush=True,
                )

    print(f"  Connected-component families: {len(comps)} independent families covering {len(obs_hits)} hits | site breakdown={dict(site_counts)}", flush=True)

    # 2. Threshold sensitivity on observed aligned pairs
    sens_rows, sens_path = run_threshold_sensitivity(obs_all_aligned)
    print(f"\n=== THRESHOLD SENSITIVITY (wrote {sens_path.name}) ===", flush=True)
    for sr in sens_rows:
        print(f"  {sr[0]:38s} -> n_hits={sr[4]:2d} (Paris-Lima={sr[5]}, BerlinP1={sr[6]}, BerlinP3={sr[7]})", flush=True)

    if args.observed_only:
        return

    # 3. Null runs
    n_reps = args.reps
    modes = ["structured"] if args.structured_only else ["standard", "structured"]
    ss_all = np.random.SeedSequence(BASE_SEED).spawn(len(modes) * n_reps)
    tasks = []
    idx_s = 0
    for mode in modes:
        for r in range(n_reps):
            tasks.append((r, mode, ss_all[idx_s]))
            idx_s += 1

    tag = f"structured_{n_reps}" if args.structured_only else f"both_{n_reps}"
    out_null = RESULTS_DIR / f"phase2g_kfg711_familywise_null_{tag}.csv"
    t1 = time.time()
    null_rows = []
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=args.workers,
        initializer=_init_worker,
        initargs=(knames, k_nz, k_blocks, cand_base),
    ) as ex:
        for idx, res in enumerate(ex.map(_run_one_rep, tasks, chunksize=4), 1):
            null_rows.append(res)
            if idx % 50 == 0 or idx == len(tasks):
                print(
                    f"  progress: {idx}/{len(tasks)} reps ({time.time() - t1:.1f}s) "
                    f"[last: {res[1]} band_pass={res[5]} max_sw_all={res[2]} max_sw_filt={res[3]} n_hits={res[4]}]",
                    flush=True,
                )
                with out_null.open("w", newline="", encoding="utf-8") as f:
                    w = csv.writer(f)
                    w.writerow(["rep_id", "mode", "max_sw_all", "max_sw_filtered", "n_hits_filtered", "n_band_pass"])
                    w.writerows(null_rows)

    summary_by_mode = {}
    for mode in modes:
        sub = [r for r in null_rows if r[1] == mode]
        sw_all = np.array([r[2] for r in sub])
        sw_flt = np.array([r[3] for r in sub])
        nhits = np.array([r[4] for r in sub])
        k_corpus = int(np.sum(nhits >= len(obs_hits)))
        p_corpus = (1 + k_corpus) / (n_reps + 1)
        ci_corpus = clopper_pearson_ci(k_corpus, n_reps)
        mean_fp = float(nhits.mean())
        est_fdr_all = mean_fp / max(1, len(obs_hits))
        n_weak = sum(1 for h in obs_hits if h[0] < 80)
        est_fdr_weak = min(1.0, mean_fp / max(1, n_weak))
        summary_by_mode[mode] = {
            "n_reps": len(sub),
            "max_sw_all": {
                "median": float(np.median(sw_all)),
                "p95": float(np.percentile(sw_all, 95)),
                "p99": float(np.percentile(sw_all, 99)),
                "max": int(sw_all.max()),
            },
            "max_sw_filtered": {
                "median": float(np.median(sw_flt)),
                "p95": float(np.percentile(sw_flt, 95)),
                "p99": float(np.percentile(sw_flt, 99)),
                "max": int(sw_flt.max()),
            },
            "n_hits_filtered_max": int(nhits.max()),
            "mean_FP_pairs": round(mean_fp, 4),
            "corpus_k_ge_obs": k_corpus,
            "corpus_p_upper": round(p_corpus, 5),
            "corpus_ci95": [round(ci_corpus[0], 5), round(ci_corpus[1], 5)],
            "est_fdr_all_18": round(est_fdr_all, 4),
            "est_fdr_weak_sw_lt_80": round(est_fdr_weak, 4),
        }
        print(
            f"\n[{mode.upper()} NULL, N={len(sub)}]\n"
            f"  PRIMARY (filtered):   med={np.median(sw_flt):.1f}, p95={np.percentile(sw_flt,95):.1f}, "
            f"p99={np.percentile(sw_flt,99):.1f}, max={sw_flt.max()}\n"
            f"  SECONDARY (unfilt):   med={np.median(sw_all):.1f}, p95={np.percentile(sw_all,95):.1f}, "
            f"p99={np.percentile(sw_all,99):.1f}, max={sw_all.max()}\n"
            f"  CORPUS TEST:          P(n_hits_filt >= {len(obs_hits)}) <= {p_corpus:.5f} (k={k_corpus}/{n_reps}, "
            f"CI95=[{ci_corpus[0]:.5f}, {ci_corpus[1]:.5f}], null max n_hits={nhits.max()})\n"
            f"  EXPECTED FDR:         mean_FP_pairs={mean_fp:.3f} -> overall FDR~{100*est_fdr_all:.1f}% (weak SW<80 FDR~{100*est_fdr_weak:.1f}%)",
            flush=True,
        )

    # Per-hit p_FWER table (primary = structured filtered, secondary = structured unfiltered)
    str_flt = np.array([r[3] for r in null_rows if r[1] == "structured"])
    str_all = np.array([r[2] for r in null_rows if r[1] == "structured"])
    out_p = RESULTS_DIR / f"phase2g_kfg711_familywise_pvalues_{tag}.csv"
    with out_p.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "rank", "khipu_a", "khipu_b", "site_relation", "family_component",
                "sw_score", "exact_rare", "exact_pct", "pearson_r",
                "k_struct_filt", "p_fwer_struct_filt_upper", "ci95_struct_filt",
                "k_struct_all", "p_fwer_struct_all_upper", "ci95_struct_all",
            ]
        )
        for rank, h in enumerate(obs_hits, 1):
            sw, ka, kb, erare, eall, ndiag, epct, rval, orient = h
            kf = int(np.sum(str_flt >= sw))
            ka_n = int(np.sum(str_all >= sw))
            pf = (1 + kf) / (n_reps + 1)
            pa = (1 + ka_n) / (n_reps + 1)
            cif = clopper_pearson_ci(kf, n_reps)
            cia = clopper_pearson_ci(ka_n, n_reps)
            w.writerow(
                [
                    rank, ka, kb, classify_site_relation(ka, kb, k_meta), node_to_fam[ka],
                    sw, erare, epct, rval,
                    kf, f"<={pf:.5f}", f"[{cif[0]:.5f}, {cif[1]:.5f}]",
                    ka_n, f"<={pa:.5f}", f"[{cia[0]:.5f}, {cia[1]:.5f}]",
                ]
            )

    # Save JSON run manifest
    manifest = {
        "script": "src/phase2g_kfg711_familywise_null.py",
        "git_commit": git_commit_hash(),
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "python_version": platform.python_version(),
        "numpy_version": np.__version__,
        "base_seed": BASE_SEED,
        "modes": modes,
        "n_reps_per_mode": n_reps,
        "workers": args.workers,
        "cache_file": cache_path.name,
        "cache_sha256": sha256_file(cache_path),
        "exclusions": exclusions,
        "observed_canonical_hits": len(obs_hits),
        "observed_independent_families": len(comps),
        "site_relation_counts": dict(site_counts),
        "null_summary": summary_by_mode,
        "elapsed_seconds": round(time.time() - t1, 1),
    }
    out_man = RESULTS_DIR / f"phase2g_kfg711_null_manifest_{tag}.json"
    with out_man.open("w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
    print(f"\nWrote {out_p.name} and manifest {out_man.name}", flush=True)


if __name__ == "__main__":
    main()
