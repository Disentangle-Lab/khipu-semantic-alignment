#!/usr/bin/env python3
"""
Phase 2G-Null [EXPLORATORY]: Full 711-Khipu KFG Familywise Max-Statistic Null
=============================================================================
Calibrates the full 711-khipu KFG unrestricted-lag Smith-Waterman sweep
(`phase2g_kfg711_oos_and_sweep.py`) against TWO full-corpus familywise nulls
(default N = 500 replicates each, configurable via --reps):

1. OBSERVED CONTROL RUN (unpermuted):
   Runs the exact same `band_cluster_pass + local_gap_align_fast + filter`
   pipeline on unpermuted data to verify it reproduces the 17 observed hits
   and exact SW scores (Paris-Lima KH0097<->KH0586 SW=431, Berlin
   KH0192<->KH0470 SW=226, KH0192<->KH0469 SW=99) before computing p_FWER.

2. STANDARD SHUFFLE NULL (`standard`, N replicates):
   Independently permutes the non-zero pendant sequence within each eligible
   khipu (preserving exact khipu lengths and value multisets).

3. STRUCTURED COLUMN-AND-BLOCK NULL (`structured`, N replicates):
   Preserves full-width CordGroups INCLUDING zeros, permutes (a) cluster order
   and (b) a consistent column-slot permutation across clusters, and filters
   zeros ONLY AFTER permuting — strictly preserving repeating column marginals
   (e.g., repeated 222/100/40 columns) and cluster-level multisets.

Note on dependence: Permutation nulls test alignment under independence of
internal sequence order across khipus; known physical duplicates or related
paired specimens remain in the corpus (explicitly noted when interpreting
p_FWER).

Outputs:
  results/phase2g_kfg711_familywise_null_{N}.csv
  results/phase2g_kfg711_familywise_pvalues.csv
"""

import argparse
import concurrent.futures
import csv
import math
import os
import pickle
import re
import time
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results"
RESULTS_DIR.mkdir(exist_ok=True)
SWEEP_CSV = RESULTS_DIR / "phase2g_kfg711_sweep.csv"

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
            s += math.exp(lg_n - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * lp + (n - i) * lq)
        return min(1.0, s)

    # Lower bound: P(X >= k | p_lo) = alpha/2  <=>  binom_cdf(p_lo, k-1) = 1 - alpha/2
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

    # Upper bound: P(X <= k | p_hi) = alpha/2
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


def load_kfg_711_sequences(data_dir: Path, cache_path: Path):
    """Load non-zero L1 pendant values + full-width CordGroups (WITH zeros) with pickle cache."""
    if cache_path.exists():
        with cache_path.open("rb") as f:
            cached = pickle.load(f)
        if cached.get("version") == 2:
            print(
                f"Loaded {len(cached['k_nz'])} eligible KFG-711 khipus from cache {cache_path.name} "
                f"(parse failures={cached['n_failed']})",
                flush=True,
            )
            return cached["k_nz"], cached["k_blocks"]

    k_nz = {}
    k_blocks = {}  # full-width blocks INCLUDING zeros
    failures = []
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

                if 8 <= len(nz_seq) <= 600:
                    rare = [v for v in nz_seq if v >= 11 and v % 10 != 0]
                    if len(rare) >= 5:
                        k_nz[kname] = np.array(nz_seq, dtype=np.int32)
                        # Full-width blocks WITH zeros preserved!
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

    print(f"Parsed {len(xlsx_files)} workbooks -> {len(k_nz)} eligible, {len(failures)} failures", flush=True)
    for kname, msg in failures[:10]:
        print(f"  [PARSE FAIL] {kname}: {msg}", flush=True)

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    with cache_path.open("wb") as f:
        pickle.dump({"version": 2, "k_nz": k_nz, "k_blocks": k_blocks, "n_failed": len(failures)}, f)
    return k_nz, k_blocks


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
                best = (fast_max, 0, 0, 0, 0.0, float("nan"))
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
        cand = (max_score, exact_rare, exact_all, n_diag, 100.0 * exact_all / n_diag, r)
        if best is None or cand[0] > best[0]:
            best = cand
    return best


def band_cluster_pass(za_pos, zb_pos, shared_vals, lb):
    """Exact same band-clustering seed filter as phase2g_kfg711_oos_and_sweep.py."""
    bins_f = {}
    bins_r = {}
    lb1 = lb - 1
    for v in shared_vals:
        pa = za_pos[v]
        pb = zb_pos[v]
        if len(pa) * len(pb) > 40:
            continue
        for ia in pa:
            for ib in pb:
                kf = (ia - ib) // 5
                nf = bins_f.get(kf, 0) + 1
                bins_f[kf] = nf
                if nf >= 7:
                    return True
                kr = (ia - (lb1 - ib)) // 5
                nr = bins_r.get(kr, 0) + 1
                bins_r[kr] = nr
                if nr >= 7:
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
            # Structured null: full-width blocks WITH zeros; permute cluster order +
            # consistent column-slot permutation across clusters, THEN filter > 0!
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
    obs_hits = []

    for ka, kb, shared_vals in _G_CAND_BASE:
        za = perm_nz[ka]
        zb = perm_nz[kb]
        # Match phase2g orientation: longer sequence first
        if len(za) < len(zb):
            ka, kb = kb, ka
            za, zb = zb, za
        if not band_cluster_pass(rare_pos[ka], rare_pos[kb], shared_vals, len(zb)):
            continue
        n_band_pass += 1
        res = local_gap_align_fast(za, zb, min_tb_score=25)
        if res is None:
            continue
        sw, erare, eall, ndiag, epct, r = res
        if sw > max_sw_all:
            max_sw_all = sw
        if erare >= 7 and epct >= 40.0 and not math.isnan(r) and r >= 0.55:
            n_hits_filt += 1
            if sw > max_sw_filt:
                max_sw_filt = sw
            if mode == "observed":
                obs_hits.append((sw, ka, kb, erare, round(epct, 1), round(r, 4)))

    if mode == "observed":
        obs_hits.sort(reverse=True)
        return rep_id, mode, max_sw_all, max_sw_filt, n_hits_filt, n_band_pass, obs_hits
    return rep_id, mode, max_sw_all, max_sw_filt, n_hits_filt, n_band_pass


def main():
    ap = argparse.ArgumentParser(description="711-Khipu KFG Familywise Max-Statistic Null (Standard + Structured)")
    ap.add_argument(
        "--data-dir",
        type=Path,
        default=Path(os.environ.get("KFG_EXCEL_DIR", "")),
        help="Directory containing the 711 KFG .xlsx workbooks (or set KFG_EXCEL_DIR env var).",
    )
    ap.add_argument("--reps", type=int, default=500, help="Number of replicates per null mode (default: 500).")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 4), help="Parallel worker count.")
    args = ap.parse_args()

    if not str(args.data_dir) or not args.data_dir.exists():
        raise FileNotFoundError(
            "Provide --data-dir or set KFG_EXCEL_DIR pointing to the directory of 711 KFG .xlsx files."
        )

    n_reps = args.reps
    cache_path = RESULTS_DIR / ".cache_kfg711_blocks_v2.pkl"

    t0 = time.time()
    k_nz, k_blocks = load_kfg_711_sequences(args.data_dir, cache_path)
    knames = sorted(k_nz.keys())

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
            cand_base.append((ka, kb, tuple(inter.keys())))
    print(f"Eligible={len(knames)}, rare-set candidates={len(cand_base)} ({time.time() - t0:.1f}s)", flush=True)

    # 1. OBSERVED CONTROL RUN (verify exact reproduction of 17 hits & SW=431/226/99)
    _init_worker(knames, k_nz, k_blocks, cand_base)
    t_obs = time.time()
    _, _, obs_max_all, obs_max_flt, obs_nhits, obs_nband, obs_hits = _run_one_rep((0, "observed", np.random.SeedSequence(BASE_SEED)))
    print(
        f"\n=== OBSERVED CONTROL RUN ({time.time() - t_obs:.2f}s) ===\n"
        f"  band_pass={obs_nband}, filtered_hits={obs_nhits}, max_sw={obs_max_flt}",
        flush=True,
    )
    for idx, h in enumerate(obs_hits[:10], 1):
        print(f"  #{idx:2d} {h[1]}<->{h[2]}: SW={h[0]}, rare={h[3]}, pct={h[4]}%, r={h[5]}", flush=True)

    # 2. Spawn independent RNG streams via SeedSequence
    ss_all = np.random.SeedSequence(BASE_SEED).spawn(2 * n_reps)
    tasks = []
    for r in range(n_reps):
        tasks.append((r, "standard", ss_all[r]))
    for r in range(n_reps):
        tasks.append((r, "structured", ss_all[n_reps + r]))

    out_null = RESULTS_DIR / f"phase2g_kfg711_familywise_null_{n_reps}.csv"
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
                    f"[last: {res[1]} band_pass={res[5]} max_sw={res[2]}/{res[3]}]",
                    flush=True,
                )
                # Checkpoint every 50 reps
                with out_null.open("w", newline="", encoding="utf-8") as f:
                    w = csv.writer(f)
                    w.writerow(["rep_id", "mode", "max_sw_all", "max_sw_filtered", "n_hits_filtered", "n_band_pass"])
                    w.writerows(null_rows)

    print(f"\nCompleted {len(null_rows)} null replicates ({n_reps} standard + {n_reps} structured) in {time.time() - t1:.1f}s")
    for mode in ("standard", "structured"):
        sub = [r for r in null_rows if r[1] == mode]
        sw_all = np.array([r[2] for r in sub])
        sw_flt = np.array([r[3] for r in sub])
        nhits = np.array([r[4] for r in sub])
        print(
            f"[{mode.upper()} NULL, N={len(sub)}] "
            f"max_sw_all: med={np.median(sw_all):.1f}, p95={np.percentile(sw_all,95):.1f}, p99={np.percentile(sw_all,99):.1f}, max={sw_all.max()} | "
            f"max_sw_filt: med={np.median(sw_flt):.1f}, p95={np.percentile(sw_flt,95):.1f}, p99={np.percentile(sw_flt,99):.1f}, max={sw_flt.max()} | "
            f"mean_FP_pairs={nhits.mean():.3f}"
        )

    std_all = np.array([r[2] for r in null_rows if r[1] == "standard"])
    std_flt = np.array([r[3] for r in null_rows if r[1] == "standard"])
    str_all = np.array([r[2] for r in null_rows if r[1] == "structured"])
    str_flt = np.array([r[3] for r in null_rows if r[1] == "structured"])

    pval_rows = []
    for rank, (sw, ka, kb, erare, epct, rval) in enumerate(obs_hits, 1):
        k_sa = int(np.sum(std_all >= sw))
        k_sf = int(np.sum(std_flt >= sw))
        k_ta = int(np.sum(str_all >= sw))
        k_tf = int(np.sum(str_flt >= sw))
        p_sa = (1 + k_sa) / (n_reps + 1)
        p_sf = (1 + k_sf) / (n_reps + 1)
        p_ta = (1 + k_ta) / (n_reps + 1)
        p_tf = (1 + k_tf) / (n_reps + 1)
        ci_sa = clopper_pearson_ci(k_sa, n_reps)
        ci_tf = clopper_pearson_ci(k_tf, n_reps)
        pval_rows.append(
            [
                rank,
                ka,
                kb,
                sw,
                erare,
                epct,
                rval,
                k_sa,
                f"{p_sa:.4f}",
                f"[{ci_sa[0]:.4f}, {ci_sa[1]:.4f}]",
                k_sf,
                f"{p_sf:.4f}",
                k_ta,
                f"{p_ta:.4f}",
                k_tf,
                f"{p_tf:.4f}",
                f"[{ci_tf[0]:.4f}, {ci_tf[1]:.4f}]",
            ]
        )

    out_p = RESULTS_DIR / "phase2g_kfg711_familywise_pvalues.csv"
    with out_p.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "rank",
                "khipu_a",
                "khipu_b",
                "sw_score",
                "exact_rare",
                "exact_pct",
                "pearson_r",
                "k_std_all",
                "p_fwer_std_all",
                "ci95_std_all",
                "k_std_filt",
                "p_fwer_std_filt",
                "k_struct_all",
                "p_fwer_struct_all",
                "k_struct_filt",
                "p_fwer_struct_filt",
                "ci95_struct_filt",
            ]
        )
        w.writerows(pval_rows)

    print(f"\nObserved Hits FWER p-values (N={n_reps}, min p={1/(n_reps+1):.4f}; wrote {out_p}):")
    for pr in pval_rows[:10]:
        print(
            f"  #{pr[0]:2d} {pr[1]}<->{pr[2]}: SW={pr[3]}, rare={pr[4]}, pct={pr[5]}%, r={pr[6]} | "
            f"p_std={pr[8]}/{pr[11]} (k={pr[7]}/{pr[10]}) | p_struct={pr[13]}/{pr[15]} (k={pr[12]}/{pr[14]}, CI95={pr[16]})"
        )


if __name__ == "__main__":
    main()
