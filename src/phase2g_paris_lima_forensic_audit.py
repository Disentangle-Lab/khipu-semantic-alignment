#!/usr/bin/env python3
"""
Phase 2G Forensic Audit: Cord-by-Cord Alignment of KH0097 (Paris) vs. KH0586 (Lima)

Candidate sister-khipu pair surfaced as #1 in the 711-khipu KFG Excel sweep:
  - KH0097 (AS084 / UR1084): Musee du Quai Branly, Paris (71.1930.19.470), 319 L1 pendants
  - KH0586 (HP055): MNAAHP, Lima (29934), 189 L1 pendants

Reads the local KFG Excel workbooks (pure stdlib zipfile + XML with column-letter
indexing to preserve empty cells), runs Smith-Waterman alignment on L1 pendant
values, classifies each aligned pair (exact, missing/broken reconstruction,
decimal-register discrepancy, or intact numerical difference), and writes:
  results/phase2g_paris_lima_alignment.csv

Note: Archival / primary-source verification (Ascher field notes, Quai Branly
photographs, Hugo Pereyra / MNAAHP documentation, and Khipu Bibliography check)
is required before drawing historical conclusions on transcription vs. real
recording differences.
"""

import csv
import os
import re
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_KFG_DIR = Path(
    os.environ.get(
        "KFG_EXCEL_DIR",
        r"C:\Users\maria\.gemini\antigravity\scratch\Khipu-ML\data\kfg_711_excel",
    )
)
OUT_CSV = REPO_ROOT / "results" / "phase2g_paris_lima_alignment.csv"


def col_to_idx(col_str: str) -> int:
    idx = 0
    for ch in col_str:
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return idx - 1


def read_cords_xlsx(path: Path):
    with zipfile.ZipFile(path, "r") as z:
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", NS):
                txt = "".join(
                    t.text or ""
                    for t in si.iter(
                        "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t"
                    )
                )
                ss.append(txt)
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        target = None
        for sh in wb.findall(".//m:sheet", NS):
            if sh.attrib["name"] == "Cords":
                rid = sh.attrib[
                    "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
                ]
                target = "xl/" + rid_to_target[rid].lstrip("/")
                break
        if target is None:
            raise ValueError(f"No Cords sheet in {path}")

        sroot = ET.fromstring(z.read(target))
        rows = []
        for row in sroot.findall(".//m:sheetData/m:row", NS):
            vals = {}
            max_c = -1
            for c in row.findall("m:c", NS):
                ref = c.attrib.get("r", "")
                m = re.match(r"([A-Z]+)", ref)
                if not m:
                    continue
                ci = col_to_idx(m.group(1))
                max_c = max(max_c, ci)
                t = c.attrib.get("t", "")
                v_el = c.find("m:v", NS)
                if t == "inlineStr":
                    txt = "".join(
                        x.text or ""
                        for x in c.iter(
                            "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t"
                        )
                    )
                    vals[ci] = txt
                elif v_el is None:
                    vals[ci] = ""
                elif t == "s":
                    vals[ci] = ss[int(v_el.text)]
                else:
                    vals[ci] = v_el.text or ""
            if max_c >= 0:
                rows.append([vals.get(i, "") for i in range(max_c + 1)])

    hdr_idx = 0
    for i, r in enumerate(rows[:10]):
        if "Cord_Name" in r or "Value" in r:
            hdr_idx = i
            break
    hdr = rows[hdr_idx]
    out = []
    for r in rows[hdr_idx + 1 :]:
        d = {hdr[j]: (r[j] if j < len(r) else "") for j in range(len(hdr))}
        cn = d.get("Cord_Name", "").strip()
        if re.match(r"^p\d+$", cn):
            out.append(d)
    return out


def to_int(val: str) -> int:
    try:
        return int(float(val))
    except (ValueError, TypeError):
        return 0


def smith_waterman(v1, v2):
    n, m = len(v1), len(v2)
    H = [[0] * (m + 1) for _ in range(n + 1)]
    TB = [[0] * (m + 1) for _ in range(n + 1)]
    best = (0, 0, 0)
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            sc = (4 if v1[i - 1] >= 10 else 1) if v1[i - 1] == v2[j - 1] else -3
            d = H[i - 1][j - 1] + sc
            u = H[i - 1][j] - 3
            l = H[i][j - 1] - 3
            mx = max(0, d, u, l)
            H[i][j] = mx
            if mx == 0:
                TB[i][j] = 0
            elif mx == d:
                TB[i][j] = 1
            elif mx == u:
                TB[i][j] = 2
            else:
                TB[i][j] = 3
            if mx > best[0]:
                best = (mx, i, j)

    aln = []
    _, i, j = best
    while i > 0 and j > 0 and TB[i][j] != 0:
        if TB[i][j] == 1:
            aln.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif TB[i][j] == 2:
            aln.append((i - 1, None))
            i -= 1
        else:
            aln.append((None, j - 1))
            j -= 1
    aln.reverse()
    return best[0], aln


def classify_pair(c97, c586, v97, v586):
    if c97 is None:
        return "gap_only_KH0586"
    if c586 is None:
        return "gap_only_KH0097"
    if v97 == v586:
        return "exact_match"
    t97 = c97.get("Termination", "").strip()
    t586 = c586.get("Termination", "").strip()
    col97 = c97.get("Color", "").strip()
    if col97 == "PK" and t97 in ("?", "", "B"):
        return "KH0097_missing_or_broken"
    if t97 == "B" and t586 != "B":
        return "KH0097_broken"
    if t586 == "B" and t97 != "B":
        return "KH0586_broken"
    return "intact_value_diff"


def main():
    p97 = DEFAULT_KFG_DIR / "KH0097.xlsx"
    p586 = DEFAULT_KFG_DIR / "KH0586.xlsx"
    if not p97.exists() or not p586.exists():
        raise FileNotFoundError(
            f"Missing KFG Excel files in {DEFAULT_KFG_DIR}. "
            "Set KFG_EXCEL_DIR to the directory containing KH0097.xlsx and KH0586.xlsx."
        )

    c97 = read_cords_xlsx(p97)
    c586 = read_cords_xlsx(p586)
    v97 = [to_int(x.get("Value", "")) for x in c97]
    v586 = [to_int(x.get("Value", "")) for x in c586]

    score, aln = smith_waterman(v97, v586)

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    counts = {}
    with OUT_CSV.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "aln_step",
                "status",
                "kh0097_cord",
                "kh0097_val",
                "kh0097_term",
                "kh0097_color",
                "kh0097_knots",
                "kh0586_cord",
                "kh0586_val",
                "kh0586_term",
                "kh0586_color",
                "kh0586_knots",
            ]
        )
        for step, (a, b) in enumerate(aln, 1):
            x = c97[a] if a is not None else None
            y = c586[b] if b is not None else None
            vx = v97[a] if a is not None else ""
            vy = v586[b] if b is not None else ""
            st = classify_pair(x, y, vx, vy)
            counts[st] = counts.get(st, 0) + 1
            w.writerow(
                [
                    step,
                    st,
                    x.get("Cord_Name", "") if x else "",
                    vx,
                    x.get("Termination", "") if x else "",
                    x.get("Color", "") if x else "",
                    x.get("Knots", "") if x else "",
                    y.get("Cord_Name", "") if y else "",
                    vy,
                    y.get("Termination", "") if y else "",
                    y.get("Color", "") if y else "",
                    y.get("Knots", "") if y else "",
                ]
            )

    print(f"KH0097 L1={len(c97)}, KH0586 L1={len(c586)}, SW score={score}, aligned={len(aln)}")
    for k, v in sorted(counts.items()):
        print(f"  {k:28s}: {v}")
    print(f"Wrote {OUT_CSV}")


if __name__ == "__main__":
    main()
