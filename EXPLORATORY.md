# Exploratory Post-Hoc Extensions (`[EXPLORATORY]`)

> **Date executed:** 2026-11-27 (post-hoc, executed after Phase 1 `PREREGISTRATION.md` was recorded)  
> **Scope:** All analyses below are explicitly designated **`[EXPLORATORY]`** and should be treated as hypothesis-generating or independently replicated candidate findings rather than pre-specified confirmatory tests.

---

## 1. Step 1–2 Hardening Extensions (`src/step1_2_hardening.py`)

1. **Exact intra-row subsidiary slot permutation (`primary_86`, `N_PERM = 5,000`):** Replaces the asymptotic chi-square test mentioned in Step 2 with exact intra-row permutations (`p >= 1/5001 = 0.0002` per specimen). Result: **`27 / 38` (`71.1%`)** on raw counts and **`26 / 34` (`76.5%`)** on binary presence pass BH-FDR `q < 0.05` (exact binomial vs. 5% nominal rate: `p = 2.84e-29`; [`results/step2_subsidiary_perm_5000.csv`](results/step2_subsidiary_perm_5000.csv)).
2. **Outlier functional enrichment (two-sided Fisher exact):** Deterministic geometric outliers (`OUT`, `21 / 86`) are enriched in official calendar khipus (`KFG10 + UR006/KH0242`: `3/21` vs. `1/65`, `OR = 10.67`, `p = 0.0435`) and KFG Part B newly identified paired khipus (`4/21` vs. `2/65`, `OR = 7.41`, `p = 0.0294`), whereas unsupervised HDBSCAN noise (`45 / 86`) shows no enrichment (`OR = 0.29–0.43`, all `p > 0.34`; [`results/step2_outlier_enrichment_fisher.csv`](results/step2_outlier_enrichment_fisher.csv)).
3. **Archive color-complexity & lot audit:** Verifies that within-archive color matches involve complex/dyed codes (Pachacámac `k=6`: `58.3%` complex; `k=9`: `72.2%`; Incahuasi `k=3`: `54.6%` within-site vs. `21.0%` between-site across distinct excavation units), while documenting museum-lot caveats (`KH0469`/`KH0470` in Berlin `VA 63038`, `KH0152`/`KH0156` in consecutive Berlin numbers `VA16635`/`VA16636`; [`results/step1_cells_detailed_audit.csv`](results/step1_cells_detailed_audit.csv)).

---

## 2. Phase 2A — Five Candidate Hierarchical Subsidiary Regularities (`src/phase2a_subsidiary_grammar.py`, `src/p0_audits_and_power.py`)

### Deduplication & Multiple-Testing Control Across the Five Candidate Regularities

To prevent inflation from known or putative duplicate/paired specimens, all five candidate regularities were re-evaluated after removing `9` duplicate/paired specimens (`KH0483`, `KH0304`, `KH0473`, `KH0469`, `KH0470`, `KH0156`, `KH0305`, `KH0503`, `KH0504`; see [`results/phase2a_dedup_effect_sizes.csv`](results/phase2a_dedup_effect_sizes.csv)). Every primary test below operates at the **khipu level** (including `R5`, using the khipu-level Wilcoxon test `p = 1.06e-03` across `137` khipus rather than treating `1,070` sibling pairs as independent). Both **Benjamini–Hochberg FDR (`q_bh_5reg`)** and **Holm–Bonferroni (`p_holm_5reg`)** corrections were applied across the five primary tests. **Multiplicity caveat:** because these five regularities were defined post-hoc after inspecting the corpus, Holm/BH over `m = 5` tests controls only the reported family and **underestimates the broader exploratory multiplicity**; blind KFG-only out-of-sample replication (`n = 36` workbooks) serves as the primary guard against overfitting.

| Candidate Regularity | Deduplicated OKR Sample (Khipu-Level) | Effect Size & 95% CI | Primary Khipu-Level Test & `p` | BH `q` (5 tests) | Holm `p` (5 tests) | Blind KFG-Only OOS (`n=27` khipus, `605` subs) |
| :--- | :--- | :--- | :--- | :---: | :---: | :--- |
| **R1: Slot-locked subsidiary presence** | `39 / 83` khipus (`47.0%`) | `47.0%` (Wilson 95% CI `36.6–57.6%`) passing individual BH `q < 0.05` (`N_PERM = 2,000`, `p_min = 1/2001`) | Exact binomial vs. `5%`: `p = 1.47e-28` | `7.35e-28` | `7.35e-28` | **`5 / 6` (`83.3%`)** BH `q < 0.05` (`p = 1.80e-06`) |
| **R2: 4th-axis subsidiary color** (strict `sub != parent`) | `44 / 65` khipus (`67.7%` pos.) | Median `+3.69 pp` (boot 95% CI `+0.72` to `+7.67`); `r_rb = +0.635`, `Z = +4.35` | Asymptotic Wilcoxon: `p = 1.36e-05` | `2.26e-05` | `4.08e-05` | `3 / 5` pos., median `+18.1 pp` (`QU021 +23.2 pp` non-parent) |
| **R3: 5th-axis subsidiary numeric homology** | `41 / 73` khipus (`56.2%` pos.) | Median excess `R² = +5.13 pp` (**boot 95% CI `-2.02` to `+11.67`, includes 0**); `r_rb = +0.428`, `Z = +3.18` | Asymptotic Wilcoxon: `p = 1.47e-03` | `1.47e-03` | `2.12e-03` | **`5 / 5` (`100%`)** pos. (`AS005`: `R²=0.500` vs `0.156`, `p=0.019`) |
| **R4: Hierarchical decay `L1 → L2`** | `363` khipus (`7,971` pairs) | Median khipu `frac(L2 < L1) = 77.8%` (95% CI `70.0–81.0%`), `r_rb = +0.561`, `Z = +8.93` (pair-level `71.6%`, `r_rb = -0.633`, `Z = -46.6`, asymptotic `p < 1e-300`) | Asymptotic Wilcoxon (khipu): `p = 2.41e-19` | `6.03e-19` | `9.64e-19` | **`72.4%`** (`n=402`, `p = 1.15e-32`; khipu med `87.1%`, `p = 1.94e-04`) |
| **R5: Vertical descending sibling order** (`ΔAP ≥ 3 cm` contrast) | **`84 / 137` khipus** (`697 / 1,070` pairs at `ΔAP ≥ 3 cm`) | Khipu median `64.7%` (`84/137 > 50%`); descriptive pair contrast `65.1%` (Wilson 95% CI `62.2–67.9%`) vs. `46.7%` negative control at `ΔAP = 0 cm` (`Δ = +18.5 pp`, 6 catalogers) | **Khipu-level Wilcoxon: `p = 1.06e-03`** *(descriptive pair binomial `p = 2.49e-23` does not account for within-khipu clustering)* | `1.33e-03` | `2.12e-03` | KFG omits `ATTACH_POS` (`55.2%` mixed height; consistent with `ΔAP = 0` ctrl) |

*Note on `R3` uncertainty:* Although the signed-rank test (`p = 1.47e-03`, `r_rb = +0.428`) and KFG OOS (`5/5` positive) favor positive excess `R²`, the bootstrap 95% CI for the OKR median (`-2.02` to `+11.67 pp`) spans zero, so `R3` should be treated as a modest, heterogeneous candidate signal rather than a uniform rule.

*Auxiliary deduplicated subtests (`results/phase2a_dedup_aux_tests.csv`):*
- **R4c (Non-trivial exact part-whole summation, `parent >= 10`, `>= 2` knotted subsidiaries):** `24` exact hits across `n = 1,230` parents vs. `9.92` expected under within-khipu shuffle null (`2.42×` enrichment; **`p = 0.0002`** at `N_PERM = 5,000`, minimum possible `p = 1/5001`).
- **Rejected artifact (cataloger control):** An apparent `R → V` attachment asymmetry (`72.1%` flip) was traced to a single cataloger (`tania`, `1,041 / 1,390` pairs across `6` khipus); all other catalogers showed `> 90%` parent `R/V` conservation.
- **Regional variation across 8 archives (`results/phase2a_regional_subsidiary_dialects.csv`):** Exact mirror rate (`sub == parent`) varies across sites (`χ² = 191.3`, `p = 8.12e-38`: Incahuasi `19.8%` / Huacho `20.4%` vs. Nazca/Ica/Pachacámac `5.6–5.7%`), and khipu-level median attachment height varies significantly (Kruskal–Wallis `H = 21.75`, `p = 0.0028`: Santa Valley `8.5 cm`, Puruchuco `4.8 cm` vs. `0.5–1.5 cm` elsewhere).

---

## 3. Phase 2C — Descriptive `611 × 611` Pair Sweep (`src/phase2c_pair_discovery.py`)

### Sweep Scope, Exact Pre-Filter (`538` Pairs), and Selection-Bias Disclosure

Across the `611` OKR v2.1.0 khipus (`611 × 610 / 2 = 186,355` total possible unordered pairs), `run_corpus_rare_number_sweep()` restricts to khipus with `≥ 5` rare non-round pendant values (`val >= 11` and `val % 10 != 0`) and evaluates every pair passing a deterministic pre-filter:
- `n_rare_dist >= 5` distinct shared rare values, **AND**
- `rare_dice >= 0.25` **OR** `n_rare_dist >= 10`.

Exactly **`538` pairs** pass this filter and are recorded in [`results/phase2c_corpus_pair_sweep.csv`](results/phase2c_corpus_pair_sweep.csv), ranked by `ord_rare_ex` (exact ordered rare-number matches across lags `[-10, +10]` in forward/reversed orientation) and `rare_dice`. **Multiplicity & selection disclosure:** because these pairs were surfaced from an `~186k`-pair corpus sweep without sweep-wide multiple-testing correction, all Phase 2C findings below are presented **descriptively via their discovery rank** among the `538` filtered pairs; the cell-shuffling `p <= 1e-4` values reported for the Berlin triptych halves are **conditional post-selection permutations** (not adjusted for the `~186k`-pair search). Full empirical null calibration of the entire sweep is deferred to the companion OKR↔KFG concordance study (`v1.1.0`).

### Descriptive Discovery Ranks & Putative Berlin Links (`DUPLICATE_FLAG = 0`)

The sweep recovers known controls (`#2/538` `AS125/UR247`, `#7–8/538` Incahuasi `UR255/UR267A` & `UR256/UR267B`, plus `UR066/UR067` and Puruchuco `UR064/UR068`) and surfaces two putative unflagged Berlin museum links pending archival verification:

1. **Putative Berlin Split-Ledger Triptych (3 physical artifacts):**
   - **Sweep Rank `#1 / 538` (`ord_rare_ex = 36` vs. highest background pair `#4 / 538` at `ord_rare_ex = 8`):** Piece 1 master `KH0192` (`AS175`/`UR1175`, Berlin `VA 42518`, Pachacámac, `45` groups of `5` = **Part 1 [Groups 1–21]** + **Part 2 [Groups 22–24, internal Part-3 summary bridge]** + **Part 3 [Groups 25–45]**, median length `65 cm`, `114` subsidiaries) ↔ Piece 2 `KH0470` (`UR233`, Berlin `VA 63038 b`, Huacho, `21` groups of `6` with a `100%`-zero spacer column, median length `40.0 cm`, `18` subsidiaries) matching Part 1 on **`88 / 104` (`84.6%`)** exact cells (`r = 0.9823`, `ρ = 0.9795`, conditional post-selection `p <= 1/10001 = 1e-4`; physical length Mann–Whitney `p = 6.21e-28`).
   - **Targeted Berlin lot `VA 63038` follow-up (outside `±10` sweep lag):** Piece 3 `KH0469` (`UR232`, Berlin `VA 63038(B)`, Huacho, `21` groups of `6` with zero spacer, median length `51.5 cm`, `9` subsidiaries) matches `UR1175` Part 3 (Groups 25–45) on **`73 / 105` (`69.5%`)** exact cells (`r = 0.9446`, `ρ = 0.9565`, conditional post-selection `p <= 1/10001 = 1e-4`; physical length Mann–Whitney `p = 1.20e-06`).
   - **Part 2 verification (`results/phase2c_part2_va63038_check.csv`):** `UR1175` Part 2 (Groups 22–24, 15 cords) correlates strongly internally with the column-by-column 7-set sums of Part 3 (`r = 0.990, 0.995, 0.978`, confirming Ascher's Note 5), and **does not appear** in any of the three khipus of Berlin lot `VA 63038` (`UR231/KH0468`, `UR232/KH0469`, `UR233/KH0470`; max `2/15` matches).
2. **Putative unflagged reversed physical duplicate (`KH0121` ↔ `KH0473`, Sweep Rank `#3 / 538`):** Reading `KH0473` (`UR237`, Berlin `VA 66834`, provenance unknown) in reverse matches `KH0121` (`AS107`/`UR1107`, Berlin `VA 24370(B)`, Márquez) on **`27 / 29` (`93.1%`)** pendant values (`ρ = 0.9332`, `ord_rare_ex = 9`, `rare_dice = 0.900`) and physical cord lengths (`r = 0.9767`, median `|Δlen| = 1.5 cm`, `66.5` vs. `66.2 cm`). This **suggests** the same Berlin physical artifact was cataloged twice in opposite directions and **suggests** Márquez provenance for `UR237`, pending verification against Ethnologisches Museum Berlin inventory records. *(Dec 2026 update: Karen Thompson confirmed this coalescence had been traced internally in KFG without formal academic publication, and Ashok Khosla's updated 711-khipu KFG staging `khipu_summary.csv` now lists `KH0121` with `aliases = "UR1107, AS107, UR237, KH0473"` and `museum_num = VA66834`.)*

### Phase 2C Follow-Up (Dec 2026): Structural Divider Cords & Slot 1–2 Subsidiary Restriction in the Berlin Triptych

Prompted by Karen Thompson's structural observation (pers. comm., Dec 2026; cross-checked against her *Khipu Bibliography*, DOI `10.26188/25661322`, which indicates the `KH0192` ↔ `KH0469`/`KH0470` link has not been previously published), `src/phase2c_berlin_dividers.py` audits slot-level structure across all three khipus (`results/phase2c_berlin_slot_summary.csv`, `results/phase2c_berlin_divider_cords.csv`):

- **Strict Slot 1–2 subsidiary restriction (100% across all three khipus):** In `KH0192` (`5`-cord clusters, `114` subsidiaries), `45 / 45` Slot-1 pendants (`64` subs, sum `979`) and `44 / 45` Slot-2 pendants (`50` subs, sum `1,315`) carry subsidiaries, with **`0 / 134` (`0%`)** on Slots 3–5. The same restriction holds in `KH0470` (`18` subs, all on Slots 1–2, including three exact value matches with `KH0192` Slot-1 subsidiaries in groups 16, 20, and 21: `6`, `7`, `6`; `0 / 79` on Slots 3–6) and `KH0469` (`9` unknotted `KB` subs, all on Slot 1; `0 / 104` on Slots 2–6).
- **Inserted unknotted divider cords sharing the `KB` dark-brown signature:** Converting `KH0192`'s 5-column layout into 6-column layouts, `KH0470` inserts a divider at **Slot 3** (separating subsidiary-bearing Slots 1–2 from non-subsidiary Slots 3–5) and `KH0469` inserts a divider at **Slot 4** (between `KH0192` Slots 3 and 4):
  - In `KH0469` Slot 4, **`21 / 21` (`100%`)** are unknotted (`val = 0`) and colored **`KB:MB` (`16`) or `KB:AB` (`5`)**; `19 / 21` (`90.5%`) are broken (`mean = 13.1 cm`, vs. `42.7–64.4 cm` and `95–100%` intact in the other 5 slots), and **both intact cords** (clusters 13 and 20, `37.5 cm` and `26.0 cm`) are also unknotted (`val = 0`).
  - In `KH0470` Slot 3, **`19 / 21` (`90.5%`)** are unknotted (`val = 0`; the 2 exceptions occur in shortened 4- and 5-cord clusters lacking the divider); the first three clusters are likewise **`KB:MB`/`KB:AB`** and are the **only 3 broken cords** in that column (`16.5`, `2.0`, `36.0 cm`), before switching to intact unknotted `KB:AB:W`/`LG:AB` cords (`40–62.5 cm`).
  - Together, the intact unknotted controls and shared `KB` dye signature indicate that both inserted columns functioned as **unknotted structural divider cords**, with `KB` dark-brown dye brittleness (or deliberate cutting) accounting for the selective breakage.

---

## 4. Phase 2D — Corpus-Wide Dark-Dye Preservation & Zero-Value Censoring Audit (`src/phase2d_dark_dye_breakage.py`)

Testing the heritage-science mechanism of **Milillo et al. (2023)** (*Heritage* 6(3): 2355–2378, `doi:10.3390/heritage6030124` — iron-mordanted dark/black threads degrading via oxidative/acid hydrolysis) across all `611` OKR v2.1.0 khipus (`36,992` level-1 pendants and `15,224` subsidiaries with valid color and termination; [`results/phase2d_color_tier_summary.csv`](results/phase2d_color_tier_summary.csv), [`results/phase2d_top_colors_breakage.csv`](results/phase2d_top_colors_breakage.csv), [`results/phase2d_within_khipu_paired.csv`](results/phase2d_within_khipu_paired.csv)):

- **`KB` (dark brown) has the highest breakage rate in OKR:** Among all Ascher primary colors with `n ≥ 200` pendants, **`KB`** ranks **`#1`** in breakage at **`37.74%`** (`n = 1,868`, median length `30.5 cm`) vs. **`12.59%`** for white **`W`** (`n = 10,764`, median `36.0 cm`). Across OKR's built-in `ascher_color_dc` darkness tiers, breakage rises monotonically from **Tier 1 (`12.59%`)** → **Tier 2 (`17.20%`)** → **Tier 3 (`17.97%`)** → **Tier 4 (`26.08%`)**.
- **Within-khipu paired tests (eliminating site, museum, humidity, and cataloger confounding):**
  - **Dark (`T4–T5`) vs. Light (`T1–T2`)** (`219` khipus): `126 / 176` non-zero khipus show higher dark breakage (**mean `Δ = +16.06 pp`**, median `+8.00 pp`, Wilcoxon `Z = +7.41`, `r_rb = +0.644`, **`p = 1.26e-13`**) and shorter surviving lengths (**`-4.85 cm`**, `p = 1.99e-08`).
  - **`KB` specifically vs. `W`/`AB`** (`120` khipus): `85 / 107` non-zero khipus (**mean `Δ = +26.95 pp`**, median `+20.61 pp`, `Z = +7.49`, `r_rb = +0.834`, **`p = 6.87e-14`**; length **`-7.92 cm`**, `p = 1.28e-08`).
  - **Subsidiaries (`L ≥ 2`, `124` khipus):** `74 / 98` non-zero khipus (**mean `Δ = +17.93 pp`**, `Z = +6.33`, `r_rb = +0.737`, **`p = 2.44e-10`**).
  - **Fiber & cataloger robustness:** Strong in cotton (`CN`, `117` khipus: `+16.91 pp`, `p = 1.43e-09`; only `9` mixed camelid khipus have `≥ 3` cords per side), and positive across **`9 / 9`** catalogers with `≥ 5` khipus (`6 / 9` individually `p < 0.05`).
- **Material-censoring bias in `val = 0`:** Across all `219` paired khipus, dark cords (`T4–T5`) show a **`+11.60 pp`** excess of unknotted (`val = 0`) cords (`p = 3.18e-09`), which **collapses to `+2.45 pp` (median `0.00 pp`, `p = 0.076`, n.s.)** when restricted to intact cords (`TERMINATION != 'B'`). For `KB` vs. `W`/`AB`, the excess drops by two-thirds (`+23.95 pp`, `p = 1.55e-12` → `+8.16 pp`, `p = 1.07e-03`), separating chemical knot-loss censoring from genuine unknotted `KB` divider usage.

---

## 5. Phase 2E — Unrestricted-Lag Gap-Tolerant Subsequence & Split-Ledger Hub Sweep (`src/phase2e_subsequence_and_split_ledger_sweep.py`)

In Phase 2C, restricting the lag sweep to `[-10, +10]` without gaps surfaced `KH0192 Part 1 ↔ KH0470` blindly at `#1`, whereas `KH0192 Part 3 ↔ KH0469` (offset `~+110` non-zero cords) required targeted lot inspection. Phase 2E removes the lag cap using **band-clustered seed-and-extend + Smith–Waterman local alignment** across all `357` OKR v2.1.0 khipus with `≥ 8` non-zero pendants and `≥ 5` rare values (`799` band-clustered candidate pairs; cross-referenced against Ashok Khosla's 711-khipu KFG staging CSV; [`results/phase2e_unrestricted_subsequence_sweep.csv`](results/phase2e_unrestricted_subsequence_sweep.csv), [`results/phase2e_split_ledger_hubs.csv`](results/phase2e_split_ledger_hubs.csv), [`results/phase2e_additive_2to1_candidates.csv`](results/phase2e_additive_2to1_candidates.csv)):

- **Only `9` high-confidence pairs survive corpus-wide (`r ≥ 0.55`, `exact_rare ≥ 7`, `exact_pct ≥ 40%`), with zero false positives:**
  - **`#1`:** `KH0192` (`VA 42518`) ↔ `KH0470` (`VA 63038(B)`): `SW = 226`, `36` rare matches, `74/89` (`83.1%`), `r = 0.8805`, span `[0–88]` (Berlin Triptych Part 1).
  - **`#3`:** **`KH0192` (`VA 42518`) ↔ `KH0469` (`VA 63038(A)`)**: `SW = 106`, `18` rare matches, `51/69` (`73.9%`), **`r = 0.9832`**, span **`[110–183]`** — **now recovered blindly without targeted lot inspection**.
  - The remaining 7 hits are established museum/site controls: `#2` Incahuasi `UR267A↔UR255` (`SW=164`), `#4` Incahuasi `UR275↔UR266` (`SW=97`), `#5` Puruchuco `UR068↔UR064` (`SW=86`), `#6` Puruchuco/Ate `UR053C↔UR053B` (`ATE 3517`, `SW=76`, `r=0.9585`), `#7` duplicate `AS125↔UR247` (`SW=69`, `100%`), `#8` duplicate `UR067↔UR066` (`SW=49`, `100%`), and `#9` Incahuasi `UR256↔UR267B` (`SW=44`).
- **Unique multi-source split-ledger hub in OKR v2.1.0:** Scanning all `9` high-confidence hits for any master khipu aligned to `≥ 2` disjoint source spans (`≤ 20%` span overlap) yields **exactly `1` hub across all `619` OKR khipus**: the **Berlin Triptych** (`KH0192` ← `KH0470 [0–88]` + `KH0469 [110–183]`).
- **2-to-1 cluster-sum additive master search (`A + B ≈ C` within museum, `r ≥ 0.90`, `≥ 4` exact cluster sums):** `0` candidates found in OKR v2.1.0.

---

## 6. Phase 2F — Primary-Cord "Cocoon" & Subsidiary Attachment-Height Audit (`src/phase2f_cocoon_attach_pos_audit.py`)

Testing **FitzPatrick's (2025)** primary-cord "cocoon" protection and high-attachment hypothesis across all `13,356` level-2 subsidiaries with valid `ATTACH_POS` and `TERMINATION` across `402` OKR v2.1.0 khipus ([`results/phase2f_attach_pos_bins.csv`](results/phase2f_attach_pos_bins.csv), [`results/phase2f_within_khipu_cocoon_tests.csv`](results/phase2f_within_khipu_cocoon_tests.csv)):

- **Extreme proximal clustering:** Exactly `50%` of all OKR subsidiaries attach within **`≤ 2.0 cm`** of the primary cord (`p25 = 0.5 cm`, `43.0%` within `0.0–1.0 cm`).
- **Length & numeric magnitude gradient (strong within-khipu effect, reinforcing `R5`):** Using relative height (`≤ 15%` vs. `> 15%` of parent length, `122` khipus), proximal subsidiaries are **`+6.72 cm` longer** (`Z = +7.17`, `r_rb = +0.757`, **`p = 7.50e-13`**; partly geometric) and carry **significantly larger non-zero values** (`Z = +4.41`, `r_rb = +0.577`, **`p = 1.05e-05`**, `n = 77` khipus; intact parents `≤ 3 cm` vs. `> 3 cm`: `Z = +3.16`, `p = 1.56e-03`).
- **Breakage protection (`TERMINATION = 'B'`): modest and secondary to dye chemistry:** Proximal (`≤ 3 cm`) vs. distal (`> 3 cm`) subsidiaries show a mild breakage reduction (`mean Δ = -3.24 pp`, `51` vs. `32` khipus, `p = 0.032`, `n = 109`), which attenuates under relative-height control (`-2.71 pp`, `p = 0.068`) and on intact parents (`-1.89 pp`, `p = 0.189`). Thus, dark-dye chemistry (Phase 2D: `+16–27 pp`, `p = 6.87e-14`) dominates differential breakage by nearly an order of magnitude over attachment height (`~2–3 pp`).
