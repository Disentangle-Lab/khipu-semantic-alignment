#!/usr/bin/env python3
"""
Regression test for Phase 2G canonical observed control run:
Verifies deterministic `(len, name)` ordering reproduces exactly 18 observed
hits across the 405 of 711 eligible KFG khipus, including:
  - Paris-Lima KH0097 <-> KH0586 (SW = 431, exact_rare = 95)
  - Berlin Part 1 KH0192 <-> KH0470 (SW = 226)
  - Berlin Part 3 KH0192 <-> KH0469 (SW = 99)
  - Incahuasi KH0514 <-> KH0502 (SW = 75)
"""

import os
import sys
import unittest
from pathlib import Path
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "src"))
import phase2g_kfg711_familywise_null as mod

KFG_DIR = Path(
    os.environ.get(
        "KFG_EXCEL_DIR",
        r"C:\Users\maria\.gemini\antigravity\scratch\Khipu-ML\data\kfg_711_excel",
    )
)


class TestPhase2GObservedControl(unittest.TestCase):
    def test_canonical_18_hits_and_key_scores(self):
        if not KFG_DIR.exists():
            self.skipTest(f"KFG Excel directory not present: {KFG_DIR}")
        cache_path = REPO_ROOT / "results" / ".cache_kfg711_blocks_v3.pkl"
        k_nz, k_blocks, k_meta, ex = mod.load_kfg_711_sequences(KFG_DIR, cache_path)
        self.assertEqual(ex["total_workbooks"], 711)
        self.assertEqual(ex["eligible_khipus"], 405)
        self.assertEqual(ex["excl_parse_fail"], 0)

        knames = sorted(k_nz.keys())
        cand_base = mod.build_cand_base(knames, k_nz)
        mod._init_worker(knames, k_nz, k_blocks, cand_base)
        _, _, _, _, n_hits, _, obs_all = mod._run_one_rep(
            (0, "observed", np.random.SeedSequence(mod.BASE_SEED))
        )
        obs_hits = [h for h in obs_all if h[3] >= 7 and h[6] >= 40.0 and h[7] >= 0.55]
        self.assertEqual(len(obs_hits), 18)
        self.assertEqual(n_hits, 18)

        by_pair = {frozenset([h[1], h[2]]): h for h in obs_hits}
        self.assertEqual(by_pair[frozenset(["KH0097", "KH0586"])][0], 431)
        self.assertEqual(by_pair[frozenset(["KH0097", "KH0586"])][3], 95)
        self.assertEqual(by_pair[frozenset(["KH0192", "KH0470"])][0], 226)
        self.assertEqual(by_pair[frozenset(["KH0192", "KH0469"])][0], 99)
        self.assertEqual(by_pair[frozenset(["KH0514", "KH0502"])][0], 75)


if __name__ == "__main__":
    unittest.main()
