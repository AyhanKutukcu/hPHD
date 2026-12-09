import json
import unittest
from unittest import mock

import app as hphd
import genome_check as gc


def product(left, right, chrom, start0, end_excl, mm=("0", "0"), tm=("62", "62")):
    return {"left_oligo": left, "right_oligo": right, "record": chrom, "start": str(start0),
            "end_exclusive": str(end_excl), "amplicon_length": str(end_excl - start0),
            "orientation": "F|R" if left[-1] != right[-1] else "F|F",
            "left_mismatches": mm[0], "right_mismatches": mm[1], "tm_left_c": tm[0], "tm_right_c": tm[1]}


PAIRS = [
    {"id": "O1", "round": "outer", "rank": 1, "forward": "A" * 20, "reverse": "C" * 20,
     "forward_start": 100, "reverse_end": 9000, "expected": {"chrom": "chr16", "start": 1001, "end": 9900}},
    {"id": "O2", "round": "outer", "rank": 2, "forward": "G" * 20, "reverse": "T" * 20,
     "forward_start": 120, "reverse_end": 8900, "expected": {"chrom": "chr16", "start": 1021, "end": 9800}},
    {"id": "I1", "round": "inner", "rank": 1, "forward": "AC" * 10, "reverse": "CA" * 10,
     "forward_start": 4000, "reverse_end": 4700, "expected": {"chrom": "chr16", "start": 4901, "end": 5600}},
]
THERMO = {seq: {"tm_c": 62.0, "flags": []} for p in PAIRS for seq in (p["forward"], p["reverse"])}


class GenomeCheckLogicTests(unittest.TestCase):
    def vpcr(self):
        return {"summary": {"products": 5, "oligos": {"O1F": {"sites": 3}, "O1R": {"sites": 2},
                                                       "O2F": {"sites": 1}, "O2R": {"sites": 1},
                                                       "I1F": {"sites": 1}, "I1R": {"sites": 1}}},
                "products": [
                    product("O1F", "O1R", "chr16", 1000, 9900),                                 # intended
                    product("O1F", "O1R", "chr16", 15000000, 15009850, mm=("1", "0"), tm=("60", "62")),  # pseudogene, credible
                    product("O1F", "O1R", "chr9", 5, 9000, mm=("3", "3"), tm=("45", "48")),     # weak, ignored
                    product("O2F", "O2R", "chr16", 1020, 9800),                                 # intended, clean
                    product("I1F", "I1R", "chr16", 4900, 5600),                                 # intended, clean
                ]}

    def test_classify_and_select_prefers_clean_alternative(self):
        verdicts = gc.classify(PAIRS, self.vpcr(), THERMO, annotate=lambda c, s, e: ["PKD1P1"] if c == "chr16" else [])
        self.assertIsNotNone(verdicts["O1"]["intended"])
        self.assertEqual(len(verdicts["O1"]["off_targets"]), 1)
        self.assertEqual(verdicts["O1"]["off_targets"][0]["overlaps"], ["PKD1P1"])
        self.assertEqual(verdicts["O1"]["weak_products_ignored"], 1)
        self.assertFalse(verdicts["O1"]["clean"])
        self.assertTrue(verdicts["O2"]["clean"])
        chosen = gc.select(PAIRS, verdicts, contains=hphd._contains)
        self.assertEqual(chosen["outer"]["id"], "O2")
        self.assertTrue(chosen["outer_clean"])
        self.assertEqual(chosen["inner"]["id"], "I1")

    def test_inner_off_target_only_counts_inside_outer_amplicon(self):
        data = self.vpcr()
        # I1 also amplifies MST1L-like copy far away on chr1 - irrelevant in nested use
        data["products"].append(product("I1F", "I1R", "chr1", 16757150, 16757832, mm=("1", "1"), tm=("61", "61")))
        verdicts = gc.classify(PAIRS, data, THERMO)
        chosen = gc.select(PAIRS, verdicts, contains=hphd._contains)
        self.assertEqual(chosen["inner"]["id"], "I1")
        self.assertTrue(chosen["inner_clean"])
        # ... but an off-target inside the chosen outer product does block it
        data["products"].append(product("I1F", "I1R", "chr16", 2000, 2700, mm=("1", "0"), tm=("61", "62")))
        verdicts = gc.classify(PAIRS, data, THERMO)
        chosen = gc.select(PAIRS, verdicts, contains=hphd._contains)
        self.assertFalse(chosen["inner_clean"])

    def test_only_relevant_qc_flags_are_shown(self):
        flags = [{"id": "TH-01", "severity": "FAIL"}, {"id": "TH-02", "severity": "WARN"},
                 {"id": "DIM-01", "severity": "FAIL", "value": "-9.4"}, {"id": "TH-04", "severity": "INFO"}]
        self.assertEqual([f["label"] for f in gc.relevant_flags(flags)], ["self-dimer"])

    def test_repeat_primer_is_rejected(self):
        data = self.vpcr()
        data["summary"]["oligos"]["O2F"]["sites"] = 90000
        verdicts = gc.classify(PAIRS, data, THERMO)
        self.assertTrue(verdicts["O2"]["repetitive"])
        self.assertFalse(verdicts["O2"]["clean"])

    def test_missing_intended_product_is_not_clean(self):
        data = self.vpcr()
        data["products"] = [p for p in data["products"] if p["left_oligo"] != "I1F"]
        self.assertFalse(gc.classify(PAIRS, data, THERMO)["I1"]["clean"])


class RankedPairTests(unittest.TestCase):
    def test_alternatives_use_distinct_oligos(self):
        def cand(seq, start, score):
            return {"sequence": seq, "start": start, "end": start + 19, "score": score}
        forwards = [cand(f"F{i}", 10 + 20 * i, 1 - i / 10) for i in range(4)]
        reverses = [cand(f"R{i}", 650 + 20 * i, 1 - i / 10) for i in range(4)]
        pairs = hphd.ranked_pair_candidates(forwards, reverses, (500, 900), limit=3)
        self.assertEqual(len(pairs), 3)
        self.assertEqual(len({p["forward"]["sequence"] for p in pairs}), 3)
        self.assertEqual(len({p["reverse"]["sequence"] for p in pairs}), 3)
        self.assertEqual(pairs[0]["forward"]["sequence"], "F0")

    def test_alternatives_are_spaced_apart(self):
        def cand(seq, start, score):
            return {"sequence": seq, "start": start, "end": start + 19, "score": score}
        forwards = [cand(f"F{i}", 10 + i, 1 - i / 100) for i in range(40)]      # 1-nt shifts
        reverses = [cand(f"R{i}", 600 + i, 1 - i / 100) for i in range(40)]
        pairs = hphd.ranked_pair_candidates(forwards, reverses, (500, 900), limit=5)
        starts = [p["forward"]["start"] for p in pairs]
        self.assertTrue(all(abs(a - b) >= hphd.PRIMER_MIN_SPACING for i, a in enumerate(starts) for b in starts[i + 1:]))

    def test_minus_strand_canvas_maps_to_genome(self):
        canvas = {"source": "genome", "genome_start": 1001, "strand": "-", "chromosome": "chr1", "sequence": "N" * 100}
        self.assertEqual(hphd.canvas_genomic_span(canvas, None, 1, 10), ("chr1", 1091, 1100))


class GenomeCheckApiTests(unittest.TestCase):
    def setUp(self):
        import tempfile
        from pathlib import Path
        self.client = hphd.app.test_client()
        self.dir = Path(tempfile.mkdtemp())
        patcher = mock.patch.object(hphd, "GENOME_CHECK_DIR", self.dir)
        patcher.start(); self.addCleanup(patcher.stop)
        design = {"error": None, "candidates": PAIRS}
        p2 = mock.patch.object(hphd, "compute_primer_design", return_value=("ENSG1", {}, design))
        p2.start(); self.addCleanup(p2.stop)

    def fake_call(self, tool, args, timeout=0):
        if tool == "oligoscout_thermo":
            return {"results": [{"sequence": s, "tm_c": 62.0, "flags": []} for s in args["sequences"]]}
        if tool == "oligoscout_virtual_pcr":
            if args.get("product_range") == [50, 51]:   # pre-screen
                sites = {o["id"]: {"sites": 1} for o in args["oligos"]}
                sites.update({k: {"sites": 5000} for k in getattr(self, "repeat_ids", ())})
                return {"summary": {"products": 0, "oligos": sites}, "products": []}
            return GenomeCheckLogicTests().vpcr()
        if tool == "oligoscout_dimer":
            return {"severity": {"any": "INFO", "3prime": "INFO"}}
        raise AssertionError(tool)

    def test_done_and_cached(self):
        with mock.patch.dict("os.environ", {"OLIGOSCOUT_URL": "http://x"}), \
                mock.patch.object(hphd.oligoscout_client, "call", side_effect=self.fake_call) as call:
            first = self.client.get("/api/primer-design/ENSG00000186301.8/genome-check").get_json()
            calls = call.call_count
            second = self.client.get("/api/primer-design/ENSG00000186301.8/genome-check").get_json()
        self.assertEqual(first["status"], "done")
        self.assertEqual(first["outer"]["id"], "O2")
        self.assertTrue(first["outer"]["changed"])
        self.assertEqual(second, first)
        self.assertEqual(call.call_count, calls)   # served from cache

    def test_running_then_done(self):
        state = {"n": 0}

        def call(tool, args, timeout=0):
            if tool == "oligoscout_virtual_pcr":
                if args.get("product_range") == [50, 51]:
                    return {"status": "running", "job_id": "abcdef1234"}
                return GenomeCheckLogicTests().vpcr()
            if tool == "oligoscout_job_status":
                return {"status": "done", "result": {"summary": {"products": 0, "oligos": {}}, "products": []}}
            return self.fake_call(tool, args)
        with mock.patch.dict("os.environ", {"OLIGOSCOUT_URL": "http://x"}), \
                mock.patch.object(hphd.oligoscout_client, "call", side_effect=call):
            running = self.client.get("/api/primer-design/ENSG00000186301.8/genome-check").get_json()
            self.assertEqual(running, {"status": "running", "job_id": "abcdef1234"})
            done = self.client.get("/api/primer-design/ENSG00000186301.8/genome-check?job=abcdef1234").get_json()
        self.assertEqual(done["status"], "done")

    def test_second_request_follows_running_job(self):
        def call(tool, args, timeout=0):
            if tool == "oligoscout_virtual_pcr":
                call.started += 1
                return {"status": "running", "job_id": f"abcdef00{call.started}"}
            if tool == "oligoscout_job_status":
                return {"status": "running", "job_id": args["job_id"]}
            return self.fake_call(tool, args)
        call.started = 0
        with mock.patch.dict("os.environ", {"OLIGOSCOUT_URL": "http://x"}), \
                mock.patch.object(hphd.oligoscout_client, "call", side_effect=call):
            first = self.client.get("/api/primer-design/ENSG00000186301.8/genome-check").get_json()
            again = self.client.get("/api/primer-design/ENSG00000186301.8/genome-check").get_json()
            polled = self.client.get(f"/api/primer-design/ENSG00000186301.8/genome-check?job={first['job_id']}").get_json()
        self.assertEqual(call.started, 1)               # no duplicate scan
        self.assertEqual(again["job_id"], first["job_id"])
        self.assertEqual(polled["status"], "running")

    def test_prescreen_drops_repeat_candidates(self):
        self.repeat_ids = ("O2F",)
        seen = []

        def call(tool, args, timeout=0):
            if tool == "oligoscout_virtual_pcr" and args.get("product_range") != [50, 51]:
                seen.append(sorted(o["pair"] for o in args["oligos"]))
            return self.fake_call(tool, args)
        with mock.patch.dict("os.environ", {"OLIGOSCOUT_URL": "http://x"}), \
                mock.patch.object(hphd.oligoscout_client, "call", side_effect=call):
            data = self.client.get("/api/primer-design/ENSG00000186301.8/genome-check").get_json()
        self.assertNotIn("O2", seen[0])               # repeat candidate never reached the full scan
        verdict = {c["id"]: c["verdict"] for c in data["candidates"]}
        self.assertTrue(verdict["O2"]["repetitive"])
        self.assertEqual(data["outer"]["id"], "O1")    # only remaining outer, flagged not clean
        self.assertFalse(data["outer"]["clean"])

    def test_overlong_scan_times_out_and_is_cached(self):
        def call(tool, args, timeout=0):
            if tool == "oligoscout_virtual_pcr":
                return {"status": "running", "job_id": "abcdef9999"}
            if tool == "oligoscout_job_status":
                return {"status": "running", "job_id": args["job_id"]}
            return self.fake_call(tool, args)
        with mock.patch.dict("os.environ", {"OLIGOSCOUT_URL": "http://x"}), \
                mock.patch.object(hphd.oligoscout_client, "call", side_effect=call), \
                mock.patch.object(hphd, "GENOME_CHECK_MAX_SECONDS", -1):
            self.client.get("/api/primer-design/ENSG00000186301.8/genome-check")
            stopped = self.client.get("/api/primer-design/ENSG00000186301.8/genome-check?job=abcdef9999").get_json()
            again = self.client.get("/api/primer-design/ENSG00000186301.8/genome-check").get_json()
        self.assertEqual(stopped["status"], "unavailable")
        self.assertIn("took too long", stopped["message"])
        self.assertEqual(again["status"], "unavailable")   # not restarted straight away

    def test_unconfigured_degrades(self):
        with mock.patch.dict("os.environ", {"OLIGOSCOUT_URL": ""}):
            data = self.client.get("/api/primer-design/ENSG00000186301.8/genome-check").get_json()
        self.assertEqual(data["status"], "unavailable")


if __name__ == "__main__":
    unittest.main()
