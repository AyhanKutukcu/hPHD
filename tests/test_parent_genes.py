import json
import random
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import app as hphd


class ParentGeneTests(unittest.TestCase):
    def setUp(self):
        self.dir = Path(tempfile.mkdtemp())
        (self.dir / "parent_genes").mkdir()
        record = {"gene_id": "ENSG00000008710.21", "gene_name": "PKD1", "gene_type": "protein_coding",
                  "chromosome": "chr16", "start_1based": 2088708, "end_1based": 2135898, "strand": "-",
                  "sequence_length": 47191, "ensembl_transcripts": [], "refseq_nm": [], "refseq_nr": [],
                  "fasta_file": "ENSG00000008710.21.fasta"}
        (self.dir / "parent_genes.jsonl").write_text(json.dumps(record) + "\n")
        (self.dir / "parent_genes" / "ENSG00000008710.21.fasta").write_text(">ENSG00000008710.21|gene_name=PKD1\nACGT\n")
        for target, value in (("PARENT_CATALOG_PATH", self.dir / "parent_genes.jsonl"),
                              ("PARENT_FASTA_DIR", self.dir / "parent_genes")):
            patcher = mock.patch.object(hphd, target, value)
            patcher.start()
            self.addCleanup(patcher.stop)
        hphd.load_parent_catalog.cache_clear()
        hphd._catalog_by_chromosome.cache_clear()
        self.addCleanup(hphd.load_parent_catalog.cache_clear)
        self.addCleanup(hphd._catalog_by_chromosome.cache_clear)

    def test_parent_record_and_fasta_are_found(self):
        self.assertEqual(hphd.get_pseudogene_record("ENSG00000008710")["gene_name"], "PKD1")
        self.assertTrue(hphd.get_pseudogene_record("ENSG00000008710.21")["is_parent_gene"])
        self.assertEqual(hphd.safe_fasta_path("ENSG00000008710").name, "ENSG00000008710.21.fasta")
        self.assertEqual(hphd.parent_gene_for_symbol("pkd1")["gene_id"], "ENSG00000008710.21")
        self.assertEqual([r["gene_name"] for r in hphd.parent_genes_for_record("PKD1/NOPE")], ["PKD1"])

    def test_parent_gene_named_in_off_target_annotation(self):
        self.assertIn("PKD1 (gene)", hphd.catalog_overlaps("chr16", 2100000, 2100700))

    def test_primer_page_offers_design_for_parent_gene(self):
        page = hphd.app.test_client().get("/search?mode=primers&query=PKD1").data.decode()
        self.assertIn("/primer-design/ENSG00000008710.21", page)
        self.assertIn("/blast/ENSG00000008710.21", page)


class TargetPositionTests(unittest.TestCase):
    def test_strict_target_window_contains_the_position(self):
        random.seed(5)
        profile = [0.0] + [random.random() for _ in range(5000)]
        best = hphd.choose_target_region(profile, 5000, 4200, 120, strict=True)
        self.assertTrue(best["start"] <= 4200 <= best["end"])

    def test_target_parameter_parsing(self):
        self.assertEqual(hphd.target_position({"target": "1,200"}, 5000), 1200)
        self.assertIsNone(hphd.target_position({"target": "9999"}, 5000))
        self.assertIsNone(hphd.target_position({}, 5000))


if __name__ == "__main__":
    unittest.main()
