import json
import unittest

from app import app, load_primer_database


class PseudogeneAppTests(unittest.TestCase):
    def setUp(self):
        app.config.update(TESTING=True)
        self.client = app.test_client()

    def test_public_pages_render(self):
        for path in ["/", "/submission", "/protocol", "/resources", "/downloads", "/cite", "/chat", "/help"]:
            with self.subTest(path=path):
                self.assertEqual(self.client.get(path).status_code, 200)
        home = self.client.get("/")
        self.assertIn(b"hphd-wordmark-v11.png", home.data)
        self.assertIn(b'data-language="tr"', home.data)
        self.assertIn(b"14,702", home.data)
        self.assertIn(b"GENCODE v50", home.data)
        self.assertNotIn(b"AI nested", home.data)
        self.assertEqual(self.client.get("/customers").status_code, 301)

    def test_primer_search_preserves_pkd1_dataset(self):
        response = self.client.get("/search?mode=primers&query=PKD1")
        self.assertEqual(response.status_code, 200)
        self.assertIn(b"PKD1-LR-27_34", response.data)
        self.assertNotIn(b"<th>Reference</th>", response.data)
        self.assertIn(b"https://pubmed.ncbi.nlm.nih.gov/25531466/", response.data)
        self.assertIn(b"PMID 25531466", response.data)
        self.assertNotIn(b"In-house protocol", response.data)
        self.assertNotIn(b"PKD1-LR-29_34", response.data)   # in-house pair, removed

    def test_docx_primer_database_and_gene_aliases(self):
        abcc6 = self.client.get("/search?mode=primers&query=ABCC6")
        self.assertEqual(abcc6.status_code, 200)
        self.assertIn(b"ABCC6-Exon_31", abcc6.data)
        self.assertIn(b"https://www.omim.org/entry/264800", abcc6.data)
        self.assertIn(b"https://doi.org/10.1007/s004390100582", abcc6.data)

        old_name = self.client.get("/search?mode=primers&query=KAL1")
        self.assertEqual(old_name.status_code, 200)
        self.assertIn(b"ANOS1 PCR primer evidence.", old_name.data)

        combined_gene = self.client.get("/search?mode=primers&query=HBA2")
        self.assertEqual(combined_gene.status_code, 200)
        self.assertIn(b"HBA1/HBA2 PCR primer evidence.", combined_gene.data)

        missing = self.client.get("/search?mode=primers&query=NOT_A_GENE")
        self.assertEqual(missing.status_code, 200)
        gene_total = load_primer_database()["gene_count"]
        self.assertIn(f"{gene_total} genes".encode(), missing.data)

    def test_every_curated_primer_gene_renders(self):
        database = load_primer_database()
        # Manually curated core (release 1.0.0): 2,004 pairs for 86 genes; automated pairs
        # from the literature agent (release 1.1.0) are labelled and counted on top.
        manual = [(record["gene"], primer) for record in database["genes"]
                  for primer in record["primers"] if primer.get("curation") != "automated"]
        self.assertEqual(len(manual), 2004)
        self.assertEqual(len({gene for gene, _ in manual}), 86)
        self.assertEqual(database["gene_count"], len(database["genes"]))
        self.assertEqual(database["primer_count"],
                         sum(len(record["primers"]) for record in database["genes"]))
        for record in database["genes"]:
            for primer in record["primers"]:
                if primer.get("curation") == "automated":
                    self.assertTrue(primer["references"], primer["name"])
        for record in database["genes"]:
            with self.subTest(gene=record["gene"]):
                response = self.client.get("/search", query_string={"mode": "primers", "query": record["gene"]})
                self.assertEqual(response.status_code, 200)
                self.assertIn(record["primers"][0]["name"].encode("utf-8"), response.data)
                self.assertIn(record["primers"][-1]["name"].encode("utf-8"), response.data)

    def test_homology_example_finds_bundled_gene(self):
        query = "GAAGGATGGGGTGGCTCCCACTCCTGCTGCTTCTGACTCAATGCT"
        response = self.client.get("/search", query_string={"mode": "homology", "query": query})
        self.assertEqual(response.status_code, 200)
        self.assertIn(b"FASTA exact-substring search", response.data)
        self.assertIn(b"ENSG00000186301.8", response.data)
        self.assertIn(b"MST1P2", response.data)
        self.assertIn(b"NR_027504.1", response.data)
        self.assertIn(b"FASTA position 1", response.data)
        self.assertIn(b"Preview matched FASTA context", response.data)
        self.assertNotIn(b"Pairwise alignment with dots marking identities", response.data)
        self.assertIn(b"Open selected FASTA record", response.data)

    def test_fasta_version_fallback_and_download(self):
        match = "GAAGGATGGGGTGGCTCCCACTCCTGCTGCTTCTGACTCAATGCT"
        detail = self.client.get(
            "/homology/gene/ENSG00000186301",
            query_string={"query": match, "match": match},
        )
        download = self.client.get("/download/fasta/ENSG00000186301")
        self.assertEqual(detail.status_code, 200)
        self.assertEqual(download.status_code, 200)
        self.assertIn(b"MST1P2", detail.data)
        self.assertIn(b"ENST00000457982.3", detail.data)
        self.assertIn(b"BLAST full gene", detail.data)
        self.assertIn(b"<mark>" + match.encode("ascii") + b"</mark>", detail.data)
        self.assertIn("attachment", download.headers.get("Content-Disposition", ""))
        download.close()

    def test_blast_results_and_api(self):
        page = self.client.get("/blast/ENSG00000186301")
        api = self.client.get("/api/blast/ENSG00000186301")
        self.assertEqual(page.status_code, 200)
        self.assertEqual(api.status_code, 200)
        self.assertIn(b"Full-gene BLASTN", page.data)
        self.assertIn(b"Pairwise alignment with dots marking identities", page.data)
        self.assertIn(b"Identities:", page.data)
        self.assertIn(b"Strand:", page.data)
        self.assertIn(b"Sbjct", page.data)
        self.assertIn(b"................................", page.data)
        self.assertGreater(len(api.get_json()), 10)

    def test_blast_hits_grouped_per_locus(self):
        from app import group_blast_hits
        def hit(gene, qs, qe, score, same=False, intra=False):
            return {"gene": gene, "query_start": qs, "query_end": qe, "bit_score": score,
                    "same_locus": same, "intra_locus": intra}
        matches = [
            hit("SELF", 1, 1000, 1800, same=True),
            hit("SELF", 1, 1000, 1800, same=True),      # second annotation, same bases
            hit("SELF", 200, 300, 150, intra=True),
            hit("PARA", 1, 400, 700),
            hit("PARA", 300, 600, 500),
            hit("OTHER", 900, 1000, 900),
        ]
        rows = group_blast_hits(matches, 1000)
        self.assertEqual([row["gene"] for row in rows], ["SELF", "OTHER", "PARA"])
        self.assertEqual(rows[0]["hsp_count"], 2)
        self.assertEqual(rows[0]["intra_count"], 1)
        para = rows[2]
        self.assertEqual(para["hsp_count"], 2)
        self.assertAlmostEqual(para["query_coverage"], 60.0)   # union of 1-400 and 300-600
        self.assertEqual(para["bit_score"], 700)

    def test_legacy_catalog_address_is_retired(self):
        self.assertEqual(self.client.post("/submit", data={"searchBox": "x"}).status_code, 301)

    def test_submission_and_contact_validation(self):
        # Never append test records to the real submission/contact logs.
        import tempfile
        from pathlib import Path
        import app as app_module
        temp = Path(tempfile.mkdtemp())
        saved = (app_module.SUBMISSIONS_LOG_PATH, app_module.CONTACT_LOG_PATH)
        app_module.SUBMISSIONS_LOG_PATH = temp / "submissions.jsonl"
        app_module.CONTACT_LOG_PATH = temp / "contact.jsonl"
        self.addCleanup(lambda: setattr(app_module, "SUBMISSIONS_LOG_PATH", saved[0]))
        self.addCleanup(lambda: setattr(app_module, "CONTACT_LOG_PATH", saved[1]))
        submission = self.client.post(
            "/submission",
            data={
                "name": "Test User",
                "institution": "Research Lab",
                "email": "test@example.com",
                "gene": "pkd1",
                "primer_name": "PKD1-TEST",
                "forward": "TAGCTGGGATTATAGGTGCCTG",
                "reverse": "5'-CAGACACCTC CTGGAACTCTTC-3'",
                "amplicon_bp": "4200",
                "validation": "published",
                "pmid": "PMID: 25531466",
                "licence_consent": "yes",
            },
            follow_redirects=True,
        )
        stored_record = json.loads((temp / "submissions.jsonl").read_text(encoding="utf-8").splitlines()[-1])
        self.assertEqual(stored_record["gene"], "PKD1")
        self.assertEqual(stored_record["reverse"], "CAGACACCTCCTGGAACTCTTC")
        self.assertEqual(stored_record["pmid"], "25531466")
        rejected = self.client.post("/submission", data={
            "name": "A", "institution": "B", "email": "a@b.co", "gene": "PKD1",
            "forward": "ACGTXX", "reverse": "ACGTACGTACGTACGTACGT", "validation": "published",
        })
        self.assertIn(b"Forward primer: use 15", rejected.data)
        self.assertIn(b"needs its PMID or DOI", rejected.data)
        self.assertIn(b"CC BY 4.0", rejected.data)
        self.assertFalse(any(json.loads(line)["forward"] == "ACGTXX"
                             for line in (temp / "submissions.jsonl").read_text(encoding="utf-8").splitlines()))
        contact = self.client.post(
            "/contact",
            data={"name": "Test User", "email": "test@example.com", "message": "Question"},
            follow_redirects=True,
        )
        self.assertIn(b"sent to the project team for review", submission.data)
        self.assertIn(b"sent to the project team", contact.data)


class ReleaseDownloadTests(unittest.TestCase):
    def setUp(self):
        app.config.update(TESTING=True)
        self.client = app.test_client()

    def test_downloads_page_lists_versioned_files(self):
        import release
        response = self.client.get("/downloads")
        self.assertEqual(response.status_code, 200)
        self.assertIn(release.HPHD_VERSION.encode(), response.data)
        self.assertIn(b"CC BY 4.0", response.data)
        self.assertIn(f"hphd_primers_v{release.HPHD_VERSION}.tsv".encode(), response.data)

    def test_primer_tsv_matches_database(self):
        import csv, io, release
        name = f"hphd_primers_v{release.HPHD_VERSION}.tsv"
        response = self.client.get(f"/downloads/{name}")
        self.assertEqual(response.status_code, 200)
        self.assertIn("attachment", response.headers["Content-Disposition"])
        rows = list(csv.DictReader(io.StringIO(response.data.decode("utf-8")), delimiter="\t"))
        self.assertEqual(len(rows), load_primer_database()["primer_count"])
        self.assertTrue(all(row["evidence_type"] == "literature" for row in rows))

    def test_checksums_and_unknown_files(self):
        import hashlib, json
        manifest = json.loads(self.client.get("/downloads/manifest.json").data)
        for entry in manifest["files"]:
            body = self.client.get(f"/downloads/{entry['file']}").data
            self.assertEqual(hashlib.sha256(body).hexdigest(), entry["sha256"])
        self.assertEqual(self.client.get("/downloads/primer_database.json").status_code, 404)
        self.assertEqual(self.client.get("/downloads/../app.py").status_code, 404)


class SameLocusExclusionTests(unittest.TestCase):
    """Full-gene BLAST returns the query itself (and records annotated over the
    same bases); those must not count as competing paralogues."""

    def test_query_itself_is_same_locus(self):
        from app import get_pseudogene_record, is_same_genomic_dna
        record = get_pseudogene_record("ENSG00000186301.8")  # MST1P2
        hit = {"gene": "ENSG00000186301.8", "query_start": 1, "query_end": 4668,
               "subject_start": 1, "subject_end": 4668}
        self.assertTrue(is_same_genomic_dna("ENSG00000186301.8", record, hit))

    def test_enclosing_annotation_on_opposite_strand_is_same_locus(self):
        from app import get_pseudogene_record, is_same_genomic_dna
        record = get_pseudogene_record("ENSG00000186301.8")  # MST1P2, chr1 +
        # CROCCP2 (chr1 -, 16,618,969-16,657,232) encloses MST1P2.
        hit = {"gene": "ENSG00000215908.12", "query_start": 1, "query_end": 4668,
               "subject_start": 11611, "subject_end": 6944}
        self.assertTrue(is_same_genomic_dna("ENSG00000186301.8", record, hit))

    def test_duplicated_block_inside_the_same_gene_is_not_same_locus(self):
        from app import get_pseudogene_record, is_same_genomic_dna
        record = get_pseudogene_record("ENSG00000186301.8")
        hit = {"gene": "ENSG00000186301.8", "query_start": 100, "query_end": 400,
               "subject_start": 3000, "subject_end": 3300}
        self.assertFalse(is_same_genomic_dna("ENSG00000186301.8", record, hit))

    def test_true_paralogue_is_kept(self):
        from app import get_pseudogene_record, is_same_genomic_dna
        record = get_pseudogene_record("ENSG00000186301.8")
        hit = {"gene": "ENSG00000186715.12", "query_start": 1, "query_end": 4600,  # MST1L
               "subject_start": 1, "subject_end": 4600}
        self.assertFalse(is_same_genomic_dna("ENSG00000186301.8", record, hit))

    def test_profile_ignores_same_locus_hits(self):
        from app import build_specificity_profile
        own = {"same_locus": True, "query_alignment": "ACGT", "subject_alignment": "ACGT",
               "query_start": 1, "query_end": 4}
        paralogue = {"same_locus": False, "query_alignment": "AC", "subject_alignment": "AG",
                     "query_start": 1, "query_end": 2}
        profile = build_specificity_profile(4, [own, paralogue])
        # base 1 is shared but has one mismatch within a primer footprint
        self.assertEqual(profile[1:], [1 / 3, 1.0, 1.0, 1.0])

    def test_closest_competitor_decides_the_profile(self):
        # One near-identical paralogue and five divergent ones over 40 nt.
        # Averaging would call almost every base specific; it is not, because
        # the close copy matches everywhere except base 20.
        from app import build_specificity_profile, discriminating_base_count
        query = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"
        close = query[:19] + ("A" if query[19] != "A" else "C") + query[20:]
        divergent = "".join("T" if base != "T" else "G" for base in query)
        hits = [{"gene": "CLOSE", "query_alignment": query, "subject_alignment": close,
                 "query_start": 1, "query_end": 40}]
        hits += [{"gene": f"FAR{n}", "query_alignment": query, "subject_alignment": divergent,
                  "query_start": 1, "query_end": 40} for n in range(5)]
        profile = build_specificity_profile(40, hits)
        self.assertEqual(profile[20], 1.0)
        self.assertEqual(profile[1], 0.0)      # >10 nt from the only difference
        self.assertAlmostEqual(profile[15], 1 / 3)
        self.assertEqual(discriminating_base_count(40, hits), 1)
        # Divergent copies alone defeat a primer anywhere: every base counts.
        self.assertEqual(discriminating_base_count(40, hits[1:]), 40)

    def test_target_windows_are_ranked_and_distinct(self):
        from app import choose_target_regions
        profile = [0.0] * 6001
        for position in list(range(1000, 1700)) + list(range(4000, 4700)):
            profile[position] = 1.0
        windows = choose_target_regions(profile, 6000, None, 120)
        self.assertGreaterEqual(len(windows), 2)
        self.assertGreaterEqual(windows[0]["score"], windows[1]["score"])
        for a in windows:
            for b in windows:
                if a is not b:
                    overlap = min(a["end"], b["end"]) - max(a["start"], b["start"]) + 1
                    self.assertLessEqual(overlap, a["size"] // 2)

    def test_design_falls_back_to_next_window(self):
        # The most discriminating window is a GC-only block in which no primer
        # meets the Tm limits; the design must move to the next window instead
        # of failing.
        import random
        from app import design_nested_primer_set, parse_primer_design_params
        random.seed(11)
        locus = [random.choice("ACGT") for _ in range(6000)]
        locus[900:1900] = list("GC" * 500)
        locus = "".join(locus)
        paralog = list(locus)
        # the GC block differs more densely, so it is the best-ranked window
        for position in list(range(950, 1850, 5)) + list(range(4000, 4800, 9)):
            paralog[position] = "A" if locus[position] != "A" else "T"
        paralog = "".join(paralog)
        hit = {"gene": "PARA", "same_locus": False, "query_alignment": locus, "subject_alignment": paralog,
               "query_start": 1, "query_end": 6000, "identity": 98.0, "bit_score": 9000.0,
               "alignment_length": 6000, "identity_count": 5880}
        params = parse_primer_design_params({})
        params["catalog_record"] = None
        design = design_nested_primer_set(locus, [hit], None, params)
        self.assertIsNone(design.get("error"), design.get("error"))
        self.assertGreater(design["target_rank"], 1)
        self.assertFalse(4000 - 600 > design["target"]["locus_end"] or design["target"]["locus_start"] > 4800 + 600)

    def test_minus_strand_interval(self):
        from app import genomic_interval
        record = {"chromosome": "chr1", "start_1based": 101, "end_1based": 200, "strand": "-"}
        self.assertEqual(genomic_interval(record, 1, 10), ("chr1", 191, 200))

    def test_protocol_lists_parameters_from_code(self):
        from app import DEFAULT_PRIMER_DESIGN_PARAMS, SEGMENT_MIN_DENSITY
        page = app.test_client().get("/protocol").data.decode("utf-8")
        self.assertIn(f"{DEFAULT_PRIMER_DESIGN_PARAMS['tm_min']:g}", page)
        self.assertIn(f"{SEGMENT_MIN_DENSITY:g}", page)
        self.assertIn("Same-locus exclusion", page)


if __name__ == "__main__":
    unittest.main()
