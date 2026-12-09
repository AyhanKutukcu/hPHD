import importlib.util
import sys
import tempfile
import unittest
from argparse import Namespace
from pathlib import Path


SCRIPT_PATH = Path(__file__).resolve().parents[1] / "scripts" / "build_gencode_pseudogene_fastas.py"
SPEC = importlib.util.spec_from_file_location("gencode_builder", SCRIPT_PATH)
BUILDER = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
sys.modules[SPEC.name] = BUILDER
SPEC.loader.exec_module(BUILDER)


class GencodePseudogeneBuilderTests(unittest.TestCase):
    def test_gtf_filter_and_transcript_mapping(self):
        gtf = """##description: synthetic GENCODE-style fixture
chr1\tHAVANA\tgene\t2\t9\t.\t+\t.\tgene_id \"ENSG00000000001.1\"; gene_type \"processed_pseudogene\"; gene_name \"GENE1P\";
chr1\tHAVANA\ttranscript\t2\t9\t.\t+\t.\tgene_id \"ENSG00000000001.1\"; transcript_id \"ENST00000000001.2\"; gene_type \"processed_pseudogene\"; gene_name \"GENE1P\";
chr1\tHAVANA\tgene\t11\t20\t.\t-\t.\tgene_id \"ENSG00000000002.1\"; gene_type \"IG_V_pseudogene\"; gene_name \"IGVP1\";
chr1\tHAVANA\ttranscript\t11\t20\t.\t-\t.\tgene_id \"ENSG00000000002.1\"; transcript_id \"ENST00000000002.1\"; gene_type \"IG_V_pseudogene\"; gene_name \"IGVP1\";
chr1\tENSEMBL\tgene\t22\t30\t.\t+\t.\tgene_id \"ENSG00000000003.1\"; gene_type \"rRNA_pseudogene\"; gene_name \"RRNAP1\";
chr1\tENSEMBL\tgene\t32\t40\t.\t+\t.\tgene_id \"ENSG00000000004.1\"; gene_type \"protein_coding\"; gene_name \"GENE4\";
"""
        refseq = """ENST00000000001.2\tNM_000001.3\tNP_000001.1
ENST00000000001.2\tNR_000001.1\t
ENST00000000002.1\tNR_000002.1\t
"""
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            gtf_path = temp_path / "gencode.v50.annotation.gtf"
            refseq_path = temp_path / "gencode.v50.metadata.RefSeq"
            gtf_path.write_text(gtf, encoding="utf-8")
            refseq_path.write_text(refseq, encoding="utf-8")

            genes, biotypes = BUILDER.parse_gtf(gtf_path)
            mapping = BUILDER.parse_refseq_map(refseq_path)
            BUILDER.attach_refseq_accessions(genes, mapping)

        self.assertEqual([gene.gene_name for gene in genes], ["GENE1P", "IGVP1"])
        self.assertEqual(genes[0].transcripts, {"ENST00000000001.2"})
        self.assertEqual(genes[0].refseq_nm, {"NM_000001.3"})
        self.assertEqual(genes[0].refseq_nr, {"NR_000001.1"})
        self.assertEqual(genes[1].refseq_nm, set())
        self.assertEqual(biotypes["rRNA_pseudogene"], 1)

    def test_header_contains_requested_identifiers(self):
        gene = BUILDER.GeneRecord(
            gene_id="ENSG00000000001.1",
            gene_name="GENE1P",
            gene_type="processed_pseudogene",
            chromosome="chr1",
            start=10,
            end=20,
            strand="-",
            transcripts={"ENST00000000001.2"},
            refseq_nm={"NM_000001.3"},
            refseq_nr=set(),
        )
        header = BUILDER.build_fasta_header(gene, "gene")
        self.assertIn("gene_name=GENE1P", header)
        self.assertIn("ENST=ENST00000000001.2", header)
        self.assertIn("RefSeq_NM=NM_000001.3", header)
        self.assertIn("location=chr1:10-20(-)", header)

    def test_reverse_complement_and_release_validation(self):
        self.assertEqual(BUILDER.reverse_complement("ACGTN"), "NACGT")
        self.assertEqual(
            BUILDER.resolve_contig("chr1", {"NC_000001.11", "NC_000002.12"}),
            "NC_000001.11",
        )
        self.assertEqual(BUILDER.resolve_contig("chrM", {"NC_012920.1"}), "NC_012920.1")
        self.assertEqual(
            BUILDER.validate_matching_releases(
                Path("gencode.v50.annotation.gtf.gz"), Path("gencode.v50.metadata.RefSeq.gz")
            ),
            "50",
        )
        with self.assertRaises(ValueError):
            BUILDER.validate_matching_releases(
                Path("gencode.v50.annotation.gtf.gz"), Path("gencode.v49.metadata.RefSeq.gz")
            )

    def test_end_to_end_locus_extraction(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            genome = root / "hg38.fa"
            gtf = root / "gencode.v50.annotation.gtf"
            refseq = root / "gencode.v50.metadata.RefSeq"
            output_dir = root / "fastas"
            genome.write_text(">chr1\nAACCGGTTAACCGGTT\n", encoding="utf-8")
            gtf.write_text(
                "chr1\tHAVANA\tgene\t2\t9\t.\t-\t.\tgene_id \"ENSG00000000001.1\"; "
                "gene_type \"processed_pseudogene\"; gene_name \"GENE1P\";\n"
                "chr1\tHAVANA\ttranscript\t2\t9\t.\t-\t.\tgene_id \"ENSG00000000001.1\"; "
                "transcript_id \"ENST00000000001.2\"; gene_type \"processed_pseudogene\"; "
                "gene_name \"GENE1P\";\n",
                encoding="utf-8",
            )
            refseq.write_text("ENST00000000001.2\tNR_000001.1\t\n", encoding="utf-8")
            args = Namespace(
                genome=genome,
                gtf=gtf,
                refseq_map=refseq,
                output_dir=output_dir,
                combined_fasta=root / "data" / "combined.fa",
                manifest=root / "data" / "manifest.tsv",
                catalog_jsonl=root / "data" / "catalog.jsonl",
                report=root / "data" / "report.json",
                orientation="gene",
                line_width=60,
                expected_count=1,
                allow_count_mismatch=False,
                include_rna_pseudogenes=False,
                replace_output=False,
                dry_run=False,
            )
            BUILDER.build_dataset(args)

            fasta = (output_dir / "ENSG00000000001.1.fasta").read_text(encoding="utf-8")
            manifest = args.manifest.read_text(encoding="utf-8")
            report = args.report.read_text(encoding="utf-8")

        self.assertIn("gene_name=GENE1P", fasta)
        self.assertIn("RefSeq_NR=NR_000001.1", fasta)
        self.assertTrue(fasta.rstrip().endswith("TAACCGGT"))
        self.assertIn("ENST00000000001.2", manifest)
        self.assertIn('"gene_count": 1', report)


if __name__ == "__main__":
    unittest.main()
