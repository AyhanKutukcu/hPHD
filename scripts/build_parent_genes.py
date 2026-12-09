"""Add the parent (functional) genes of the curated primer set to hPHD.

For every gene symbol in data/primer_database.json the matching GENCODE gene
record (protein-coding first) is taken from the same GENCODE GTF and GRCh38
FASTA as the pseudogene set, written in gene orientation, and catalogued. A
combined BLAST database (pseudogenes + parent genes) is then built so that
full-gene searches see the functional gene and its pseudogenes together.

Run on the server from dist/:

    ../.venv-linux/bin/python scripts/build_parent_genes.py \\
        --genome /opt/hphd-genome/GRCh38.primary_assembly.genome.fa \\
        --gtf /opt/hphd-genome/gencode.v50.annotation.gtf.gz

Outputs: templates/parent_genes/*.fasta, data/parent_genes.{fa,jsonl,tsv},
data/blastdb/hphd_combined.* and data/parent_genes_build_report.json.
"""

import argparse
import json
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIST = HERE.parent
sys.path.insert(0, str(HERE))

import build_gencode_pseudogene_fastas as gencode  # noqa: E402

PREFERRED_TYPES = ("protein_coding", "lncRNA")


def target_symbols(primer_db_path):
    database = json.loads(Path(primer_db_path).read_text(encoding="utf-8"))
    # Some records cover a gene pair ("SMN1/SMN2", "HBA1/HBA2"): add both.
    return sorted({part.strip().upper() for gene in database["genes"] for part in gene["gene"].split("/") if part.strip()})


def pick_records(symbols, gtf_path):
    """GENCODE gene record per symbol; protein-coding preferred, PAR_Y copies skipped."""
    all_types = frozenset({"protein_coding", "lncRNA", "polymorphic_pseudogene"})
    records, _ = gencode.parse_gtf(gtf_path, biotypes=all_types)
    by_name = {}
    for record in records:
        if record.gene_id.endswith("_PAR_Y"):
            continue
        by_name.setdefault(record.gene_name.upper(), []).append(record)
    chosen, missing = [], []
    for symbol in symbols:
        candidates = by_name.get(symbol, [])
        if not candidates:
            missing.append(symbol)
            continue
        candidates.sort(key=lambda r: (PREFERRED_TYPES.index(r.gene_type) if r.gene_type in PREFERRED_TYPES else 9,
                                       "_" in r.chromosome, r.gene_id))
        chosen.append(candidates[0])
    return chosen, missing


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--genome", required=True, type=Path)
    parser.add_argument("--gtf", required=True, type=Path)
    parser.add_argument("--primer-db", type=Path, default=DIST / "data" / "primer_database.json")
    parser.add_argument("--pseudogene-fasta", type=Path, default=DIST / "data" / "gencode_v50_pseudogenes.fa")
    parser.add_argument("--makeblastdb", default=shutil.which("makeblastdb") or "makeblastdb")
    args = parser.parse_args()

    symbols = target_symbols(args.primer_db)
    genes, missing = pick_records(symbols, args.gtf)
    print(f"{len(symbols)} primer genes -> {len(genes)} GENCODE records; missing: {missing or 'none'}")

    fasta_dir = DIST / "templates" / "parent_genes"
    fasta_dir.mkdir(parents=True, exist_ok=True)
    combined = DIST / "data" / "parent_genes.fa"
    with gencode.open_indexed_genome(args.genome) as genome, combined.open("w", encoding="utf-8", newline="\n") as out:
        references = set(genome.references)
        for gene in genes:
            contig = gencode.resolve_contig(gene.chromosome, references)
            sequence = genome.fetch(contig, gene.start - 1, gene.end).upper()
            if len(sequence) != gene.length:
                raise SystemExit(f"{gene.gene_id}: length {len(sequence)} != {gene.length}")
            if gene.strand == "-":
                sequence = gencode.reverse_complement(sequence)
            text = f">{gencode.build_fasta_header(gene, 'gene')}\n{gencode.wrap_sequence(sequence)}\n"
            (fasta_dir / f"{gene.gene_id}.fasta").write_text(text, encoding="utf-8", newline="\n")
            out.write(text)
            print(f"  {gene.gene_name:10s} {gene.gene_id:20s} {gene.chromosome}:{gene.start}-{gene.end}({gene.strand}) "
                  f"{gene.length:,} nt {gene.gene_type}")

    gencode.write_catalogs(genes, DIST / "data" / "parent_genes.tsv", DIST / "data" / "parent_genes.jsonl")

    blast_input = DIST / "data" / "blastdb" / "hphd_combined.fa"
    blast_input.parent.mkdir(parents=True, exist_ok=True)
    with blast_input.open("wb") as out:
        for part in (args.pseudogene_fasta, combined):
            with part.open("rb") as handle:
                shutil.copyfileobj(handle, out)
    subprocess.run([args.makeblastdb, "-in", str(blast_input), "-dbtype", "nucl",
                    "-title", "hPHD GENCODE v50 pseudogenes + parent genes",
                    "-out", str(blast_input.with_suffix(""))], check=True)
    blast_input.unlink()

    report = {
        "created_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "gtf": str(args.gtf), "genome": str(args.genome),
        "primer_genes": len(symbols), "parent_genes": len(genes), "missing_symbols": missing,
        "total_bases": sum(gene.length for gene in genes),
        "gene_types": sorted({gene.gene_type for gene in genes}),
    }
    (DIST / "data" / "parent_genes_build_report.json").write_text(json.dumps(report, indent=1), encoding="utf-8")
    print(json.dumps({k: v for k, v in report.items() if k != "gtf"}, indent=1))


if __name__ == "__main__":
    main()
