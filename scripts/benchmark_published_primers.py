"""Benchmark: how do the curated, published primer pairs behave against the
14,702 GENCODE pseudogene loci?

For every oligo (2 per pair) the script finds candidate binding sites in the
local pseudogene BLAST database (blastn-short), re-reads each site from the
FASTA records as an ungapped, full-length alignment, and counts mismatches
overall and in the 3'-terminal 5 nt (the bases that gate extension).

Per pair it then predicts pseudogene co-amplification: a locus on which both
primers have a 3'-intact site (0 mismatches in the last 5 nt, <= MAX_TOTAL_MM
overall), on opposite strands, facing each other, with a product <= MAX_PRODUCT.

Limitations (stated in the output): the parent genes are not in the
database, so "binds the intended target" is not assessed here; sites that
span two GENCODE records are not modelled; IUPAC-degenerate primer bases
count as matches.

Run on the server, from dist/:
    ../.venv-linux/bin/python scripts/benchmark_published_primers.py
Outputs go to data/benchmark/.
"""

import argparse
import csv
import json
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE))

TAIL = 5                 # 3'-terminal bases scored separately
CLOSE_TOTAL_MM = 3       # a "close" site has at most this many mismatches overall
MAX_TOTAL_MM = 2         # a site counted for co-amplification: <= this overall ...
MAX_PRODUCT = 20000      # ... and the pair's product must not exceed this (long-range PCR)
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT",
    "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}


def revcomp(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def compare(primer, site):
    """Mismatch count overall and in the 3'-terminal TAIL bases (primer 5'->3')."""
    mismatches = [
        index for index, (p, s) in enumerate(zip(primer, site))
        if s not in IUPAC.get(p, p)
    ]
    tail_start = len(primer) - TAIL
    return len(mismatches), sum(1 for index in mismatches if index >= tail_start)


def site_from_hit(primer, record_sequence, qstart, qend, sstart, send):
    """Re-read the full-length, ungapped site for a BLAST HSP.

    Returns (site 5'->3' as read by the primer, strand, 3'-end coordinate on
    the record). Positions falling off the record become 'N' (no template),
    which counts as a mismatch.
    """
    length = len(primer)
    if send >= sstart:  # primer anneals to the reverse strand of the record = copies the + strand
        first = sstart - (qstart - 1)            # record position of primer base 1
        positions = range(first, first + length)
        site = "".join(record_sequence[p - 1] if 1 <= p <= len(record_sequence) else "N" for p in positions)
        return site, "+", first + length - 1
    first = sstart + (qstart - 1)                # primer base 1 sits here, reading leftwards
    positions = range(first, first - length, -1)
    site = "".join(
        revcomp(record_sequence[p - 1]) if 1 <= p <= len(record_sequence) else "N" for p in positions
    )
    return site, "-", first - length + 1


def run_blast(blastn, database, oligos, threads):
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as handle:
        for name, sequence in oligos.items():
            handle.write(f">{name}\n{sequence}\n")
        query_path = handle.name
    command = [
        blastn, "-task", "blastn-short", "-query", query_path, "-db", database.name,
        "-dust", "no", "-soft_masking", "false", "-ungapped",
        "-word_size", "7", "-evalue", "1000", "-max_target_seqs", "2000", "-max_hsps", "20",
        "-num_threads", str(threads),
        "-outfmt", "6 qseqid sseqid qstart qend sstart send",
    ]
    environment = dict(os.environ, BLASTDB=str(database.parent))
    try:
        result = subprocess.run(command, capture_output=True, text=True, check=True,
                                cwd=str(database.parent), env=environment)
    finally:
        os.unlink(query_path)
    for line in result.stdout.splitlines():
        qseqid, sseqid, qstart, qend, sstart, send = line.split("\t")
        yield qseqid, sseqid.split("|", 1)[0], int(qstart), int(qend), int(sstart), int(send)


def analyse(database, records, hits):
    """database: primer DB dict; records: {gene_id: sequence}; hits: iterable of BLAST rows."""
    oligo_info = {}
    for gene in database["genes"]:
        for index, primer in enumerate(gene["primers"]):
            pair_id = f"{gene['gene']}|{index}"
            for role in ("forward", "reverse"):
                oligo_info[f"{pair_id}|{role}"] = {
                    "gene": gene["gene"], "pair": primer["name"], "pair_id": pair_id,
                    "role": role, "sequence": primer[role].upper(),
                    "evidence": "literature" if primer.get("references") else "in-house",
                }

    sites = defaultdict(dict)   # oligo -> {(locus, strand, end): (total_mm, tail_mm)}
    for qseqid, locus, qstart, qend, sstart, send in hits:
        info = oligo_info.get(qseqid)
        sequence = records.get(locus)
        if not info or not sequence:
            continue
        site, strand, three_prime = site_from_hit(info["sequence"], sequence, qstart, qend, sstart, send)
        sites[qseqid][(locus, strand, three_prime)] = compare(info["sequence"], site)

    oligo_rows = []
    for oligo, info in oligo_info.items():
        found = sites.get(oligo, {})
        close = {key: value for key, value in found.items() if value[0] <= CLOSE_TOTAL_MM}
        best = min(found.values(), default=None)
        exact = sorted({key[0] for key, value in found.items() if value[0] == 0})
        intact = sorted({key[0] for key, value in close.items() if value[1] == 0})
        if exact:
            category = "exact pseudogene site"
        elif intact:
            category = "close site, 3' end intact"
        elif close:
            category = "close sites, all 3'-mismatched"
        else:
            category = "no close pseudogene site"
        oligo_rows.append({
            **{k: info[k] for k in ("gene", "pair", "role", "evidence", "sequence")},
            "length_nt": len(info["sequence"]),
            "category": category,
            "best_total_mismatches": best[0] if best else "",
            "best_3prime_mismatches": best[1] if best else "",
            "close_sites": len(close),
            "exact_loci": ";".join(exact),
            "three_prime_intact_loci": ";".join(intact),
        })

    pair_rows = []
    for gene in database["genes"]:
        for index, primer in enumerate(gene["primers"]):
            pair_id = f"{gene['gene']}|{index}"
            usable = {}
            for role in ("forward", "reverse"):
                usable[role] = [
                    key for key, (total, tail) in sites.get(f"{pair_id}|{role}", {}).items()
                    if total <= MAX_TOTAL_MM and tail == 0
                ]
            products = set()
            for f_locus, f_strand, f_end in usable["forward"]:
                for r_locus, r_strand, r_end in usable["reverse"]:
                    if f_locus != r_locus or f_strand == r_strand:
                        continue
                    # facing each other: + primer upstream of - primer on the record
                    plus_end, minus_end = (f_end, r_end) if f_strand == "+" else (r_end, f_end)
                    plus_start = plus_end - len(primer["forward" if f_strand == "+" else "reverse"]) + 1
                    minus_start = minus_end + len(primer["reverse" if f_strand == "+" else "forward"]) - 1
                    size = minus_start - plus_start + 1
                    if 0 < size <= MAX_PRODUCT:
                        products.add((f_locus, size))
            pair_rows.append({
                "gene": gene["gene"], "pair": primer["name"],
                "evidence": "literature" if primer.get("references") else "in-house",
                "predicted_pseudogene_products": len(products),
                "products": ";".join(f"{locus}:{size}bp" for locus, size in sorted(products)),
            })
    return oligo_rows, pair_rows


def summarise(oligo_rows, pair_rows):
    by_category = Counter(row["category"] for row in oligo_rows)
    genes = defaultdict(lambda: {"pairs": 0, "pairs_with_predicted_pseudogene_product": 0})
    for row in pair_rows:
        genes[row["gene"]]["pairs"] += 1
        if row["predicted_pseudogene_products"]:
            genes[row["gene"]]["pairs_with_predicted_pseudogene_product"] += 1
    return {
        "oligos": len(oligo_rows),
        "pairs": len(pair_rows),
        "oligo_categories": dict(by_category.most_common()),
        "pairs_with_predicted_pseudogene_product": sum(1 for r in pair_rows if r["predicted_pseudogene_products"]),
        "per_gene": dict(sorted(genes.items())),
        "parameters": {
            "three_prime_tail_nt": TAIL, "close_site_max_mismatches": CLOSE_TOTAL_MM,
            "coamplification_max_mismatches": MAX_TOTAL_MM, "coamplification_tail_mismatches": 0,
            "max_product_bp": MAX_PRODUCT, "blast": "blastn-short, ungapped, word_size 7, evalue 1000, dust off",
        },
        "limitations": [
            "Parent genes are not in the database, so binding to the intended target is not assessed.",
            "Sites spanning two GENCODE records and off-target sites outside pseudogene loci are not modelled.",
            "IUPAC-degenerate primer bases are counted as matches.",
        ],
    }


def write_tsv(path, rows):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    import app as hphd  # noqa: E402  (needs dist/ on sys.path)

    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--threads", type=int, default=min(4, os.cpu_count() or 1))
    arguments = parser.parse_args()

    blastn = hphd.find_blastn_executable()
    if blastn is None:
        sys.exit("blastn not found")
    database = hphd.load_primer_database()
    records = {record["gene"]: record["sequence"].upper() for record in hphd.load_fasta_records()}
    oligos = {
        f"{gene['gene']}|{index}|{role}": primer[role].upper()
        for gene in database["genes"] for index, primer in enumerate(gene["primers"])
        for role in ("forward", "reverse")
    }
    print(f"{len(oligos)} oligos, {len(records)} pseudogene records; running BLAST ...", flush=True)
    # BLAST+ reads '|' in a query name as an ID scheme, so query with plain ids.
    safe_ids = {f"q{number:05d}": key for number, key in enumerate(oligos, start=1)}
    safe_oligos = {safe: oligos[key] for safe, key in safe_ids.items()}
    hits = [
        (safe_ids[qseqid], *rest)
        for qseqid, *rest in run_blast(str(blastn), hphd.BLAST_DB_PATH, safe_oligos, arguments.threads)
    ]
    print(f"{len(hits)} HSPs", flush=True)
    oligo_rows, pair_rows = analyse(database, records, hits)

    out = HERE / "data" / "benchmark"
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out / "published_primers_oligos.tsv", oligo_rows)
    write_tsv(out / "published_primers_pairs.tsv", pair_rows)
    summary = summarise(oligo_rows, pair_rows)
    summary["built_at_utc"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    (out / "published_primers_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps({k: summary[k] for k in ("oligos", "pairs", "oligo_categories",
                                              "pairs_with_predicted_pseudogene_product")}, indent=1))
    print(f"Written to {out}")


if __name__ == "__main__":
    main()
