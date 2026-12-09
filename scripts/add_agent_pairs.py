"""Add literature-agent primer pairs to the hPHD primer catalogue.

Input: the review table made from the agent's genome-wide check
(ajan_adaylari_kontrol_listesi.csv). Every row there passed:
  * the sequences were copied verbatim from an open-access article (Europe PMC);
  * both primers map onto the human gene (Ensembl GRCh38, <= 2 mismatches,
    exact 3' end) with a product of <= 30 kb;
  * a GRCh38-wide virtual PCR (OligoScout, hPHD's rules) gives a single
    product, on the target gene.
They have NOT been checked by a person against the source article, so each is
stored with  curation = "automated"  and shown with that label on the site.

Rows whose  karar (evet/hayir)  column says "hayir" (or "no") are skipped; an
empty decision counts as accepted. Targets that are themselves pseudogenes
(e.g. PMS2CL, TNXA) and pairs already in the catalogue (either orientation) are
skipped. A timestamped backup of the catalogue is written first; running the
script twice adds nothing the second time.

    python scripts/add_agent_pairs.py --review ajan_adaylari_kontrol_listesi.csv \
        [--database data/primer_database.json]
"""
import argparse
import csv
import json
import re
import shutil
from collections import OrderedDict
from datetime import datetime, timezone
from pathlib import Path


def normalize_gene_query(value):
    """Same rule as app.normalize_gene_query: the site looks genes up by this key."""
    return re.sub(r"[^A-Z0-9]+", "", (value or "").upper())

PSEUDOGENE_TARGETS = {"PMS2CL", "TNXA"}  # pseudogenes, whose parents are already catalogued
ASSAY_SHORT = {
    "long-range PCR": "LR", "PCR + Sanger sequencing": "SEQ", "nested PCR": "NEST",
    "allele-specific PCR": "AS", "PCR (other)": "PCR",
}
CURATION_NOTE = (
    "Primer pairs labelled 'automated curation' were found by the hPHD literature agent in "
    "open-access articles (Europe PMC). Each pair's sequences were copied verbatim from the article, "
    "map onto this gene in GRCh38 and give a single product in a genome-wide virtual PCR "
    "(OligoScout, hPHD rules). They have not yet been checked by a curator against the source."
)


def clean(sequence):
    return re.sub(r"[^A-Za-z]", "", sequence or "").upper()


def references(pmids, dois):
    refs = []
    for pmid in [p.strip() for p in (pmids or "").split(";") if p.strip()]:
        refs.append({"kind": "PubMed", "label": f"PMID {pmid}", "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"})
    for doi in [d.strip() for d in (dois or "").split(";") if d.strip()]:
        refs.append({"kind": "DOI", "label": doi, "url": f"https://doi.org/{doi}"})
    return refs


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--review", required=True)
    parser.add_argument("--database", default=str(Path(__file__).resolve().parent.parent / "data" / "primer_database.json"))
    args = parser.parse_args()

    path = Path(args.database)
    database = json.loads(path.read_text(encoding="utf-8"))
    by_key = {record["key"]: record for record in database["genes"]}
    known = set()
    for record in database["genes"]:
        for primer in record["primers"]:
            known.add((clean(primer["forward"]), clean(primer["reverse"])))

    with open(args.review, encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    decision_column = next((c for c in rows[0] if c.lower().startswith("karar")), None) if rows else None

    added, skipped = OrderedDict(), {"rejected": 0, "pseudogene target": 0, "already in catalogue": 0, "catalogue gene": 0}
    for row in rows:
        decision = (row.get(decision_column) or "").strip().lower() if decision_column else ""
        if decision in ("hayir", "hayır", "no", "h", "n"):
            skipped["rejected"] += 1
            continue
        gene = row["gen"].strip().upper()
        forward, reverse = clean(row["forward_5to3"]), clean(row["reverse_5to3"])
        if gene in PSEUDOGENE_TARGETS:
            skipped["pseudogene target"] += 1
            continue
        if (forward, reverse) in known or (reverse, forward) in known:
            skipped["already in catalogue"] += 1
            continue
        key = normalize_gene_query(gene)
        record = by_key.get(database["aliases"].get(key, key))
        if record is not None and not record.get("automated_record"):
            # a manually curated gene: its pairs belong to the manual review, not here
            skipped["catalogue gene"] += 1
            continue
        if record is None:
            pseudogenes = row.get("gencode_psodogenleri", "").strip()
            context = (f"{gene} has GENCODE v50 pseudogenes with names derived from it: {pseudogenes}."
                       if pseudogenes else
                       f"{gene} has homologous sequence elsewhere in the genome; see its full-gene BLAST page.")
            record = {
                "key": key, "gene": gene, "source_title": gene, "aliases": sorted({gene, key}), "context": context,
                "notes": [CURATION_NOTE], "omim_links": [],
                "source_document": "hPHD literature agent (Europe PMC open-access full text)",
                "automated_record": True, "primers": [],
            }
            by_key[key] = record
            database["genes"].append(record)
            database["aliases"][key] = key
        assay = (row.get("yontem") or "").split(";")[0].strip()
        number = sum(1 for p in record["primers"] if p.get("curation") == "automated") + 1
        conditions = (row.get("pcr_kosullari") or "").strip() or "Cycling conditions not extracted; see the source article."
        primer = {
            "name": f"{gene}-{ASSAY_SHORT.get(assay, 'PCR')}-{number}",
            "forward": forward, "reverse": reverse, "conditions": conditions,
            "references": references(row.get("pmid"), row.get("doi")),
            "curation": "automated",
            "assay": assay,
            "product_bp": int(row["urun_bp_genomik"]) if (row.get("urun_bp_genomik") or "").isdigit() else None,
            "locus": row.get("genomik_konum", ""),
            "pseudogene_note": (row.get("psodogen_notu") or "").strip(),
            "evidence": (row.get("kanit") or "").strip(),
            "genome_check": "single on-target product (OligoScout virtual PCR, GRCh38)",
        }
        record["primers"].append(primer)
        known.add((forward, reverse))
        added[gene] = added.get(gene, 0) + 1

    if not added:
        print("Nothing new to add.", skipped)
        return
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    backup = path.with_name(f"{path.stem}.before-agent-pairs-{stamp}{path.suffix}")
    shutil.copy2(path, backup)
    database["gene_count"] = len(database["genes"])
    database["primer_count"] = sum(len(record["primers"]) for record in database["genes"])
    path.write_text(json.dumps(database, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(f"Backup: {backup}")
    print(f"Added {sum(added.values())} pair(s) for {len(added)} gene(s); skipped {skipped}")
    print(f"Catalogue now: {database['primer_count']} primer pairs across {database['gene_count']} genes.")


if __name__ == "__main__":
    main()
