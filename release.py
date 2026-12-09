"""Versioned, citable bulk-download files for hPHD.

The website and the download files are generated from the same data, so what
a user downloads is exactly what the site shows. Files are written to
``data/release/<version>/`` atomically (temp file + rename) and described by a
manifest with byte sizes and SHA-256 checksums, so a download can be verified
and cited by version.

Build ahead of time on the server (recommended after every deploy):

    cd /opt/hphd/dist && ../.venv-linux/bin/python release.py

If the files are missing, the /downloads page builds them on first request.
"""

import csv
import gzip
import hashlib
import json
import os
import tempfile
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

try:  # Linux server: serialise builds across gunicorn workers.
    import fcntl
except ImportError:  # Windows development machines.
    fcntl = None

# ---------------------------------------------------------------------------
# Release metadata — the single place to change when a new version is issued.
# Bump HPHD_VERSION whenever any downloadable content changes, and add an
# entry to CHANGELOG (newest first).
# ---------------------------------------------------------------------------

HPHD_VERSION = "1.1.0"
RELEASE_DATE = "2026-12-10"
GENCODE_RELEASE = "50"
GENOME_BUILD = "GRCh38.p14"
SITE_URL = "https://hphd.trakya.edu.tr"

DATA_LICENSE = {
    "name": "CC BY 4.0",
    "title": "Creative Commons Attribution 4.0 International",
    "url": "https://creativecommons.org/licenses/by/4.0/",
}

# Fill in once the article is published, e.g.
# ARTICLE_CITATION = {"text": "Author A, Author B, ... hPHD: ... Database 2027;2027:baxNNN.",
#                     "doi": "10.1093/database/baxNNN"}
ARTICLE_CITATION = None

# Archived snapshot on Zenodo: the concept DOI, which always resolves to the latest version.
ARCHIVE_DOI = "10.5281/zenodo.25026998"

MAINTENANCE_STATEMENT = (
    "hPHD is maintained by the Trakya University Bioinformatics Team. We are committed to "
    "keeping the database online and freely accessible, without registration, for at least "
    "two years from the date of publication. Every release keeps its own versioned files, so "
    "a dataset cited by version remains downloadable after newer releases appear."
)

CHANGELOG = [
    {
        "version": "1.1.0",
        "date": RELEASE_DATE,
        "changes": [
            "171 primer pairs for 67 genes that were not yet in the catalogue added from the hPHD "
            "literature agent (open-access full text, Europe PMC). Each pair maps to its gene in GRCh38 "
            "and gives a single product in a genome-wide virtual PCR; pairs are labelled "
            "'automated curation' until a curator has checked them.",
            "Primer TSV gains a 'curation' column (manual / automated).",
        ],
    },
    {
        "version": "1.0.0",
        "date": "2026-12-06",
        "changes": [
            "First versioned public release.",
            "Bulk downloads added: curated primer pairs (TSV, JSON), pseudogene loci (TSV) "
            "and pseudogene sequences (FASTA), each with SHA-256 checksums.",
            "Data licence (CC BY 4.0), citation guidance and this release history published.",
            "Submission form redesigned for human primer pairs, with validation status and licence consent.",
            "Two unpublished in-house PKD1 long-range pairs removed; every catalogued pair now cites its publication.",
            "Parent genes of the curated primer set (89) added to the BLAST database; designs can target a "
            "functional gene against its pseudogenes.",
            "Specificity is now scored against the closest competing locus at every base instead of the "
            "average of all aligned homologues; near-identical copies (e.g. SMN1/SMN2) are reported as such.",
            "Full-gene BLAST summary shows one row per locus; all aligned blocks are kept in its alignment panel.",
        ],
    },
]

RELEASE_SUBDIR = Path("data") / "release"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def release_dir(base_dir):
    return Path(base_dir) / RELEASE_SUBDIR / HPHD_VERSION


def file_name(stem, extension):
    return f"hphd_{stem}_v{HPHD_VERSION}.{extension}"


@contextmanager
def _atomic_writer(path, mode="w", **kwargs):
    """Write to a temp file in the same folder, then rename over ``path``."""
    path.parent.mkdir(parents=True, exist_ok=True)
    handle, temp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    os.close(handle)
    try:
        with open(temp_name, mode, **kwargs) as stream:
            yield stream
        os.chmod(temp_name, 0o644)  # readable by the web user even if built as root
        os.replace(temp_name, path)
    except BaseException:
        if os.path.exists(temp_name):
            os.remove(temp_name)
        raise


@contextmanager
def _build_lock(directory):
    directory.mkdir(parents=True, exist_ok=True)
    if fcntl is None:
        yield
        return
    with open(directory / ".build.lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(lock, fcntl.LOCK_UN)


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def evidence_type(primer):
    return "literature" if primer.get("references") else "unspecified"


def _reference_values(primer, kind):
    return ";".join(
        ref["label"].replace("PMID ", "").strip()
        for ref in primer.get("references") or []
        if ref.get("kind") == kind
    )


# ---------------------------------------------------------------------------
# Individual files
# ---------------------------------------------------------------------------

PRIMER_TSV_COLUMNS = [
    "gene", "primer_pair_name", "forward_primer_5to3", "reverse_primer_5to3",
    "forward_length_nt", "reverse_length_nt", "evidence_type", "curation", "pmid", "doi",
]


def _write_primer_tsv(database, path):
    with _atomic_writer(path, "w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(PRIMER_TSV_COLUMNS)
        for gene in sorted(database["genes"], key=lambda record: record["gene"]):
            for primer in gene["primers"]:
                kind = evidence_type(primer)
                writer.writerow([
                    gene["gene"], primer["name"], primer["forward"], primer["reverse"],
                    len(primer["forward"]), len(primer["reverse"]), kind,
                    primer.get("curation", "manual"),
                    _reference_values(primer, "PubMed"), _reference_values(primer, "DOI"),
                ])


def _write_primer_json(database, path):
    payload = {
        "release": release_metadata(),
        "gene_count": database["gene_count"],
        "primer_pair_count": database["primer_count"],
        "aliases": database["aliases"],
        "genes": [
            {key: value for key, value in gene.items() if key != "source_document"}
            for gene in sorted(database["genes"], key=lambda record: record["gene"])
        ],
    }
    with _atomic_writer(path, "w", encoding="utf-8") as stream:
        json.dump(payload, stream, ensure_ascii=False, indent=1)
        stream.write("\n")


LOCI_TSV_DROP = {"fasta_file"}


def _write_loci_tsv(source_tsv, path):
    with open(source_tsv, "r", encoding="utf-8", newline="") as source, \
            _atomic_writer(path, "w", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(source, delimiter="\t")
        columns = [name for name in reader.fieldnames if name not in LOCI_TSV_DROP]
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        count = 0
        for row in reader:
            writer.writerow(row)
            count += 1
    return count


def _iter_fasta_files(fasta_dir, combined_fasta):
    """Yield raw FASTA text blocks, preferring the single combined file."""
    if combined_fasta and Path(combined_fasta).is_file():
        with open(combined_fasta, "r", encoding="utf-8", errors="replace") as handle:
            yield handle.read()
        return
    for fasta in sorted(Path(fasta_dir).glob("*.fasta")):
        with open(fasta, "r", encoding="utf-8", errors="replace") as handle:
            yield handle.read()


def _write_fasta_gz(fasta_dir, combined_fasta, path):
    count = 0
    with _atomic_writer(path, "wb") as raw:
        # mtime=0 keeps the archive byte-identical between rebuilds.
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as stream:
            for block in _iter_fasta_files(fasta_dir, combined_fasta):
                text = block.strip()
                if not text:
                    continue
                count += text.count(">")
                stream.write((text + "\n").encode("utf-8"))
    return count


def _readme_text(counts):
    return f"""hPHD — Human Pseudogenes and Homology Database
Release {HPHD_VERSION} ({RELEASE_DATE})
{SITE_URL}

CONTENTS
  {file_name('primers', 'tsv')}
      {counts['primer_pairs']:,} curated primer pairs for {counts['primer_genes']} genes, one row per pair.
      Columns:
        gene                     HGNC gene symbol the assay targets
        primer_pair_name         name used in the source publication
        forward_primer_5to3      forward primer, 5'->3'
        reverse_primer_5to3      reverse primer, 5'->3'
        forward_length_nt        forward primer length (nt)
        reverse_length_nt        reverse primer length (nt)
        evidence_type            literature (every pair is taken from a peer-reviewed publication)
        curation                 manual    = checked by the hPHD team against the source
                                 automated = found by the hPHD literature agent in open-access full text,
                                             mapped to the gene in GRCh38 and single-product in a
                                             genome-wide virtual PCR; not yet checked by a curator
        pmid                     PubMed ID(s) of the source publication, ';'-separated
        doi                      DOI(s) of the source publication, ';'-separated

  {file_name('primers', 'json')}
      The same primer pairs with per-gene context notes, OMIM links and gene aliases.

  {file_name('pseudogene_loci', 'tsv')}
      {counts['loci']:,} human pseudogene loci from GENCODE Release {GENCODE_RELEASE}
      ({GENOME_BUILD}); coordinates are 1-based, inclusive.

  {file_name('pseudogene_sequences', 'fa.gz')}
      Gene-level sequences of the same loci, gzip-compressed FASTA.
      Minus-strand loci are reverse-complemented, so every record reads 5'->3'
      in the orientation of its own annotation.

  SHA256SUMS.txt
      Checksums; verify with:  sha256sum -c SHA256SUMS.txt

LICENCE
  The hPHD data files are released under the {DATA_LICENSE['title']} licence
  ({DATA_LICENSE['name']}): {DATA_LICENSE['url']}
  Primer sequences were compiled from the publications listed in the pmid/doi
  columns; please cite those original studies as well when you use a primer.
  Pseudogene annotation and sequences are derived from GENCODE Release
  {GENCODE_RELEASE} on {GENOME_BUILD}; please also cite GENCODE.

HOW TO CITE
  See {SITE_URL}/cite

DISCLAIMER
  Research use only. Primer specificity is assessed in silico; validate every
  assay experimentally before diagnostic or clinical use.
"""


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def release_metadata():
    return {
        "name": "hPHD — Human Pseudogenes and Homology Database",
        "version": HPHD_VERSION,
        "release_date": RELEASE_DATE,
        "gencode_release": GENCODE_RELEASE,
        "genome_build": GENOME_BUILD,
        "licence": DATA_LICENSE,
        "url": SITE_URL,
    }


def build_release(base_dir, *, primer_database_path, loci_tsv_path, fasta_dir,
                  combined_fasta=None, force=False):
    """Create every release file (if missing or ``force``) and return the manifest."""
    target = release_dir(base_dir)
    manifest_path = target / "manifest.json"
    with _build_lock(target):
        if manifest_path.is_file() and not force:
            return json.loads(manifest_path.read_text(encoding="utf-8"))

        with open(primer_database_path, "r", encoding="utf-8") as handle:
            database = json.load(handle)

        counts = {
            "primer_genes": database["gene_count"],
            "primer_pairs": sum(len(gene["primers"]) for gene in database["genes"]),
        }
        files = []

        path = target / file_name("primers", "tsv")
        _write_primer_tsv(database, path)
        files.append((path, "Curated primer pairs", "TSV",
                      f"{counts['primer_pairs']:,} primer pairs · {counts['primer_genes']} genes"))

        path = target / file_name("primers", "json")
        _write_primer_json(database, path)
        files.append((path, "Curated primer pairs with gene context", "JSON",
                      "Primer pairs, context notes, OMIM links, aliases"))

        path = target / file_name("pseudogene_loci", "tsv")
        counts["loci"] = _write_loci_tsv(loci_tsv_path, path)
        files.append((path, "Pseudogene loci", "TSV",
                      f"{counts['loci']:,} loci · GENCODE v{GENCODE_RELEASE} · {GENOME_BUILD}"))

        path = target / file_name("pseudogene_sequences", "fa.gz")
        counts["sequences"] = _write_fasta_gz(fasta_dir, combined_fasta, path)
        files.append((path, "Pseudogene sequences", "FASTA (gzip)",
                      f"{counts['sequences']:,} gene-level sequences, 5′→3′"))

        readme = target / "README.txt"
        with _atomic_writer(readme, "w", encoding="utf-8") as stream:
            stream.write(_readme_text(counts))
        files.append((readme, "Release notes and column definitions", "Text", "Read me first"))

        entries = [
            {
                "file": item.name,
                "title": title,
                "format": fmt,
                "summary": summary,
                "bytes": item.stat().st_size,
                "sha256": _sha256(item),
            }
            for item, title, fmt, summary in files
        ]
        with _atomic_writer(target / "SHA256SUMS.txt", "w", encoding="utf-8", newline="\n") as stream:
            for entry in entries:
                stream.write(f"{entry['sha256']}  {entry['file']}\n")

        manifest = {
            "release": release_metadata(),
            "built_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "counts": counts,
            "files": entries,
        }
        with _atomic_writer(manifest_path, "w", encoding="utf-8") as stream:
            json.dump(manifest, stream, ensure_ascii=False, indent=1)
        return manifest


def database_citation(accessed):
    """Plain-text and BibTeX citations for the database itself."""
    text = (
        f"hPHD — Human Pseudogenes and Homology Database, release {HPHD_VERSION} "
        f"({RELEASE_DATE}). Trakya University Bioinformatics Team, Edirne, Türkiye. "
        f"{SITE_URL} (accessed {accessed})."
    )
    if ARCHIVE_DOI:
        text += f" doi:{ARCHIVE_DOI}"
    year = RELEASE_DATE[:4]
    lines = [
        f"@misc{{hphd_{HPHD_VERSION.replace('.', '_')},",
        "  title        = {{hPHD} -- Human Pseudogenes and Homology Database},",
        "  author       = {{Trakya University Bioinformatics Team}},",
        f"  year         = {{{year}}},",
        f"  version      = {{{HPHD_VERSION}}},",
        f"  howpublished = {{\\url{{{SITE_URL}}}}},",
        f"  note         = {{Release {HPHD_VERSION}, {RELEASE_DATE}; accessed {accessed}}},",
    ]
    if ARCHIVE_DOI:
        lines.append(f"  doi          = {{{ARCHIVE_DOI}}},")
    lines.append("}")
    return {"text": text, "bibtex": "\n".join(lines)}


def human_size(size):
    for unit in ("B", "KB", "MB", "GB"):
        if size < 1024 or unit == "GB":
            return f"{size:.0f} {unit}" if unit == "B" else f"{size:.1f} {unit}"
        size /= 1024
    return f"{size} B"


if __name__ == "__main__":
    import argparse

    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description="Build the hPHD bulk-download release files.")
    parser.add_argument("--force", action="store_true", help="rebuild even if the files exist")
    arguments = parser.parse_args()
    templates = here / "templates"
    built = build_release(
        here,
        primer_database_path=here / "data" / "primer_database.json",
        loci_tsv_path=here / "data" / "gencode_v50_pseudogenes.tsv",
        fasta_dir=templates / "gencode_v50_pseudogenes",
        combined_fasta=here / "data" / "gencode_v50_pseudogenes.fa",
        force=arguments.force,
    )
    for entry in built["files"]:
        print(f"{human_size(entry['bytes']):>10}  {entry['sha256'][:12]}  {entry['file']}")
    print(f"Release {HPHD_VERSION} ready in {release_dir(here)}")
