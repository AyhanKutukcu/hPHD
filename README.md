# hPHD — Human Pseudogenes and Homology Database

**Website:** https://hphd.trakya.edu.tr

hPHD helps design and choose PCR assays for human genes that have pseudogenes or
close paralogues, where an ordinary primer pair can amplify the wrong copy. It
combines three things in one place:

- **A curated catalogue of published primer pairs.** Every pair is taken from a
  peer-reviewed article, with its PCR conditions and a PubMed/DOI link to the
  source.
- **The 14,702 human pseudogene loci of GENCODE Release 50 (GRCh38).** You can
  search them by sequence, inspect each locus and run a local full-gene BLASTN
  of a gene against its pseudogenes and paralogous genes.
- **Pseudogene-aware nested primer design.** For a functional gene, hPHD scores
  each base by how well it separates the gene from its closest competing locus,
  picks the most locus-specific window and designs an outer long-range pair and
  an inner 500–900 bp pair. A genome-wide virtual PCR then checks the design.

The catalogue grows through a literature agent. Every 12 hours it searches
open-access full text (Europe PMC) for primer pairs targeting genes that have
pseudogenes. Candidates pass a genome-wide virtual PCR before they are added,
and stay labelled as automated curation until a curator has checked them
against the source article.

## Data and licences

| What | Licence |
|---|---|
| Source code in this repository | MIT (see `LICENSE`) |
| Data: primer catalogue, pseudogene catalogue, release files | CC BY 4.0 |

Versioned data releases (primer pairs as TSV and JSON, pseudogene loci as TSV,
pseudogene sequences as FASTA, with SHA-256 checksums) can be downloaded from
https://hphd.trakya.edu.tr/downloads. Each release keeps its own files.

## Repository layout

```
app.py                  Flask application (all routes and the design engine)
genome_check.py         genome-wide virtual PCR rules used by the design check
oligoscout_client.py    client for the OligoScout virtual-PCR service
release.py              builds a versioned data release (data/release/<version>)
templates/, static/     web pages, styles and scripts
data/
  primer_database.json        curated primer catalogue
  gencode_v50_pseudogenes.*   pseudogene catalogue (JSONL and TSV)
  gene_context.json           NCBI Gene / GeneReviews notes per gene
scripts/                build and maintenance scripts (see below)
tests/                  unit tests
deploy/                 example service, web-server and environment files
```

Large generated files are not in the repository: the per-locus pseudogene FASTA
files, the BLAST databases, the chatbot corpus and the release files. The
scripts below rebuild them.

## Requirements

- Python 3.10 or newer
- NCBI BLAST+ (`blastn`, `makeblastdb`) for full-gene BLAST and the design steps
- The GRCh38 primary-assembly FASTA and the GENCODE v50 comprehensive GTF
- Optional: an OligoScout instance for the genome-wide virtual PCR
  (`OLIGOSCOUT_URL`, `OLIGOSCOUT_TOKEN`)
- Optional: an OpenAI-compatible chat endpoint for the literature chatbot

## Running it locally

```bash
python3 -m venv .venv
. .venv/bin/activate
pip install -r requirements.txt

# 1. Pseudogene FASTA files and catalogue (GENCODE v50, GRCh38)
python scripts/build_gencode_pseudogene_fastas.py \
    --genome /path/GRCh38.primary_assembly.genome.fa \
    --gtf /path/gencode.v50.annotation.gtf.gz

# 2. Parent genes of the catalogue and the combined BLAST database
python scripts/build_parent_genes.py \
    --genome /path/GRCh38.primary_assembly.genome.fa \
    --gtf /path/gencode.v50.annotation.gtf.gz

# 3. Optional: the chatbot's open-access corpus (Europe PMC)
python scripts/build_chat_corpus.py

# 4. Start the site
flask --app app run
```

The site starts without the optional parts. Pages that need them say what is
missing.

## Tests

```bash
python -m unittest tests.test_app tests.test_genome_check tests.test_parent_genes
```

Some tests in `tests.test_app` need the pseudogene FASTA files and the BLAST
database from steps 1–2.

## Making a data release

```bash
python release.py --force
```

This writes `data/release/<version>/`: the primer TSV/JSON, the pseudogene TSV
and FASTA, a README, `manifest.json` and `SHA256SUMS.txt`. Change
`HPHD_VERSION` and the changelog in `release.py` whenever downloadable content
changes.

## Deployment

`deploy/` has example files for a Linux server: a systemd unit running gunicorn,
an nginx site that serves `static/` directly, and an environment file listing
the settings the application reads. Copy them, fill in your own values and keep
the real environment file out of version control.

## Citing hPHD

See `CITATION.cff` or https://hphd.trakya.edu.tr/cite. Please cite the release
version you used.

## Disclaimer

hPHD is a research resource. Primer pairs and designs must be validated
experimentally before any diagnostic or clinical use.
