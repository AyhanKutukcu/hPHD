import bisect
import csv
import hashlib
import json
import os
import re
import shutil
import smtplib
import ssl
import sqlite3
import subprocess
import urllib.error
import urllib.request
from datetime import datetime, timezone
from email.message import EmailMessage
from functools import lru_cache
from pathlib import Path

from markupsafe import Markup, escape

from flask import (
    Flask,
    abort,
    flash,
    jsonify,
    redirect,
    render_template,
    request,
    send_file,
    url_for,
)

try:  # imported as dist.app by the project-root launcher (gunicorn)
    from . import genome_check
    from . import oligoscout_client
    from . import release as hphd_release
except ImportError:  # imported as app from inside dist/ (tests, local runs)
    import genome_check
    import oligoscout_client
    import release as hphd_release


BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "templates"
LEGACY_FASTA_DIR = DATA_DIR / "gget_2"
GENCODE_FASTA_DIR = DATA_DIR / "gencode_v50_pseudogenes"
FASTA_DIR = GENCODE_FASTA_DIR if GENCODE_FASTA_DIR.is_dir() else LEGACY_FASTA_DIR
BLAST_DIR = DATA_DIR / "blast_csv"
FASTA_INDEX_PATH = BASE_DIR / "data" / "fasta_index.jsonl"
PSEUDOGENE_CATALOG_PATH = BASE_DIR / "data" / "gencode_v50_pseudogenes.jsonl"
GENCODE_COMBINED_FASTA_PATH = BASE_DIR / "data" / "gencode_v50_pseudogenes.fa"
BLAST_DB_PATH = BASE_DIR / "data" / "blastdb" / "gencode_v50_pseudogenes"
# Parent (functional) genes of the curated primer set, built by
# scripts/build_parent_genes.py, and the combined BLAST database
# (pseudogenes + parent genes) used for full-gene searches when present.
PARENT_FASTA_DIR = DATA_DIR / "parent_genes"
PARENT_CATALOG_PATH = BASE_DIR / "data" / "parent_genes.jsonl"
COMBINED_BLAST_DB_PATH = BASE_DIR / "data" / "blastdb" / "hphd_combined"
BLAST_DB_REPORT_PATH = BLAST_DB_PATH.with_suffix(".njs")
PRIMER_DATABASE_PATH = BASE_DIR / "data" / "primer_database.json"

app = Flask(__name__)
app.config["SECRET_KEY"] = os.getenv("FLASK_SECRET_KEY", "local-pseudogene-development-key")


def normalize_gene_query(value):
    return re.sub(r"[^A-Z0-9]+", "", (value or "").upper())


@lru_cache(maxsize=1)
def load_primer_database():
    with PRIMER_DATABASE_PATH.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def get_primer_record(query):
    database = load_primer_database()
    canonical_key = database["aliases"].get(normalize_gene_query(query))
    if not canonical_key:
        return None
    return next((record for record in database["genes"] if record["key"] == canonical_key), None)


GENE_CONTEXT_PATH = BASE_DIR / "data" / "gene_context.json"


@lru_cache(maxsize=1)
def load_gene_context():
    """NCBI-sourced context notes, keyed by gene, or {} if not built yet.

    Kept in a separate file from the primer database so the curated primer
    evidence is never mixed with fetched reference text, and so a missing
    file degrades to "no note" instead of breaking the page.
    """
    if not GENE_CONTEXT_PATH.is_file():
        return {}
    try:
        with GENE_CONTEXT_PATH.open("r", encoding="utf-8") as handle:
            return json.load(handle)
    except (OSError, json.JSONDecodeError):
        return {}


def available_primer_genes():
    return [record["gene"] for record in load_primer_database()["genes"]]

RESOURCES = [
    {"name": "NCBI BLAST", "category": "Sequence analysis", "description": "Compare nucleotide or protein sequences against NCBI databases.", "url": "https://blast.ncbi.nlm.nih.gov/Blast.cgi"},
    {"name": "Ensembl", "category": "Genome browser", "description": "Explore human genes, transcripts, variants and comparative genomics.", "url": "https://www.ensembl.org/Homo_sapiens/Info/Index"},
    {"name": "GENCODE", "category": "Annotation", "description": "Reference gene annotation for the human and mouse genomes.", "url": "https://www.gencodegenes.org/"},
    {"name": "PubMed", "category": "Literature", "description": "Search biomedical literature and validate primer evidence by PMID.", "url": "https://pubmed.ncbi.nlm.nih.gov/"},
    {"name": "OMIM", "category": "Disease knowledge", "description": "Review relationships between human genes, phenotypes and inherited disorders.", "url": "https://www.omim.org/"},
    {"name": "NCBI Gene", "category": "Gene records", "description": "Find curated gene-specific records, reference sequences and links.", "url": "https://www.ncbi.nlm.nih.gov/gene/"},
]

TEAM = [
    {"name": "Nihan Bilge Kamer", "role": "Assistant Professor", "image": "nıhan_bılge_kamer.png", "linkedin": "https://www.linkedin.com/in/nihan-bilge-kamer-a316a322", "profile": "https://personel.trakya.edu.tr/nbilgekamer/", "email": None},
    {"name": "Güzin Tunca Alparslan", "role": "Assistant Professor", "image": "guzın_tunca_alparslan.png", "linkedin": "https://www.linkedin.com/in/guzin-tunca-5a001848", "profile": "https://personel.trakya.edu.tr/guzintunca/", "email": "guzintunca@trakya.edu.tr"},
    {"name": "Ayhan Kütükcü", "role": "Bioinformatics researcher", "image": "ayhan_kutukcu.png", "linkedin": "https://www.linkedin.com/in/ayhan-kutukcu-434a69235", "profile": None, "email": "bioinformaticianayhan@gmail.com"},
]


# ---------------------------------------------------------------------------
# Form notifications
#
# Submissions and contact messages are appended to a JSONL file on the server
# (so nothing is lost if mail delivery fails) and e-mailed to the project team.
# SMTP settings come from the environment (/etc/hphd.env on the server):
#   SMTP_HOST, SMTP_PORT (587 = STARTTLS, 465 = SSL), SMTP_USER,
#   SMTP_PASSWORD, SMTP_FROM, NOTIFY_EMAILS (comma-separated recipients).
# ---------------------------------------------------------------------------

SUBMISSIONS_LOG_PATH = BASE_DIR / "data" / "submissions.jsonl"
CONTACT_LOG_PATH = BASE_DIR / "data" / "contact_messages.jsonl"
DEFAULT_NOTIFY_EMAILS = "bioinformaticianayhan@gmail.com,guzintunca@trakya.edu.tr"
EMAIL_PATTERN = re.compile(r"^[^@\s]+@[^@\s]+\.[^@\s]+$")
FORM_FIELD_LIMIT = 5000


def notification_recipients():
    raw = os.getenv("NOTIFY_EMAILS", "").strip() or DEFAULT_NOTIFY_EMAILS
    return [address.strip() for address in raw.split(",") if address.strip()]


def store_form_record(path, record):
    """Append one form record to a JSONL file; never raises."""
    try:
        with path.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(record, ensure_ascii=False) + "\n")
        return True
    except OSError as exc:
        print(f"[forms] Could not write {path}: {exc}", flush=True)
        return False


def send_notification(subject, body, reply_to=None):
    """E-mail the project team. Returns True only if the server accepted it."""
    host = os.getenv("SMTP_HOST", "").strip()
    if not host:
        print("[mail] SMTP_HOST is not set; notification not sent.", flush=True)
        return False
    port = int(os.getenv("SMTP_PORT", "587") or 587)
    user = os.getenv("SMTP_USER", "").strip()
    password = os.getenv("SMTP_PASSWORD", "")
    sender = os.getenv("SMTP_FROM", "").strip() or user
    recipients = notification_recipients()

    message = EmailMessage()
    message["Subject"] = " ".join(subject.split())[:200]
    message["From"] = sender
    message["To"] = ", ".join(recipients)
    if reply_to and EMAIL_PATTERN.match(reply_to):
        message["Reply-To"] = reply_to
    message.set_content(body)

    try:
        context = ssl.create_default_context()
        if port == 465:
            server = smtplib.SMTP_SSL(host, port, context=context, timeout=20)
        else:
            server = smtplib.SMTP(host, port, timeout=20)
            server.starttls(context=context)
        with server:
            if user:
                server.login(user, password)
            server.send_message(message)
        return True
    except (smtplib.SMTPException, OSError, ValueError) as exc:
        print(f"[mail] Notification failed: {exc}", flush=True)
        return False


@app.after_request
def apply_security_headers(response):
    response.headers.setdefault("X-Content-Type-Options", "nosniff")
    response.headers.setdefault("Referrer-Policy", "strict-origin-when-cross-origin")
    response.headers.setdefault("X-Frame-Options", "SAMEORIGIN")
    return response


# Old page addresses (index.html, submission.html, ...) still work, but are
# permanently redirected to the clean address so the bar only ever shows
# hphd.trakya.edu.tr/<page>.
LEGACY_PAGE_REDIRECTS = {
    "/home": "/",
    "/index.html": "/",
    "/submission.html": "/submission",
    "/protocol.html": "/protocol",
    "/resources.html": "/resources",
    "/help.html": "/help",
    "/citation": "/cite",
    "/changelog": "/cite#releases",
    "/customers": "/chat",
    "/customers.html": "/chat",
}


@app.before_request
def redirect_legacy_page_addresses():
    target = LEGACY_PAGE_REDIRECTS.get(request.path)
    if target and request.method in ("GET", "HEAD"):
        query = request.query_string.decode("utf-8", "replace")
        return redirect(target + (f"?{query}" if query else ""), code=301)
    return None


@app.get("/")
def home():
    return render_template(
        "index.html",
        active_page="home",
        sequence_count=pseudogene_sequence_count(),
        chat_articles=chat_corpus_status()["articles"],
        primer_pair_count=load_primer_database()["primer_count"],
        primer_gene_count=load_primer_database()["gene_count"],
    )


@app.get("/search")
def search():
    mode = request.args.get("mode", "primers").strip().lower()
    query = request.args.get("query", "").strip()

    if not query:
        flash("Enter a gene symbol or nucleotide sequence to begin.", "error")
        return redirect(url_for("home"))

    if mode == "primers":
        record = get_primer_record(query)
        if not record:
            return render_template(
                "no_results.html",
                active_page="home",
                mode="primers",
                query=query,
                available_genes=available_primer_genes(),
                gene_count=load_primer_database()["gene_count"],
            )
        return render_template(
            "primers.html",
            active_page="home",
            gene=record["gene"],
            record=record,
            primers=record["primers"],
            context=load_gene_context().get(record["gene"]),
            parents=parent_genes_for_record(record["gene"]),
        )

    if mode == "homology":
        sequence, error = normalize_sequence(query, minimum=8)
        if error:
            flash(error, "error")
            return redirect(url_for("home"))
        length, matches = find_longest_homology(sequence)
        return render_template(
            "homology_results.html",
            active_page="home",
            query=sequence,
            match_length=length,
            matches=matches,
            sequence_count=pseudogene_sequence_count(),
        )

    abort(400)


@app.get("/homology/gene/<gene>")
def homology_gene(gene):
    fasta_path = safe_fasta_path(gene)
    query, error = normalize_sequence(request.args.get("query", ""), minimum=0)
    if error and request.args.get("query"):
        abort(400)
    header, sequence = read_fasta(fasta_path)
    record = get_pseudogene_record(gene)
    match = request.args.get("match", "").upper()
    if match and match not in sequence:
        match = ""
    return render_template(
        "gene_detail.html",
        active_page="home",
        gene=gene,
        header=header,
        sequence=sequence,
        record=record,
        query=query,
        match=match,
        blast_gene=gene.split(".", 1)[0],
        blast_available=(BLAST_DIR / f"{gene.split('.', 1)[0]}.csv").is_file(),
    )


@app.context_processor
def inject_release():
    """Version and licence shown in every page footer."""
    return {"release": hphd_release.release_metadata()}


def current_release(force=False):
    return hphd_release.build_release(
        BASE_DIR,
        primer_database_path=PRIMER_DATABASE_PATH,
        loci_tsv_path=BASE_DIR / "data" / "gencode_v50_pseudogenes.tsv",
        fasta_dir=GENCODE_FASTA_DIR if GENCODE_FASTA_DIR.is_dir() else FASTA_DIR,
        combined_fasta=GENCODE_COMBINED_FASTA_PATH,
        force=force,
    )


@app.get("/downloads")
def downloads_page():
    manifest = current_release()
    files = [dict(entry, size=hphd_release.human_size(entry["bytes"])) for entry in manifest["files"]]
    return render_template(
        "downloads.html",
        active_page="downloads",
        manifest=manifest,
        files=files,
    )


@app.get("/downloads/<path:filename>")
def download_release_file(filename):
    manifest = current_release()
    allowed = {entry["file"] for entry in manifest["files"]} | {"SHA256SUMS.txt", "manifest.json"}
    if filename not in allowed:
        abort(404)
    return send_file(
        hphd_release.release_dir(BASE_DIR) / filename,
        as_attachment=filename not in {"README.txt", "SHA256SUMS.txt", "manifest.json"},
        download_name=filename,
        max_age=3600,
    )


@app.get("/cite")
def cite_page():
    accessed = datetime.now(timezone.utc).date().isoformat()
    return render_template(
        "cite.html",
        active_page="cite",
        citation=hphd_release.database_citation(accessed),
        archive_doi=hphd_release.ARCHIVE_DOI,
        article=hphd_release.ARTICLE_CITATION,
        changelog=hphd_release.CHANGELOG,
        maintenance=hphd_release.MAINTENANCE_STATEMENT,
    )


@app.get("/download/fasta/<gene>")
def download_fasta(gene):
    return send_file(safe_fasta_path(gene), as_attachment=True, download_name=f"{gene}.fasta")


@app.get("/blast/<gene>")
def blast_results(gene):
    if not re.fullmatch(r"ENSG\d+(?:\.\d+)?", gene):
        abort(404)
    fasta_path = safe_fasta_path(gene)
    actual_gene = fasta_path.stem
    try:
        header, sequence_length, matches, search_method = run_full_gene_blast(actual_gene)
        search_error = None
    except RuntimeError as exc:
        header, sequence = read_fasta(fasta_path)
        sequence_length, matches, search_method = len(sequence), [], "BLASTN"
        search_error = str(exc)

    # Same specificity profile the primer designer works from, so the page can
    # actually show where this locus differs from its paralogs instead of
    # leaving the user to eyeball thousands of alignment characters.
    profile = build_specificity_profile(sequence_length, matches) if matches else []
    segments = specific_segments(profile, sequence_length) if matches else []
    specific_base_count = discriminating_base_count(sequence_length, matches, profile) if matches else 0

    return render_template(
        "blast_results.html",
        active_page="home",
        gene=actual_gene,
        record=get_pseudogene_record(actual_gene),
        header=header,
        query_length=sequence_length,
        rows=group_blast_hits(matches, sequence_length),
        search_method=search_method,
        search_error=search_error,
        sequence_count=pseudogene_sequence_count(),
        parent_gene_count=len(load_parent_catalog()),
        segments=segments,
        specific_base_count=specific_base_count,
        source_query=request.args.get("query", ""),
        source_match=request.args.get("match", ""),
    )


@app.get("/primer-design/<gene>")
def primer_design(gene):
    if not re.fullmatch(r"ENSG\d+(?:\.\d+)?", gene):
        abort(404)
    fasta_path = safe_fasta_path(gene)
    actual_gene = fasta_path.stem
    header, sequence = read_fasta(fasta_path)
    record = get_pseudogene_record(actual_gene)

    params = parse_primer_design_params(request.args)
    params["catalog_record"] = record

    # If the user arrived from a FASTA match, centre the assay on what they
    # were actually looking at; otherwise the designer picks the most
    # discriminating region on its own.
    detected_match = normalize_sequence(request.args.get("match", ""), minimum=0)[0]
    anchor = target_position(request.args, len(sequence))
    params["strict_anchor"] = anchor is not None
    if detected_match and anchor is None:
        position = sequence.find(detected_match)
        if position != -1:
            anchor = position + len(detected_match) // 2 + 1

    submitted = request.args.get("submitted") == "1"
    design = None
    search_error = None
    if submitted:
        try:
            _header, _length, matches, _method = run_full_gene_blast(actual_gene)
        except RuntimeError as exc:
            matches = []
            search_error = str(exc)
        if not search_error:
            design = design_nested_primer_set(sequence, matches, anchor, params)

    return render_template(
        "primer_design.html",
        active_page="home",
        gene=actual_gene,
        record=record,
        header=header,
        sequence_length=len(sequence),
        params=params,
        submitted=submitted,
        anchor=anchor,
        design=design,
        search_error=search_error,
        inner_min=INNER_MIN_BP,
        inner_max=INNER_MAX_BP,
        long_range_max=LONG_RANGE_MAX_BP,
        source_query=request.args.get("query", ""),
        source_match=request.args.get("match", ""),
    )


SUBMISSION_VALIDATION_CHOICES = {
    "published": "Published and validated in the cited study",
    "in_house_sanger": "Validated in-house (amplified and Sanger-confirmed)",
    "in_house_pcr": "Validated in-house (amplification only)",
    "in_silico": "Designed in silico, not yet tested",
}
PRIMER_PATTERN = re.compile(r"^[ACGTRYSWKMBDHVN]{15,60}$")      # IUPAC, 15-60 nt
GENE_SYMBOL_PATTERN = re.compile(r"^[A-Z0-9][A-Z0-9\-\.]{0,24}$")
PMID_PATTERN = re.compile(r"^\d{1,9}$")
DOI_PATTERN = re.compile(r"^10\.\d{4,9}/\S+$")


def clean_primer(value):
    return re.sub(r"[\s\-]+", "", value or "").upper().removeprefix("5'").removesuffix("3'")


def validate_primer_submission(form):
    """Normalise and check one submitted primer pair; return (values, errors)."""
    text = lambda name: (form.get(name) or "").strip()[:FORM_FIELD_LIMIT]
    values = {
        "name": text("name"),
        "institution": text("institution"),
        "email": text("email"),
        "gene": text("gene").upper(),
        "primer_name": text("primer_name"),
        "forward": clean_primer(text("forward")),
        "reverse": clean_primer(text("reverse")),
        "amplicon_bp": text("amplicon_bp"),
        "target": text("target"),
        "genome_build": text("genome_build") or "GRCh38",
        "pcr_conditions": text("pcr_conditions"),
        "pmid": text("pmid").replace("PMID", "").replace(":", "").strip(),
        "doi": re.sub(r"^(https?://(dx\.)?doi\.org/|doi:)", "", text("doi"), flags=re.I),
        "validation": text("validation"),
        "pseudogenes": text("pseudogenes"),
        "comments": text("comments"),
        "licence_consent": "yes" if form.get("licence_consent") else "",
    }
    errors = []
    for field, label in (("name", "Name"), ("institution", "Institution"), ("email", "Email"),
                         ("gene", "Gene symbol"), ("forward", "Forward primer"),
                         ("reverse", "Reverse primer"), ("validation", "Validation status")):
        if not values[field]:
            errors.append(f"{label} is required.")
    if values["email"] and not EMAIL_PATTERN.match(values["email"]):
        errors.append("Enter a valid email address.")
    if values["gene"] and not GENE_SYMBOL_PATTERN.match(values["gene"]):
        errors.append("Enter an HGNC gene symbol, e.g. PKD1.")
    for field, label in (("forward", "Forward primer"), ("reverse", "Reverse primer")):
        if values[field] and not PRIMER_PATTERN.match(values[field]):
            errors.append(f"{label}: use 15–60 nucleotides (A, C, G, T or IUPAC codes), written 5′→3′.")
    if values["amplicon_bp"]:
        if not values["amplicon_bp"].isdigit() or not 30 <= int(values["amplicon_bp"]) <= 30000:
            errors.append("Expected product size must be a whole number of base pairs (30–30,000).")
    if values["pmid"] and not PMID_PATTERN.match(values["pmid"]):
        errors.append("PMID must be digits only, e.g. 25531466.")
    if values["doi"] and not DOI_PATTERN.match(values["doi"]):
        errors.append("DOI must look like 10.1002/humu.10080.")
    if values["validation"] and values["validation"] not in SUBMISSION_VALIDATION_CHOICES:
        errors.append("Choose a validation status from the list.")
    if values["validation"] == "published" and not (values["pmid"] or values["doi"]):
        errors.append("A published primer pair needs its PMID or DOI.")
    if values["validation"].startswith("in_house") and not values["pcr_conditions"]:
        errors.append("In-house primer pairs need their PCR cycling conditions.")
    if not values["licence_consent"]:
        errors.append("Please agree that an accepted record may be published under CC BY 4.0.")
    return values, errors


# ---------------------------------------------------------------------------
# Genome-wide check of the designed primers (OligoScout)
# ---------------------------------------------------------------------------

GENOME_CHECK_DIR = BASE_DIR / "data" / "genome_checks"
GENOME_CHECK_WAIT = 25          # seconds a request waits before handing back a job id
GENOME_CHECK_PENDING_TTL = 30 * 60   # a pending scan older than this is abandoned and restarted
GENOME_CHECK_MAX_SECONDS = 300       # give up (and say so) when a scan runs longer than this
GENOME_CHECK_RETRY_AFTER = 3600      # a timed-out check is retried after this long


def target_position(args, length):
    """Optional user-chosen target (1-based position in the locus, gene orientation)."""
    raw = (args.get("target") or "").replace(",", "").strip()
    if raw.isdigit() and 1 <= int(raw) <= length:
        return int(raw)
    return None


def compute_primer_design(gene, args):
    """Re-run the page's design for the API (BLAST result is cached per worker)."""
    fasta_path = safe_fasta_path(gene)
    actual_gene = fasta_path.stem
    _header, sequence = read_fasta(fasta_path)
    record = get_pseudogene_record(actual_gene)
    params = parse_primer_design_params(args)
    params["catalog_record"] = record
    anchor = target_position(args, len(sequence))
    params["strict_anchor"] = anchor is not None
    detected_match = normalize_sequence(args.get("match", ""), minimum=0)[0]
    if detected_match and anchor is None:
        position = sequence.find(detected_match)
        if position != -1:
            anchor = position + len(detected_match) // 2 + 1
    _h, _l, matches, _m = run_full_gene_blast(actual_gene)
    return actual_gene, record, design_nested_primer_set(sequence, matches, anchor, params)


@lru_cache(maxsize=1)
def _catalog_by_chromosome():
    index = {}
    for record in list(load_pseudogene_catalog().values()) + list(load_parent_catalog().values()):
        name = record.get("gene_name") or record["gene_id"]
        if record.get("is_parent_gene"):
            name += " (gene)"
        index.setdefault(record.get("chromosome"), []).append(
            (int(record["start_1based"]), int(record["end_1based"]), name))
    return index


def catalog_overlaps(chromosome, start, end, limit=6):
    """Names of catalogued pseudogenes overlapping a genomic interval."""
    names = [name for low, high, name in _catalog_by_chromosome().get(chromosome, []) if low <= end and start <= high]
    return sorted(set(names))[:limit]


def _contains(outer, inner):
    return outer["forward_start"] <= inner["forward_start"] and inner["reverse_end"] <= outer["reverse_end"]


def _vpcr(pairs, wait=GENOME_CHECK_WAIT, screen=False):
    result = oligoscout_client.call("oligoscout_virtual_pcr", {
        "genome": "grch38", "mode": "pairs",
        "oligos": genome_check.vpcr_oligos(pairs),
        "product_range": genome_check.SCREEN_PRODUCT_RANGE if screen else genome_check.VPCR_PRODUCT_RANGE,
        "wait_seconds": wait,
        **(genome_check.SCREEN_RULE if screen else genome_check.VPCR_RULE),
    }, timeout=wait + 30)
    return oligoscout_client.unwrap_job(result)


def _after_screen(key, pairs, thermo, screen_result):
    """Drop candidates with a primer in a genomic repeat, then start the full scan."""
    repeats = genome_check.repetitive_oligos(screen_result.get("summary") or {}, genome_check.SCREEN_SITE_LIMIT)
    excluded = [pair["id"] for pair in pairs if set(genome_check.oligo_ids(pair)) & repeats]
    remaining = [pair for pair in pairs if pair["id"] not in excluded]
    if not remaining:
        return _finish_genome_check(key, pairs, thermo, {"summary": {}, "products": []}, excluded)
    status, vpcr, job_id = _vpcr(remaining)
    if status == "running":
        _write_json(GENOME_CHECK_DIR / f"{key}.pending.json",
                    {"job_id": job_id, "stage": "full", "thermo": thermo, "excluded": excluded,
                     "started": datetime.now(timezone.utc).timestamp()})
        return {"status": "running", "job_id": job_id}
    return _finish_genome_check(key, pairs, thermo, vpcr, excluded)


def _write_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(payload), encoding="utf-8")
    os.replace(temp, path)


def _finish_genome_check(key, pairs, thermo, vpcr, excluded):
    """Classify, select, add pair dimers, cache. Returns the response or a
    running-job response if the repeat filter forced a second scan."""
    summary = vpcr.get("summary") or {}
    truncated = int(summary.get("products", 0) or 0) > len(vpcr.get("products") or [])
    repeats = genome_check.repetitive_oligos(summary)
    if truncated and repeats:
        newly = [pair["id"] for pair in pairs if pair["id"] not in excluded
                 and set(genome_check.oligo_ids(pair)) & repeats]
        remaining = [pair for pair in pairs if pair["id"] not in excluded and pair["id"] not in newly]
        if newly and remaining:
            excluded = excluded + newly
            status, vpcr, job_id = _vpcr(remaining)
            if status == "running":
                _write_json(GENOME_CHECK_DIR / f"{key}.pending.json",
                            {"job_id": job_id, "stage": "full", "thermo": thermo, "excluded": excluded,
                     "started": datetime.now(timezone.utc).timestamp()})
                return {"status": "running", "job_id": job_id}
    scanned = [pair for pair in pairs if pair["id"] not in excluded]
    verdicts = genome_check.classify(scanned, vpcr, thermo, annotate=catalog_overlaps)
    for pair in pairs:
        if pair["id"] in excluded:
            verdicts[pair["id"]] = {"id": pair["id"], "round": pair["round"], "rank": pair["rank"],
                                    "intended": None, "intended_expected": True, "off_targets": [],
                                    "weak_products_ignored": 0, "sites": {}, "repetitive": True,
                                    "complete": True, "clean": False}
    chosen = genome_check.select(pairs, verdicts, contains=_contains)

    outer_span = genome_check._span(chosen["outer"], verdicts[chosen["outer"]["id"]]) if chosen["outer"] else None

    def describe(pair, clean):
        if pair is None:
            return None
        extra = {}
        if pair["round"] == "inner":
            inside = genome_check.off_targets_inside(verdicts[pair["id"]], outer_span)
            extra = {"off_targets_inside_outer": inside,
                     "off_targets_elsewhere": len(verdicts[pair["id"]]["off_targets"]) - len(inside)}
        dimer = {}
        try:
            dimer = oligoscout_client.call(
                "oligoscout_dimer", {"sequence_a": pair["forward"], "sequence_b": pair["reverse"]}, timeout=30
            ).get("severity", {})
        except oligoscout_client.OligoScoutUnavailable:
            dimer = {}
        return {
            **pair, **extra, "verdict": verdicts[pair["id"]], "clean": clean,
            "changed": pair["rank"] != 1, "hetero_dimer": dimer,
            "thermo": {"forward": thermo.get(pair["forward"]), "reverse": thermo.get(pair["reverse"])},
        }

    response = {
        "status": "done",
        "checked_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "engine": (vpcr.get("provenance") or {}).get("engine_version") or summary.get("engine"),
        "rule": {**genome_check.VPCR_RULE, "credible_tm_drop_c": genome_check.CREDIBLE_TM_DROP,
                 "repeat_site_limit": genome_check.REPEAT_SITE_LIMIT,
                 "product_range": genome_check.VPCR_PRODUCT_RANGE},
        "outer": describe(chosen["outer"], chosen["outer_clean"]),
        "inner": describe(chosen["inner"], chosen["inner_clean"]),
        "candidates": [{**pair, "verdict": verdicts[pair["id"]]} for pair in pairs],
    }
    _write_json(GENOME_CHECK_DIR / f"{key}.json", response)
    try:
        (GENOME_CHECK_DIR / f"{key}.pending.json").unlink()
    except OSError:
        pass
    return response


def genome_check_for_design(design, job_id=None):
    pairs = design.get("candidates") or []
    if not pairs:
        return {"status": "error", "message": "No primer candidates to check."}
    fingerprint = json.dumps([(p["id"], p["forward"], p["reverse"], p["expected"]) for p in pairs], sort_keys=True)
    key = hashlib.sha256(fingerprint.encode()).hexdigest()[:24]
    cached = GENOME_CHECK_DIR / f"{key}.json"
    if cached.is_file():
        stored = json.loads(cached.read_text(encoding="utf-8"))
        if stored.get("status") == "done" or stored.get("retry_after", 0) > datetime.now(timezone.utc).timestamp():
            return stored
    if not oligoscout_client.configured():
        return {"status": "unavailable", "message": "The genome-wide check (OligoScout) is not configured on this server."}
    try:
        pending_path = GENOME_CHECK_DIR / f"{key}.pending.json"
        pending = None
        if pending_path.is_file():
            age = datetime.now(timezone.utc).timestamp() - pending_path.stat().st_mtime
            if age < GENOME_CHECK_PENDING_TTL:
                pending = json.loads(pending_path.read_text(encoding="utf-8"))
        if pending:
            # A scan for exactly these candidates is already running (another
            # visitor, a reload, or this page's own poll): follow that job
            # rather than starting a duplicate that would replace it.
            current = pending["job_id"]
            status, vpcr, _ = oligoscout_client.unwrap_job(oligoscout_client.job_status(current))
            if status == "running":
                if datetime.now(timezone.utc).timestamp() - pending.get("started", 0) > GENOME_CHECK_MAX_SECONDS:
                    timed_out = {
                        "status": "unavailable",
                        "message": "The genome-wide scan took too long for these candidates and was stopped.",
                        "retry_after": datetime.now(timezone.utc).timestamp() + GENOME_CHECK_RETRY_AFTER,
                    }
                    _write_json(cached, timed_out)
                    pending_path.unlink(missing_ok=True)
                    return timed_out
                return {"status": "running", "job_id": current}
            if pending.get("stage") == "screen":
                return _after_screen(key, pairs, pending["thermo"], vpcr)
            return _finish_genome_check(key, pairs, pending["thermo"], vpcr, pending.get("excluded", []))
        if job_id:
            # The job finished and was cached by another request, or expired.
            if cached.is_file():
                return json.loads(cached.read_text(encoding="utf-8"))

        sequences = sorted({seq for pair in pairs for seq in (pair["forward"], pair["reverse"])})
        thermo_result = oligoscout_client.call("oligoscout_thermo", {"sequences": sequences[:50]}, timeout=60)
        thermo = {
            item["sequence"]: {"tm_c": item.get("tm_c"), "flags": genome_check.relevant_flags(item.get("flags"))}
            for item in thermo_result.get("results", [])
        }
        status, screen, new_job = _vpcr(pairs, screen=True)
        if status == "running":
            _write_json(pending_path, {"job_id": new_job, "stage": "screen", "thermo": thermo, "excluded": [],
                                       "started": datetime.now(timezone.utc).timestamp()})
            return {"status": "running", "job_id": new_job}
        return _after_screen(key, pairs, thermo, screen)
    except oligoscout_client.OligoScoutUnavailable as exc:
        print(f"[genome-check] {exc}", flush=True)
        return {"status": "unavailable", "message": "The genome-wide check could not be completed right now."}


@app.get("/api/primer-design/<gene>/genome-check")
def primer_design_genome_check(gene):
    if not re.fullmatch(r"ENSG\d+(?:\.\d+)?", gene):
        abort(404)
    try:
        _gene, _record, design = compute_primer_design(gene, request.args)
    except RuntimeError as exc:
        return jsonify({"status": "error", "message": str(exc)}), 200
    if not design or design.get("error"):
        return jsonify({"status": "error", "message": (design or {}).get("error") or "No design."})
    job = request.args.get("job", "")
    if job and not re.fullmatch(r"[0-9a-f]{8,64}", job):
        abort(400)
    return jsonify(genome_check_for_design(design, job_id=job or None))


@app.route("/submission.html", methods=["POST"])
@app.route("/submission", methods=["GET", "POST"])
def submission():
    errors = []
    if request.method == "POST":
        if request.form.get("website", "").strip():
            # Hidden honeypot field: only automated spam fills it in.
            flash("Thank you. Your primer pair has been sent to the project team for review.", "success")
            return redirect(url_for("submission"))
        values, errors = validate_primer_submission(request.form)
        if not errors:
            record = {
                "received_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                "kind": "primer_pair",
                **values,
            }
            stored = store_form_record(SUBMISSIONS_LOG_PATH, record)
            labels = [
                ("Name", "name"), ("Institution", "institution"), ("Email", "email"),
                ("Gene", "gene"), ("Primer pair name", "primer_name"),
                ("Forward 5'->3'", "forward"), ("Reverse 5'->3'", "reverse"),
                ("Expected product (bp)", "amplicon_bp"), ("Target region", "target"),
                ("Genome build", "genome_build"), ("PCR conditions", "pcr_conditions"),
                ("PMID", "pmid"), ("DOI", "doi"), ("Pseudogenes discriminated", "pseudogenes"),
            ]
            body = "A new primer pair was submitted on hPHD.\n\n"
            body += "\n".join(f"{label}: {values[key] or '-'}" for label, key in labels)
            body += f"\nValidation: {SUBMISSION_VALIDATION_CHOICES[values['validation']]}"
            body += "\nCC BY 4.0 consent: yes"
            body += f"\n\nComments:\n{values['comments'] or '-'}\n\nReceived: {record['received_at']} (UTC)\n"
            mailed = send_notification(
                f"hPHD primer submission: {values['gene']} {values['primer_name']} ({values['name']})",
                body,
                reply_to=values["email"],
            )
            if stored or mailed:
                flash("Thank you. Your primer pair has been sent to the project team for review.", "success")
                return redirect(url_for("submission"))
            errors = ["Your record could not be delivered right now. Please try again later."]
    return render_template(
        "submission.html",
        active_page="submission",
        errors=errors,
        validation_choices=SUBMISSION_VALIDATION_CHOICES,
    )


@app.route("/submit", methods=["GET", "POST"])
def legacy_submit():
    """The old form address; the legacy catalogue it served has been retired."""
    return redirect(url_for("submission"), code=301)


@app.get("/protocol")
def protocol():
    return render_template(
        "protocol.html",
        active_page="protocol",
        parameters=method_parameters(),
        paralog_limit=FULL_GENE_BLAST_PARALOGS,
        design_candidates=DESIGN_CANDIDATES,
    )


def method_parameters():
    """Every threshold the analysis uses, read from the constants themselves,
    so the Protocol page can never drift from the code that runs."""
    p = DEFAULT_PRIMER_DESIGN_PARAMS
    return [
        ("Homology search", [
            ("Query length accepted", "8–5,000 nt (A, C, G, T, N)"),
            ("Fast-path probe budget", f"{MAX_BLOB_PROBES} substring probes, then exhaustive suffix-automaton scan"),
            ("Occurrences walked per length", f"{MAX_BLOB_OCCURRENCES:,} (duplicates within already-reported records only)"),
        ]),
        ("BLASTN (NCBI BLAST+)", [
            ("Task", "blastn-short for queries ≤ 50 nt, otherwise blastn; full-gene search always blastn"),
            ("Filtering", "-dust no, -soft_masking false"),
            ("E-value cut-off", "10"),
            ("Database", f"{pseudogene_sequence_count():,} GENCODE pseudogene loci" + (f" + {len(load_parent_catalog())} parent genes of the curated primer set" if load_parent_catalog() else "")),
            ("HSPs per subject", f"1 for sequence searches; up to {FULL_GENE_BLAST_HSPS} for full-gene searches (homology is often split into blocks)"),
            ("Paralogous loci per full-gene search", f"{FULL_GENE_BLAST_PARALOGS} (best-scoring)"),
            ("Same-locus exclusion", f"the query itself and records whose aligned span overlaps the query's genomic span by ≥ {SAME_LOCUS_MIN_OVERLAP:.0%} are shown but not used in the specificity map"),
        ]),
        ("Specificity map", [
            ("Per-position score", f"minimum over competing alignments: 1.0 where the base differs, else (mismatches within ±{PROFILE_WINDOW} nt) ÷ {PROFILE_SATURATION}, capped at 1; 1.0 where no paralogue aligns"),
            ("Near-identical warning", f"shown when the chosen window's primer bands score below {WEAK_DISCRIMINATION_SCORE:g}"),
            ("Sliding window", f"{SEGMENT_WINDOW} nt"),
            ("Minimum window density to call a region", f"{SEGMENT_MIN_DENSITY:g}"),
            ("Minimum region length", f"{SEGMENT_MIN_LENGTH} nt"),
            ("3′-end bases scored", f"{PRIMER_TAIL_BASES} (region score = 1 − (1 − d)^{PRIMER_TAIL_BASES})"),
        ]),
        ("Primer filters (defaults; user-adjustable)", [
            ("Primer length", f"{p['min_length']}–{p['max_length']} nt"),
            ("Tm window", f"{p['tm_min']:g}–{p['tm_max']:g} °C"),
            ("GC window", f"{p['gc_min']:g}–{p['gc_max']:g} %"),
            ("Tm estimate", "Wallace rule 2(A+T) + 4(G+C) for ≤ 13 nt; otherwise 64.9 + 41 × (G+C − 16.4) / N"),
            ("Rejected outright", "a run of 4 identical bases at the 3′ end; any N"),
            ("Fallback if nothing passes", "Tm window widened by ±3 °C and GC by ±10 % (bounded to 20–80 %), once"),
        ]),
        ("Primer ranking", [
            ("Score", "0.55 × 3′-end (last 5 nt) specificity + 0.25 × mean specificity + 0.15 × Tm closeness to window centre (linear, 0 at ≥ 5 °C) + 0.05 if the 3′ pentamer is not self-complementary"),
            ("Pairing", "best forward × reverse sum among the top 250 of each, product size in range"),
        ]),
        ("Assay layout (fixed)", [
            ("Round 2 (inner) product", f"{INNER_MIN_BP}–{INNER_MAX_BP} bp"),
            ("Round 1 (outer) product", f"{LONG_RANGE_MIN_BP:,}–{LONG_RANGE_MAX_BP:,} bp, longest span that yields a valid pair (tried in 500 bp steps, product ≥ 80 % of span)"),
            ("Primer landing zone", "max(90 nt, 5 × maximum primer length)"),
            ("Target window search", "inner windows stepped by 20 bp in size and 10 bp in position; scored on the two primer landing zones"),
        ]),
        ("Genome-wide check (OligoScout virtual PCR, GRCh38)", [
            ("Candidates screened", f"up to {OUTER_CANDIDATES} outer pairs (≤ {PER_SPAN_CANDIDATES} per product length, longest first) and {DESIGN_CANDIDATES} inner pairs; alternatives' primers ≥ {PRIMER_MIN_SPACING} nt apart"),
            ("Search rule", f"≤ {genome_check.VPCR_RULE['max_mismatches']} mismatches per primer, ≤ {genome_check.VPCR_RULE['terminal_max']} in the 3′-terminal {genome_check.VPCR_RULE['terminal_window']} nt; all 24 chromosomes; single-primer products included"),
            ("Products considered", f"{genome_check.VPCR_PRODUCT_RANGE[0]:,}–{genome_check.VPCR_PRODUCT_RANGE[1]:,} bp"),
            ("Credible product", f"both binding sites melt within {genome_check.CREDIBLE_TM_DROP:g} °C of the primer's perfect-match nearest-neighbour Tm"),
            ("Repeat filter", f"pre-screen (≤ {genome_check.SCREEN_RULE['max_mismatches']} mismatch, exact 3′-terminal {genome_check.SCREEN_RULE['terminal_window']} nt): primers with more than {genome_check.SCREEN_SITE_LIMIT} genomic sites are repeat-derived and dropped before the full scan; full scan: more than {genome_check.REPEAT_SITE_LIMIT} sites"),
            ("Selection", "the highest-ranked pair whose only credible product is the intended one; the outer pair must contain the inner pair"),
        ]),
        ("Literature assistant", [
            ("Passages retrieved (BM25, SQLite FTS5)", f"{CHAT_PASSAGES}"),
            ("Scope test", f"at least {CHAT_MIN_TERM_HITS} of the question's content words in one passage, otherwise refused without a model call"),
            ("Longest question", f"{CHAT_MAX_QUESTION} characters"),
        ]),
    ]


@app.get("/resources")
def resources():
    return render_template("resources.html", active_page="resources", resources=RESOURCES)


@app.get("/chat")
def chat_page():
    return render_template(
        "chat.html",
        active_page="chat",
        corpus=chat_corpus_status(),
        model=CHAT_MODEL,
        model_label=chat_model_label(),
        local_model=chat_uses_local_model(),
        api_key_present=primary_chat_available() or fallback_configured(),
        fallback_label=FALLBACK_CHAT_MODEL if fallback_configured() else "",
    )


@app.post("/api/chat")
def chat_api():
    payload = request.get_json(silent=True) or {}
    return jsonify(answer_question(payload.get("question", "")))


@app.route("/help", methods=["GET"])
def help_page():
    return render_template("help.html", active_page="help", team=TEAM)


@app.post("/contact")
def contact():
    name = request.form.get("name", "").strip()
    email = request.form.get("email", "").strip()
    message = request.form.get("message", "").strip()
    if request.form.get("website", "").strip():
        flash("Thank you. Your message has been sent to the project team.", "success")
    elif not name or not email or not message:
        flash("Add your name, email address and message before sending.", "error")
    elif not EMAIL_PATTERN.match(email):
        flash("Enter a valid email address.", "error")
    else:
        record = {
            "received_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "name": name[:FORM_FIELD_LIMIT],
            "email": email[:FORM_FIELD_LIMIT],
            "message": message[:FORM_FIELD_LIMIT],
        }
        stored = store_form_record(CONTACT_LOG_PATH, record)
        mailed = send_notification(
            f"hPHD contact message from {record['name']}",
            f"Name: {record['name']}\nEmail: {record['email']}\n\n{record['message']}\n\nReceived: {record['received_at']} (UTC)\n",
            reply_to=email,
        )
        if stored or mailed:
            flash("Thank you. Your message has been sent to the project team.", "success")
        else:
            flash("Your message could not be sent right now. Please try again later.", "error")
    return redirect(url_for("help_page"))


@app.get("/get_primers_PKD1.html")
def legacy_primers():
    return redirect(url_for("search", mode="primers", query="PKD1"))


@app.get("/blast.html")
def legacy_homology():
    return redirect(url_for("search", mode="homology", query=request.args.get("searchText", "")))


@app.get("/get_blast.html")
def legacy_blast():
    gene = request.args.get("selectedGene", "")
    return redirect(url_for("blast_results", gene=gene))


@app.get("/api/blast/<gene>")
def blast_api(gene):
    csv_path = BLAST_DIR / f"{gene.split('.', 1)[0]}.csv"
    if not csv_path.is_file():
        return jsonify({"error": "BLAST dataset not found"}), 404
    with csv_path.open("r", encoding="utf-8-sig", newline="") as handle:
        return jsonify(list(csv.DictReader(handle)))


@app.errorhandler(404)
def not_found(_error):
    return render_template("404.html", active_page=""), 404


def normalize_sequence(raw, minimum=3):
    if raw is None:
        return "", None
    lines = [line.strip() for line in raw.splitlines() if line.strip() and not line.startswith(">")]
    sequence = re.sub(r"\s+", "", "".join(lines)).upper()
    if not sequence and minimum:
        return "", "Enter a nucleotide sequence to search."
    if sequence and not re.fullmatch(r"[ACGTN]+", sequence):
        return "", "Use nucleotide characters A, C, G, T or N only."
    if len(sequence) < minimum:
        return "", f"Enter at least {minimum} nucleotide characters."
    if len(sequence) > 5000:
        return "", "Limit the query to 5,000 nucleotide characters."
    return sequence, None


@lru_cache(maxsize=1)
def load_pseudogene_catalog():
    records = {}
    if not PSEUDOGENE_CATALOG_PATH.is_file():
        return records
    with PSEUDOGENE_CATALOG_PATH.open("r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            record = json.loads(line)
            records[record["gene_id"]] = record
    return records


@lru_cache(maxsize=1)
def load_parent_catalog():
    records = {}
    if PARENT_CATALOG_PATH.is_file():
        with PARENT_CATALOG_PATH.open("r", encoding="utf-8") as handle:
            for line in handle:
                if line.strip():
                    record = json.loads(line)
                    records[record["gene_id"]] = {**record, "is_parent_gene": True}
    return records


def parent_gene_for_symbol(symbol):
    wanted = (symbol or "").upper()
    return next((r for r in load_parent_catalog().values() if r["gene_name"].upper() == wanted), None)


def parent_genes_for_record(symbol):
    """Parent-gene records for a primer record, which may name a pair ("SMN1/SMN2")."""
    found = [parent_gene_for_symbol(part.strip()) for part in (symbol or "").split("/")]
    return [record for record in found if record]


def get_pseudogene_record(gene):
    """Catalog record of a locus: a GENCODE pseudogene or a parent gene."""
    base_gene = gene.split(".", 1)[0]
    for records in (load_pseudogene_catalog(), load_parent_catalog()):
        if gene in records:
            return records[gene]
        match = next((record for gene_id, record in records.items() if gene_id.split(".", 1)[0] == base_gene), None)
        if match:
            return match
    return None


@lru_cache(maxsize=1)
def pseudogene_sequence_count():
    if BLAST_DB_REPORT_PATH.is_file():
        with BLAST_DB_REPORT_PATH.open("r", encoding="utf-8") as handle:
            return int(json.load(handle).get("number-of-sequences", 0))
    return len(load_pseudogene_catalog()) or len(list(FASTA_DIR.glob("*.fasta")))


@lru_cache(maxsize=1)
def find_blastn_executable():
    configured = os.getenv("BLASTN_PATH", "").strip()
    if configured and Path(configured).is_file():
        return Path(configured)

    executable = shutil.which("blastn")
    if executable:
        return Path(executable)

    program_files = Path(os.getenv("ProgramFiles", r"C:\Program Files"))
    ncbi_dir = program_files / "NCBI"
    if ncbi_dir.is_dir():
        candidates = sorted(ncbi_dir.glob("blast-*/bin/blastn.exe"), reverse=True)
        if candidates:
            return candidates[0]
    return None


def format_location(record):
    if not record:
        return "Location not available"
    return (
        f"{record.get('chromosome', '—')}:"
        f"{record.get('start_1based', '—'):,}–{record.get('end_1based', '—'):,}"
        f" ({record.get('strand', '—')})"
    )


def display_e_value(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if number == 0:
        return "0.0"
    return f"{number:.2e}"


def build_pairwise_blocks(
    query_alignment,
    subject_alignment,
    subject_dots,
    query_start,
    query_end,
    subject_start,
    subject_end,
    width=60,
):
    blocks = []
    query_cursor = query_start
    subject_cursor = subject_start
    query_direction = 1 if query_end >= query_start else -1
    subject_direction = 1 if subject_end >= subject_start else -1

    for offset in range(0, len(query_alignment), width):
        query_chunk = query_alignment[offset : offset + width]
        subject_chunk = subject_alignment[offset : offset + width]
        dots_chunk = subject_dots[offset : offset + width]
        query_bases = sum(base != "-" for base in query_chunk)
        subject_bases = sum(base != "-" for base in subject_chunk)
        query_chunk_end = query_cursor + query_direction * max(query_bases - 1, 0)
        subject_chunk_end = subject_cursor + subject_direction * max(subject_bases - 1, 0)
        blocks.append(
            {
                "query_start": query_cursor,
                "query_end": query_chunk_end,
                "query_sequence": query_chunk,
                "subject_start": subject_cursor,
                "subject_end": subject_chunk_end,
                "subject_sequence": dots_chunk,
            }
        )
        query_cursor = query_chunk_end + query_direction
        subject_cursor = subject_chunk_end + subject_direction
    return blocks


@lru_cache(maxsize=32)
def run_local_blast(query):
    return execute_local_blast(query)


def full_blast_db_path():
    """Combined pseudogene + parent-gene database when built, else pseudogenes only."""
    if COMBINED_BLAST_DB_PATH.with_suffix(".nin").is_file() or any(
        COMBINED_BLAST_DB_PATH.parent.glob(f"{COMBINED_BLAST_DB_PATH.name}.*.nin")
    ):
        return COMBINED_BLAST_DB_PATH
    return BLAST_DB_PATH


def execute_local_blast(query, task=None, timeout=30, max_target_seqs=25, max_hsps=1):
    blastn = find_blastn_executable()
    if blastn is None:
        print(
            "[blastn] No blastn executable found on PATH, via BLASTN_PATH, or under the "
            "standard NCBI install directories.",
            flush=True,
        )
        raise RuntimeError(
            "NCBI BLAST+ was not found. Install BLAST+ or set BLASTN_PATH, then restart the site."
        )
    # A large database is split into volumes (gencode_v50_pseudogenes.00.nin,
    # .01.nin, ... plus a .nal alias) instead of a single .nin, so accept any
    # of those shapes rather than only the single-volume one.
    database_ready = (
        BLAST_DB_PATH.with_suffix(".nin").is_file()
        or BLAST_DB_PATH.with_suffix(".nal").is_file()
        or any(BLAST_DB_PATH.parent.glob(f"{BLAST_DB_PATH.name}.*.nin"))
    )
    if not database_ready:
        print(f"[blastn] No BLAST database files found next to {BLAST_DB_PATH}.", flush=True)
        raise RuntimeError("The 14,702-record local BLAST database has not been built yet.")

    task = task or ("blastn-short" if len(query) <= 50 else "blastn")

    # BLAST+ interprets the value of -db as a SPACE-SEPARATED LIST of
    # database names (that is how you search several databases at once).
    # An absolute path containing a space is therefore silently torn into
    # multiple nonexistent database names and the search dies immediately
    # with "No alias or index file found for nucleotide database".
    #
    # That is easy to hit by accident, because it depends only on where the
    # project folder happens to be unzipped — "Pseudogene ... - Kopya",
    # "My Documents", or a Windows user name with a space in it are all
    # enough, and the same project works perfectly from a space-free path.
    #
    # Passing the bare database name and telling BLAST where to look via
    # the working directory plus the official BLASTDB variable keeps the
    # argument space-free no matter where the project lives.
    database_dir = BLAST_DB_PATH.parent
    environment = os.environ.copy()
    environment["BLASTDB"] = str(database_dir)

    command = [
        str(blastn),
        "-task",
        task,
        "-query",
        "-",
        "-db",
        full_blast_db_path().name,
        "-dust",
        "no",
        "-soft_masking",
        "false",
        "-evalue",
        "10",
        "-max_target_seqs",
        str(max_target_seqs),
        "-max_hsps",
        str(max_hsps),
        "-num_threads",
        str(min(4, os.cpu_count() or 1)),
        "-outfmt",
        "6 sseqid pident length mismatch gapopen gaps qstart qend sstart send evalue bitscore score qseq sseq",
    ]
    creation_flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
    try:
        result = subprocess.run(
            command,
            input=f">query\n{query}\n",
            capture_output=True,
            text=True,
            check=False,
            timeout=timeout,
            creationflags=creation_flags,
            cwd=str(database_dir),
            env=environment,
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(
            f"The local BLAST search did not finish within {timeout} seconds and was stopped. "
            "This usually means the machine is short on free memory (BLAST+ competing with other "
            "programs) rather than a problem with the query itself — close other heavy applications "
            "and try again."
        ) from exc
    except OSError as exc:
        raise RuntimeError(
            f"The local BLAST program could not be started ({exc.strerror or exc}). "
            f"Verify that BLAST+ is installed at {blastn} and that the machine has free memory."
        ) from exc

    if result.returncode != 0:
        # Echo the whole failure to the server console as well as the page.
        # BLAST's own stderr names the exact cause (missing database, bad
        # option, out of memory), and the terminal running the site is the
        # one place a user can copy it from verbatim when asking for help.
        print(
            "[blastn] Search failed with exit code "
            f"{result.returncode}.\n[blastn] Command: {' '.join(command)}\n"
            f"[blastn] Working directory: {database_dir}\n"
            f"[blastn] stderr: {result.stderr.strip() or '(empty)'}",
            flush=True,
        )
        detail = result.stderr.strip().splitlines()[-1] if result.stderr.strip() else "Unknown BLAST error"
        raise RuntimeError(f"The local BLAST search failed: {detail}")

    matches = []
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) != 15:
            continue
        (
            subject_id,
            identity,
            alignment_length,
            mismatches,
            gap_openings,
            gaps,
            query_start,
            query_end,
            subject_start,
            subject_end,
            e_value,
            bit_score,
            raw_score,
            query_alignment,
            subject_alignment,
        ) = fields
        gene = subject_id.split("|", 1)[0]
        record = get_pseudogene_record(gene) or {}
        alignment_length_int = int(alignment_length)
        identity_float = float(identity)
        query_start_int = int(query_start)
        query_end_int = int(query_end)
        subject_start_int = int(subject_start)
        subject_end_int = int(subject_end)
        identity_count = sum(
            1 for query_base, subject_base in zip(query_alignment, subject_alignment)
            if query_base == subject_base and query_base != "-"
        )
        subject_dots = "".join(
            "." if query_base == subject_base and query_base != "-" else subject_base
            for query_base, subject_base in zip(query_alignment, subject_alignment)
        )
        exact_match = ""
        if (
            identity_float == 100.0
            and int(mismatches) == 0
            and int(gaps) == 0
            and query_alignment == subject_alignment
        ):
            exact_match = subject_alignment.replace("-", "")
        matches.append(
            {
                "gene": gene,
                "gene_name": record.get("gene_name") or gene,
                "gene_type": record.get("gene_type", "pseudogene"),
                "sequence_length": record.get("sequence_length"),
                "location": format_location(record),
                "strand": record.get("strand", "—"),
                "ensembl_transcripts": record.get("ensembl_transcripts", []),
                "refseq_nm": record.get("refseq_nm", []),
                "refseq_nr": record.get("refseq_nr", []),
                "identity": identity_float,
                "identity_count": identity_count,
                "query_coverage": min(
                    100.0,
                    (abs(query_end_int - query_start_int) + 1) / len(query) * 100,
                ),
                "alignment_length": alignment_length_int,
                "mismatches": int(mismatches),
                "gap_openings": int(gap_openings),
                "gaps": int(gaps),
                "e_value": display_e_value(e_value),
                "bit_score": float(bit_score),
                "raw_score": int(raw_score),
                "query_start": query_start_int,
                "query_end": query_end_int,
                "subject_start": subject_start_int,
                "subject_end": subject_end_int,
                "query_strand": "Plus" if query_start_int <= query_end_int else "Minus",
                "subject_strand": "Plus" if subject_start_int <= subject_end_int else "Minus",
                "query_alignment": query_alignment,
                "subject_alignment": subject_alignment,
                "subject_dots": subject_dots,
                "pairwise_blocks": build_pairwise_blocks(
                    query_alignment,
                    subject_alignment,
                    subject_dots,
                    query_start_int,
                    query_end_int,
                    subject_start_int,
                    subject_end_int,
                ),
                "exact_match": exact_match,
            }
        )

    best_length = matches[0]["alignment_length"] if matches else 0
    return best_length, matches, "BLASTN-short" if task == "blastn-short" else "BLASTN"


FULL_GENE_BLAST_PARALOGS = 25   # paralogous loci kept per full-gene search
FULL_GENE_BLAST_EXTRA = 10      # head-room for the query's own / overlapping records
FULL_GENE_BLAST_HSPS = 20       # alignment blocks kept per subject
SAME_LOCUS_MIN_OVERLAP = 0.5    # aligned spans sharing >= this fraction are the same DNA


def genomic_interval(record, first, last):
    """Genomic span (chromosome, start, end; 1-based inclusive) of record
    positions first..last. Records are stored in gene orientation, so for a
    minus-strand locus position 1 is the annotation's genomic end."""
    if not record or not record.get("chromosome"):
        return None
    low, high = sorted((int(first), int(last)))
    start, end = int(record["start_1based"]), int(record["end_1based"])
    if record.get("strand") == "-":
        return record["chromosome"], end - high + 1, end - low + 1
    return record["chromosome"], start + low - 1, start + high - 1


def is_same_genomic_dna(query_gene, query_record, match):
    """True when a hit is the query locus itself or another GENCODE record
    annotated over the same genomic bases (nested or overlapping loci).

    Such a hit is not a paralogue: it is the very DNA a primer would anneal
    to, so counting it would make every position look non-specific.
    """
    same_record = match["gene"].split(".", 1)[0] == query_gene.split(".", 1)[0]
    query_span = genomic_interval(query_record, match["query_start"], match["query_end"])
    subject_span = genomic_interval(
        get_pseudogene_record(match["gene"]), match["subject_start"], match["subject_end"]
    )
    if not query_span or not subject_span:
        # Without coordinates, fall back to identity of the record (the
        # diagonal self-hit); a duplicated block inside the same record is
        # then indistinguishable and is excluded too.
        return same_record
    if query_span[0] != subject_span[0]:
        return False
    overlap = min(query_span[2], subject_span[2]) - max(query_span[1], subject_span[1]) + 1
    shortest = min(query_span[2] - query_span[1] + 1, subject_span[2] - subject_span[1] + 1)
    return overlap >= SAME_LOCUS_MIN_OVERLAP * shortest


@lru_cache(maxsize=16)
def run_full_gene_blast(gene):
    fasta_path = safe_fasta_path(gene)
    header, sequence = read_fasta(fasta_path)
    # Several HSPs per subject: homology between a gene and its pseudogene is
    # usually split into blocks (diverged introns, indels); keeping only the
    # best block would leave the rest scored as "specific".
    _best_length, raw_matches, search_method = execute_local_blast(
        sequence,
        task="blastn",
        timeout=180,
        max_target_seqs=FULL_GENE_BLAST_PARALOGS + FULL_GENE_BLAST_EXTRA,
        max_hsps=FULL_GENE_BLAST_HSPS,
    )
    query_record = get_pseudogene_record(fasta_path.stem)
    matches, paralogs = [], []
    for match in raw_matches:
        match["same_locus"] = is_same_genomic_dna(fasta_path.stem, query_record, match)
        # A duplicated block inside the query's own record: it competes for
        # primers exactly like a paralogue, so it stays in the profile.
        match["intra_locus"] = (not match["same_locus"]
                                and match["gene"].split(".", 1)[0] == fasta_path.stem.split(".", 1)[0])
        if not match["same_locus"]:
            if match["gene"] not in paralogs:
                if len(paralogs) >= FULL_GENE_BLAST_PARALOGS:
                    continue
                paralogs.append(match["gene"])
        matches.append(match)
    return header, len(sequence), matches, search_method


def group_blast_hits(matches, query_length):
    """One summary row per subject locus, as NCBI BLAST shows it.

    With up to FULL_GENE_BLAST_HSPS blocks per subject the raw HSP list runs to
    hundreds of rows, so a reader could no longer see which loci were hit.
    Query cover is the union of every block's query span (NCBI "Query cover");
    E-value and identity come from the best-scoring block ("Max ident"). The
    individual blocks stay available in the row's alignment panel.

    Only the first same-locus hit is kept: further annotations over the query's
    own bases carry no extra information and are excluded from specificity.
    """
    groups, order = {}, []
    seen_same_locus = False
    for match in matches:
        if match.get("same_locus"):
            if seen_same_locus:
                continue
            seen_same_locus = True
        key = match["gene"]
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(match)

    rows = []
    for key in order:
        hsps = groups[key]
        best = max(hsps, key=lambda hit: hit["bit_score"])
        covered = set()
        for hit in hsps:
            low, high = sorted((hit["query_start"], hit["query_end"]))
            covered.update(range(low, high + 1))
        row = dict(best)
        row["hsps"] = sorted(hsps, key=lambda hit: (not hit.get("same_locus"), -hit["bit_score"]))
        row["hsp_count"] = len(hsps)
        row["query_coverage"] = min(100.0, len(covered) / query_length * 100) if query_length else 0.0
        row["same_locus"] = any(hit.get("same_locus") for hit in hsps)
        row["intra_count"] = sum(1 for hit in hsps if hit.get("intra_locus"))
        row["total_score"] = sum(hit["bit_score"] for hit in hsps)
        rows.append(row)
    # The query's own locus first, then by best block, as the BLAST report orders hits.
    rows.sort(key=lambda row: (not row["same_locus"], -row["bit_score"]))
    return rows


# ---------------------------------------------------------------------------
# Grounded pseudogene chatbot
#
# The guarantee this is built around is NOT "the model promises not to make
# things up" - no language model can promise that. It is that the model is
# never asked a question the corpus cannot support:
#
#   1. The question is matched against the local open-access corpus first.
#   2. If nothing retrieves above the relevance floor, the request is
#      REFUSED HERE and the model is never called at all. That check is
#      ordinary code, so it cannot be talked around by a clever prompt.
#   3. Only when passages are found are they sent, and the model is told to
#      answer strictly from them and cite them by number.
#   4. The reply is then checked for citations; an answer citing nothing is
#      shown as unsupported rather than presented as fact.
#
# Every passage shown carries its article, licence and a link back to
# Europe PMC, so any claim can be traced to the sentence it came from.
# ---------------------------------------------------------------------------

CHAT_CORPUS_PATH = BASE_DIR / "data" / "chat_corpus.sqlite3"
CHAT_MODEL = os.getenv("NVIDIA_CHAT_MODEL", "nvidia/nemotron-3-nano-omni-30b-a3b-reasoning,nvidia/nemotron-3.5-bolt-e4b")
CHAT_API_BASE = os.getenv("NVIDIA_API_BASE", "https://integrate.api.nvidia.com/v1")
CHAT_PASSAGES = int(os.getenv("CHAT_PASSAGES", "6") or 6)            # passages handed to the model
CHAT_MAX_TOKENS = int(os.getenv("CHAT_MAX_TOKENS", "900") or 900)    # longest answer the model may write
CHAT_ANSWER_WORDS = int(os.getenv("CHAT_ANSWER_WORDS", "0") or 0)    # 0 = no explicit length limit

# Optional backup model (e.g. Ollama on this server). When the primary model
# (normally NVIDIA NIM) is unreachable, rate limited or has no key, the same
# question is answered by this one instead, so the assistant never goes dark.
FALLBACK_API_BASE = os.getenv("FALLBACK_API_BASE", "").strip().rstrip("/")
FALLBACK_CHAT_MODEL = os.getenv("FALLBACK_CHAT_MODEL", "").strip()
FALLBACK_TIMEOUT = int(os.getenv("FALLBACK_TIMEOUT", "240") or 240)
FALLBACK_PASSAGES = int(os.getenv("FALLBACK_PASSAGES", "4") or 4)
FALLBACK_MAX_TOKENS = int(os.getenv("FALLBACK_MAX_TOKENS", "400") or 400)
FALLBACK_ANSWER_WORDS = int(os.getenv("FALLBACK_ANSWER_WORDS", "150") or 150)
CHAT_MIN_PASSAGES = 1        # at least one passage must match at all
CHAT_MAX_QUESTION = 600
CHAT_TIMEOUT = int(os.getenv("CHAT_TIMEOUT", "90") or 90)

# A question has to share real vocabulary with the corpus, not just one
# incidental word, before it counts as answerable.
CHAT_MIN_TERM_HITS = 2

CHAT_STOPWORDS = {
    "the", "and", "for", "are", "but", "not", "you", "your", "with", "that", "this",
    "what", "when", "where", "which", "who", "how", "why", "does", "did", "can",
    "could", "would", "should", "from", "into", "about", "there", "their", "have",
    "has", "was", "were", "been", "being", "its", "it's", "they", "them", "than",
    "then", "also", "more", "most", "some", "any", "all", "one", "two", "may",
    "nedir", "nasil", "nasıl", "nicin", "niçin", "hangi", "olan", "olur", "icin",
    "için", "bir", "bu", "şu", "ile", "veya", "ama", "daha", "çok", "cok", "var",
    "yok", "mi", "mı", "mu", "mü", "ne", "kim", "gibi", "kadar", "sonra", "once",
    "önce", "ise", "eger", "eğer", "beni", "bana", "bize", "bende",
}


# The Ψ Library is English, but questions arrive in Turkish too. The scope
# gate and the search both work on shared vocabulary, so a Turkish question
# whose terms never appear in an English paper would be refused however
# relevant it is. Mapping the domain vocabulary across closes that gap
# without translating anything the user actually reads.
CHAT_TERM_TRANSLATIONS = {
    "pseudogen": "pseudogene", "psödogen": "pseudogene", "psodogen": "pseudogene",
    "gen": "gene", "genom": "genome", "genetik": "genetic",
    "dizileme": "sequencing", "dizi": "sequence", "dizilim": "sequence",
    "varyant": "variant", "mutasyon": "mutation", "polimorfizm": "polymorphism",
    "ekzon": "exon", "ekson": "exon", "intron": "intron",
    "primer": "primer", "amplifikasyon": "amplification", "çoğaltma": "amplification",
    "amplikon": "amplicon", "homoloji": "homology", "homolog": "homologous",
    "paralog": "paralog", "hizalama": "alignment", "girişim": "interference",
    "özgüllük": "specificity", "özgül": "specific", "spesifik": "specific",
    "delesyon": "deletion", "duplikasyon": "duplication", "dönüşüm": "conversion",
    "kopya": "copy", "sayı": "number", "taşıyıcı": "carrier", "tarama": "screening",
    "tanı": "diagnosis", "hastalık": "disease", "transkript": "transcript",
    "protein": "protein", "kromozom": "chromosome", "lokus": "locus",
    "yanlış": "false", "hatalı": "false", "çağrı": "calling", "okuma": "read",
    "haritalama": "mapping", "referans": "reference", "anotasyon": "annotation",
    "klinik": "clinical", "laboratuvar": "laboratory", "yöntem": "method",
    "ayrım": "discrimination", "ayırt": "discriminate", "fark": "difference",
    "bölge": "region", "uzunluk": "length", "sıcaklık": "temperature",
}


def translate_terms(terms):
    """Add English equivalents for Turkish domain words.

    Turkish is agglutinative, so a term is matched by its stem: "pseudogenler",
    "pseudogenlerin" and "pseudogende" all reduce to the same English word.
    Both the original and the translation are kept, so an English question is
    entirely unaffected.
    """
    expanded = list(terms)
    for term in terms:
        for turkish, english in CHAT_TERM_TRANSLATIONS.items():
            if term.startswith(turkish) and english not in expanded:
                expanded.append(english)
                break
    return expanded


@lru_cache(maxsize=1)
def chat_corpus_status():
    """Whether a corpus exists, and how big it is."""
    if not CHAT_CORPUS_PATH.is_file():
        return {"ready": False, "articles": 0, "passages": 0}
    try:
        connection = sqlite3.connect(f"file:{CHAT_CORPUS_PATH}?mode=ro", uri=True)
        try:
            articles = connection.execute("SELECT COUNT(*) FROM articles").fetchone()[0]
            passages = connection.execute("SELECT COUNT(*) FROM chunks").fetchone()[0]
        finally:
            connection.close()
    except sqlite3.Error:
        return {"ready": False, "articles": 0, "passages": 0}
    return {"ready": articles > 0, "articles": articles, "passages": passages}


def chat_question_terms(question):
    """Content words of a question, lowercased, stopwords removed."""
    words = re.findall(r"[0-9A-Za-zÇĞİÖŞÜçğıöşü\-]{3,}", question.lower())
    return [word for word in words if word not in CHAT_STOPWORDS]


def build_fts_query(terms):
    """A safe FTS5 MATCH expression built from user words.

    User text is never interpolated raw: every term is quoted, which stops
    FTS operators (NEAR, OR, *, parentheses) in a question from changing the
    query's meaning or raising a syntax error.
    """
    quoted = ['"' + term.replace('"', "") + '"' for term in terms if term.strip('-')]
    return " OR ".join(quoted)


def retrieve_passages(question, limit=CHAT_PASSAGES):
    """Best-matching corpus passages for a question, BM25-ranked."""
    if not chat_corpus_status()["ready"]:
        return []
    terms = translate_terms(chat_question_terms(question))
    if not terms:
        return []
    expression = build_fts_query(terms)
    if not expression:
        return []

    connection = sqlite3.connect(f"file:{CHAT_CORPUS_PATH}?mode=ro", uri=True)
    connection.row_factory = sqlite3.Row
    try:
        rows = connection.execute(
            """
            SELECT c.id, c.pmcid, c.section, c.text,
                   a.title, a.journal, a.year, a.authors, a.license, a.url,
                   bm25(chunks_fts) AS rank
            FROM chunks_fts
            JOIN chunks c ON c.id = chunks_fts.rowid
            JOIN articles a ON a.pmcid = c.pmcid
            WHERE chunks_fts MATCH ?
            ORDER BY rank
            LIMIT ?
            """,
            (expression, limit * 3),
        ).fetchall()
    except sqlite3.Error:
        return []
    finally:
        connection.close()

    # Prefer breadth of sources over several passages from one paper.
    passages, seen = [], {}
    for row in rows:
        used = seen.get(row["pmcid"], 0)
        if used >= 2:
            continue
        seen[row["pmcid"]] = used + 1
        passages.append(dict(row))
        if len(passages) >= limit:
            break
    return passages


def question_is_supported(question, passages):
    """Does the corpus actually cover this question?

    Requires a SINGLE passage to contain several of the question's own
    content words, rather than counting words scattered across different
    passages. Retrieval alone is not a scope test - BM25 always returns its
    best guess even when that guess is weak - and a passage that happens to
    contain one incidental word ("web", "python") is not evidence the
    corpus can answer anything. Demanding the overlap be concentrated in
    one passage is what separates "the corpus discusses this" from "these
    words appear somewhere in the corpus".
    """
    if len(passages) < CHAT_MIN_PASSAGES:
        return False, 0
    terms = set(translate_terms(chat_question_terms(question)))
    if not terms:
        return False, 0
    needed = min(CHAT_MIN_TERM_HITS, len(terms))
    best = 0
    for passage in passages:
        words = set(re.findall(r"[0-9a-z\-]{3,}", passage["text"].lower()))
        overlap = sum(1 for term in terms if term in words)
        best = max(best, overlap)
    return best >= needed, best


CHAT_SYSTEM_PROMPT = """You are the assistant of the Human Pseudogenes and Homology Database (hPHD), a research tool for pseudogene-aware genetic analysis.

You answer ONLY from the numbered passages supplied with each question. They come from open-access scientific articles.

Rules you must follow:
1. Use only information stated in the passages. Never add facts from memory, however confident you feel.
2. Cite every claim with the passage number in square brackets, like [1] or [2][4]. A sentence with no citation is not allowed.
3. If the passages do not answer the question, say so plainly and state what they do cover. Do not guess or fill the gap.
4. If the passages disagree, report the disagreement instead of choosing a side.
5. Stay on pseudogenes, homology, and the genetic-analysis topics the passages cover. Decline anything else.
6. Answer in the language of the question (Turkish question, Turkish answer; English question, English answer). Keep gene names, and technical terms in parentheses, in English.
7. Be concise and specific. No preamble, no invented numbers, no clinical advice.

You are a literature-lookup aid, not a diagnostic tool."""


def build_chat_messages(question, passages, answer_words=None):
    blocks = []
    for index, passage in enumerate(passages, start=1):
        source = f"{passage['title'] or 'Untitled'} ({passage['journal'] or 'journal n/a'}, {passage['year'] or 'n.d.'}; {passage['pmcid']})"
        blocks.append(f"[{index}] {source}\nSection: {passage['section'] or 'Body'}\n{passage['text']}")
    context = "\n\n".join(blocks)
    return [
        {"role": "system", "content": CHAT_SYSTEM_PROMPT},
        {
            "role": "user",
            "content": (
                f"Passages:\n\n{context}\n\n"
                f"Question: {question}\n\n"
                "Answer using only the passages above, citing them by number."
                + (f" Keep the answer under {words} words." if (words := CHAT_ANSWER_WORDS if answer_words is None else answer_words) else "")
            ),
        },
    ]


def chat_uses_local_model():
    """True when the assistant talks to a model served on this machine (e.g. Ollama)."""
    return "nvidia.com" not in CHAT_API_BASE


def chat_model_label():
    name = (primary_chat_models() or [CHAT_MODEL])[0].split("/")[-1]
    return name if chat_uses_local_model() else f"NVIDIA {name}"


def fallback_configured():
    return bool(FALLBACK_API_BASE and FALLBACK_CHAT_MODEL)


def primary_chat_available():
    """The primary model can be tried: it is local, or it has an API key."""
    return chat_uses_local_model() or bool(os.getenv("NVIDIA_API_KEY", "").strip())


def call_chat_model(messages, *, base, model, api_key, timeout, max_tokens, provider):
    """POST to an OpenAI-compatible chat endpoint (NVIDIA NIM, Ollama, ...).

    Plain urllib rather than an SDK, so the site keeps its single Flask
    dependency and nothing new has to be installed to use the chatbot.
    """
    payload = json.dumps(
        {
            "model": model,
            "messages": messages,
            "temperature": 0.2,      # low: this is a lookup task, not a creative one
            "top_p": 0.9,
            "max_tokens": max_tokens,
            "stream": False,
        }
    ).encode("utf-8")

    request = urllib.request.Request(
        f"{base}/chat/completions",
        data=payload,
        headers={
            "Authorization": f"Bearer {api_key or 'local'}",
            "Content-Type": "application/json",
            "Accept": "application/json",
        },
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            body = json.load(response)
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", "replace")[:300]
        print(f"[chat] {provider} returned HTTP {exc.code}: {detail}", flush=True)
        if exc.code in (401, 403):
            raise RuntimeError(f"The {provider} rejected the key. Check NVIDIA_API_KEY.") from exc
        if exc.code == 429:
            raise RuntimeError(f"The {provider} is rate limited right now. Wait a moment and retry.") from exc
        raise RuntimeError(f"The {provider} returned an error (HTTP {exc.code}).") from exc
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        print(f"[chat] Could not reach the {provider}: {exc}", flush=True)
        raise RuntimeError(f"Could not reach the {provider}. Check the machine's internet connection.") from exc
    except json.JSONDecodeError as exc:
        raise RuntimeError(f"The {provider} returned an unreadable answer.") from exc

    choices = body.get("choices") or []
    if not choices:
        raise RuntimeError(f"The {provider} returned no answer.")
    message = choices[0].get("message") or {}
    text = (message.get("content") or "").strip()
    # Reasoning-capable models may return their scratchpad separately
    # or inline; neither belongs in a cited answer.
    text = re.sub(r"<think>.*?</think>", "", text, flags=re.DOTALL).strip()
    if not text:
        raise RuntimeError(f"The {provider} returned an empty answer.")
    return text


def primary_chat_models():
    """NVIDIA_CHAT_MODEL may list several models, comma-separated, tried in order."""
    return [model.strip() for model in CHAT_MODEL.split(",") if model.strip()]


def call_nemotron(messages):
    """The primary model chain (NVIDIA NIM by default, or a local endpoint).

    Each listed model is tried in turn, so a retired (HTTP 410), overloaded
    or rate-limited model does not take the assistant down. Returns
    (answer text, model that produced it).
    """
    api_key = os.getenv("NVIDIA_API_KEY", "").strip()
    if not primary_chat_available():
        raise RuntimeError(
            "No NVIDIA API key found. Create a free key at build.nvidia.com, then set the "
            "NVIDIA_API_KEY environment variable and restart the site."
        )
    last_error = RuntimeError("No primary chat model is configured.")
    for model in primary_chat_models():
        try:
            text = call_chat_model(
                messages,
                base=CHAT_API_BASE,
                model=model,
                api_key=api_key,
                timeout=CHAT_TIMEOUT,
                max_tokens=CHAT_MAX_TOKENS,
                provider="local model" if chat_uses_local_model() else "NVIDIA API",
            )
            return text, model
        except RuntimeError as exc:
            print(f"[chat] {model} failed: {exc}", flush=True)
            last_error = exc
    raise last_error


def call_fallback(messages):
    """The backup model on this server."""
    return call_chat_model(
        messages,
        base=FALLBACK_API_BASE,
        model=FALLBACK_CHAT_MODEL,
        api_key="",
        timeout=FALLBACK_TIMEOUT,
        max_tokens=FALLBACK_MAX_TOKENS,
        provider="backup model",
    )


def verify_citations(answer, passage_count):
    """Which passages the answer actually cited, and whether it cited any.

    A grounded answer must point at its evidence. One that cites nothing is
    surfaced to the user as unverified rather than being shown as if the
    corpus backed it.
    """
    cited = sorted({int(number) for number in re.findall(r"\[(\d{1,2})\]", answer) if 1 <= int(number) <= passage_count})
    return cited, bool(cited)


def answer_question(question):
    """Full guarded pipeline: retrieve, gate, ask, verify."""
    question = (question or "").strip()
    if not question:
        return {"status": "empty", "message": "Ask something about pseudogenes to begin."}
    if len(question) > CHAT_MAX_QUESTION:
        return {"status": "too_long", "message": f"Please keep the question under {CHAT_MAX_QUESTION} characters."}

    status = chat_corpus_status()
    if not status["ready"]:
        return {
            "status": "no_corpus",
            "message": (
                "The \u03a8 Library has not been built yet. Run "
                "dist/scripts/build_chat_corpus.py once, then restart the site."
            ),
        }

    passages = retrieve_passages(question)
    supported, hits = question_is_supported(question, passages)
    if not supported:
        # The model is deliberately never called on this path.
        return {
            "status": "out_of_scope",
            "message": (
                "That is outside what the \u03a8 Library covers. I can only answer from open-access "
                "articles about pseudogenes and pseudogene-aware genetic analysis — try asking "
                "about pseudogene interference in testing, gene conversion, homology, or a "
                "specific locus such as PKD1, SMN1 or CYP21A2."
            ),
            "passages": [],
            "term_hits": hits,
        }

    answer, model_used, fallback_used, primary_error = None, CHAT_MODEL, False, None
    if primary_chat_available():
        try:
            answer, model_used = call_nemotron(build_chat_messages(question, passages))
        except RuntimeError as exc:
            primary_error = exc
    else:
        primary_error = RuntimeError(
            "No NVIDIA API key found. Create a free key at build.nvidia.com, then set the "
            "NVIDIA_API_KEY environment variable and restart the site."
        )

    if answer is None and fallback_configured():
        print(f"[chat] Primary model unavailable ({primary_error}); using the backup model.", flush=True)
        passages = passages[:FALLBACK_PASSAGES]
        try:
            answer = call_fallback(build_chat_messages(question, passages, FALLBACK_ANSWER_WORDS))
            model_used, fallback_used = FALLBACK_CHAT_MODEL, True
        except RuntimeError as exc:
            print(f"[chat] Backup model failed too: {exc}", flush=True)

    if answer is None:
        return {"status": "api_error", "message": str(primary_error), "passages": passages}

    cited, grounded = verify_citations(answer, len(passages))
    return {
        "status": "ok",
        "answer": answer,
        "passages": passages,
        "cited": cited,
        "grounded": grounded,
        "model": model_used,
        "fallback": fallback_used,
    }


# ---------------------------------------------------------------------------
# AI-assisted, paralog-specific nested primer design
#
# The workflow is fixed, not a menu of options the user has to choose from:
#
#   1. Learn from the full-gene BLASTN homology table which positions of the
#      selected locus actually differ from its closest paralogs. Those
#      positions are the only thing that lets PCR tell the real gene apart
#      from its pseudogene(s), so everything below is organised around them.
#   2. Round 1 - a LONG-RANGE outer pair, as large as possible up to
#      LONG_RANGE_MAX_BP, placed on discriminating sequence and spanning the
#      specific region. Where the locus itself is too short for that (most
#      GENCODE pseudogene records are only a few hundred bp), the flanking
#      genomic sequence is pulled from the local GRCh38 FASTA so the outer
#      pair can sit in unique sequence outside the homologous block, which
#      is exactly where a pseudogene-aware long-range PCR wants it.
#   3. Round 2 - an INNER pair whose product is always INNER_MIN_BP to
#      INNER_MAX_BP, nested inside the round 1 product and centred on the
#      specific region.
#   4. If one of the round 1 primers already sits close enough to the
#      specific region to give a valid round 2 product on its own, that
#      primer is REUSED and only the single missing primer is designed
#      (hemi-nested), so only one new oligo has to be ordered.
#
# This is heuristic decision support, not a certified primer design
# service: Tm is a fast approximation (see `estimate_tm`), and
# "specificity" is only ever as good as the local BLASTN homology table it
# was learned from. Always confirm finalists with dedicated primer QC
# (Primer-BLAST, Primer3, IDT OligoAnalyzer, ...) before ordering.
# ---------------------------------------------------------------------------

INNER_MIN_BP = 500          # Round 2 product is always within this range.
INNER_MAX_BP = 900
LONG_RANGE_MAX_BP = 20000   # Round 1 ceiling requested for long-range PCR.
LONG_RANGE_MIN_BP = 1200    # Below this an "outer" pair adds nothing useful.

_COMPLEMENT_TABLE = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(sequence):
    return sequence.translate(_COMPLEMENT_TABLE)[::-1]


def gc_percent(sequence):
    if not sequence:
        return 0.0
    return sum(1 for base in sequence if base in "GC") / len(sequence) * 100


def estimate_tm(sequence):
    """Fast screening estimate of melting temperature (Wallace rule for very
    short oligos, GC%-based approximation otherwise). Not a nearest-neighbour
    thermodynamic calculation - re-check finalists in dedicated software."""
    length = len(sequence)
    if length == 0:
        return 0.0
    a, t = sequence.count("A"), sequence.count("T")
    g, c = sequence.count("G"), sequence.count("C")
    if length <= 13:
        return float(2 * (a + t) + 4 * (g + c))
    return 64.9 + 41 * (g + c - 16.4) / length


def has_terminal_repeat_run(sequence, run_length=4):
    tail = sequence[-run_length:]
    return len(tail) == run_length and len(set(tail)) == 1


def has_self_complementary_tail(sequence, window=5):
    """Lightweight terminal hairpin / self-dimer flag."""
    tail = sequence[-window:]
    return len(tail) == window and tail == reverse_complement(tail)


# ---------------------------------------------------------------------------
# Local GRCh38 access, used only when a locus is too short to hold a
# long-range outer amplicon on its own.
# ---------------------------------------------------------------------------

GENOME_POINTER_PATH = BASE_DIR / "data" / "genome_fasta_path.txt"

# GRCh38 primary chromosome lengths, used to recognise the right sequence in
# a genome FASTA whatever naming scheme it uses (chr1 / 1 / NC_000001.11).
GRCH38_CHROMOSOME_LENGTHS = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555,
    "chr5": 181538259, "chr6": 170805979, "chr7": 159345973, "chr8": 145138636,
    "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189, "chr16": 90338345,
    "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
    "chr21": 46709983, "chr22": 50818468, "chrX": 156040895, "chrY": 57227415,
    "chrM": 16569,
}


def _genome_fasta_path():
    """Where the local GRCh38 FASTA lives, if it is configured at all.

    Checked in order: the GRCH38_FASTA environment variable, then a
    `data/genome_fasta_path.txt` pointer file holding a single path. Both are
    optional - without them the designer simply stays inside the locus.
    """
    configured = os.getenv("GRCH38_FASTA", "").strip()
    if configured:
        candidate = Path(configured)
        if candidate.is_file():
            return candidate
    if GENOME_POINTER_PATH.is_file():
        try:
            pointer = GENOME_POINTER_PATH.read_text(encoding="utf-8").strip()
        except OSError:
            return None
        if pointer:
            candidate = Path(pointer)
            if candidate.is_file():
                return candidate
    return None


@lru_cache(maxsize=1)
def load_genome_index():
    """Parse the samtools `.fai` index sitting next to the genome FASTA.

    The `.fai` is what makes pulling a 20 kb window out of a 3 GB FASTA cheap:
    it records, per sequence, the byte offset of its first base plus the line
    layout, so any region maps to a direct byte range. Building one from
    scratch would mean a full pass over the genome, so if it is missing the
    designer just reports that and stays inside the locus rather than
    silently blocking a page load for minutes.
    """
    genome_path = _genome_fasta_path()
    if genome_path is None:
        return None
    index_path = genome_path.with_name(genome_path.name + ".fai")
    if not index_path.is_file():
        print(
            f"[primer-design] {genome_path} has no .fai index next to it; genomic flanking "
            "is unavailable. Create one with: samtools faidx <genome.fna>",
            flush=True,
        )
        return None

    entries = {}
    try:
        with index_path.open("r", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 5:
                    continue
                name, length, offset, line_bases, line_width = fields[:5]
                entries[name] = {
                    "length": int(length),
                    "offset": int(offset),
                    "line_bases": int(line_bases),
                    "line_width": int(line_width),
                }
    except (OSError, ValueError) as exc:
        print(f"[primer-design] Could not read {index_path}: {exc}", flush=True)
        return None

    # Map catalog-style chromosome names onto whatever this FASTA calls them.
    aliases = {}
    by_length = {}
    for name, entry in entries.items():
        by_length.setdefault(entry["length"], name)
    for chromosome, length in GRCH38_CHROMOSOME_LENGTHS.items():
        bare = chromosome[3:]
        for candidate in (chromosome, bare, f"chr{bare}"):
            if candidate in entries:
                aliases[chromosome] = candidate
                break
        else:
            # Fall back to matching on the exact chromosome length, which
            # identifies RefSeq accessions (NC_000001.11) without hardcoding
            # an accession list that would age with each assembly patch.
            matched = by_length.get(length)
            if matched:
                aliases[chromosome] = matched
    return {"path": genome_path, "entries": entries, "aliases": aliases}


def read_genome_region(chromosome, start_1based, end_1based):
    """Return the plus-strand GRCh38 sequence for a 1-based inclusive range."""
    index = load_genome_index()
    if index is None:
        return None
    name = index["aliases"].get(chromosome, chromosome)
    entry = index["entries"].get(name)
    if entry is None:
        return None

    start = max(1, start_1based)
    end = min(entry["length"], end_1based)
    if end < start:
        return None

    line_bases, line_width = entry["line_bases"], entry["line_width"]

    def byte_offset(position):
        zero_based = position - 1
        return entry["offset"] + zero_based // line_bases * line_width + zero_based % line_bases

    first, last = byte_offset(start), byte_offset(end)
    try:
        with index["path"].open("rb") as handle:
            handle.seek(first)
            raw = handle.read(last - first + 1)
    except OSError as exc:
        print(f"[primer-design] Could not read the genome FASTA: {exc}", flush=True)
        return None
    return re.sub(r"[^A-Za-z]", "", raw.decode("ascii", "ignore")).upper()


def build_design_canvas(record_sequence, catalog_record, wanted_span):
    """Sequence the design runs on, in the same orientation as the record.

    Returns a dict describing the canvas plus where the locus sits inside it.
    When the locus alone can hold `wanted_span`, the canvas is just the
    record. Otherwise equal flanks are pulled from GRCh38 either side, so the
    outer pair can be placed in unique sequence outside the homologous block.
    """
    record_length = len(record_sequence)
    canvas = {
        "sequence": record_sequence,
        "record_offset": 0,          # 0-based index of the locus within the canvas
        "record_length": record_length,
        "flank": 0,
        "source": "locus",
        "note": None,
    }
    if not catalog_record:
        return canvas

    chromosome = catalog_record.get("chromosome")
    start = catalog_record.get("start_1based")
    end = catalog_record.get("end_1based")
    strand = catalog_record.get("strand", "+")
    if not chromosome or not start or not end:
        return canvas

    if load_genome_index() is None:
        canvas["note"] = (
            "The locus is shorter than the requested long-range span and no local GRCh38 FASTA "
            "is configured, so the outer pair had to stay inside the locus. Point the "
            "GRCH38_FASTA environment variable (or data/genome_fasta_path.txt) at an indexed "
            "genome FASTA to enable true long-range design."
        )
        return canvas

    # Flanks on both sides even for a locus longer than the span: when the most
    # discriminating window lies near one end of the locus, the outer primer
    # has to sit beyond that end (without flanks, PTEN, ABCD1, PROS1 ... got no
    # outer pair at all).
    flank = wanted_span // 2 + 200
    genomic = read_genome_region(chromosome, start - flank, end + flank)
    if not genomic:
        canvas["note"] = (
            f"Genomic flanking sequence for {chromosome} could not be read, so the outer pair "
            "had to stay inside the locus."
        )
        return canvas

    # How much flank actually came back on each side (clipped at chromosome ends).
    left = min(flank, start - 1)
    if strand == "-":
        # The FASTA record is stored in gene orientation, so flip the genomic
        # window to match; the left flank in record orientation is then what
        # was the right flank on the plus strand.
        genomic = reverse_complement(genomic)
        left = len(genomic) - left - record_length

    canvas.update(
        {
            "sequence": genomic,
            "record_offset": max(0, left),
            "flank": flank,
            "source": "genome",
            "chromosome": chromosome,
            "genome_start": max(1, start - flank),
            "strand": strand,
        }
    )
    return canvas


# ---------------------------------------------------------------------------
# Specificity profile learned from the BLASTN homology table
# ---------------------------------------------------------------------------


# A primer is defeated by its closest competitor, not by the average one: a
# pseudogene identical at a primer site amplifies no matter how many divergent
# relatives also align there. So each position is scored against every
# competing alignment separately and the profile keeps the worst case.
PROFILE_WINDOW = 10       # +/- nt around a base: roughly one primer footprint
PROFILE_SATURATION = 3    # mismatches in that footprint that defeat a competitor
WEAK_DISCRIMINATION_SCORE = 0.15  # chosen window's band score below which the locus is called near-identical


def _competitor_tracks(query_length, matches):
    """For each competing HSP: (query position, base differs, mismatches nearby)."""
    for match in matches:
        if match.get("same_locus"):
            continue  # the query's own DNA is not a competing paralogue
        query_start = match.get("query_start", 1)
        query_end = match.get("query_end", query_start)
        direction = 1 if query_end >= query_start else -1
        positions, flags = [], []
        cursor = query_start
        for query_base, subject_base in zip(match.get("query_alignment", ""), match.get("subject_alignment", "")):
            if query_base != "-":
                positions.append(cursor)
                flags.append(query_base != subject_base)
                cursor += direction
        prefix = [0]
        for flag in flags:
            prefix.append(prefix[-1] + flag)
        count = len(flags)
        track = []
        for index, position in enumerate(positions):
            if 1 <= position <= query_length:
                low = max(0, index - PROFILE_WINDOW)
                high = min(count, index + PROFILE_WINDOW + 1)
                track.append((position, flags[index], prefix[high] - prefix[low]))
        yield track


def build_specificity_profile(query_length, matches):
    """Per-position (1-based) paralog-specificity score for the locus.

    Against one competing alignment a base scores 1.0 if it differs there,
    otherwise mismatches within one primer footprint around it give partial
    credit (saturating at PROFILE_SATURATION). The position's score is the
    minimum over all competitors, so the closest paralogue decides. A
    position no competitor aligns to is maximally specific.
    """
    profile = [1.0] * (query_length + 1)
    profile[0] = 0.0
    for track in _competitor_tracks(query_length, matches):
        for position, differs, nearby in track:
            score = 1.0 if differs else min(1.0, nearby / PROFILE_SATURATION)
            if score < profile[position]:
                profile[position] = score
    return profile


def discriminating_base_count(query_length, matches, profile=None):
    """Bases a primer can use against every competitor at once: each aligned
    competitor differs at the base itself or is already defeated within the
    primer footprint around it (profile score 1.0)."""
    if profile is None:
        profile = build_specificity_profile(query_length, matches)
    return sum(1 for position in range(1, query_length + 1) if profile[position] >= 1.0)


def closest_competitor(matches, query_length):
    """The competing locus most similar to the query over most of its length."""
    best = None
    for row in group_blast_hits(matches, query_length):
        if row.get("same_locus") and not row.get("intra_count"):
            continue
        hsps = [hit for hit in row["hsps"] if not hit.get("same_locus")]
        if not hsps:
            continue
        # Identity of the main (best-scoring) alignment: averaging in the short
        # cross-mapped side blocks would understate a 99.9%-identical copy.
        identity = max(hsps, key=lambda hit: hit.get("bit_score", 0)).get("identity", 0.0)
        covered = set()
        for hit in hsps:
            low, high = sorted((hit["query_start"], hit["query_end"]))
            covered.update(range(low, high + 1))
        coverage = min(100.0, len(covered) / query_length * 100) if query_length else 0.0
        candidate = {"gene": row["gene"], "gene_name": row.get("gene_name", row["gene"]),
                     "identity": identity, "coverage": coverage,
                     "intra": bool(row.get("same_locus"))}
        if best is None or identity * coverage > best["identity"] * best["coverage"]:
            best = candidate
    return best


def canvas_specificity_profile(canvas, matches):
    """Specificity across the whole canvas.

    Inside the locus this is the BLASTN-derived profile. Flanking genomic
    sequence has no paralog alignment at all, so it scores 1.0 - which is
    both literally true of the local homology table and the reason flanking
    sequence is the right place to anchor a long-range primer.
    """
    locus_profile = build_specificity_profile(canvas["record_length"], matches)
    if canvas["source"] == "locus":
        return locus_profile
    profile = [1.0] * (len(canvas["sequence"]) + 1)
    for position in range(1, canvas["record_length"] + 1):
        profile[canvas["record_offset"] + position] = locus_profile[position]
    return profile


def build_prefix_sums(values):
    prefix = [0.0] * (len(values) + 1)
    total = 0.0
    for index, value in enumerate(values, start=1):
        total += value
        prefix[index] = total
    return prefix


def window_mean(prefix, start, end):
    """Mean of a 1-based profile over [start, end], in O(1) via prefix sums."""
    if end < start:
        return 0.0
    start = max(1, start)
    end = min(len(prefix) - 1, end)
    if end < start:
        return 0.0
    return (prefix[end] - prefix[start - 1]) / (end - start + 1)


SEGMENT_WINDOW = 30          # bases averaged when judging "is this stretch discriminating"
SEGMENT_MIN_DENSITY = 0.08   # below this a stretch carries too little signal to use
SEGMENT_MIN_LENGTH = 30
PRIMER_TAIL_BASES = 5        # 3'-end bases that actually gate extension


def three_prime_discrimination(density):
    """Chance that a primer's 3' end lands on at least one discriminating base.

    A region is useful not because every base differs but because *enough*
    do that the last few bases of a primer are likely to cover one. With a
    per-base divergence `density`, a PRIMER_TAIL_BASES-long 3' end misses
    every difference with probability (1 - density)^n, so this is the
    complement of that - a far more meaningful score for a region than the
    raw per-base fraction.
    """
    return 1 - (1 - density) ** PRIMER_TAIL_BASES


def specific_segments(profile, length, limit=40):
    """Stretches dense in paralog-discriminating positions, for display.

    Real divergence between a gene and its pseudogene is scattered single
    bases, not solid blocks, so this scores a sliding window's *density* of
    discriminating positions rather than demanding consecutive ones - the
    latter finds nothing on real data.
    """
    if length <= 0:
        return []
    prefix = build_prefix_sums(profile[1 : length + 1])
    window = min(SEGMENT_WINDOW, length)
    half = window // 2

    marked = [False] * (length + 2)
    for position in range(1, length + 1):
        density = window_mean(prefix, position - half, position - half + window - 1)
        marked[position] = density >= SEGMENT_MIN_DENSITY

    segments = []
    run_start = None
    for position in range(1, length + 2):
        if position <= length and marked[position]:
            if run_start is None:
                run_start = position
        elif run_start is not None:
            if position - run_start >= SEGMENT_MIN_LENGTH:
                start, end = run_start, position - 1
                density = window_mean(prefix, start, end)
                segments.append(
                    {
                        "start": start,
                        "end": end,
                        "length": end - start + 1,
                        "density": density,
                        "score": three_prime_discrimination(density),
                    }
                )
            run_start = None

    segments.sort(key=lambda item: item["score"] * item["length"], reverse=True)
    return segments[:limit]


# ---------------------------------------------------------------------------
# Primer candidate generation and scoring
# ---------------------------------------------------------------------------


def generate_primer_candidates(sequence, prefix, zone_start, zone_end, length_range, strand):
    """Slide every allowed primer length across [zone_start, zone_end].

    `strand` is 'forward' (primer reads the same as the template) or
    'reverse' (primer is the reverse complement, priming back toward the
    amplicon's 5' end). `tail_specificity` deliberately scores only the last
    five bases at the primer's 3' end, because that is where a mismatch
    actually blocks extension and therefore where paralog discrimination has
    to live.
    """
    min_length, max_length = length_range
    sequence_length = len(sequence)
    zone_start = max(1, zone_start)
    zone_end = min(sequence_length, zone_end)
    candidates = []
    for length in range(min_length, max_length + 1):
        for start in range(zone_start, zone_end - length + 2):
            end = start + length - 1
            window = sequence[start - 1 : end]
            if "N" in window:
                continue
            if strand == "forward":
                primer_sequence = window
                tail_start, tail_end = max(start, end - 4), end
            else:
                primer_sequence = reverse_complement(window)
                tail_start, tail_end = start, min(end, start + 4)
            candidates.append(
                {
                    "start": start,
                    "end": end,
                    "length": length,
                    "sequence": primer_sequence,
                    "strand": strand,
                    "gc": gc_percent(primer_sequence),
                    "tm": estimate_tm(primer_sequence),
                    "mean_specificity": window_mean(prefix, start, end),
                    "tail_specificity": window_mean(prefix, tail_start, tail_end),
                    "has_repeat_run": has_terminal_repeat_run(primer_sequence),
                    "has_hairpin_risk": has_self_complementary_tail(primer_sequence),
                }
            )
    return candidates


def filter_and_rank_candidates(candidates, tm_range, gc_range):
    """Hard-filter on Tm/GC/quality, then rank by 3'-end specificity first.

    Specificity is deliberately not a hard filter: on a narrow divergence
    island it is common for only one primer to reach discriminating bases
    while the other must sit on conserved flanking sequence. Rejecting that
    outright would report "no primers found" for a case a bench scientist
    still wants to see, with its achieved specificity stated honestly.
    """
    tm_low, tm_high = tm_range
    gc_low, gc_high = gc_range
    tm_mid = (tm_low + tm_high) / 2
    ranked = []
    for candidate in candidates:
        if candidate["has_repeat_run"]:
            continue
        if not (tm_low <= candidate["tm"] <= tm_high):
            continue
        if not (gc_low <= candidate["gc"] <= gc_high):
            continue
        score = (
            candidate["tail_specificity"] * 0.55
            + candidate["mean_specificity"] * 0.25
            + (1 - min(abs(candidate["tm"] - tm_mid) / 5, 1)) * 0.15
            + (0.0 if candidate["has_hairpin_risk"] else 0.05)
        )
        ranked.append({**candidate, "score": score})
    ranked.sort(key=lambda item: item["score"], reverse=True)
    return ranked


def specificity_label(value):
    if value >= 0.6:
        return "high"
    if value >= 0.3:
        return "moderate"
    return "low"


app.jinja_env.filters["specificity_label"] = specificity_label


def mark_mismatches(dotted):
    """Wrap runs of non-identical bases in the dots-for-identities line.

    BLAST's pairwise view writes "." wherever the subject matches the query,
    so every remaining letter is a position where this paralog differs - i.e.
    exactly the positions a primer's 3' end can discriminate on. Marking them
    up turns a wall of dots into a visible map of the specific sites.
    """
    output = []
    run = []
    for character in dotted:
        if character == ".":
            if run:
                output.append(f'<b class="mm">{escape("".join(run))}</b>')
                run = []
            output.append(".")
        else:
            run.append(character)
    if run:
        output.append(f'<b class="mm">{escape("".join(run))}</b>')
    return Markup("".join(output))


app.jinja_env.filters["mark_mismatches"] = mark_mismatches


def pick_candidates(sequence, prefix, zone, length_range, strand, params):
    """Ranked candidates in a zone, widening Tm/GC once if nothing fits."""
    zone_start, zone_end = zone
    if zone_end < zone_start:
        return []
    raw = generate_primer_candidates(sequence, prefix, zone_start, zone_end, length_range, strand)
    ranked = filter_and_rank_candidates(raw, (params["tm_min"], params["tm_max"]), (params["gc_min"], params["gc_max"]))
    if ranked:
        return ranked
    return filter_and_rank_candidates(
        raw,
        (params["tm_min"] - 3, params["tm_max"] + 3),
        (max(20.0, params["gc_min"] - 10), min(80.0, params["gc_max"] + 10)),
    )


DESIGN_CANDIDATES = 5   # ranked inner alternatives handed to the genome-wide check
OUTER_CANDIDATES = 8    # ranked outer alternatives, drawn from several product lengths
PER_SPAN_CANDIDATES = 1 # outer alternatives taken from each product length
OUTER_SPAN_STEP = 1500  # product lengths tried for alternatives differ by this much, so the
                        # alternatives' primers spread over ~5 kb on each side instead of
                        # sharing one repeat-rich stretch (all 8 fell in one Alu block before)
PRIMER_MIN_SPACING = 15 # alternatives' primers start at least this far apart


def ranked_pair_candidates(forward_candidates, reverse_candidates, size_range, pool=250,
                           limit=DESIGN_CANDIDATES, spacing=PRIMER_MIN_SPACING):
    """Up to `limit` best pairs whose forward and reverse primers each sit at
    least `spacing` nt from those of every higher-ranked pair, so alternatives
    land on different sequence (a 1-nt shift of a repeat-derived primer is
    no alternative at all)."""
    size_min, size_max = size_range
    combos = []
    for forward in forward_candidates[:pool]:
        for reverse in reverse_candidates[:pool]:
            if reverse["start"] <= forward["end"]:
                continue
            size = reverse["end"] - forward["start"] + 1
            if size_min <= size <= size_max:
                combos.append((forward["score"] + reverse["score"], forward, reverse, size))
    combos.sort(key=lambda item: item[0], reverse=True)
    chosen, used_forward, used_reverse = [], [], []
    for score, forward, reverse, size in combos:
        if any(abs(forward["start"] - start) < spacing for start in used_forward):
            continue
        if any(abs(reverse["end"] - end) < spacing for end in used_reverse):
            continue
        chosen.append({"forward": forward, "reverse": reverse, "size": size, "pair_score": score})
        used_forward.append(forward["start"])
        used_reverse.append(reverse["end"])
        if len(chosen) == limit:
            break
    return chosen


def pair_candidates(forward_candidates, reverse_candidates, size_range, pool=250):
    """Best-scoring forward/reverse combination whose product is in range."""
    size_min, size_max = size_range
    best = None
    for forward in forward_candidates[:pool]:
        for reverse in reverse_candidates[:pool]:
            if reverse["start"] <= forward["end"]:
                continue
            size = reverse["end"] - forward["start"] + 1
            if not (size_min <= size <= size_max):
                continue
            score = forward["score"] + reverse["score"]
            if best is None or score > best["pair_score"]:
                best = {"forward": forward, "reverse": reverse, "size": size, "pair_score": score}
    return best


# ---------------------------------------------------------------------------
# The design itself
# ---------------------------------------------------------------------------


def choose_target_region(profile, locus_length, anchor, primer_zone, strict=False):
    regions = choose_target_regions(profile, locus_length, anchor, primer_zone, strict=strict, limit=1)
    return regions[0] if regions else None


TARGET_ALTERNATIVES = 8   # windows tried, best first, when no inner pair fits the best one


def choose_target_regions(profile, locus_length, anchor, primer_zone, strict=False, limit=TARGET_ALTERNATIVES):
    """The `limit` best inner windows, best first, none overlapping a better one
    by more than half. A window whose sequence allows no primer pair (extreme
    GC, low complexity) is then replaced by the next best rather than failing
    the whole design."""
    prefix = build_prefix_sums(profile[1 : locus_length + 1])
    best_by_start = {}
    for size in range(INNER_MIN_BP, INNER_MAX_BP + 1, 20):
        if size > locus_length:
            break
        for start in range(1, locus_length - size + 2, 10):
            end = start + size - 1
            forward_band_end = min(end, start + primer_zone - 1)
            reverse_band_start = max(start, end - primer_zone + 1)
            score = (
                window_mean(prefix, start, forward_band_end)
                + window_mean(prefix, reverse_band_start, end)
            ) / 2
            if anchor and start <= anchor <= end:
                score += 0.25  # prefer covering what the user searched for
            elif anchor and strict:
                continue       # a user-chosen target must be inside the window
            current = best_by_start.get(start)
            if current is None or score > current["score"]:
                best_by_start[start] = {"start": start, "end": end, "size": size, "score": score}
    chosen = []
    # Ties (common on plateaus of fully discriminating sequence) go to the
    # shortest window, then the earliest: a 500-bp window keeps the primer
    # landing zones tight, as the original single-window choice did.
    for window in sorted(best_by_start.values(), key=lambda w: (-round(w["score"], 9), w["size"], w["start"])):
        if all(min(window["end"], c["end"]) - max(window["start"], c["start"]) + 1 <= window["size"] // 2
               for c in chosen):
            chosen.append(window)
            if len(chosen) == limit:
                break
    return chosen


def design_inner_pair(sequence, prefix, target, params, primer_zone):
    """Round 2: a product of INNER_MIN_BP..INNER_MAX_BP around `target`."""
    length_range = (params["min_length"], params["max_length"])
    forward_zone = (target["start"] - primer_zone // 2, target["start"] + primer_zone)
    reverse_zone = (target["end"] - primer_zone, target["end"] + primer_zone // 2)
    forwards = pick_candidates(sequence, prefix, forward_zone, length_range, "forward", params)
    reverses = pick_candidates(sequence, prefix, reverse_zone, length_range, "reverse", params)
    if not forwards or not reverses:
        return None
    return pair_candidates(forwards, reverses, (INNER_MIN_BP, INNER_MAX_BP))


def design_inner_candidates(sequence, prefix, target, params, primer_zone):
    """Ranked round 2 alternatives (the first equals design_inner_pair's choice)."""
    length_range = (params["min_length"], params["max_length"])
    forward_zone = (target["start"] - primer_zone // 2, target["start"] + primer_zone)
    reverse_zone = (target["end"] - primer_zone, target["end"] + primer_zone // 2)
    forwards = pick_candidates(sequence, prefix, forward_zone, length_range, "forward", params)
    reverses = pick_candidates(sequence, prefix, reverse_zone, length_range, "reverse", params)
    return ranked_pair_candidates(forwards, reverses, (INNER_MIN_BP, INNER_MAX_BP))


def design_outer_pair(sequence, prefix, inner_start, inner_end, params, primer_zone):
    """Round 1: the largest workable product up to LONG_RANGE_MAX_BP.

    Spans are tried from the ceiling downward and the first that yields a
    valid pair wins, so the result is as long-range as the available
    sequence genuinely allows rather than an arbitrary fixed size. Each
    span's landing zones are centred on the round 2 amplicon rather than
    pinned to the ends of the available sequence - otherwise a canvas
    slightly larger than the ceiling can only produce products that exceed
    it, and every span is rejected.
    """
    length_range = (params["min_length"], params["max_length"])
    sequence_length = len(sequence)
    available = min(LONG_RANGE_MAX_BP, sequence_length)
    if available < LONG_RANGE_MIN_BP:
        return None

    centre = (inner_start + inner_end) // 2
    for span in range(available, LONG_RANGE_MIN_BP - 1, -500):
        desired_start = max(1, min(centre - span // 2, sequence_length - span + 1))
        desired_end = min(sequence_length, desired_start + span - 1)
        forward_zone = (desired_start, min(inner_start - 1, desired_start + primer_zone))
        reverse_zone = (max(inner_end + 1, desired_end - primer_zone), desired_end)
        if forward_zone[1] < forward_zone[0] or reverse_zone[1] < reverse_zone[0]:
            continue
        forwards = pick_candidates(sequence, prefix, forward_zone, length_range, "forward", params)
        reverses = pick_candidates(sequence, prefix, reverse_zone, length_range, "reverse", params)
        if not forwards or not reverses:
            continue
        pair = pair_candidates(forwards, reverses, (int(span * 0.8), span))
        if pair:
            return pair
    return None


def design_outer_candidates(sequence, prefix, inner_start, inner_end, params, primer_zone):
    """Ranked round 1 alternatives, longest products first, one from each of
    several product lengths OUTER_SPAN_STEP apart, so the primers land in
    different places (a repeat that defeats one alternative should not defeat
    them all)."""
    length_range = (params["min_length"], params["max_length"])
    sequence_length = len(sequence)
    available = min(LONG_RANGE_MAX_BP, sequence_length)
    if available < LONG_RANGE_MIN_BP:
        return []
    centre = (inner_start + inner_end) // 2
    collected = []
    for span in range(available, LONG_RANGE_MIN_BP - 1, -OUTER_SPAN_STEP):
        desired_start = max(1, min(centre - span // 2, sequence_length - span + 1))
        desired_end = min(sequence_length, desired_start + span - 1)
        forward_zone = (desired_start, min(inner_start - 1, desired_start + primer_zone))
        reverse_zone = (max(inner_end + 1, desired_end - primer_zone), desired_end)
        if forward_zone[1] < forward_zone[0] or reverse_zone[1] < reverse_zone[0]:
            continue
        forwards = pick_candidates(sequence, prefix, forward_zone, length_range, "forward", params)
        reverses = pick_candidates(sequence, prefix, reverse_zone, length_range, "reverse", params)
        if not forwards or not reverses:
            continue
        pairs = ranked_pair_candidates(forwards, reverses, (int(span * 0.8), span), limit=PER_SPAN_CANDIDATES)
        for pair in pairs:
            if all(abs(pair["forward"]["start"] - other["forward"]["start"]) >= PRIMER_MIN_SPACING
                   and abs(pair["reverse"]["end"] - other["reverse"]["end"]) >= PRIMER_MIN_SPACING
                   for other in collected):
                collected.append(pair)
        if len(collected) >= OUTER_CANDIDATES:
            break
    return collected[:OUTER_CANDIDATES]


def canvas_genomic_span(canvas, catalog_record, start, end):
    """GRCh38 (chromosome, start, end) of canvas positions start..end, or None."""
    if canvas.get("source") == "genome" and canvas.get("genome_start"):
        genome_start = canvas["genome_start"]
        if canvas.get("strand") == "-":
            genome_end = genome_start + len(canvas["sequence"]) - 1
            return canvas["chromosome"], genome_end - end + 1, genome_end - start + 1
        return canvas["chromosome"], genome_start + start - 1, genome_start + end - 1
    offset = canvas.get("record_offset", 0)
    return genomic_interval(catalog_record, start - offset, end - offset)


def try_hemi_nested(sequence, prefix, outer, target, params, primer_zone):
    """Can one round 1 primer double as a round 2 primer?

    If the outer forward already sits close enough that pairing it with a new
    reverse gives a valid INNER_MIN_BP..INNER_MAX_BP product still covering
    the specific region, only that one new reverse has to be ordered - and
    the mirror image for the outer reverse. Returns None when neither works,
    in which case a full inner pair is designed instead.
    """
    length_range = (params["min_length"], params["max_length"])

    # Reuse the outer forward, design a new reverse.
    forward = outer["forward"]
    lowest_end = forward["start"] + INNER_MIN_BP - 1
    highest_end = forward["start"] + INNER_MAX_BP - 1
    if highest_end >= target["end"] and lowest_end <= len(sequence):
        zone = (max(target["end"] + 1, lowest_end - primer_zone), min(len(sequence), highest_end))
        reverses = pick_candidates(sequence, prefix, zone, length_range, "reverse", params)
        for reverse in reverses:
            size = reverse["end"] - forward["start"] + 1
            if INNER_MIN_BP <= size <= INNER_MAX_BP and reverse["start"] > target["end"]:
                return {"forward": forward, "reverse": reverse, "size": size,
                        "reused": "forward", "pair_score": forward["score"] + reverse["score"]}

    # Reuse the outer reverse, design a new forward.
    reverse = outer["reverse"]
    highest_start = reverse["end"] - INNER_MIN_BP + 1
    lowest_start = reverse["end"] - INNER_MAX_BP + 1
    if lowest_start <= target["start"] and highest_start >= 1:
        zone = (max(1, lowest_start), min(target["start"] - 1, highest_start + primer_zone))
        forwards = pick_candidates(sequence, prefix, zone, length_range, "forward", params)
        for candidate in forwards:
            size = reverse["end"] - candidate["start"] + 1
            if INNER_MIN_BP <= size <= INNER_MAX_BP and candidate["end"] < target["start"]:
                return {"forward": candidate, "reverse": reverse, "size": size,
                        "reused": "reverse", "pair_score": candidate["score"] + reverse["score"]}
    return None


def to_report_positions(primer, canvas):
    """Annotate a primer with locus-relative and genomic coordinates."""
    offset = canvas["record_offset"]
    locus_start = primer["start"] - offset
    locus_end = primer["end"] - offset
    inside = 1 <= locus_start and locus_end <= canvas["record_length"]
    annotated = {
        **primer,
        "locus_start": locus_start if inside else None,
        "locus_end": locus_end if inside else None,
        "in_locus": inside,
    }
    if canvas["source"] == "genome" and canvas.get("genome_start"):
        if canvas.get("strand") == "-":
            annotated["genomic"] = None  # direction flips; locus coords are the useful ones
        else:
            annotated["genomic"] = (
                f"{canvas['chromosome']}:"
                f"{canvas['genome_start'] + primer['start'] - 1:,}-"
                f"{canvas['genome_start'] + primer['end'] - 1:,}"
            )
    else:
        annotated["genomic"] = None
    return annotated


def design_nested_primer_set(record_sequence, matches, anchor, params):
    """Full round 1 + round 2 design for one locus. See the module header."""
    locus_length = len(record_sequence)
    if locus_length < INNER_MIN_BP:
        return {
            "error": (
                f"This locus is only {locus_length:,} nt, shorter than the fixed "
                f"{INNER_MIN_BP}-{INNER_MAX_BP} bp inner amplicon, so no assay can be placed inside it."
            )
        }

    primer_zone = max(90, params["max_length"] * 5)
    catalog_record = params.get("catalog_record")
    canvas = build_design_canvas(record_sequence, catalog_record, LONG_RANGE_MAX_BP)
    sequence = canvas["sequence"]
    profile = canvas_specificity_profile(canvas, matches)
    prefix = build_prefix_sums(profile[1 : len(sequence) + 1])

    # The specific region is found in locus coordinates (that is where the
    # paralogs are), then shifted onto the canvas.
    locus_profile = build_specificity_profile(locus_length, matches)
    windows = choose_target_regions(locus_profile, locus_length, anchor, primer_zone,
                                    strict=bool(params.get("strict_anchor")))
    if not windows:
        return {"error": f"No {INNER_MIN_BP}-{INNER_MAX_BP} bp window fits inside this {locus_length:,} nt locus."}

    def as_target(window):
        return {
            "start": window["start"] + canvas["record_offset"],
            "end": window["end"] + canvas["record_offset"],
            "size": window["size"],
            "score": window["score"],
            "locus_start": window["start"],
            "locus_end": window["end"],
        }

    # The best window first; if its sequence allows no primer pair, the next
    # best windows; only then the same windows with wider primer constraints.
    relaxed_params = {**params, "tm_min": params["tm_min"] - 2, "tm_max": params["tm_max"] + 2,
                      "max_length": params["max_length"] + 4}
    inner, target_locus, target, window_rank, relaxed = None, None, None, None, False
    for attempt_params, is_relaxed in ((params, False), (relaxed_params, True)):
        for rank, window in enumerate(windows, 1):
            candidate_target = as_target(window)
            inner = design_inner_pair(sequence, prefix, candidate_target, attempt_params, primer_zone)
            if inner:
                target_locus, target, window_rank, relaxed = window, candidate_target, rank, is_relaxed
                break
        if inner:
            break
    if inner is None:
        return {
            "error": (
                f"No inner primer pair satisfied the Tm/GC/length constraints in any of the "
                f"{len(windows)} most discriminating windows, even with Tm widened by 2 °C and primers "
                "allowed 4 nt longer. Try a wider Tm or GC% range."
            )
        }
    if relaxed:
        params = relaxed_params

    # The outer pair must fully contain the round 2 product, so it is placed
    # around the inner primers' actual footprint rather than the target window.
    outer = design_outer_pair(
        sequence, prefix, inner["forward"]["start"], inner["reverse"]["end"], params, primer_zone
    )

    hemi = try_hemi_nested(sequence, prefix, outer, target, params, primer_zone) if outer else None
    round_two = hemi or inner
    reused = hemi["reused"] if hemi else None

    segments = [
        {**segment, "start": segment["start"], "end": segment["end"]}
        for segment in specific_segments(locus_profile, locus_length)
    ]

    # Ranked alternatives for the genome-wide check. Rank 1 of each round is
    # exactly what this page shows (including a hemi-nested reuse).
    def candidate(round_name, rank, pair):
        span = canvas_genomic_span(canvas, catalog_record, pair["forward"]["start"], pair["reverse"]["end"])
        return {
            "id": f"{'O' if round_name == 'outer' else 'I'}{rank}",
            "round": round_name, "rank": rank,
            "forward": pair["forward"]["sequence"], "reverse": pair["reverse"]["sequence"],
            "forward_start": pair["forward"]["start"], "reverse_end": pair["reverse"]["end"],
            "size": pair["size"],
            "expected": {"chrom": span[0], "start": span[1], "end": span[2]} if span else None,
        }

    inner_alternatives = [round_two] + [
        pair for pair in design_inner_candidates(sequence, prefix, target, params, primer_zone)
        if (pair["forward"]["sequence"], pair["reverse"]["sequence"])
        != (round_two["forward"]["sequence"], round_two["reverse"]["sequence"])
    ]
    outer_alternatives = ([outer] + [
        pair for pair in design_outer_candidates(
            sequence, prefix, inner["forward"]["start"], inner["reverse"]["end"], params, primer_zone)
        if (pair["forward"]["sequence"], pair["reverse"]["sequence"])
        != (outer["forward"]["sequence"], outer["reverse"]["sequence"])
    ]) if outer else []
    candidates = (
        [candidate("outer", rank, pair) for rank, pair in enumerate(outer_alternatives[:OUTER_CANDIDATES], 1)]
        + [candidate("inner", rank, pair) for rank, pair in enumerate(inner_alternatives[:DESIGN_CANDIDATES], 1)]
    )

    max_identity = max((match.get("identity", 0.0) for match in matches), default=0.0)
    closest = closest_competitor(matches, locus_length)
    competing_loci = len({match["gene"] for match in matches if not match.get("same_locus")})
    tail_average = (round_two["forward"]["tail_specificity"] + round_two["reverse"]["tail_specificity"]) / 2

    return {
        "error": None,
        "canvas": canvas,
        "locus_length": locus_length,
        "target": target,
        "segments": segments,
        "outer": {
            **outer,
            "forward": to_report_positions(outer["forward"], canvas),
            "reverse": to_report_positions(outer["reverse"], canvas),
        } if outer else None,
        "inner": {
            **round_two,
            "forward": to_report_positions(round_two["forward"], canvas),
            "reverse": to_report_positions(round_two["reverse"], canvas),
        },
        "reused_primer": reused,
        "new_primer_count": 1 if reused else 2,
        "max_identity": max_identity,
        "paralog_count": competing_loci,
        "closest": closest,
        # Mean worst-case specificity over the primer bands of the chosen
        # window: near zero means the closest paralogue is effectively
        # identical wherever a primer could sit.
        "weak_discrimination": (target_locus["score"]
                                - (0.25 if anchor and target_locus["start"] <= anchor <= target_locus["end"] else 0.0)
                                ) < WEAK_DISCRIMINATION_SCORE,
        "tail_average": tail_average,
        "anchor": anchor,
        "long_range_limited": bool(outer) and outer["size"] < LONG_RANGE_MAX_BP,
        "target_rank": window_rank,          # 1 = the most discriminating window
        "relaxed_constraints": relaxed,      # Tm widened by 2 C and primers 4 nt longer
        "effective_params": {k: params[k] for k in ("min_length", "max_length", "tm_min", "tm_max", "gc_min", "gc_max")},
        "candidates": candidates,
    }


DEFAULT_PRIMER_DESIGN_PARAMS = {
    "min_length": 20,
    "max_length": 26,
    "tm_min": 58.0,
    "tm_max": 63.0,
    "gc_min": 40.0,
    "gc_max": 60.0,
}


def parse_primer_design_params(args):
    """Only primer properties are user-supplied; the assay layout is fixed."""

    def as_float(name, default):
        try:
            return float(args.get(name, default))
        except (TypeError, ValueError):
            return default

    def as_int(name, default):
        try:
            return int(float(args.get(name, default)))
        except (TypeError, ValueError):
            return default

    params = dict(DEFAULT_PRIMER_DESIGN_PARAMS)
    params["min_length"] = max(15, min(35, as_int("min_length", params["min_length"])))
    params["max_length"] = max(params["min_length"], min(40, as_int("max_length", params["max_length"])))
    params["tm_min"] = max(45.0, min(80.0, as_float("tm_min", params["tm_min"])))
    params["tm_max"] = max(params["tm_min"], min(85.0, as_float("tm_max", params["tm_max"])))
    params["gc_min"] = max(20.0, min(80.0, as_float("gc_min", params["gc_min"])))
    params["gc_max"] = max(params["gc_min"], min(90.0, as_float("gc_max", params["gc_max"])))
    return params


@lru_cache(maxsize=1)
def load_fasta_records():
    if GENCODE_COMBINED_FASTA_PATH.is_file():
        records = []
        header = None
        sequence_parts = []
        with GENCODE_COMBINED_FASTA_PATH.open("r", encoding="utf-8", errors="replace") as handle:
            for raw_line in handle:
                line = raw_line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if header is not None:
                        records.append(
                            {
                                "gene": header.split("|", 1)[0],
                                "header": header,
                                "sequence": "".join(sequence_parts).upper(),
                            }
                        )
                    header = line[1:]
                    sequence_parts = []
                else:
                    sequence_parts.append(line)
        if header is not None:
            records.append(
                {
                    "gene": header.split("|", 1)[0],
                    "header": header,
                    "sequence": "".join(sequence_parts).upper(),
                }
            )
        return records

    if FASTA_INDEX_PATH.is_file():
        records = []
        with FASTA_INDEX_PATH.open("r", encoding="utf-8") as handle:
            for line in handle:
                record = json.loads(line)
                record["sequence"] = record["sequence"].replace("|", "").upper()
                records.append(record)
        return records

    records = []
    for path in sorted(FASTA_DIR.glob("*.fasta")):
        with path.open("r", encoding="utf-8", errors="replace") as handle:
            lines = [line.strip().upper() for line in handle if line.strip()]
        header = lines[0][1:] if lines and lines[0].startswith(">") else path.stem
        sequence = "".join(line for line in lines if not line.startswith(">"))
        records.append({"gene": path.stem, "header": header, "sequence": sequence})
    return records


def build_query_suffix_automaton(query):
    transitions = [{}]
    links = [-1]
    lengths = [0]
    last = 0

    for base in query:
        current = len(transitions)
        transitions.append({})
        lengths.append(lengths[last] + 1)
        links.append(0)
        previous = last
        while previous >= 0 and base not in transitions[previous]:
            transitions[previous][base] = current
            previous = links[previous]
        if previous == -1:
            links[current] = 0
        else:
            candidate = transitions[previous][base]
            if lengths[previous] + 1 == lengths[candidate]:
                links[current] = candidate
            else:
                clone = len(transitions)
                transitions.append(transitions[candidate].copy())
                lengths.append(lengths[previous] + 1)
                links.append(links[candidate])
                while previous >= 0 and transitions[previous].get(base) == candidate:
                    transitions[previous][base] = clone
                    previous = links[previous]
                links[candidate] = clone
                links[current] = clone
        last = current
    return transitions, links, lengths


def longest_query_substring_in_sequence(sequence, automaton):
    transitions, links, lengths = automaton
    state = 0
    current_length = 0
    best_length = 0
    best_end = -1
    for index, base in enumerate(sequence):
        while state and base not in transitions[state]:
            state = links[state]
            current_length = min(current_length, lengths[state])
        if base in transitions[state]:
            state = transitions[state][base]
            current_length += 1
        else:
            state = 0
            current_length = 0
        if current_length > best_length:
            best_length = current_length
            best_end = index
    return best_length, best_end


@lru_cache(maxsize=1)
def build_search_blob():
    """Concatenate every local FASTA record into one searchable string.

    The homology step answers "what is the longest exact stretch of the
    query that appears anywhere in the local collection, and in which
    records". The original implementation answered that by walking a
    suffix automaton over every base of every record in pure Python — tens
    of millions of interpreted loop iterations per search, which is what
    made it take ~30 s on the real ~41 Mbp GENCODE collection.

    Joining the records into a single string lets `str.find` answer
    "does this stretch occur anywhere?" in one call, running at C speed
    (roughly 40-80 ms across the whole 41 Mbp collection) instead of
    interpreting a Python loop per base. `find_longest_homology` below
    turns that primitive into the actual answer using a handful of calls.

    Deliberately NOT an index: an earlier attempt here precomputed a
    k-mer -> records lookup table, which made individual searches fast but
    needed roughly 4.7 GB of RAM for 27.6 M distinct 16-mers (genomic
    sequence barely repeats at k=16, so the table was nearly as large as
    the database itself, in Python's most memory-hungry container). On a
    normal workstation that pushed the process into swap, which made every
    part of the site slower and starved the BLAST+ subprocess. This
    approach adds only ~40 MB (one copy of the sequence text) and needs no
    build step, so startup stays instant.

    The separator is a newline, which cannot occur inside a sequence, so a
    match can never span two records.
    """
    records = load_fasta_records()
    blob = "\n".join(record["sequence"] for record in records)
    starts = []
    cursor = 0
    for record in records:
        starts.append(cursor)
        cursor += len(record["sequence"]) + 1
    return records, blob, starts


# `str.find` over the whole collection costs ~40-80 ms. The probe loop
# below normally needs only a few of them, but a long query whose best
# match is short needs one probe per query offset, which would eventually
# cost more than the exhaustive scan it replaced. Past this many probes we
# stop and hand off to that scan instead, so a pathological query is never
# slower than the original implementation was.
MAX_BLOB_PROBES = 160


def _longest_query_substring_in_blob(query, blob):
    """Length of the longest substring of `query` occurring in `blob`.

    Returns `(best_length, complete)`. `complete` is False if the probe
    budget ran out, in which case `best_length` is only a lower bound and
    the caller must fall back to the exhaustive scan.

    Uses the fact that "some substring of length L occurs" is monotonic in
    L (any substring of an occurring substring also occurs), so the
    longest match starting at a given offset can be found by binary
    search, and an offset can be dismissed with a single probe once a
    better match is already known.
    """
    length = len(query)
    if length == 0:
        return 0, True

    # Overwhelmingly the common case: the whole query is present verbatim
    # (the user pasted a real sequence from one of these loci). One probe.
    if blob.find(query) != -1:
        return length, True

    best = 0
    probes = 1
    offset = 0
    while offset < length and length - offset > best:
        if probes >= MAX_BLOB_PROBES:
            return best, False
        probes += 1
        # Can a match starting here beat `best`? One probe decides it.
        if blob.find(query[offset : offset + best + 1]) != -1:
            low, high = best + 1, length - offset
            while low < high:
                middle = (low + high + 1) // 2
                probes += 1
                if blob.find(query[offset : offset + middle]) != -1:
                    low = middle
                else:
                    high = middle - 1
            best = low
        offset += 1
    return best, True


# Enumerating which records contain the winning stretch is normally a
# handful of hits. A short winning stretch in a 41 Mbp collection can
# occur a great many times, though, so cap the walk; every record is
# recorded the first time it is seen, so the cap only ever drops
# duplicate hits within records already reported.
MAX_BLOB_OCCURRENCES = 20000


def _records_matching_length(query, best, blob, starts):
    """Map every record containing a `best`-long stretch of `query` to
    (matched text, 0-based offset within that record)."""
    found = {}
    seen_occurrences = 0
    for offset in range(len(query) - best + 1):
        window = query[offset : offset + best]
        position = blob.find(window)
        while position != -1:
            record_index = bisect.bisect_right(starts, position) - 1
            if record_index not in found:
                found[record_index] = (window, position - starts[record_index])
            seen_occurrences += 1
            if seen_occurrences >= MAX_BLOB_OCCURRENCES:
                return found
            position = blob.find(window, position + 1)
    return found


def _build_match_record(record, matched, start):
    """Shared presentation shape for one homology hit."""
    sequence = record["sequence"]
    end = start + len(matched) - 1
    catalog_record = get_pseudogene_record(record["gene"]) or {}
    return {
        "gene": record["gene"],
        "gene_name": catalog_record.get("gene_name") or record["gene"],
        "gene_type": catalog_record.get("gene_type", "pseudogene"),
        "location": format_location(catalog_record),
        "header": record["header"],
        "match": matched,
        "match_start": start + 1,
        "match_end": end + 1,
        "context": sequence[max(0, start - 30) : min(len(sequence), end + 31)],
        "ensembl_transcripts": catalog_record.get("ensembl_transcripts", []),
        "refseq_nr": catalog_record.get("refseq_nr", []),
    }


def _exhaustive_scan_for_homology(records, automaton):
    """Original exhaustive scan: walk a suffix automaton of the query across
    every base of every record. Kept as the fallback for the rare query the
    fast path cannot finish within its probe budget, so the answer stays
    exactly what it always was, just usually arrived at far quicker."""
    best_length = 0
    matches = []
    for record in records:
        sequence = record["sequence"]
        if len(sequence) < max(best_length, 3):
            continue  # Too short to tie or beat the current best; skip the walk entirely.
        record_length, record_end = longest_query_substring_in_sequence(sequence, automaton)
        if record_length < 3 or record_length < best_length:
            continue
        start = record_end - record_length + 1
        match_record = _build_match_record(record, sequence[start : record_end + 1], start)
        if record_length > best_length:
            best_length = record_length
            matches = [match_record]
        else:
            matches.append(match_record)
    return best_length, matches


@lru_cache(maxsize=32)
def find_longest_homology(query):
    """Longest exact stretch of `query` present in the local FASTA
    collection, plus every record achieving that stretch.

    Two C-speed `str.find` phases (find the winning length, then find who
    has it) replace what used to be an interpreted per-base walk over the
    entire collection. The exhaustive walk remains as an exact fallback if
    the probe budget is exhausted (see `MAX_BLOB_PROBES`).
    """
    records, blob, starts = build_search_blob()

    best_length, complete = _longest_query_substring_in_blob(query, blob)
    if not complete:
        return _exhaustive_scan_for_homology(records, build_query_suffix_automaton(query))

    # The original reported nothing below a 3-base match; keep that floor.
    if best_length < 3:
        return 0, []

    found = _records_matching_length(query, best_length, blob, starts)
    matches = [
        _build_match_record(records[record_index], matched, start)
        for record_index, (matched, start) in sorted(found.items())
    ]
    return best_length, matches


def safe_fasta_path(gene):
    if not re.fullmatch(r"ENSG\d+(?:\.\d+)?", gene):
        abort(404)
    for directory in (FASTA_DIR, PARENT_FASTA_DIR):
        path = directory / f"{gene}.fasta"
        if not path.is_file() and "." not in gene and directory.is_dir():
            candidates = sorted(directory.glob(f"{gene}.*.fasta"))
            if candidates:
                path = candidates[-1]
        if path.is_file():
            return path
    abort(404)


def read_fasta(path):
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        lines = [line.strip() for line in handle if line.strip()]
    header = lines[0][1:] if lines and lines[0].startswith(">") else path.stem
    sequence = "".join(line for line in lines if not line.startswith(">"))
    return header, sequence


def parse_blast_sections(path):
    text = path.read_text(encoding="utf-8", errors="replace")
    sections = []
    for chunk in re.split(r"(?m)^>", text)[1:]:
        heading = chunk.splitlines()[0].strip()
        sections.append((heading, ">" + chunk))
    return sections


if __name__ == "__main__":
    app.run(debug=True)
