"""Build the pseudogene chatbot's grounding corpus from Europe PMC.

The chatbot is only allowed to answer from text that exists in this corpus,
so this script is what defines the boundary it cannot step outside. It
harvests *open access* articles about pseudogenes from Europe PMC, pulls
their full text, splits it into passages, and stores everything in a SQLite
database with an FTS5 full-text index.

Why SQLite FTS5 rather than an in-memory index: the index lives on disk,
BM25 ranking is built in, and a query touches only the pages it needs, so
the running site stays at a few MB of RAM no matter how large the corpus
grows. It also needs no third-party packages.

Only open access records are stored, each with its licence and a link back
to the original article, and the chatbot always displays that attribution
next to anything it quotes.

Usage (from the project root):

    Windows:      .venv\\Scripts\\python.exe dist\\scripts\\build_chat_corpus.py
    macOS/Linux:  .venv/bin/python dist/scripts/build_chat_corpus.py

Articles are taken newest-first and every one that is stored must contain,
in its own full text, all of: "pseudogene", PCR (or "polymerase chain
reaction"), "primer", and at least one gene symbol. That check runs against
the retrieved article rather than the search index, because a term matching
in metadata does not mean the paper discusses it.

Options:
    --limit N     stop after N articles (default 20,000)
    --query "..." override the Europe PMC query
    --rebuild     discard an existing corpus instead of adding to it

The script is resumable: articles already stored are skipped, so if it is
interrupted (or you raise --limit later) just run it again.
"""

import argparse
import json
import re
import sqlite3
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ElementTree
from pathlib import Path

DIST_DIR = Path(__file__).resolve().parents[1]
DEFAULT_DB_PATH = DIST_DIR / "data" / "chat_corpus.sqlite3"

EPMC_REST = "https://www.ebi.ac.uk/europepmc/webservices/rest"

# Europe PMC narrows the field; the real gate is applied locally in
# `text_meets_requirements` below, because a term appearing in an abstract
# index is not the same as it appearing in the article you are about to
# store. Sorted newest first so the corpus grows backwards from today.
DEFAULT_QUERY = (
    '(pseudogene OR pseudogenes) '
    'AND (primer OR primers) '
    'AND (PCR OR "polymerase chain reaction") '
    'AND (OPEN_ACCESS:y AND IN_EPMC:y AND HAS_FT:y) '
    'sort_date:y'
)

# Every stored article must genuinely contain all of these in its full
# text: the topic, an amplification method, an oligo, and a named gene.
REQUIRED_PSEUDOGENE = re.compile(r"pseudogene", re.IGNORECASE)
REQUIRED_PCR = re.compile(r"\bPCR\b|polymerase chain reaction", re.IGNORECASE)
REQUIRED_PRIMER = re.compile(r"\bprimers?\b", re.IGNORECASE)

# An HGNC-style symbol: 2-6 leading capitals/digits, optionally suffixed.
# Deliberately strict, and screened against the false friends that a plain
# "all caps token" rule would otherwise wave through.
GENE_SYMBOL = re.compile(r"\b[A-Z][A-Z0-9]{1,5}[0-9][A-Z]?\b|\b(?:CFTR|NF1|GBA|STRC|TP53|BRCA1|BRCA2|MLH1|MSH2)\b")
GENE_SYMBOL_BLOCKLIST = {
    "PCR", "DNA", "RNA", "CDNA", "MRNA", "NGS", "SNP", "SNPS", "PDF", "HTML", "USA", "UK",
    "II", "III", "IV", "CO2", "H2O", "P2", "P1", "S1", "T1", "T2", "N1", "N2", "V1", "V2",
    "FIG", "FIGS", "TABLE", "ID", "IDS", "OR", "AND", "NOT", "ISBN", "DOI", "PMID", "PMC",
}


def find_gene_symbols(text):
    """Gene symbols mentioned in a document, minus common look-alikes."""
    found = set()
    for match in GENE_SYMBOL.findall(text):
        symbol = match if isinstance(match, str) else match[0]
        if symbol and symbol not in GENE_SYMBOL_BLOCKLIST:
            found.add(symbol)
    return found


def text_meets_requirements(text):
    """Enforce the corpus contract on the article's own full text.

    Returns (ok, reason). Checking the retrieved text rather than trusting
    the search index is the whole point: Europe PMC can match on metadata,
    supplementary files or a reference title, none of which mean the paper
    actually discusses primers for a named gene.
    """
    if not REQUIRED_PSEUDOGENE.search(text):
        return False, "no 'pseudogene'"
    if not REQUIRED_PCR.search(text):
        return False, "no PCR"
    if not REQUIRED_PRIMER.search(text):
        return False, "no primer"
    symbols = find_gene_symbols(text)
    if not symbols:
        return False, "no gene symbol"
    return True, ", ".join(sorted(symbols)[:3])


USER_AGENT = "hPHD-pseudogene-chatbot/1.0 (research use; Europe PMC REST client)"
REQUEST_PAUSE = 0.34          # polite spacing between calls, ~3 requests/second
CHUNK_TARGET = 1100           # characters per passage
CHUNK_OVERLAP = 150           # carried between neighbouring passages

# Reference lists, competing-interest notes and similar boilerplate add
# nothing a reader would ask about but do add plenty of retrievable noise.
SKIP_SECTIONS = re.compile(
    r"^(references?|bibliograph|acknowledg|competing interest|conflict of interest"
    r"|author contribution|funding|supplementary|abbreviation|ethics)",
    re.IGNORECASE,
)


def strip_namespaces(element):
    for node in element.iter():
        if isinstance(node.tag, str) and "}" in node.tag:
            node.tag = node.tag.split("}", 1)[1]
    return element


def request_json(url, attempts=4):
    for attempt in range(attempts):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(request, timeout=60) as response:
                return json.load(response)
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            if attempt == attempts - 1:
                raise
            wait = 2 ** attempt
            print(f"    retrying in {wait}s ({exc})", flush=True)
            time.sleep(wait)
    return None


def request_text(url, attempts=3):
    for attempt in range(attempts):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(request, timeout=90) as response:
                return response.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as exc:
            if exc.code in (403, 404):
                return None      # not actually available as open full text
            if attempt == attempts - 1:
                return None
            time.sleep(2 ** attempt)
        except (urllib.error.URLError, TimeoutError):
            if attempt == attempts - 1:
                return None
            time.sleep(2 ** attempt)
    return None


def search_articles(query, limit):
    """Yield Europe PMC metadata records, paging with cursorMark."""
    cursor = "*"
    seen = 0
    while seen < limit:
        parameters = urllib.parse.urlencode(
            {
                "query": query,
                "format": "json",
                "pageSize": min(100, limit - seen),
                "cursorMark": cursor,
                "resultType": "core",
            }
        )
        payload = request_json(f"{EPMC_REST}/search?{parameters}")
        results = payload.get("resultList", {}).get("result", [])
        if not results:
            return
        for record in results:
            yield record
            seen += 1
            if seen >= limit:
                return
        next_cursor = payload.get("nextCursorMark")
        if not next_cursor or next_cursor == cursor:
            return
        cursor = next_cursor
        time.sleep(REQUEST_PAUSE)


def extract_passages(xml_text):
    """Turn a JATS full-text document into (section, text) paragraphs."""
    try:
        root = strip_namespaces(ElementTree.fromstring(xml_text))
    except ElementTree.ParseError:
        return []

    passages = []

    abstract = root.find(".//abstract")
    if abstract is not None:
        text = " ".join(abstract.itertext())
        text = re.sub(r"\s+", " ", text).strip()
        if len(text) > 120:
            passages.append(("Abstract", text))

    body = root.find(".//body")
    if body is None:
        return passages

    def walk(section, heading):
        title_element = section.find("title")
        if title_element is not None:
            title_text = re.sub(r"\s+", " ", " ".join(title_element.itertext())).strip()
            if title_text:
                heading = title_text
        if SKIP_SECTIONS.match(heading or ""):
            return
        for paragraph in section.findall("p"):
            text = re.sub(r"\s+", " ", " ".join(paragraph.itertext())).strip()
            if len(text) > 160:
                passages.append((heading or "Body", text))
        for child in section.findall("sec"):
            walk(child, heading)

    for paragraph in body.findall("p"):
        text = re.sub(r"\s+", " ", " ".join(paragraph.itertext())).strip()
        if len(text) > 160:
            passages.append(("Body", text))
    for section in body.findall("sec"):
        walk(section, None)
    return passages


def chunk_passages(passages):
    """Merge/split paragraphs into retrievable passages of even size.

    Retrieval works best on chunks big enough to carry a complete claim but
    small enough that an answer can cite a specific one; overlapping the
    boundary keeps a sentence split across two chunks from becoming
    unfindable in both.
    """
    chunks = []
    for section, text in passages:
        if len(text) <= CHUNK_TARGET:
            chunks.append((section, text))
            continue
        start = 0
        while start < len(text):
            end = min(len(text), start + CHUNK_TARGET)
            if end < len(text):
                stop = text.rfind(". ", start + CHUNK_TARGET // 2, end)
                if stop != -1:
                    end = stop + 1
            piece = text[start:end].strip()
            if len(piece) > 120:
                chunks.append((section, piece))
            if end >= len(text):
                break
            start = max(start + 1, end - CHUNK_OVERLAP)
    return chunks


def open_corpus(path, rebuild=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    if rebuild and path.exists():
        path.unlink()
    connection = sqlite3.connect(path)
    connection.executescript(
        """
        PRAGMA journal_mode=WAL;
        CREATE TABLE IF NOT EXISTS articles (
            pmcid TEXT PRIMARY KEY,
            pmid TEXT, doi TEXT, title TEXT, journal TEXT, year TEXT,
            authors TEXT, license TEXT, url TEXT, harvested_at TEXT
        );
        CREATE TABLE IF NOT EXISTS chunks (
            id INTEGER PRIMARY KEY,
            pmcid TEXT NOT NULL REFERENCES articles(pmcid),
            section TEXT, ord INTEGER, text TEXT NOT NULL
        );
        CREATE INDEX IF NOT EXISTS chunks_by_article ON chunks(pmcid);
        CREATE VIRTUAL TABLE IF NOT EXISTS chunks_fts
            USING fts5(text, content='chunks', content_rowid='id', tokenize='porter unicode61');
        """
    )
    return connection


def store_article(connection, record, chunks):
    pmcid = record.get("pmcid")
    journal = (record.get("journalInfo") or {}).get("journal") or {}
    connection.execute(
        "INSERT OR REPLACE INTO articles(pmcid,pmid,doi,title,journal,year,authors,license,url,harvested_at)"
        " VALUES(?,?,?,?,?,?,?,?,?,datetime('now'))",
        (
            pmcid,
            record.get("pmid"),
            record.get("doi"),
            record.get("title"),
            journal.get("title"),
            str(record.get("pubYear") or ""),
            record.get("authorString"),
            record.get("license"),
            f"https://europepmc.org/article/PMC/{pmcid}",
        ),
    )
    connection.execute("DELETE FROM chunks WHERE pmcid = ?", (pmcid,))
    for order, (section, text) in enumerate(chunks):
        cursor = connection.execute(
            "INSERT INTO chunks(pmcid, section, ord, text) VALUES(?,?,?,?)",
            (pmcid, section, order, text),
        )
        connection.execute(
            "INSERT INTO chunks_fts(rowid, text) VALUES(?,?)", (cursor.lastrowid, text)
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=5000)
    parser.add_argument("--query", default=DEFAULT_QUERY)
    parser.add_argument("--db", default=str(DEFAULT_DB_PATH))
    parser.add_argument("--rebuild", action="store_true")
    arguments = parser.parse_args()

    database_path = Path(arguments.db)
    connection = open_corpus(database_path, arguments.rebuild)
    existing = {row[0] for row in connection.execute("SELECT pmcid FROM articles")}
    print(f"Corpus: {database_path}")
    print(f"Already stored: {len(existing):,} articles")
    print(f"Query: {arguments.query}\n")

    stored = skipped = failed = rejected = 0
    try:
        for record in search_articles(arguments.query, arguments.limit):
            pmcid = record.get("pmcid")
            if not pmcid or record.get("isOpenAccess") != "Y" or record.get("inEPMC") != "Y":
                skipped += 1
                continue
            if pmcid in existing:
                skipped += 1
                continue

            time.sleep(REQUEST_PAUSE)
            xml_text = request_text(f"{EPMC_REST}/{pmcid}/fullTextXML")
            if not xml_text:
                failed += 1
                continue

            passages = extract_passages(xml_text)
            plain = " ".join(text for _, text in passages)
            meets, reason = text_meets_requirements(plain)
            if not meets:
                rejected += 1
                continue

            chunks = chunk_passages(passages)
            if len(chunks) < 3:
                failed += 1
                continue

            store_article(connection, record, chunks)
            connection.commit()
            stored += 1
            existing.add(pmcid)
            title = (record.get("title") or "")[:52]
            print(f"[{stored:5d}] {pmcid}  {len(chunks):3d}p  {record.get('pubYear') or '????'}  "
                  f"genes: {reason:24s} {title}", flush=True)
    except KeyboardInterrupt:
        print("\nInterrupted - everything harvested so far is saved; re-run to continue.")

    total_articles = connection.execute("SELECT COUNT(*) FROM articles").fetchone()[0]
    total_chunks = connection.execute("SELECT COUNT(*) FROM chunks").fetchone()[0]
    connection.execute("INSERT INTO chunks_fts(chunks_fts) VALUES('optimize')")
    connection.commit()
    connection.close()

    size_mb = database_path.stat().st_size / 1e6
    print(
        f"\nDone. Added {stored:,} articles this run ({skipped:,} skipped, "
        f"{rejected:,} rejected for missing a required term, "
        f"{failed:,} without usable full text).\n"
        f"Corpus now holds {total_articles:,} articles / {total_chunks:,} passages "
        f"({size_mb:.1f} MB).\n"
        f"Restart the site and open /chat to use it."
    )


if __name__ == "__main__":
    sys.exit(main())
