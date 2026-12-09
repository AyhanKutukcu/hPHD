"""Benchmark B: genome-wide virtual PCR of published primer pairs and of hPHD's
own designs, under one rule set.

Two parts, each resumable (finished items are skipped on a re-run):

  designs    For every parent gene in data/parent_genes.jsonl, run the hPHD
             nested design exactly as the website does (same code path:
             compute_primer_design + genome_check_for_design) and record what
             the genome-wide check concludes.

  published  Every curated, published primer pair (data/primer_database.json)
             is run through OligoScout's GRCh38 virtual PCR with the same rule
             the website uses for its own designs:
               * pre-screen (<= 1 mismatch, exact 3'-terminal 7 nt): a primer
                 with more than SCREEN_SITE_LIMIT sites is repeat-derived;
               * full scan: <= 3 mismatches per primer, <= 1 in the 3'-terminal
                 7 nt, products 50-25,000 bp;
               * a product is credible when both sites melt within 5 C of the
                 primer's perfect-match Tm.
             Published papers rarely give product coordinates, so a credible
             product counts as ON TARGET when it overlaps the target gene
             (+/- TARGET_FLANK bp) and as OFF TARGET otherwise; off-target
             products are annotated with overlapping GENCODE pseudogenes and
             parent genes.

Outputs (data/benchmark_b/): designs.jsonl, published.jsonl, run.log and the
isolated genome-check cache used by this run (the website's cache is not
touched).

Run it on the server as a transient systemd unit, so it survives a dropped SSH
session and gets OligoScout's settings from /etc/hphd.env without printing
them (see the README section printed by --help):

  systemd-run --unit=hphd-benchmark-b --uid=hphd --gid=hphd \
      -p EnvironmentFile=/etc/hphd.env -p WorkingDirectory=/opt/hphd/dist \
      /opt/hphd/.venv-linux/bin/python scripts/benchmark_genome_wide.py --part all

  journalctl -u hphd-benchmark-b -f        # follow progress
"""

import argparse
import json
import sys
import time
import traceback
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE))

import app as hphd  # noqa: E402
import genome_check  # noqa: E402
import oligoscout_client  # noqa: E402

OUT = HERE / "data" / "benchmark_b"
TARGET_FLANK = 10_000        # bp either side of the target gene that still count as on target
BATCH_PAIRS = 10             # published pairs per virtual-PCR call
JOB_POLL_SECONDS = 5
JOB_MAX_SECONDS = 900        # give up on one OligoScout job after this
DESIGN_MAX_SECONDS = 1800    # give up on one gene's genome check after this
ACGT = set("ACGT")


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def log(message):
    line = f"{now()} {message}"
    print(line, flush=True)
    with (OUT / "run.log").open("a", encoding="utf-8") as handle:
        handle.write(line + "\n")


def done_keys(path, field):
    keys = set()
    if path.is_file():
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.strip():
                keys.add(json.loads(line)[field])
    return keys


def append(path, row):
    with path.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(row, ensure_ascii=False) + "\n")


# ---------------------------------------------------------------------------
# OligoScout helpers
# ---------------------------------------------------------------------------

def wait_for(status, result, job_id):
    started = time.time()
    while status == "running":
        if time.time() - started > JOB_MAX_SECONDS:
            raise TimeoutError(f"OligoScout job {job_id} still running after {JOB_MAX_SECONDS} s")
        time.sleep(JOB_POLL_SECONDS)
        status, result, _ = oligoscout_client.unwrap_job(oligoscout_client.job_status(job_id))
    return result


def vpcr(pairs, screen=False):
    result = oligoscout_client.call("oligoscout_virtual_pcr", {
        "genome": "grch38", "mode": "pairs",
        "oligos": genome_check.vpcr_oligos(pairs),
        "product_range": genome_check.SCREEN_PRODUCT_RANGE if screen else genome_check.VPCR_PRODUCT_RANGE,
        "wait_seconds": 60,
        **(genome_check.SCREEN_RULE if screen else genome_check.VPCR_RULE),
    }, timeout=120)
    return wait_for(*oligoscout_client.unwrap_job(result))


def thermo_for(sequences):
    table = {}
    sequences = sorted(set(sequences))
    for start in range(0, len(sequences), 50):
        result = oligoscout_client.call("oligoscout_thermo", {"sequences": sequences[start:start + 50]}, timeout=60)
        for item in result.get("results", []):
            table[item["sequence"]] = {"tm_c": item.get("tm_c")}
    return table


# ---------------------------------------------------------------------------
# Part 1: hPHD designs
# ---------------------------------------------------------------------------

def summarise_pair(pair):
    if not pair:
        return None
    verdict = pair.get("verdict") or {}
    intended = verdict.get("intended") or {}
    return {
        "id": pair.get("id"), "rank": pair.get("rank"), "clean": pair.get("clean"),
        "forward": pair.get("forward"), "reverse": pair.get("reverse"), "size": pair.get("size"),
        "intended_found": bool(verdict.get("intended")),
        "intended_size": intended.get("size"),
        "repetitive": verdict.get("repetitive"),
        "off_targets": [
            {k: o.get(k) for k in ("chrom", "start", "end", "size", "mismatches", "overlaps")}
            for o in verdict.get("off_targets") or []
        ],
        "off_targets_inside_outer": len(pair.get("off_targets_inside_outer") or []),
        "off_targets_elsewhere": pair.get("off_targets_elsewhere"),
    }


def run_designs(limit=None, genes=None):
    path = OUT / "designs.jsonl"
    finished = done_keys(path, "gene_id")
    parents = sorted(hphd.load_parent_catalog().values(), key=lambda record: record.get("gene_name") or "")
    if genes:
        wanted = {g.upper() for g in genes}
        parents = [p for p in parents if (p.get("gene_name") or "").upper() in wanted]
    todo = [p for p in parents if p["gene_id"] not in finished][: limit or None]
    log(f"designs: {len(parents)} parent genes, {len(finished)} already done, {len(todo)} to run")
    for number, parent in enumerate(todo, 1):
        gene_id, symbol = parent["gene_id"], parent.get("gene_name")
        row = {"gene_id": gene_id, "gene": symbol, "locus_length": parent.get("sequence_length"), "started": now()}
        started = time.time()
        try:
            _gene, _record, design = hphd.compute_primer_design(gene_id, {})
            if not design or design.get("error"):
                row.update(status="design_error", message=(design or {}).get("error"))
            else:
                closest = design.get("closest") or {}
                row.update(
                    weak_discrimination=design.get("weak_discrimination"),
                    closest=closest.get("gene_name"), closest_identity=closest.get("identity"),
                    closest_coverage=closest.get("coverage"), competing_loci=design.get("paralog_count"),
                    target=[design["target"]["locus_start"], design["target"]["locus_end"]],
                    outer_size=(design.get("outer") or {}).get("size"),
                    inner_size=(design.get("inner") or {}).get("size"),
                    tail_average=design.get("tail_average"),
                    target_rank=design.get("target_rank"),
                    relaxed_constraints=design.get("relaxed_constraints"),
                    canvas_source=(design.get("canvas") or {}).get("source"),
                    candidates=len(design.get("candidates") or []),
                )
                check, job = hphd.genome_check_for_design(design), None
                while check.get("status") == "running":
                    if time.time() - started > DESIGN_MAX_SECONDS:
                        check = {"status": "timeout"}
                        break
                    time.sleep(JOB_POLL_SECONDS)
                    job = check.get("job_id")
                    check = hphd.genome_check_for_design(design, job_id=job)
                row["status"] = check.get("status")
                if check.get("status") == "done":
                    row["outer"] = summarise_pair(check.get("outer"))
                    row["inner"] = summarise_pair(check.get("inner"))
                    row["candidate_verdicts"] = [
                        {"id": c["id"], "round": c["round"], "rank": c["rank"],
                         "clean": c["verdict"]["clean"], "repetitive": c["verdict"]["repetitive"],
                         "intended_found": bool(c["verdict"]["intended"]),
                         "off_targets": len(c["verdict"]["off_targets"])}
                        for c in check.get("candidates") or []
                    ]
                else:
                    row["message"] = check.get("message")
        except Exception as exc:  # one gene must not stop the run
            row.update(status="exception", message=f"{type(exc).__name__}: {exc}",
                       trace=traceback.format_exc(limit=3))
        row["seconds"] = round(time.time() - started, 1)
        append(path, row)
        outer, inner = row.get("outer") or {}, row.get("inner") or {}
        log(f"designs [{number}/{len(todo)}] {symbol}: {row['status']}"
            f" outer_clean={outer.get('clean')} inner_clean={inner.get('clean')}"
            f" weak={row.get('weak_discrimination')} ({row['seconds']} s)")


# ---------------------------------------------------------------------------
# Part 2: published pairs
# ---------------------------------------------------------------------------

def target_intervals(symbol):
    intervals = []
    for record in hphd.parent_genes_for_record(symbol):
        intervals.append((record["chromosome"], int(record["start_1based"]) - TARGET_FLANK,
                          int(record["end_1based"]) + TARGET_FLANK, record.get("gene_name")))
    return intervals


def on_target(product, intervals):
    return any(product["chrom"] == chrom and product["start"] <= end and start <= product["end"]
               for chrom, start, end, _name in intervals)


def published_pairs():
    database = json.loads((HERE / "data" / "primer_database.json").read_text(encoding="utf-8"))
    pairs = []
    for gene in database["genes"]:
        for index, primer in enumerate(gene["primers"]):
            pairs.append({
                "key": f"{gene['gene']}|{index}|{primer['name']}",
                "gene": gene["gene"], "name": primer["name"],
                "forward": "".join(primer["forward"].split()).upper(),
                "reverse": "".join(primer["reverse"].split()).upper(),
                "pmid": ";".join(r.get("label", "") for r in primer.get("references") or []),
            })
    return pairs


def categorise(row):
    if row["status"] != "ok":
        return row["status"]
    if row["repetitive"]:
        return "repeat-derived primer"
    on, off = row["on_target_products"], row["off_target_products"]
    if on and not off:
        return "single target product" if len(on) == 1 else "several target-locus products"
    if on and off:
        return "target + off-target product(s)"
    if off:
        return "off-target product(s) only"
    return "no genomic product"


def scan_batch(batch, thermo):
    """Full scan; splits the batch when OligoScout truncates the product list."""
    result = vpcr(batch)
    summary = result.get("summary") or {}
    truncated = int(summary.get("products", 0) or 0) > len(result.get("products") or [])
    if truncated and len(batch) > 1:
        middle = len(batch) // 2
        return {**scan_batch(batch[:middle], thermo), **scan_batch(batch[middle:], thermo)}
    verdicts = genome_check.classify(batch, result, thermo, annotate=hphd.catalog_overlaps)
    for pair in batch:
        verdicts[pair["id"]]["truncated"] = truncated
    return verdicts


def agent_pairs(input_path):
    """Candidate pairs exported by the literature agent (`python ajan.py disa_aktar`):
    one row per pair, with the target gene's GRCh38 interval, because these genes
    are not in the hPHD parent-gene catalogue."""
    import csv
    pairs = []
    with open(input_path, encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            pairs.append({
                "key": row["key"], "gene": row["gene"], "name": row.get("tier", ""),
                "forward": "".join(row["forward"].split()).upper(),
                "reverse": "".join(row["reverse"].split()).upper(),
                "pmid": row.get("pmid", ""),
                "interval": (row["chrom"], int(row["gene_start"]) - TARGET_FLANK,
                             int(row["gene_end"]) + TARGET_FLANK, row["gene"]),
            })
    return pairs


def run_published(limit=None, genes=None, input_path=None):
    """Published catalogue pairs, or (with input_path) the literature agent's candidates."""
    path = OUT / ("agent.jsonl" if input_path else "published.jsonl")
    finished = done_keys(path, "key")
    pairs = agent_pairs(input_path) if input_path else published_pairs()
    if genes:
        wanted = {g.upper() for g in genes}
        pairs = [p for p in pairs if p["gene"].upper() in wanted]
    todo = [p for p in pairs if p["key"] not in finished][: limit or None]
    log(f"published: {len(pairs)} pairs, {len(finished)} already done, {len(todo)} to run")

    for start in range(0, len(todo), BATCH_PAIRS):
        chunk = todo[start:start + BATCH_PAIRS]
        rows, runnable = {}, []
        for number, pair in enumerate(chunk):
            row = {key: pair[key] for key in ("key", "gene", "name", "forward", "reverse", "pmid")}
            row.update(status="ok", repetitive=False, on_target_products=[], off_target_products=[],
                       weak_products_ignored=0,
                       intervals=[list(pair["interval"])] if pair.get("interval") else
                       [list(i) for i in target_intervals(pair["gene"])])
            rows[pair["key"]] = row
            if not (set(pair["forward"]) <= ACGT and set(pair["reverse"]) <= ACGT):
                row["status"] = "degenerate or non-ACGT primer (not evaluated)"
            elif not row["intervals"]:
                row["status"] = "target gene not in parent catalogue (not evaluated)"
            else:
                runnable.append({"id": f"P{number}", "key": pair["key"], "forward": pair["forward"],
                                 "reverse": pair["reverse"], "round": "published", "rank": 1, "expected": None})
        try:
            if runnable:
                thermo = thermo_for([s for p in runnable for s in (p["forward"], p["reverse"])])
                screen = vpcr(runnable, screen=True)
                repeats = genome_check.repetitive_oligos(screen.get("summary") or {}, genome_check.SCREEN_SITE_LIMIT)
                scan = []
                for pair in runnable:
                    row = rows[pair["key"]]
                    row["tm"] = [(thermo.get(pair["forward"]) or {}).get("tm_c"),
                                 (thermo.get(pair["reverse"]) or {}).get("tm_c")]
                    if set(genome_check.oligo_ids(pair)) & repeats:
                        row["repetitive"] = True
                    else:
                        scan.append(pair)
                verdicts = scan_batch(scan, thermo) if scan else {}
                for pair in scan:
                    row, verdict = rows[pair["key"]], verdicts[pair["id"]]
                    row["repetitive"] = verdict["repetitive"]
                    row["truncated"] = verdict.get("truncated", False)
                    row["weak_products_ignored"] = verdict["weak_products_ignored"]
                    row["sites"] = list(verdict["sites"].values())
                    intervals = [tuple(i) for i in row["intervals"]]
                    for product in verdict["off_targets"]:  # all credible products (no expected coords)
                        slim = {k: product.get(k) for k in ("chrom", "start", "end", "size", "mismatches", "overlaps", "single_primer")}
                        (row["on_target_products"] if on_target(product, intervals) else row["off_target_products"]).append(slim)
        except Exception as exc:
            for pair in runnable:
                rows[pair["key"]].update(status="error", message=f"{type(exc).__name__}: {exc}")
        for row in rows.values():
            row["category"] = categorise(row)
            row["off_target_homologue"] = any(product.get("overlaps") for product in row["off_target_products"])
            row["checked"] = now()
            append(path, row)
        log(f"published {min(start + BATCH_PAIRS, len(todo))}/{len(todo)}: "
            + ", ".join(f"{r['name']}={r['category']}" for r in rows.values())[:400])


def main():
    parser = argparse.ArgumentParser(description="Benchmark B: genome-wide virtual PCR (see module docstring).")
    parser.add_argument("--part", choices=["designs", "published", "agent", "all"], default="all")
    parser.add_argument("--input", help="for --part agent: the TSV exported by the literature agent")
    parser.add_argument("--limit", type=int, help="run at most this many items per part (for a trial)")
    parser.add_argument("--genes", nargs="*", help="restrict to these gene symbols")
    args = parser.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    # Isolated cache and a longer time limit: the website's own cache and its
    # 5-minute limit stay untouched.
    hphd.GENOME_CHECK_DIR = OUT / "genome_checks"
    hphd.GENOME_CHECK_MAX_SECONDS = DESIGN_MAX_SECONDS
    if not oligoscout_client.configured():
        sys.exit("OLIGOSCOUT_URL is not set: run with EnvironmentFile=/etc/hphd.env (see --help).")
    log(f"benchmark B start: part={args.part} limit={args.limit} genes={args.genes} "
        f"rule={genome_check.VPCR_RULE} range={genome_check.VPCR_PRODUCT_RANGE} flank={TARGET_FLANK}")
    if args.part in ("designs", "all"):
        run_designs(args.limit, args.genes)
    if args.part in ("published", "all"):
        run_published(args.limit, args.genes)
    if args.part == "agent":
        if not args.input:
            sys.exit("--part agent needs --input <TSV from ajan.py disa_aktar>")
        run_published(args.limit, args.genes, input_path=args.input)
    log("benchmark B finished")


if __name__ == "__main__":
    main()
