"""Genome-wide check of hPHD primer candidates (pure logic, no I/O).

The designer proposes a few ranked candidates for each round. OligoScout runs
one GRCh38-wide virtual PCR over all of them; this module decides, per
candidate pair, which products are credible, whether the intended product is
there, and picks the best pair for each round.

Rules (also listed on the Protocol page):
* search rule: <= 3 mismatches per primer and <= 1 in the 3'-terminal 7 nt
  (OligoScout's Primer-BLAST-style sensitive rule);
* a product is *credible* when both binding sites melt within
  CREDIBLE_TM_DROP degrees of that primer's perfect-match Tm - weaker sites
  will not prime at the annealing temperature of a long-range PCR;
* a fast pre-screen (<= 1 mismatch, exact 3'-terminal 7 nt) counts each
  primer's genomic sites; more than SCREEN_SITE_LIMIT means it is derived from
  a repeat (Alu, L1 ...) and the pair is dropped before the full scan, which
  would otherwise enumerate millions of near-matches;
* the intended product is the one at the expected GRCh38 coordinates
  (+/- COORD_TOLERANCE bp).
"""

CREDIBLE_TM_DROP = 5.0
REPEAT_SITE_LIMIT = 500          # sites under the full search rule
SCREEN_SITE_LIMIT = 20           # pre-screen sites allowed before a primer counts as repeat-derived
SCREEN_RULE = {"max_mismatches": 1, "terminal_window": 7, "terminal_max": 0}
SCREEN_PRODUCT_RANGE = [50, 51]  # the pre-screen only counts sites; products are irrelevant
COORD_TOLERANCE = 3
VPCR_RULE = {"max_mismatches": 3, "terminal_window": 7, "terminal_max": 1}
VPCR_PRODUCT_RANGE = [50, 25000]


def oligo_ids(pair):
    return f"{pair['id']}F", f"{pair['id']}R"


def vpcr_oligos(pairs):
    oligos = []
    for pair in pairs:
        forward_id, reverse_id = oligo_ids(pair)
        oligos.append({"id": forward_id, "sequence": pair["forward"], "pair": pair["id"]})
        oligos.append({"id": reverse_id, "sequence": pair["reverse"], "pair": pair["id"]})
    return oligos


def repetitive_oligos(summary, limit=REPEAT_SITE_LIMIT):
    return {
        oligo_id for oligo_id, info in (summary.get("oligos") or {}).items()
        if int(info.get("sites", 0) or 0) > limit
    }


def _number(value, default=None):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def classify(pairs, vpcr, thermo, annotate=lambda chrom, start, end: []):
    """Per-pair verdicts.

    pairs:  [{"id", "forward", "reverse", "rank", "round", "expected": {"chrom","start","end"} | None}]
    vpcr:   OligoScout virtual PCR structured result ({"summary", "products"})
    thermo: {sequence: {"tm_c", "worst_severity", "flags"}} for every primer
    annotate(chrom, start, end) -> names of catalogued loci overlapping a product
    """
    summary = vpcr.get("summary") or {}
    repeats = repetitive_oligos(summary)
    complete = int(summary.get("products", 0) or 0) <= len(vpcr.get("products") or [])
    by_pair = {}
    for product in vpcr.get("products") or []:
        left, right = product.get("left_oligo", ""), product.get("right_oligo", "")
        by_pair.setdefault(left[:-1], []).append(product)
        if right[:-1] != left[:-1]:
            by_pair.setdefault(right[:-1], []).append(product)

    verdicts = {}
    for pair in pairs:
        forward_id, reverse_id = oligo_ids(pair)
        perfect_tm = {
            forward_id: _number((thermo.get(pair["forward"]) or {}).get("tm_c")),
            reverse_id: _number((thermo.get(pair["reverse"]) or {}).get("tm_c")),
        }
        sites = {oid: int(((summary.get("oligos") or {}).get(oid) or {}).get("sites", 0) or 0)
                 for oid in (forward_id, reverse_id)}
        intended, off_targets, weak = None, [], 0
        expected = pair.get("expected")
        for product in by_pair.get(pair["id"], []):
            start = int(product["start"]) + 1
            end = int(product["end_exclusive"])
            is_intended = bool(
                expected
                and product.get("record") == expected["chrom"]
                and abs(start - expected["start"]) <= COORD_TOLERANCE
                and abs(end - expected["end"]) <= COORD_TOLERANCE
                and product.get("left_oligo") != product.get("right_oligo")
            )
            credible = True
            for side in ("left", "right"):
                reference = perfect_tm.get(product.get(f"{side}_oligo"))
                site_tm = _number(product.get(f"tm_{side}_c"))
                if reference is not None and site_tm is not None and site_tm < reference - CREDIBLE_TM_DROP:
                    credible = False
            row = {
                "chrom": product.get("record"), "start": start, "end": end,
                "size": int(product.get("amplicon_length") or end - start + 1),
                "orientation": product.get("orientation"),
                "mismatches": f"{product.get('left_mismatches')}+{product.get('right_mismatches')}",
                "site_tm": f"{product.get('tm_left_c')}/{product.get('tm_right_c')}",
                "single_primer": product.get("left_oligo") == product.get("right_oligo"),
            }
            if is_intended:
                intended = row
            elif credible:
                row["overlaps"] = annotate(row["chrom"], row["start"], row["end"])
                off_targets.append(row)
            else:
                weak += 1
        off_targets.sort(key=lambda row: (row["chrom"], row["start"]))
        repetitive = sorted(oid for oid in (forward_id, reverse_id) if oid in repeats)
        verdicts[pair["id"]] = {
            "id": pair["id"], "round": pair.get("round"), "rank": pair.get("rank"),
            "intended": intended,
            "intended_expected": expected is not None,
            "off_targets": off_targets,
            "weak_products_ignored": weak,
            "sites": sites,
            "repetitive": bool(repetitive),
            "complete": complete or not repetitive,
            "clean": bool((intended or expected is None) and not off_targets and not repetitive),
        }
    return verdicts


QC_LABELS = {
    # OligoScout rule id -> label shown to hPHD users. Tm-window, salt-model and
    # bound-fraction rules (TH-01/02/03/05) follow OligoScout's default qPCR
    # profile, not a long-range PCR, so they are not shown.
    "TH-04": "3′-end stability",
    "DIM-01": "self-dimer",
    "DIM-02": "3′ self-dimer",
    "SS-01": "secondary structure",
    "SS-02": "hairpin",
    "SS-03": "3′ end unpaired",
    "SS-04": "secondary structure",
    "SS-05": "secondary structure",
}


def relevant_flags(flags):
    return [
        {"label": QC_LABELS[flag["id"]], "severity": flag.get("severity"), "value": flag.get("value")}
        for flag in flags or []
        if flag.get("id") in QC_LABELS and flag.get("severity") in ("WARN", "FAIL")
    ]


def _fallback_key(verdict):
    return (
        not verdict["repetitive"],
        verdict["intended"] is not None,
        -len(verdict["off_targets"]),
        -(verdict.get("rank") or 0),
    )


def _span(pair, verdict):
    found = verdict.get("intended")
    if found:
        return found["chrom"], found["start"], found["end"]
    expected = pair.get("expected")
    return (expected["chrom"], expected["start"], expected["end"]) if expected else None


def off_targets_inside(inner_verdict, outer_span):
    """Inner off-target products that fall inside the round 1 amplicon - the
    only ones that matter when round 2 runs on the round 1 product."""
    if not outer_span:
        return list(inner_verdict["off_targets"])
    chrom, start, end = outer_span
    return [o for o in inner_verdict["off_targets"] if o["chrom"] == chrom and o["start"] <= end and start <= o["end"]]


def select(pairs, verdicts, contains=lambda outer, inner: True):
    """Choose the nested assay.

    The outer pair must be clean genome-wide (it is the round that sees
    genomic DNA). The inner pair runs on the outer product, so it only has
    to give its intended product and no credible off-target *inside* the
    outer amplicon; its genome-wide off-targets elsewhere are reported but do
    not disqualify it. Inner rank (paralogue discrimination) wins ties.
    """
    inner_pairs = sorted((p for p in pairs if p.get("round") == "inner"), key=lambda p: p.get("rank", 0))
    outer_pairs = sorted((p for p in pairs if p.get("round") == "outer"), key=lambda p: p.get("rank", 0))

    def inner_usable(pair):
        verdict = verdicts[pair["id"]]
        return not verdict["repetitive"] and (verdict["intended"] is not None or not verdict["intended_expected"])

    for inner in (p for p in inner_pairs if inner_usable(p)):
        for outer in outer_pairs:
            if not verdicts[outer["id"]]["clean"] or not contains(outer, inner):
                continue
            if off_targets_inside(verdicts[inner["id"]], _span(outer, verdicts[outer["id"]])):
                continue
            return {"inner": inner, "inner_clean": True, "outer": outer, "outer_clean": True}

    usable = [p for p in inner_pairs if inner_usable(p)]
    inner = usable[0] if usable else (max(inner_pairs, key=lambda p: _fallback_key(verdicts[p["id"]])) if inner_pairs else None)
    candidates = [p for p in outer_pairs if inner is None or contains(p, inner)]
    outer = None
    for pair in candidates:
        if verdicts[pair["id"]]["clean"]:
            outer = pair
            break
    outer_clean = outer is not None
    if outer is None and candidates:
        outer = max(candidates, key=lambda p: _fallback_key(verdicts[p["id"]]))
    inner_clean = bool(
        inner and inner_usable(inner)
        and not off_targets_inside(verdicts[inner["id"]], _span(outer, verdicts[outer["id"]]) if outer else None)
    )
    return {"inner": inner, "inner_clean": inner_clean, "outer": outer, "outer_clean": outer_clean}
