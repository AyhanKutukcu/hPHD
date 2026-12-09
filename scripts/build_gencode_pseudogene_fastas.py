#!/usr/bin/env python3
"""Build one locus FASTA per GENCODE pseudogene.

The default biotype set mirrors the pseudogene total reported for the GENCODE
Human Release 50 main-chromosome GTF (14,702 genes).  RNA pseudogenes such as
``rRNA_pseudogene`` are intentionally not part of that published total.

Each output FASTA is named with its versioned Ensembl gene id so it remains
compatible with the website's existing ``/homology/gene/<ENSG...>`` routes.
The FASTA header and TSV/JSONL catalog also contain the gene symbol, locus,
Ensembl transcript ids, and RefSeq NM/NR accessions.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import shutil
import sys
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, TextIO


# This set reproduces the 14,702 pseudogenes reported for GENCODE v50 CHR:
# 10,634 processed + 3,535 unprocessed + 296 unitary + 237 IG/TR.
GENCODE_PSEUDOGENE_BIOTYPES = frozenset(
    {
        "processed_pseudogene",
        "transcribed_processed_pseudogene",
        "translated_processed_pseudogene",
        "unprocessed_pseudogene",
        "transcribed_unprocessed_pseudogene",
        "translated_unprocessed_pseudogene",
        "unitary_pseudogene",
        "transcribed_unitary_pseudogene",
        "polymorphic_pseudogene",
        "IG_C_pseudogene",
        "IG_J_pseudogene",
        "IG_pseudogene",
        "IG_V_pseudogene",
        "TR_C_pseudogene",
        "TR_J_pseudogene",
        "TR_pseudogene",
        "TR_V_pseudogene",
    }
)

RNA_PSEUDOGENE_BIOTYPES = frozenset({"rRNA_pseudogene"})

# Primary chromosome accessions used by the NCBI GRCh38.p14 genomic FASTA
# (GCF_000001405.40).  This lets the GENCODE CHR GTF (chr1, chr2, ...) work
# directly with the user's NCBI-style FASTA (NC_000001.11, NC_000002.12, ...).
GRCH38_PRIMARY_ACCESSIONS = {
    "1": "NC_000001.11",
    "2": "NC_000002.12",
    "3": "NC_000003.12",
    "4": "NC_000004.12",
    "5": "NC_000005.10",
    "6": "NC_000006.12",
    "7": "NC_000007.14",
    "8": "NC_000008.11",
    "9": "NC_000009.12",
    "10": "NC_000010.11",
    "11": "NC_000011.10",
    "12": "NC_000012.12",
    "13": "NC_000013.11",
    "14": "NC_000014.9",
    "15": "NC_000015.10",
    "16": "NC_000016.10",
    "17": "NC_000017.11",
    "18": "NC_000018.10",
    "19": "NC_000019.10",
    "20": "NC_000020.11",
    "21": "NC_000021.9",
    "22": "NC_000022.11",
    "X": "NC_000023.11",
    "Y": "NC_000024.10",
    "M": "NC_012920.1",
    "MT": "NC_012920.1",
}

ATTRIBUTE_RE = re.compile(r"(?:^|;\s*)([^\s;]+)\s+\"([^\"]*)\"")
GENCODE_VERSION_RE = re.compile(r"gencode\.v(\d+)", re.IGNORECASE)
ENSEMBL_TRANSCRIPT_RE = re.compile(r"^ENST\d+(?:\.\d+)?(?:_PAR_Y)?$")
REFSEQ_RNA_RE = re.compile(r"^(N[MR]_\d+(?:\.\d+)?)$")
SAFE_HEADER_RE = re.compile(r"[^A-Za-z0-9_.:,()+\-/]")


@dataclass
class GeneRecord:
    gene_id: str
    gene_name: str
    gene_type: str
    chromosome: str
    start: int
    end: int
    strand: str
    transcripts: set[str] = field(default_factory=set)
    refseq_nm: set[str] = field(default_factory=set)
    refseq_nr: set[str] = field(default_factory=set)

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True)
class FastaIndexEntry:
    name: str
    length: int
    offset: int
    line_bases: int
    line_width: int


def open_text(path: Path) -> TextIO:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def parse_attributes(raw: str) -> dict[str, str]:
    """Parse the quoted key/value attributes in GENCODE GTF column 9."""
    return {key: value for key, value in ATTRIBUTE_RE.findall(raw)}


def natural_chromosome_key(chromosome: str) -> tuple[int, int | str]:
    value = chromosome.removeprefix("chr")
    if value.isdigit():
        return (0, int(value))
    order = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    if value in order:
        return (0, order[value])
    return (1, value)


def parse_gtf(
    gtf_path: Path,
    biotypes: frozenset[str] = GENCODE_PSEUDOGENE_BIOTYPES,
) -> tuple[list[GeneRecord], Counter[str]]:
    """Read gene loci and their ENST transcript ids from a GENCODE GTF."""
    genes: dict[str, GeneRecord] = {}
    transcripts_by_gene: dict[str, set[str]] = defaultdict(set)
    all_gene_biotypes: Counter[str] = Counter()

    with open_text(gtf_path) as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            if not raw_line or raw_line.startswith("#"):
                continue
            columns = raw_line.rstrip("\n").split("\t")
            if len(columns) != 9:
                raise ValueError(f"Invalid GTF line {line_number}: expected 9 tab-separated columns")

            chromosome, _source, feature, start, end, _score, strand, _frame, raw_attributes = columns
            if feature not in {"gene", "transcript"}:
                continue

            attributes = parse_attributes(raw_attributes)
            gene_id = attributes.get("gene_id", "")
            gene_type = attributes.get("gene_type", attributes.get("gene_biotype", ""))
            if not gene_id:
                raise ValueError(f"Missing gene_id on GTF line {line_number}")

            if feature == "gene":
                all_gene_biotypes[gene_type] += 1
                if gene_type not in biotypes:
                    continue
                gene_name = attributes.get("gene_name") or gene_id.split(".", 1)[0]
                genes[gene_id] = GeneRecord(
                    gene_id=gene_id,
                    gene_name=gene_name,
                    gene_type=gene_type,
                    chromosome=chromosome,
                    start=int(start),
                    end=int(end),
                    strand=strand,
                )
                continue

            transcript_id = attributes.get("transcript_id", "")
            if transcript_id:
                transcripts_by_gene[gene_id].add(transcript_id)

    for gene_id, gene in genes.items():
        gene.transcripts.update(transcripts_by_gene.get(gene_id, ()))

    ordered = sorted(
        genes.values(),
        key=lambda gene: (natural_chromosome_key(gene.chromosome), gene.start, gene.end, gene.gene_id),
    )
    return ordered, all_gene_biotypes


def parse_refseq_map(path: Path | None) -> dict[str, dict[str, set[str]]]:
    """Parse GENCODE metadata.RefSeq (ENST, RefSeq RNA, RefSeq protein)."""
    mapping: dict[str, dict[str, set[str]]] = defaultdict(lambda: {"NM": set(), "NR": set()})
    if path is None:
        return mapping

    with open_text(path) as handle:
        for raw_line in handle:
            if not raw_line.strip() or raw_line.startswith("#"):
                continue
            fields = raw_line.rstrip("\n").split("\t")
            if not fields or not ENSEMBL_TRANSCRIPT_RE.fullmatch(fields[0]):
                continue
            transcript_id = fields[0]
            for field_value in fields[1:]:
                match = REFSEQ_RNA_RE.fullmatch(field_value.strip())
                if not match:
                    continue
                accession = match.group(1)
                mapping[transcript_id][accession[:2]].add(accession)
    return mapping


def attach_refseq_accessions(
    genes: Iterable[GeneRecord],
    refseq_map: dict[str, dict[str, set[str]]],
) -> None:
    for gene in genes:
        for transcript_id in gene.transcripts:
            mapped = refseq_map.get(transcript_id)
            if not mapped:
                continue
            gene.refseq_nm.update(mapped["NM"])
            gene.refseq_nr.update(mapped["NR"])


def detect_gencode_version(path: Path | None) -> str | None:
    if path is None:
        return None
    match = GENCODE_VERSION_RE.search(path.name)
    return match.group(1) if match else None


def validate_matching_releases(gtf_path: Path, refseq_path: Path | None) -> str | None:
    gtf_version = detect_gencode_version(gtf_path)
    refseq_version = detect_gencode_version(refseq_path)
    if gtf_version and refseq_version and gtf_version != refseq_version:
        raise ValueError(
            f"GENCODE release mismatch: GTF is v{gtf_version}, RefSeq metadata is v{refseq_version}."
        )
    return gtf_version or refseq_version


def resolve_contig(chromosome: str, references: set[str]) -> str:
    candidates = [chromosome]
    normalized = chromosome.removeprefix("chr")
    if chromosome.startswith("chr"):
        candidates.append(normalized)
    else:
        candidates.append(f"chr{chromosome}")

    ncbi_accession = GRCH38_PRIMARY_ACCESSIONS.get(normalized)
    if ncbi_accession:
        candidates.append(ncbi_accession)

    if chromosome in {"M", "MT", "chrM", "chrMT"}:
        candidates.extend(["M", "MT", "chrM", "chrMT"])

    for candidate in candidates:
        if candidate in references:
            return candidate
    raise KeyError(
        f"GTF contig {chromosome!r} is absent from the genome FASTA. "
        "Use matching GRCh38/GENCODE files or harmonize chromosome names."
    )


def reverse_complement(sequence: str) -> str:
    table = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn", "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")
    return sequence.translate(table)[::-1]


def wrap_sequence(sequence: str, width: int = 60) -> str:
    return "\n".join(sequence[index : index + width] for index in range(0, len(sequence), width))


def header_value(value: str) -> str:
    return SAFE_HEADER_RE.sub("_", value.strip()) or "-"


def build_fasta_header(gene: GeneRecord, orientation: str) -> str:
    enst = ",".join(sorted(gene.transcripts)) or "-"
    refseq_nm = ",".join(sorted(gene.refseq_nm)) or "-"
    refseq_nr = ",".join(sorted(gene.refseq_nr)) or "-"
    fields = [
        gene.gene_id,
        f"gene_name={header_value(gene.gene_name)}",
        f"gene_type={gene.gene_type}",
        f"location={gene.chromosome}:{gene.start}-{gene.end}({gene.strand})",
        f"orientation={orientation}",
        f"ENST={enst}",
        f"RefSeq_NM={refseq_nm}",
        f"RefSeq_NR={refseq_nr}",
    ]
    return "|".join(fields)


def build_fasta_index(genome_path: Path, index_path: Path) -> None:
    """Create a standard .fai index for a plain, consistently wrapped FASTA."""
    entries: list[FastaIndexEntry] = []
    current_name: str | None = None
    sequence_length = 0
    sequence_offset = 0
    line_bases = 0
    line_width = 0
    short_line_seen = False

    def finish_record() -> None:
        if current_name is None:
            return
        if not line_bases:
            raise ValueError(f"FASTA record {current_name!r} has no sequence")
        entries.append(
            FastaIndexEntry(
                name=current_name,
                length=sequence_length,
                offset=sequence_offset,
                line_bases=line_bases,
                line_width=line_width,
            )
        )

    with genome_path.open("rb") as handle:
        while True:
            line_start = handle.tell()
            raw_line = handle.readline()
            if not raw_line:
                finish_record()
                break

            if raw_line.startswith(b">"):
                finish_record()
                header_name = raw_line[1:].strip().split(maxsplit=1)[0]
                if not header_name:
                    raise ValueError(f"Empty FASTA header at byte {line_start}")
                current_name = header_name.decode("utf-8", errors="replace")
                sequence_length = 0
                sequence_offset = 0
                line_bases = 0
                line_width = 0
                short_line_seen = False
                continue

            if current_name is None:
                raise ValueError("Genome FASTA must begin with a >header line")
            sequence_line = raw_line.rstrip(b"\r\n")
            if not sequence_line:
                raise ValueError(f"Blank sequence line is not supported in FASTA record {current_name!r}")

            if not line_bases:
                sequence_offset = line_start
                line_bases = len(sequence_line)
                line_width = len(raw_line)
            else:
                if short_line_seen:
                    raise ValueError(
                        f"Inconsistent FASTA wrapping in {current_name!r}: sequence continues after a short line"
                    )
                if len(sequence_line) > line_bases:
                    raise ValueError(f"Inconsistent FASTA line length in record {current_name!r}")
                if len(sequence_line) < line_bases or len(raw_line) != line_width:
                    short_line_seen = True
            sequence_length += len(sequence_line)

    index_path.parent.mkdir(parents=True, exist_ok=True)
    index_text = "".join(
        f"{entry.name}\t{entry.length}\t{entry.offset}\t{entry.line_bases}\t{entry.line_width}\n"
        for entry in entries
    )
    index_path.write_text(index_text, encoding="utf-8", newline="\n")


class IndexedFasta:
    """Small dependency-free reader for uncompressed FASTA + standard .fai."""

    def __init__(self, genome_path: Path):
        self.genome_path = genome_path
        self.index_path = Path(f"{genome_path}.fai")
        if not self.index_path.is_file():
            print(f"Creating FASTA index: {self.index_path}")
            build_fasta_index(self.genome_path, self.index_path)
        self._entries = self._read_index()
        self.references = tuple(self._entries)
        self._handle = self.genome_path.open("rb")

    def _read_index(self) -> dict[str, FastaIndexEntry]:
        entries: dict[str, FastaIndexEntry] = {}
        with self.index_path.open("r", encoding="utf-8") as handle:
            for line_number, raw_line in enumerate(handle, start=1):
                if not raw_line.strip():
                    continue
                fields = raw_line.rstrip("\n").split("\t")
                if len(fields) < 5:
                    raise ValueError(f"Invalid FASTA index line {line_number}: {self.index_path}")
                name = fields[0]
                entries[name] = FastaIndexEntry(
                    name=name,
                    length=int(fields[1]),
                    offset=int(fields[2]),
                    line_bases=int(fields[3]),
                    line_width=int(fields[4]),
                )
        if not entries:
            raise ValueError(f"FASTA index has no records: {self.index_path}")
        return entries

    def fetch(self, reference: str, start: int, end: int) -> str:
        entry = self._entries.get(reference)
        if entry is None:
            raise KeyError(f"Unknown FASTA reference: {reference}")
        if start < 0 or end < start or end > entry.length:
            raise ValueError(f"Invalid interval for {reference}: {start}-{end} (length {entry.length})")
        if start == end:
            return ""

        first_byte = entry.offset + (start // entry.line_bases) * entry.line_width + (start % entry.line_bases)
        last_position = end - 1
        last_byte = (
            entry.offset
            + (last_position // entry.line_bases) * entry.line_width
            + (last_position % entry.line_bases)
            + 1
        )
        self._handle.seek(first_byte)
        raw_sequence = self._handle.read(last_byte - first_byte).replace(b"\n", b"").replace(b"\r", b"")
        if len(raw_sequence) != end - start:
            raise ValueError(
                f"FASTA index/read mismatch for {reference}:{start}-{end}; rebuild {self.index_path.name}"
            )
        return raw_sequence.decode("ascii").upper()

    def close(self) -> None:
        self._handle.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback) -> None:
        self.close()


def open_indexed_genome(genome_path: Path) -> IndexedFasta:
    if genome_path.suffix.lower() == ".gz":
        raise ValueError(
            "The genome is an ordinary .gz file. Decompress it to .fa first; "
            "random-access extraction needs an uncompressed FASTA."
        )
    return IndexedFasta(genome_path)


def ensure_empty_or_replaceable(output_dir: Path, replace_output: bool) -> None:
    if not output_dir.exists():
        return
    if not output_dir.is_dir():
        raise ValueError(f"Output path exists and is not a directory: {output_dir}")
    if any(output_dir.iterdir()) and not replace_output:
        raise FileExistsError(
            f"Output directory is not empty: {output_dir}. Choose a new folder or use --replace-output."
        )


def commit_staging_directory(staging_dir: Path, output_dir: Path, replace_output: bool) -> Path | None:
    backup_path = None
    if output_dir.exists():
        if any(output_dir.iterdir()):
            if not replace_output:
                raise FileExistsError(f"Output directory is not empty: {output_dir}")
            timestamp = datetime.now().strftime("%Y%m%d-%H%M%S")
            backup_path = output_dir.with_name(f"{output_dir.name}.backup-{timestamp}")
            if backup_path.exists():
                raise FileExistsError(f"Backup path already exists: {backup_path}")
            output_dir.rename(backup_path)
        else:
            output_dir.rmdir()
    staging_dir.rename(output_dir)
    return backup_path


def write_catalogs(
    genes: list[GeneRecord],
    manifest_path: Path,
    catalog_jsonl_path: Path,
) -> None:
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    catalog_jsonl_path.parent.mkdir(parents=True, exist_ok=True)
    columns = [
        "gene_id",
        "gene_name",
        "gene_type",
        "chromosome",
        "start_1based",
        "end_1based",
        "strand",
        "sequence_length",
        "ensembl_transcripts",
        "refseq_nm",
        "refseq_nr",
        "fasta_file",
    ]
    with manifest_path.open("w", encoding="utf-8", newline="") as manifest_handle, catalog_jsonl_path.open(
        "w", encoding="utf-8", newline="\n"
    ) as jsonl_handle:
        writer = csv.DictWriter(manifest_handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for gene in genes:
            record = {
                "gene_id": gene.gene_id,
                "gene_name": gene.gene_name,
                "gene_type": gene.gene_type,
                "chromosome": gene.chromosome,
                "start_1based": gene.start,
                "end_1based": gene.end,
                "strand": gene.strand,
                "sequence_length": gene.length,
                "ensembl_transcripts": sorted(gene.transcripts),
                "refseq_nm": sorted(gene.refseq_nm),
                "refseq_nr": sorted(gene.refseq_nr),
                "fasta_file": f"{gene.gene_id}.fasta",
            }
            writer.writerow(
                {
                    **record,
                    "ensembl_transcripts": ",".join(record["ensembl_transcripts"]),
                    "refseq_nm": ",".join(record["refseq_nm"]),
                    "refseq_nr": ",".join(record["refseq_nr"]),
                }
            )
            jsonl_handle.write(json.dumps(record, ensure_ascii=False, separators=(",", ":")) + "\n")


def write_build_report(
    report_path: Path,
    *,
    args: argparse.Namespace,
    genes: list[GeneRecord],
    release: str | None,
    backup_path: Path | None,
) -> None:
    counts = Counter(gene.gene_type for gene in genes)
    report = {
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "gencode_release": release,
        "gtf": str(args.gtf.resolve()),
        "refseq_map": str(args.refseq_map.resolve()) if args.refseq_map else None,
        "genome": str(args.genome.resolve()),
        "output_dir": str(args.output_dir.resolve()),
        "orientation": args.orientation,
        "gene_count": len(genes),
        "total_bases": sum(gene.length for gene in genes),
        "genes_with_ensembl_transcript": sum(bool(gene.transcripts) for gene in genes),
        "genes_with_refseq_nm": sum(bool(gene.refseq_nm) for gene in genes),
        "genes_with_refseq_nr": sum(bool(gene.refseq_nr) for gene in genes),
        "biotype_counts": dict(sorted(counts.items())),
        "backup_dir": str(backup_path.resolve()) if backup_path else None,
    }
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def validate_inputs(args: argparse.Namespace) -> None:
    for label, path in (("GTF", args.gtf), ("genome", args.genome)):
        if not path.is_file():
            raise FileNotFoundError(f"{label} file not found: {path}")
    if args.refseq_map is not None and not args.refseq_map.is_file():
        raise FileNotFoundError(f"RefSeq metadata file not found: {args.refseq_map}")
    if args.expected_count < 0:
        raise ValueError("--expected-count cannot be negative")


def build_dataset(args: argparse.Namespace) -> None:
    validate_inputs(args)
    release = validate_matching_releases(args.gtf, args.refseq_map)
    biotypes = set(GENCODE_PSEUDOGENE_BIOTYPES)
    if args.include_rna_pseudogenes:
        biotypes.update(RNA_PSEUDOGENE_BIOTYPES)

    genes, all_gene_biotypes = parse_gtf(args.gtf, frozenset(biotypes))
    refseq_map = parse_refseq_map(args.refseq_map)
    attach_refseq_accessions(genes, refseq_map)

    if args.expected_count and len(genes) != args.expected_count and not args.allow_count_mismatch:
        selected_counts = Counter(gene.gene_type for gene in genes)
        raise ValueError(
            f"Selected {len(genes):,} pseudogenes, expected {args.expected_count:,}. "
            "For exactly 14,702 use GENCODE v50 comprehensive CHR annotation. "
            f"Selected biotypes: {dict(sorted(selected_counts.items()))}"
        )

    print(f"GENCODE release: {release or 'not detectable from filenames'}")
    print(f"Selected pseudogene loci: {len(genes):,}")
    print(f"Genes with ENST: {sum(bool(gene.transcripts) for gene in genes):,}")
    print(f"Genes with RefSeq NM: {sum(bool(gene.refseq_nm) for gene in genes):,}")
    print(f"Genes with RefSeq NR: {sum(bool(gene.refseq_nr) for gene in genes):,}")
    print(f"Total locus sequence: {sum(gene.length for gene in genes):,} nt")

    if args.dry_run:
        available_pseudogene_types = {
            biotype: count for biotype, count in sorted(all_gene_biotypes.items()) if "pseudogene" in biotype
        }
        print("Dry run complete; no files were written.")
        print("Pseudogene-like biotypes in GTF:")
        print(json.dumps(available_pseudogene_types, indent=2))
        return

    ensure_empty_or_replaceable(args.output_dir, args.replace_output)
    args.output_dir.parent.mkdir(parents=True, exist_ok=True)
    staging_dir = Path(tempfile.mkdtemp(prefix=f".{args.output_dir.name}.staging-", dir=args.output_dir.parent))
    combined_temp = args.combined_fasta.with_name(f".{args.combined_fasta.name}.tmp")
    combined_temp.parent.mkdir(parents=True, exist_ok=True)
    backup_path = None

    try:
        with open_indexed_genome(args.genome) as genome, combined_temp.open(
            "w", encoding="utf-8", newline="\n"
        ) as combined_handle:
            references = set(genome.references)
            for index, gene in enumerate(genes, start=1):
                contig = resolve_contig(gene.chromosome, references)
                sequence = genome.fetch(contig, gene.start - 1, gene.end).upper()
                if len(sequence) != gene.length:
                    raise ValueError(
                        f"Unexpected sequence length for {gene.gene_id}: got {len(sequence)}, expected {gene.length}"
                    )
                if args.orientation == "gene" and gene.strand == "-":
                    sequence = reverse_complement(sequence)

                header = build_fasta_header(gene, args.orientation)
                fasta_text = f">{header}\n{wrap_sequence(sequence, args.line_width)}\n"
                (staging_dir / f"{gene.gene_id}.fasta").write_text(fasta_text, encoding="utf-8", newline="\n")
                combined_handle.write(fasta_text)

                if index % 500 == 0 or index == len(genes):
                    print(f"Extracted {index:,}/{len(genes):,} loci")

        backup_path = commit_staging_directory(staging_dir, args.output_dir, args.replace_output)
        args.combined_fasta.parent.mkdir(parents=True, exist_ok=True)
        combined_temp.replace(args.combined_fasta)
        write_catalogs(genes, args.manifest, args.catalog_jsonl)
        write_build_report(
            args.report,
            args=args,
            genes=genes,
            release=release,
            backup_path=backup_path,
        )
    except Exception:
        if staging_dir.exists():
            shutil.rmtree(staging_dir)
        if combined_temp.exists():
            combined_temp.unlink()
        raise

    print(f"Per-gene FASTAs: {args.output_dir}")
    print(f"Combined FASTA: {args.combined_fasta}")
    print(f"TSV manifest: {args.manifest}")
    print(f"JSONL catalog: {args.catalog_jsonl}")
    print(f"Build report: {args.report}")
    if backup_path:
        print(f"Previous output preserved at: {backup_path}")


def build_parser() -> argparse.ArgumentParser:
    dist_dir = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(
        description="Extract one genomic-locus FASTA per GENCODE pseudogene.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--genome", required=True, type=Path, help="Uncompressed indexed hg38/GRCh38 FASTA")
    parser.add_argument("--gtf", required=True, type=Path, help="GENCODE comprehensive CHR GTF (.gtf or .gtf.gz)")
    parser.add_argument(
        "--refseq-map",
        type=Path,
        help="Matching GENCODE metadata.RefSeq file; needed for NM/NR accessions",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=dist_dir / "templates" / "gencode_v50_pseudogenes",
        help="Folder for individual ENSG*.fasta files",
    )
    parser.add_argument(
        "--combined-fasta",
        type=Path,
        default=dist_dir / "data" / "gencode_v50_pseudogenes.fa",
        help="Combined FASTA suitable for makeblastdb",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=dist_dir / "data" / "gencode_v50_pseudogenes.tsv",
        help="Tab-separated gene/transcript catalog",
    )
    parser.add_argument(
        "--catalog-jsonl",
        type=Path,
        default=dist_dir / "data" / "gencode_v50_pseudogenes.jsonl",
        help="JSON Lines metadata catalog for the website",
    )
    parser.add_argument(
        "--report",
        type=Path,
        default=dist_dir / "data" / "gencode_v50_build_report.json",
        help="Reproducibility report",
    )
    parser.add_argument(
        "--orientation",
        choices=("gene", "reference"),
        default="gene",
        help="Reverse-complement minus-strand loci for 5-prime to 3-prime gene orientation",
    )
    parser.add_argument("--line-width", type=int, default=60, help="FASTA sequence line width")
    parser.add_argument(
        "--expected-count",
        type=int,
        default=14702,
        help="Fail unless this many pseudogene genes are selected; 0 disables the check",
    )
    parser.add_argument(
        "--allow-count-mismatch",
        action="store_true",
        help="Continue even when --expected-count does not match",
    )
    parser.add_argument(
        "--include-rna-pseudogenes",
        action="store_true",
        help="Also include rRNA_pseudogene (not part of the published 14,702 total)",
    )
    parser.add_argument(
        "--replace-output",
        action="store_true",
        help="Replace a non-empty output folder after preserving it as a timestamped backup",
    )
    parser.add_argument("--dry-run", action="store_true", help="Validate metadata/counts without extracting sequences")
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()
    if args.line_width < 1:
        parser.error("--line-width must be at least 1")
    try:
        build_dataset(args)
    except (FileNotFoundError, FileExistsError, KeyError, RuntimeError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
