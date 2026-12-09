"""Write a samtools-compatible .fai index for an uncompressed FASTA.

Used when samtools is not installed. Requires every sequence to use one line
width (true for GENCODE/Ensembl/NCBI genome FASTAs); stops with an error
otherwise rather than writing a wrong index.

    python3 scripts/build_fai.py /path/to/genome.fa
"""
import sys
from pathlib import Path


def build(fasta):
    fasta = Path(fasta)
    rows = []
    name = None
    with fasta.open("rb") as handle:
        offset = 0
        for raw in handle:
            line_length = len(raw)
            if raw.startswith(b">"):
                if name is not None:
                    rows.append(finish(current))
                name = raw[1:].split()[0].decode()
                current = {"name": name, "length": 0, "offset": offset + line_length,
                           "bases": None, "width": None, "short_seen": False}
            elif name is not None:
                bases = len(raw.rstrip(b"\r\n"))
                if bases == 0:
                    offset += line_length
                    continue
                if current["short_seen"]:
                    sys.exit(f"{name}: lines of unequal width; cannot index")
                if current["bases"] is None:
                    current["bases"], current["width"] = bases, line_length
                elif bases != current["bases"]:
                    current["short_seen"] = True  # only the last line may be shorter
                current["length"] += bases
            offset += line_length
        if name is not None:
            rows.append(finish(current))
    out = fasta.with_name(fasta.name + ".fai")
    with out.open("w") as handle:
        for row in rows:
            handle.write("\t".join(map(str, row)) + "\n")
    print(f"{len(rows)} sequences indexed -> {out}")


def finish(current):
    return (current["name"], current["length"], current["offset"],
            current["bases"] or 0, current["width"] or 0)


if __name__ == "__main__":
    build(sys.argv[1])
