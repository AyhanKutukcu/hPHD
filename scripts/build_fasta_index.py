import json
from pathlib import Path


DIST_DIR = Path(__file__).resolve().parents[1]
FASTA_DIR = DIST_DIR / "templates" / "gget_2"
OUTPUT_PATH = DIST_DIR / "data" / "fasta_index.jsonl"


def main():
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with OUTPUT_PATH.open("w", encoding="utf-8", newline="\n") as output:
        for path in sorted(FASTA_DIR.glob("*.fasta")):
            with path.open("r", encoding="utf-8", errors="replace") as handle:
                lines = [line.strip().upper() for line in handle if line.strip()]
            header = lines[0][1:] if lines and lines[0].startswith(">") else path.stem
            sequence_lines = [line for line in lines if not line.startswith(">")]
            output.write(
                json.dumps(
                    {"gene": path.stem, "header": header, "sequence": "|".join(sequence_lines)},
                    ensure_ascii=False,
                    separators=(",", ":"),
                )
                + "\n"
            )
            count += 1
    print(f"Indexed {count} FASTA records in {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
