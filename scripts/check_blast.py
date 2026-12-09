"""Diagnose why the local full-gene BLASTN step is or is not working.

Run it from the project root with the same interpreter the site uses:

    Windows:  .venv\\Scripts\\python.exe dist\\scripts\\check_blast.py
    macOS/Linux:  .venv/bin/python dist/scripts/check_blast.py

It prints, in order: which blastn was found, whether the database files are
present, and the result of two real searches — one using the bare database
name from inside the database folder (what the site now does) and one using
the full absolute path (what it used to do). If the project folder sits
under a path containing a space, the second one is expected to fail while
the first succeeds; that difference is the whole point of the check.
"""

import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from app import BLAST_DB_PATH, find_blastn_executable  # noqa: E402


def rule(title):
    print(f"\n{'=' * 70}\n{title}\n{'=' * 70}")


def main():
    rule("1. Locating blastn")
    print(f"BLASTN_PATH variable : {os.getenv('BLASTN_PATH') or '(not set)'}")
    print(f"blastn on PATH       : {shutil.which('blastn') or '(not on PATH)'}")
    program_files = Path(os.getenv("ProgramFiles", r"C:\Program Files"))
    print(f"ProgramFiles         : {program_files}")
    ncbi_dir = program_files / "NCBI"
    if ncbi_dir.is_dir():
        for candidate in sorted(ncbi_dir.glob("blast-*/bin/blastn*")):
            print(f"  found              : {candidate}")
    else:
        print(f"  {ncbi_dir} does not exist")

    blastn = find_blastn_executable()
    print(f"\n-> resolved blastn   : {blastn or 'NOT FOUND'}")
    if blastn is None:
        print("\nInstall NCBI BLAST+, or set BLASTN_PATH to the full path of blastn.exe.")
        return 1

    version = subprocess.run([str(blastn), "-version"], capture_output=True, text=True)
    print(f"-> version           : {version.stdout.strip() or version.stderr.strip()}")

    rule("2. Locating the database")
    database_dir = BLAST_DB_PATH.parent
    print(f"database directory   : {database_dir}")
    print(f"database name        : {BLAST_DB_PATH.name}")
    if " " in str(database_dir):
        print("\n!! This path CONTAINS A SPACE.")
        print("!! blastn reads -db as a space-separated LIST of databases, so passing")
        print("!! the absolute path splits it into several nonexistent names.")
        print("!! The site now avoids this by running inside the folder and using the")
        print("!! bare name; step 4 below demonstrates the difference.")
    if not database_dir.is_dir():
        print("\nThe database folder does not exist. Rebuild the BLAST database.")
        return 1
    for entry in sorted(database_dir.iterdir()):
        print(f"  {entry.name:45s} {entry.stat().st_size:>12,} bytes")

    query = "ACGTACGTAAGGATGGGGTGGCTCCCACTCCTGCTGCTTCTGACTCAATGCT"
    common = ["-task", "blastn-short", "-query", "-", "-outfmt", "6 sseqid pident length", "-max_target_seqs", "3"]

    rule("3. Search using the bare database name (what the site does now)")
    environment = os.environ.copy()
    environment["BLASTDB"] = str(database_dir)
    fixed = subprocess.run(
        [str(blastn), *common, "-db", BLAST_DB_PATH.name],
        input=f">q\n{query}\n", capture_output=True, text=True,
        cwd=str(database_dir), env=environment,
    )
    print(f"exit code : {fixed.returncode}")
    print(f"stderr    : {fixed.stderr.strip() or '(none)'}")
    print(f"first hits:\n{fixed.stdout.strip()[:400] or '(no hits, but the search itself ran)'}")

    rule("4. Search using the full absolute path (what it used to do)")
    legacy = subprocess.run(
        [str(blastn), *common, "-db", str(BLAST_DB_PATH)],
        input=f">q\n{query}\n", capture_output=True, text=True,
    )
    print(f"exit code : {legacy.returncode}")
    print(f"stderr    : {legacy.stderr.strip() or '(none)'}")

    rule("Conclusion")
    if fixed.returncode == 0 and legacy.returncode != 0:
        print("CONFIRMED: the space in the folder path was breaking BLASTN.")
        print("The updated app.py already applies the fix — BLASTN should work on the site now.")
    elif fixed.returncode == 0:
        print("BLASTN works both ways here, so the path was not the problem.")
        print("If the website still reports a failure, copy the [blastn] lines from the")
        print("terminal running the site — they now contain BLAST's own error message.")
    else:
        print("BLASTN failed even with the fix applied. The stderr in step 3 above is the")
        print("real cause — please copy that text.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
