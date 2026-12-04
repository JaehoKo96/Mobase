#!/usr/bin/env python3
"""Iteratively polish an assembly with paired-end Illumina reads and Pilon."""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
from pathlib import Path


def run(command: list[str], *, stdout=None, env=None) -> None:
    print("+", " ".join(map(str, command)), flush=True)
    subprocess.run(command, check=True, stdout=stdout, env=env)

def changes_count(path: Path) -> int:
    if not path.exists():
        raise FileNotFoundError(f"Pilon changes file was not created: {path}")
    with path.open() as handle:
        return sum(1 for line in handle if line.strip())

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome", required=True, type=Path)
    parser.add_argument("--r1", required=True, type=Path)
    parser.add_argument("--r2", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--max-rounds", type=int, default=10)
    parser.add_argument("--java-memory-gb", type=int, default=32)
    args = parser.parse_args()

    if args.max_rounds < 1:
        parser.error("--max-rounds must be at least 1")
    for path in (args.genome, args.r1, args.r2):
        if not path.is_file():
            parser.error(f"Input file does not exist: {path}")

    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    workdir = outdir / "rounds"
    workdir.mkdir(exist_ok=True)

    current = args.genome.resolve()
    history: list[dict[str, int | str]] = []
    best_count: int | None = None
    best_fasta: Path | None = None
    best_changes: Path | None = None

    for round_number in range(1, args.max_rounds + 1):
        round_dir = workdir / f"round_{round_number:02d}"
        round_dir.mkdir(exist_ok=True)
        genome = round_dir / "input.fasta"
        shutil.copy2(current, genome)

        run(["bwa", "index", str(genome)])
        bam = round_dir / "reads.sorted.bam"
        mem = subprocess.Popen(
            ["bwa", "mem", "-t", str(args.threads), str(genome), str(args.r1), str(args.r2)],
            stdout=subprocess.PIPE,
        )
        try:
            subprocess.run(
                ["samtools", "sort", "-@", str(args.threads), "-o", str(bam), "-"],
                stdin=mem.stdout,
                check=True,
            )
        finally:
            if mem.stdout is not None:
                mem.stdout.close()
        if mem.wait() != 0:
            raise subprocess.CalledProcessError(mem.returncode or 1, mem.args)
        run(["samtools", "index", "-@", str(args.threads), str(bam)])

        prefix = f"pilon_{round_number:02d}"
        pilon_env = os.environ.copy()
        java_options = pilon_env.get("JAVA_TOOL_OPTIONS", "").strip()
        pilon_env["JAVA_TOOL_OPTIONS"] = f"{java_options} -Xmx{args.java_memory_gb}G".strip()
        run([
            "pilon", "--genome", str(genome), "--frags", str(bam),
            "--output", prefix, "--outdir", str(round_dir),
            "--changes", "--verbose", "--threads", str(args.threads),
        ], env=pilon_env)
        polished = round_dir / f"{prefix}.fasta"
        changes = round_dir / f"{prefix}.changes"
        if not polished.is_file():
            raise FileNotFoundError(f"Pilon FASTA was not created: {polished}")
        count = changes_count(changes)
        history.append({"round": round_number, "changes": count, "fasta": str(polished)})
        print(f"Round {round_number}: {count} reported changes", flush=True)

        if best_count is None or count < best_count:
            best_count, best_fasta, best_changes = count, polished, changes
        else:
            # Keep the lowest-change round; a non-decreasing count is the local
            # stopping point for this user-requested heuristic.
            break
        if count == 0:
            break
        current = polished

    assert best_fasta is not None and best_changes is not None
    final_fasta = outdir / "final.fasta"
    final_changes = outdir / "final.changes"
    shutil.copy2(best_fasta, final_fasta)
    shutil.copy2(best_changes, final_changes)
    (outdir / "summary.json").write_text(json.dumps({
        "selected_round": int(best_fasta.parent.name.split("_")[-1]),
        "selected_changes": best_count,
        "rounds": history,
        "stopping_rule": "stop when .changes line count fails to decrease, reaches zero, or max_rounds",
    }, indent=2) + "\n")
    print(f"Selected {best_fasta} ({best_count} change lines)", flush=True)
    print(f"Final assembly: {final_fasta}", flush=True)


if __name__ == "__main__":
    main()