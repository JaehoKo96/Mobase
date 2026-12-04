#!/usr/bin/env bash
# Short-read-only or hybrid Nanopore + Illumina assembly and polishing.
set -Eeuo pipefail

usage() {
  cat <<'HELP'
Usage:
  run_pipeline.sh illumina R1.fastq[.gz] R2.fastq[.gz] reference.fasta OUTDIR [THREADS]
  run_pipeline.sh hybrid  LONG.fastq[.gz] R1.fastq[.gz] R2.fastq[.gz] reference.fasta OUTDIR [THREADS] [GENOME_SIZE]

Required tools: fastp, fastqc, spades.py, flye, minimap2, racon, ragtag.py,
                bwa, samtools, pilon, python3
HELP
}

need() { command -v "$1" >/dev/null 2>&1 || { echo "ERROR: required program not found: $1" >&2; exit 127; }; }

[[ $# -ge 1 ]] || { usage >&2; exit 2; }
MODE=$1; shift
THREADS=${THREADS:-8}

case "$MODE" in
  illumina)
    [[ $# -ge 4 ]] || { usage >&2; exit 2; }
    R1=$1; R2=$2; REF=$3; OUT=$4
    THREADS=${5:-$THREADS}
    ;;
  hybrid)
    [[ $# -ge 5 ]] || { usage >&2; exit 2; }
    LONG=$1; R1=$2; R2=$3; REF=$4; OUT=$5
    THREADS=${6:-$THREADS}
    GENOME_SIZE=${7:-40m}
    ;;
  *) usage >&2; exit 2 ;;
esac

for f in "$R1" "$R2" "$REF"; do [[ -s "$f" ]] || { echo "ERROR: missing/empty input: $f" >&2; exit 2; }; done
if [[ "$MODE" == hybrid ]]; then [[ -s "$LONG" ]] || { echo "ERROR: missing/empty input: $LONG" >&2; exit 2; }; fi
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: THREADS must be a positive integer" >&2; exit 2; }

for tool in fastp fastqc bwa samtools pilon python3; do need "$tool"; done
if [[ "$MODE" == illumina ]]; then need spades.py; else need flye; need minimap2; need racon; fi
need ragtag.py

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PILON_HELPER=${PILON_HELPER:-"$SCRIPT_DIR/scripts/pilon_iterate.py"}
[[ -f "$PILON_HELPER" ]] || { echo "ERROR: missing Pilon helper: $PILON_HELPER" >&2; exit 2; }
OUT=$(mkdir -p -- "$OUT" && cd -- "$OUT" && pwd)
mkdir -p "$OUT/00_qc" "$OUT/01_assembly" "$OUT/02_ragtag" "$OUT/03_pilon"

P1="$OUT/00_qc/short_R1.fastq.gz"
P2="$OUT/00_qc/short_R2.fastq.gz"
fastp -i "$R1" -I "$R2" -o "$P1" -O "$P2" \
  -j "$OUT/00_qc/short_fastp.json" -h "$OUT/00_qc/short_fastp.html" \
  -e 20 -x --detect_adapter_for_pe --thread "$THREADS"

if [[ "$MODE" == illumina ]]; then
  fastqc -t "$THREADS" -o "$OUT/00_qc" "$P1" "$P2"
  spades.py --isolate -1 "$P1" -2 "$P2" -o "$OUT/01_assembly/spades" -t "$THREADS"
  ASSEMBLY="$OUT/01_assembly/spades/scaffolds.fasta"
else
  PL="$OUT/00_qc/long.fastq.gz"
  fastp -i "$LONG" -o "$PL" -j "$OUT/00_qc/long_fastp.json" \
    -h "$OUT/00_qc/long_fastp.html" -e 20 -x --thread "$THREADS"
  fastqc -t "$THREADS" -o "$OUT/00_qc" "$PL" "$P1" "$P2"
  flye --nano-raw "$PL" --out-dir "$OUT/01_assembly/flye" \
    --genome-size "$GENOME_SIZE" --iterations 3 --threads "$THREADS"

  CURRENT="$OUT/01_assembly/flye/assembly.fasta"
  for n in 1 2 3; do
    NEXT="$OUT/01_assembly/assembly.racon${n}.fasta"
    minimap2 -t "$THREADS" -x map-ont -a "$CURRENT" "$PL" \
      | racon -t "$THREADS" "$PL" - "$CURRENT" > "$NEXT"
    CURRENT=$NEXT
  done
  ASSEMBLY=$CURRENT
fi

# RagTag positional order is reference first, draft assembly second.
ragtag.py scaffold -t "$THREADS" "$REF" "$ASSEMBLY" -o "$OUT/02_ragtag"

python3 "$PILON_HELPER" \
  --genome "$OUT/02_ragtag/ragtag.scaffold.fasta" \
  --r1 "$P1" --r2 "$P2" --outdir "$OUT/03_pilon" \
  --threads "$THREADS" --max-rounds "${PILON_MAX_ROUNDS:-10}" \
  --java-memory-gb "${PILON_JAVA_MEMORY_GB:-32}"

echo "Pipeline complete. Final assembly: $OUT/03_pilon/final.fasta"
