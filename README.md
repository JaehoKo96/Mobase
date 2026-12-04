# Fungal genome assembly workflow

A single-isolate workflow for either paired-end Illumina reads or hybrid Nanopore + Illumina reads. It preprocesses reads with fastp, assembles a draft, scaffolds against a supplied reference with RagTag, and iteratively polishes with Pilon using the Illumina pairs.

## Important behavior

- fastp is used for both short and Nanopore reads. FastQC runs on all preprocessed reads.
- Illumina-only assembly uses SPAdes in `--isolate` mode. Hybrid assembly uses Flye, followed by three Racon passes. Each Racon pass realigns the long reads to the latest assembly.
- RagTag is called as `ragtag.py scaffold reference.fasta draft.fasta`; the reference is the first positional input.
- Pilon is run repeatedly. The helper retains the round with the fewest non-empty lines in its `.changes` file and stops when the count no longer decreases, reaches zero, or `max_rounds` is reached. This is an operational stopping heuristic; fewer reported edits do not independently prove higher biological accuracy. Inspect the change reports and assembly metrics before downstream use.
- Flye's `--nano-raw` is intended for regular/raw ONT reads. For high-accuracy ONT reads, use the Flye mode appropriate for the basecalling chemistry and quality (for example `--nano-hq`) by editing the command in the script/Snakefile.
- This template assumes one isolate per run, paired-end Illumina reads, and a reference assembly suitable for scaffolding. It does not perform read-based contamination screening, taxonomic verification, or final assembly quality assessment.

## Run as a shell pipeline

Install the listed tools and put them on `PATH`. For example:

```bash
# Illumina only
./run_pipeline.sh illumina R1.fastq.gz R2.fastq.gz reference.fasta results/isolate_01 16

# Hybrid Nanopore + Illumina; genome size is the final optional argument
./run_pipeline.sh hybrid nanopore.fastq.gz R1.fastq.gz R2.fastq.gz reference.fasta results/isolate_01 16 40m
```

Set `PILON_MAX_ROUNDS` and `PILON_JAVA_MEMORY_GB` in the environment to override the Pilon defaults.

## Run with Snakemake

Edit `config.yaml` to set `mode`, input paths, genome size, thread count, and memory. Then run from this directory:

```bash
snakemake --cores 16
```

This template assumes all tools are installed in the active environment and available on `PATH`.

For dry-run planning:

```bash
snakemake -n --cores 16
```

Outputs are written under `results/<sample>/`. The main result is `pilon/final.fasta`, accompanied by `final.changes` and `summary.json`.

## Dependencies

`fastp`, `fastqc`, `spades.py`, `flye`, `minimap2`, `racon`, `ragtag.py`, `bwa`, `samtools`, `pilon`, Python 3, and Snakemake when using the DAG workflow.
