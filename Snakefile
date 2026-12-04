"""Single-isolate Illumina-only or hybrid Nanopore/Illumina workflow."""
from pathlib import Path

configfile: "config.yaml"

MODE = config["mode"].lower()
SAMPLE = config.get("sample", "sample")
THREADS = int(config.get("threads", 8))
MEMORY_GB = int(config.get("memory_gb", 32))
if MODE not in {"illumina", "hybrid"}:
    raise ValueError("config.mode must be 'illumina' or 'hybrid'")
if THREADS < 1:
    raise ValueError("config.threads must be >= 1")

R1 = config["reads"]["short_r1"]
R2 = config["reads"]["short_r2"]
REF = config["reference"]
P1 = f"results/{SAMPLE}/qc/short_R1.fastq.gz"
P2 = f"results/{SAMPLE}/qc/short_R2.fastq.gz"
RAGTAG = f"results/{SAMPLE}/ragtag/ragtag.scaffold.fasta"
PILON = f"results/{SAMPLE}/pilon/final.fasta"

if MODE == "hybrid":
    LONG = config["reads"]["long"]
    PL = f"results/{SAMPLE}/qc/long.fastq.gz"
    FLYE_ASM = f"results/{SAMPLE}/flye/assembly.fasta"
    RACON1 = f"results/{SAMPLE}/racon/assembly.racon1.fasta"
    RACON2 = f"results/{SAMPLE}/racon/assembly.racon2.fasta"
    RACON3 = f"results/{SAMPLE}/racon/assembly.racon3.fasta"
    FINAL_DRAFT = RACON3
else:
    SPADES_ASM = f"results/{SAMPLE}/spades/scaffolds.fasta"
    FINAL_DRAFT = SPADES_ASM

rule all:
    input:
        PILON,
        f"results/{SAMPLE}/pilon/final.changes",
        f"results/{SAMPLE}/pilon/summary.json",
        f"results/{SAMPLE}/qc/fastqc/.done"

rule fastp_short:
    input:
        r1=R1,
        r2=R2
    output:
        r1=P1,
        r2=P2,
        json=f"results/{SAMPLE}/qc/short_fastp.json",
        html=f"results/{SAMPLE}/qc/short_fastp.html"
    threads: THREADS
    shell:
        """mkdir -p results/{SAMPLE}/qc && fastp -i {input.r1:q} -I {input.r2:q} -o {output.r1:q} -O {output.r2:q} -j {output.json:q} -h {output.html:q} -e 20 -x --detect_adapter_for_pe --thread {threads}"""

if MODE == "hybrid":
    rule fastp_long:
        input: LONG
        output:
            reads=PL,
            json=f"results/{SAMPLE}/qc/long_fastp.json",
            html=f"results/{SAMPLE}/qc/long_fastp.html"
        threads: THREADS
        shell:
            """mkdir -p results/{SAMPLE}/qc && fastp -i {input:q} -o {output.reads:q} -j {output.json:q} -h {output.html:q} -e 20 -x --thread {threads}"""

    rule flye:
        input: PL
        output: FLYE_ASM
        threads: THREADS
        params:
            outdir=f"results/{SAMPLE}/flye",
            genome_size=config.get("genome_size", "40m")
        shell:
            """flye --nano-raw {input:q} --out-dir {params.outdir:q} --genome-size {params.genome_size} --iterations 3 --threads {threads}"""

    rule racon1:
        input:
            assembly=FLYE_ASM,
            reads=PL
        output: RACON1
        threads: THREADS
        shell:
            """minimap2 -t {threads} -x map-ont -a {input.assembly:q} {input.reads:q} | racon -t {threads} {input.reads:q} - {input.assembly:q} > {output:q}"""

    rule racon2:
        input:
            assembly=RACON1,
            reads=PL
        output: RACON2
        threads: THREADS
        shell:
            """minimap2 -t {threads} -x map-ont -a {input.assembly:q} {input.reads:q} | racon -t {threads} {input.reads:q} - {input.assembly:q} > {output:q}"""

    rule racon3:
        input:
            assembly=RACON2,
            reads=PL
        output: RACON3
        threads: THREADS
        shell:
            """minimap2 -t {threads} -x map-ont -a {input.assembly:q} {input.reads:q} | racon -t {threads} {input.reads:q} - {input.assembly:q} > {output:q}"""
else:
    rule spades:
        input:
            r1=P1,
            r2=P2
        output: SPADES_ASM
        threads: THREADS
        resources:
            mem_mb=MEMORY_GB * 1024
        params:
            outdir=f"results/{SAMPLE}/spades",
            memory_gb=MEMORY_GB
        shell:
            """spades.py --isolate -1 {input.r1:q} -2 {input.r2:q} -o {params.outdir:q} -t {threads} -m {params.memory_gb}"""

rule ragtag_scaffold:
    input:
        ref=REF,
        assembly=FINAL_DRAFT
    output: RAGTAG
    threads: THREADS
    params:
        outdir=f"results/{SAMPLE}/ragtag"
    shell:
        """ragtag.py scaffold -t {threads} {input.ref:q} {input.assembly:q} -o {params.outdir:q}"""

rule fastqc:
    input:
        reads=[P1, P2] if MODE == "illumina" else [P1, P2, PL]
    output:
        touch(f"results/{SAMPLE}/qc/fastqc/.done")
    threads: THREADS
    params:
        outdir=f"results/{SAMPLE}/qc/fastqc"
    shell:
        """mkdir -p {params.outdir:q} && fastqc -t {threads} -o {params.outdir:q} {input:q} && touch {output:q}"""

rule pilon_iterate:
    input:
        genome=RAGTAG,
        r1=P1,
        r2=P2
    output:
        fasta=PILON,
        changes=f"results/{SAMPLE}/pilon/final.changes",
        summary=f"results/{SAMPLE}/pilon/summary.json"
    threads: THREADS
    params:
        outdir=f"results/{SAMPLE}/pilon",
        helper="scripts/pilon_iterate.py",
        max_rounds=config.get("pilon", {}).get("max_rounds", 10),
        java_memory=config.get("pilon", {}).get("java_memory_gb", 32)
    shell:
        """python3 {params.helper:q} --genome {input.genome:q} --r1 {input.r1:q} --r2 {input.r2:q} --outdir {params.outdir:q} --threads {threads} --max-rounds {params.max_rounds} --java-memory-gb {params.java_memory}"""
