import re
import subprocess
from pathlib import Path

import pandas as pd
import pysam


# ============================================================
# CONFIGURATION
# ============================================================

DATA_DIR = Path("/app/data")
RESULTS_DIR = Path("/app/results")

FASTQC_DIR = RESULTS_DIR / "fastqc"
ALIGNMENT_DIR = RESULTS_DIR / "alignment"
VARIANT_DIR = RESULTS_DIR / "variants"

THREADS = 2


# ============================================================
# UTILITY FUNCTIONS
# ============================================================

def run_command(command):
    """Execute an external command and report failures."""

    print(f"\n[RUNNING]: {' '.join(map(str, command))}")

    try:
        subprocess.run(
            [str(x) for x in command],
            check=True
        )
    except subprocess.CalledProcessError as error:
        raise RuntimeError(
            f"Command failed with exit code {error.returncode}: "
            f"{' '.join(map(str, command))}"
        ) from error


def prepare_directories():
    """Create directories for pipeline outputs."""

    for directory in [
        RESULTS_DIR,
        FASTQC_DIR,
        ALIGNMENT_DIR,
        VARIANT_DIR
    ]:
        directory.mkdir(parents=True, exist_ok=True)


def locate_inputs():
    """Find FASTQ files and reference genome."""

    fastq_files = sorted(
        list(DATA_DIR.glob("*.fastq")) +
        list(DATA_DIR.glob("*.fastq.gz"))
    )

    reference_files = sorted(
        list(DATA_DIR.glob("*.fasta")) +
        list(DATA_DIR.glob("*.fna")) +
        list(DATA_DIR.glob("*.fa"))
    )

    if not fastq_files:
        raise FileNotFoundError(
            "No FASTQ files found in /app/data."
        )

    if len(reference_files) != 1:
        raise ValueError(
            "Please provide exactly one reference FASTA file "
            "(.fasta, .fna or .fa) in /app/data."
        )

    return fastq_files, reference_files[0]


def identify_read_type(fastq_files):
    """
    Identify single-end or paired-end FASTQ data.

    Paired-end filenames should contain matching suffixes:
    sample_R1.fastq and sample_R2.fastq
    or
    sample_1.fastq and sample_2.fastq
    """

    if len(fastq_files) == 1:
        print("[INFO] Single-end sequencing data detected.")
        return fastq_files[0], None

    if len(fastq_files) != 2:
        raise ValueError(
            "This simple pipeline supports one sample at a time. "
            "Provide either one single-end FASTQ or one matched "
            "paired-end FASTQ pair."
        )

    patterns = [
        (r"(.+)_R1$", r"(.+)_R2$"),
        (r"(.+)_1$", r"(.+)_2$")
    ]

    for r1_pattern, r2_pattern in patterns:

        first = re.match(
            r1_pattern,
            fastq_files[0].name.replace(".fastq.gz", "").replace(".fastq", "")
        )

        second = re.match(
            r2_pattern,
            fastq_files[1].name.replace(".fastq.gz", "").replace(".fastq", "")
        )

        if first and second and first.group(1) == second.group(1):
            print("[INFO] Paired-end sequencing data detected.")
            return fastq_files[0], fastq_files[1]

        first = re.match(
            r1_pattern,
            fastq_files[1].name.replace(".fastq.gz", "").replace(".fastq", "")
        )

        second = re.match(
            r2_pattern,
            fastq_files[0].name.replace(".fastq.gz", "").replace(".fastq", "")
        )

        if first and second and first.group(1) == second.group(1):
            print("[INFO] Paired-end sequencing data detected.")
            return fastq_files[1], fastq_files[0]

    raise ValueError(
        "Two FASTQ files were found, but their paired-end relationship "
        "could not be established. Use matching names such as "
        "sample_R1.fastq and sample_R2.fastq."
    )


# ============================================================
# STEP 1: QUALITY CONTROL
# ============================================================

def run_fastqc(fastq_files):
    """Run FastQC on all input FASTQ files."""

    print("\n========================================")
    print("STEP 1: FASTQ QUALITY CONTROL")
    print("========================================")

    for fastq in fastq_files:

        run_command([
            "fastqc",
            str(fastq),
            "-o", str(FASTQC_DIR),
            "--threads", str(THREADS)
        ])

    print("[SUCCESS] FastQC reports generated.")


# ============================================================
# STEP 2: REFERENCE INDEXING AND ALIGNMENT
# ============================================================

def run_alignment_bwa(reference, read1, read2=None):
    """Index reference, align reads and generate sorted BAM."""

    print("\n========================================")
    print("STEP 2: REFERENCE INDEXING AND ALIGNMENT")
    print("========================================")

    # Check BWA reference indexes

    bwa_extensions = [
        ".amb", ".ann", ".bwt", ".pac", ".sa"
    ]

    indexes_exist = all(
        Path(str(reference) + extension).exists()
        for extension in bwa_extensions
    )

    if not indexes_exist:
        print("[INFO] Creating BWA reference indexes...")
        run_command(["bwa", "index", str(reference)])
    else:
        print("[INFO] BWA indexes already exist.")

    # Create FASTA index if necessary

    fai_index = Path(str(reference) + ".fai")

    if not fai_index.exists():
        print("[INFO] Creating FASTA index...")
        run_command(["samtools", "faidx", str(reference)])

    # Prepare BWA-MEM command

    sam_output = ALIGNMENT_DIR / "aligned.sam"
    bam_output = ALIGNMENT_DIR / "aligned.sorted.bam"

    bwa_command = [
        "bwa", "mem",
        "-t", str(THREADS),
        str(reference),
        str(read1)
    ]

    if read2 is not None:
        bwa_command.append(str(read2))

    print("[INFO] Aligning sequencing reads...")

    with open(sam_output, "w") as sam_file:
        run_command_to_file(bwa_command, sam_file)

    # Sort SAM to BAM

    print("[INFO] Sorting alignment file...")

    run_command([
        "samtools", "sort",
        "-@", str(THREADS),
        "-o", str(bam_output),
        str(sam_output)
    ])

    # Index BAM

    print("[INFO] Indexing BAM file...")

    run_command([
        "samtools", "index",
        str(bam_output)
    ])

    # Remove temporary SAM to save storage

    sam_output.unlink(missing_ok=True)

    print("[SUCCESS] Alignment completed.")

    return bam_output


def run_command_to_file(command, output_file):
    """Run command and redirect standard output to a file."""

    print(f"\n[RUNNING]: {' '.join(map(str, command))}")

    try:
        subprocess.run(
            [str(x) for x in command],
            stdout=output_file,
            check=True
        )
    except subprocess.CalledProcessError as error:
        raise RuntimeError(
            f"Alignment failed with exit code {error.returncode}."
        ) from error


# ============================================================
# STEP 3: VARIANT CALLING
# ============================================================

def run_variant_calling(reference, bam_file):
    """Call variants using BCFtools mpileup and call."""

    print("\n========================================")
    print("STEP 3: VARIANT CALLING")
    print("========================================")

    mpileup_file = VARIANT_DIR / "mpileup.bcf"
    vcf_output = VARIANT_DIR / "variants.vcf.gz"

    # Generate pileup in uncompressed BCF format

    run_command([
        "bcftools", "mpileup",
        "-f", str(reference),
        "-Ou",
        "-o", str(mpileup_file),
        str(bam_file)
    ])

    # Call variants

    run_command([
        "bcftools", "call",
        "-mv",
        "-Oz",
        "-o", str(vcf_output),
        str(mpileup_file)
    ])

    # Index VCF

    run_command([
        "bcftools", "index",
        str(vcf_output)
    ])

    print("[SUCCESS] Variant calling completed.")

    return vcf_output


# ============================================================
# STEP 4: VARIANT SUMMARY
# ============================================================

def parse_variants_to_csv(vcf_output):
    """Extract variant information and generate CSV summary."""

    print("\n========================================")
    print("STEP 4: VARIANT SUMMARY")
    print("========================================")

    variants = []

    with pysam.VariantFile(str(vcf_output)) as vcf:

        for record in vcf:

            variants.append({
                "Chromosome": record.chrom,
                "Position": record.pos,
                "REF": record.ref,
                "ALT": ",".join(
                    str(alt) for alt in record.alts
                ) if record.alts else "",
                "Quality": record.qual,
                "Depth": record.info.get("DP", 0)
            })

    columns = [
        "Chromosome",
        "Position",
        "REF",
        "ALT",
        "Quality",
        "Depth"
    ]

    df = pd.DataFrame(variants, columns=columns)

    summary_csv = VARIANT_DIR / "variant_summary.csv"

    df.to_csv(summary_csv, index=False)

    print(f"[SUCCESS] Total variants detected: {len(df)}")
    print(f"[SUCCESS] CSV report saved: {summary_csv}")


# ============================================================
# MAIN PIPELINE
# ============================================================

def main():

    print("\n========================================")
    print("HUMAN WES VARIANT CALLING PIPELINE")
    print("Reference: Human GRCh38 (expected input)")
    print("========================================")

    try:

        prepare_directories()

        fastq_files, reference = locate_inputs()

        read1, read2 = identify_read_type(fastq_files)

        print(f"\n[INFO] Reference genome: {reference.name}")
        print(f"[INFO] Read 1: {read1.name}")

        if read2:
            print(f"[INFO] Read 2: {read2.name}")

        # Step 1
        run_fastqc(fastq_files)

        # Step 2
        bam_file = run_alignment_bwa(
            reference,
            read1,
            read2
        )

        # Step 3
        vcf_file = run_variant_calling(
            reference,
            bam_file
        )

        # Step 4
        parse_variants_to_csv(vcf_file)

        print("\n========================================")
        print("PIPELINE COMPLETED SUCCESSFULLY!")
        print("========================================")

    except Exception as error:

        print(f"\n[ERROR] Pipeline execution failed: {error}")
        raise


if __name__ == "__main__":
    main()