# Human Whole Exome Sequencing (WES) Variant Calling Pipeline

## Overview

This project implements a Docker-based bioinformatics pipeline for variant calling from Human Whole Exome Sequencing (WES) data.

The pipeline processes FASTQ sequencing reads, performs quality control, aligns reads against a reference genome, identifies genetic variants, and generates a CSV summary of the detected variants.

The reference genome used for this project is **GRCh38 (hg38)**.

## Workflow

The pipeline consists of the following steps:

1. **Quality Control – FastQC**
   - Evaluates the quality of FASTQ sequencing reads.
   - Generates quality control reports.

2. **Reference Indexing and Read Alignment – BWA**
   - Indexes the reference genome if the index files are not already available.
   - Aligns sequencing reads to the reference genome using BWA-MEM.

3. **BAM Processing – SAMtools**
   - Converts SAM alignment output into BAM format.
   - Sorts and indexes the BAM file.

4. **Variant Calling – BCFtools**
   - Identifies potential genetic variants using `bcftools mpileup` and `bcftools call`.
   - Generates a compressed VCF file containing detected variants.

5. **Variant Parsing – PySAM and Pandas**
   - Reads the VCF file.
   - Extracts chromosome, position, reference allele, alternate allele, quality, and depth.
   - Exports the results as a CSV file.

## Tools and Technologies

| Tool | Purpose |
|---|---|
| Python | Pipeline implementation |
| FastQC | Sequencing quality control |
| BWA | Read alignment |
| SAMtools | BAM processing |
| BCFtools | Variant calling |
| PySAM | VCF parsing |
| Pandas | Data processing and CSV generation |
| Docker | Containerization |

## Project Structure

```text
Human-WES-Variant-Calling/
│
├── pipeline.py
├── Dockerfile
├── requirements.txt
└── README.md
```

## Requirements

- Docker
- Human WES FASTQ sequencing data
- Human reference genome in FASTA format (GRCh38/hg38)

Python dependencies are listed in `requirements.txt`.

## How to Run

### 1. Clone the repository

```bash
git clone <YOUR_REPOSITORY_URL>
cd Human-WES-Variant-Calling
```

### 2. Build the Docker image

```bash
docker build -t human-wes-pipeline .
```

### 3. Prepare input data

Place the following files in a directory named `data`:

- FASTQ sequencing file(s)
- GRCh38 reference genome FASTA file

### 4. Run the pipeline

```bash
docker run --rm -v "$(pwd)/data:/app/data" human-wes-pipeline
```

The pipeline will execute the analysis steps sequentially and generate the output files in the mounted data directory.

## Output Files

| File | Description |
|---|---|
| FastQC reports | Quality assessment reports |
| aligned.sorted.bam | Sorted alignment file |
| aligned.sorted.bam.bai | BAM index file |
| variants.vcf.gz | Compressed variant call file |
| variants.vcf.gz.csi or .tbi | Variant file index (depending on BCFtools configuration) |
| thyroid_variant_summary.csv | Tabular summary of detected variants |

## Variant Summary

The generated CSV contains the following fields:

- **Chromosome:** Chromosome containing the variant.
- **Position:** Genomic position of the variant.
- **REF:** Reference allele.
- **ALT:** Alternate allele.
- **Quality:** Variant quality score.
- **Depth:** Read depth information, when available.

## Notes and Limitations

- The reference genome should be compatible with the sequencing data.
- The pipeline currently selects the first FASTQ file for alignment. It does not yet implement paired-end read alignment.
- Variant calls are computational predictions and require appropriate downstream filtering and interpretation.
- This pipeline is intended for bioinformatics learning and research purposes, not clinical diagnosis.

## Author

**[Your Name]**

Bioinformatics | Computational Biology | Genomics