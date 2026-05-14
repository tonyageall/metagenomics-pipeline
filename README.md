# Metagenomics Characterization Pipeline

A Dockerized Nextflow pipeline for end-to-end metagenomic characterization of clinical and environmental samples. Identifies pathogens, assembles segmented viral genomes, calls influenza/SARS-CoV-2 clades, detects biosynthetic gene clusters, and optionally genotypes host DNA for GWAS.

Designed for deployment on local workstations or AWS Batch clusters.

## Pipeline Overview

```
Raw FASTQ (ONT or Illumina)
    │
    ├─ Filter human reads (minimap2)
    │       ├─ Non-human reads → Classification + Assembly
    │       └─ Human reads → GWAS genotyping (if sufficient depth)
    │
    ├─ Classify (Kraken2, unbiased DB)
    │       ├─ Flu/COVID detected → Extract reads → Targeted assembly → Nextclade
    │       ├─ Segmented virus detected → De novo assembly → Haplotype counting
    │       └─ Unclassified reads → Assembly for manual inspection
    │
    ├─ Clade calling (Nextclade)
    │       ├─ Flu: HA segment → subtype/clade
    │       └─ Flu: NA segment → subtype/clade
    │       └─ SARS-CoV-2: full genome → lineage
    │
    ├─ Biosynthetic gene clusters (antiSMASH)
    │
    └─ Quantification (Salmon)
```

## Features

- **Auto-detection** of ONT vs Illumina from input file patterns
- **Unbiased classification** using comprehensive Kraken2 database (bacteria, archaea, viruses, human)
- **Targeted viral assembly** — extracts Kraken-classified reads before assembly for better segment recovery
- **Flu clade calling** — separates HA and NA contigs via minimap2 against multi-subtype references (H1N1, H3N2, B/Victoria, B/Yamagata), then runs Nextclade
- **SARS-CoV-2 lineage assignment** via Nextclade on assembled genome
- **Protein haplotype counting** — Prodigal ORF prediction → CD-HIT clustering
- **Biosynthetic gene cluster detection** — antiSMASH on microbial contigs
- **Host genotyping** — GATK HaplotypeCaller on human reads when depth ≥ 0.5x (for GWAS on co-infection susceptibility)
- **Cloud-native** — AWS Batch profile for scalable deployment

## Requirements

- Docker
- Nextflow ≥ 24.x
- Human reference genome (GRCh38 or alternative, mounted)
- Kraken2 database (MinusB or Standard recommended)

## Quick Start

```bash
# Build the container
docker build -t metagenomics-pipeline:latest .

# Download reference databases
./download_references.sh

# Run inside Docker
docker run -it \
  -v $(pwd):/work \
  -v $(pwd)/reference/kraken2_minusb:/db/kraken2 \
  -v $(pwd)/reference/clade_refs/clade_refs_combined.fa:/ref/clade_refs_combined.fa \
  metagenomics-pipeline:latest bash

# Inside the container
./run.sh --reads 'data/sample_{1,2}.fastq.gz' --human_ref /work/reference/gatk_hg38/Homo_sapiens_assembly38.fasta
```

## AWS Batch Deployment

```bash
nextflow run main.nf -profile aws \
    --reads 's3://bucket/inputs/*_{1,2}.fastq.gz' \
    --human_ref 's3://bucket/refs/Homo_sapiens_assembly38.fasta' \
    --kraken2_db 's3://bucket/refs/kraken2_minusb' \
    --clade_refs 's3://bucket/refs/clade_refs_combined.fa' \
    --s3_bucket my-bucket \
    --aws_account_id 123456789012 \
    --outdir 's3://bucket/results'
```

See [metagenomics-infra](https://github.com/tonyageall/metagenomics-infra) for CloudFormation templates and job submission scripts.

## Output Structure

```
results/
├── filtered/              # Human-depleted FASTQ + human BAM
├── classification/        # Kraken2 reports + per-read assignments
├── assembly/              # De novo assembled contigs (segmented viruses)
├── clades/                # Nextclade TSVs + extracted HA/NA/COVID contigs
│   ├── sample_ha_contigs.fa
│   ├── sample_na_contigs.fa
│   ├── sample_nextclade_flu_ha.tsv
│   └── sample_nextclade_sars-cov-2.tsv
├── haplotypes/            # Protein haplotype counts per gene
├── quant/                 # Salmon quantification
├── bgc/                   # antiSMASH biosynthetic gene clusters
├── unclassified_assembly/ # Contigs from unclassified reads
├── gwas/                  # GATK GVCF (when human depth sufficient)
└── clades/clade_summary.tsv  # All clade calls across samples
```

## Input Detection

| Pattern | Mode |
|---------|------|
| `*_{1,2}.fastq.gz` or `*_R1/R2*` | Illumina paired-end |
| Single file glob | ONT long-read |

## Roadmap

- [ ] **Phase 2**: Zymo spike-in controls for absolute quantification
- [ ] **Phase 2**: Xeno thermo RNA spike-in for extraction efficiency QC
- [ ] **Phase 3**: Genome completeness assessment (CheckV/CheckM)
- [ ] **Phase 3**: Multi-pipeline orchestration across projects
- [ ] Reference-guided consensus assembly fallback for low-coverage samples

## Project Structure

```
├── Dockerfile              # Ubuntu + conda environment
├── environment.yml         # All bioinformatics tools
├── main.nf                 # Nextflow DSL2 pipeline
├── nextflow.config         # Local + AWS Batch profiles
├── run.sh                  # Convenience launcher
├── download_references.sh  # Database download script
├── bin/
│   ├── count_haplotypes.py     # Protein haplotype counter
│   ├── extract_segments.py     # Segment extraction helper
│   └── download_clade_refs.sh  # Flu/COVID reference downloader
├── test/
│   ├── build_consortium.sh     # Synthetic test data builder
│   └── README.md               # Test data accessions
├── reference/
│   └── README.md               # Database sources and versions
└── docs/
    └── ARCHITECTURE.md         # Design decisions and pipeline DAG
```

## License

MIT
