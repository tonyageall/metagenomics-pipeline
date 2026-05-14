#!/usr/bin/env bash
set -euo pipefail

# Download GATK resource bundle (GRCh38) and Kraken2 16S/18S databases
# into reference/ directory structure

BASE_DIR="$(cd "$(dirname "$0")" && pwd)"
REF_DIR="${BASE_DIR}/reference"

GATK_DIR="${REF_DIR}/gatk_hg38"
KRAKEN_16S_DIR="${REF_DIR}/kraken2_16s"
KRAKEN_18S_DIR="${REF_DIR}/kraken2_18s"

# NOTE: The genomics-public-data bucket returns 403 as of early 2026.
# Using the Broad Institute's own public bucket instead.
GATK_BASE_URL="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0"
KRAKEN_16S_URL="https://genome-idx.s3.amazonaws.com/kraken/16S_Greengenes13.5_20200326.tgz"
KRAKEN_18S_URL="https://genome-idx.s3.amazonaws.com/kraken/16S_Silva138_20200326.tgz"

# GATK bundle files needed for genotyping
GATK_FILES=(
    "Homo_sapiens_assembly38.fasta"
    "Homo_sapiens_assembly38.fasta.fai"
    "Homo_sapiens_assembly38.dict"
    "Homo_sapiens_assembly38.dbsnp138.vcf"
    "Homo_sapiens_assembly38.dbsnp138.vcf.idx"
    "Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"
    "Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi"
    "1000G_phase1.snps.high_confidence.hg38.vcf.gz"
    "1000G_phase1.snps.high_confidence.hg38.vcf.gz.tbi"
)

mkdir -p "$GATK_DIR" "$KRAKEN_16S_DIR" "$KRAKEN_18S_DIR"

echo "=== Downloading GATK Resource Bundle (GRCh38) ==="
echo "    Destination: $GATK_DIR"
for f in "${GATK_FILES[@]}"; do
    if [ -f "${GATK_DIR}/${f}" ]; then
        echo "  [skip] $f (already exists)"
    else
        echo "  [download] $f ..."
        curl -fSL -o "${GATK_DIR}/${f}" "${GATK_BASE_URL}/${f}"
    fi
done

echo ""
echo "=== Downloading Kraken2 16S Database (Greengenes 13.5) ==="
echo "    Destination: $KRAKEN_16S_DIR"
if [ -f "${KRAKEN_16S_DIR}/hash.k2d" ]; then
    echo "  [skip] Already downloaded"
else
    curl -fSL "$KRAKEN_16S_URL" | tar -xz -C "$KRAKEN_16S_DIR" --strip-components=1
fi

echo ""
echo "=== Downloading Kraken2 18S Database (Silva 138 — includes 16S+18S SSU/LSU) ==="
echo "    Destination: $KRAKEN_18S_DIR"
if [ -f "${KRAKEN_18S_DIR}/hash.k2d" ]; then
    echo "  [skip] Already downloaded"
else
    curl -fSL "$KRAKEN_18S_URL" | tar -xz -C "$KRAKEN_18S_DIR" --strip-components=1
fi

echo ""
echo "=== Done ==="
echo "Reference directory structure:"
echo "  reference/"
echo "  ├── gatk_hg38/          (~3.2 GB - GRCh38 + known sites)"
echo "  ├── kraken2_16s/        (~73 MB - Greengenes 13.5)"
echo "  └── kraken2_18s/        (~112 MB - Silva 138, 16S+18S)"
echo ""
echo "Use with pipeline:"
echo "  ./run.sh --reads '...' --human_ref reference/gatk_hg38/Homo_sapiens_assembly38.fasta"
