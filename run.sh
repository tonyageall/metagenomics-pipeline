#!/usr/bin/env bash
set -euo pipefail

# --- Metagenomics Pipeline Runner ---

READS=""
HUMAN_REF=""
OUTDIR="results"
KRAKEN_DB="/db/kraken2"
CLADE_REFS="/ref/clade_refs_combined.fa"

while [[ $# -gt 0 ]]; do
    case $1 in
        -h|--help)       READS=""; break;;
        --reads)         READS="$2"; shift 2;;
        --human_ref)     HUMAN_REF="$2"; shift 2;;
        --outdir)        OUTDIR="$2"; shift 2;;
        --kraken_db)     KRAKEN_DB="$2"; shift 2;;
        --clade_refs)    CLADE_REFS="$2"; shift 2;;
        *) echo "Unknown arg: $1"; exit 1;;
    esac
done

if [[ -z "$READS" || -z "$HUMAN_REF" ]]; then
    echo "Metagenomics Pipeline (Phase 1)"
    echo ""
    echo "Usage: ./run.sh --reads <fastq_glob> --human_ref <path> [options]"
    echo ""
    echo "Arguments:"
    echo "  --reads       FASTQ input glob (paired: 'sample_{1,2}.fastq.gz', ONT: '*.fastq.gz')"
    echo "  --human_ref   Path to human reference FASTA (e.g., GRCh38.fa)"
    echo "  --outdir      Output directory (default: results)"
    echo "  --kraken_db   Path to Kraken2 DB (default: /db/kraken2)"
    echo "  --clade_refs  Path to HA/NA/SARS-CoV-2 reference FASTA (default: /ref/clade_refs_combined.fa)"
    echo "  -h, --help    Show this help message"
    exit 0
fi

export NXF_OPTS="-Xms512m -Xmx4g"

nextflow run main.nf \
    --reads "$READS" \
    --human_ref "$HUMAN_REF" \
    --kraken2_db "$KRAKEN_DB" \
    --clade_refs "$CLADE_REFS" \
    --outdir "$OUTDIR" \
    -resume
