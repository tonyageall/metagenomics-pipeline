#!/usr/bin/env bash
set -euo pipefail

# --- Build a synthetic test consortium by mixing reads from known sources ---
#
# Supports paired-end (Illumina) and single-end (ONT) inputs.
# For paired-end, provide R1,R2 separated by comma.
#
# Usage:
#   # Single-end (ONT)
#   ./test/build_consortium.sh -h ont_human.fq.gz -f ont_flu.fq.gz -c ont_covid.fq.gz
#
#   # Paired-end (Illumina)
#   ./test/build_consortium.sh -h human_R1.fq.gz,human_R2.fq.gz \
#                              -f flu_R1.fq.gz,flu_R2.fq.gz \
#                              -c covid_R1.fq.gz,covid_R2.fq.gz \
#                              -o test/consortium

HUMAN_READS=""
FLU_READS=""
COVID_READS=""
OUTPUT="test/consortium"
SEED=42

N_HUMAN=0
N_FLU=5000
N_COVID=5000

while [[ $# -gt 0 ]]; do
    case $1 in
        -h|--human)    HUMAN_READS="$2"; shift 2;;
        -f|--flu)      FLU_READS="$2"; shift 2;;
        -c|--covid)    COVID_READS="$2"; shift 2;;
        -o|--output)   OUTPUT="$2"; shift 2;;
        --n-human)     N_HUMAN="$2"; shift 2;;
        --n-flu)       N_FLU="$2"; shift 2;;
        --n-covid)     N_COVID="$2"; shift 2;;
        --seed)        SEED="$2"; shift 2;;
        *) echo "Unknown: $1"; exit 1;;
    esac
done

if [[ -z "$FLU_READS" || -z "$COVID_READS" ]]; then
    echo "Usage: $0 -f <reads> -c <reads> [-h <reads>] [-o output_prefix]"
    echo ""
    echo "  For single-end (ONT):   -f reads.fq.gz"
    echo "  For paired-end:         -f R1.fq.gz,R2.fq.gz"
    echo "  Human reads optional:   -h reads.fq.gz"
    echo ""
    echo "Options:"
    echo "  --n-human N   Number of human reads to sample (default: $N_HUMAN)"
    echo "  --n-flu N     Number of flu reads to sample (default: $N_FLU)"
    echo "  --n-covid N   Number of covid reads to sample (default: $N_COVID)"
    echo "  --seed N      Random seed (default: $SEED)"
    exit 1
fi

# Detect paired vs single from first available input (comma = paired)
if [[ "$FLU_READS" == *","* ]]; then
    MODE="paired"
else
    MODE="single"
fi

mkdir -p "$(dirname "$OUTPUT")"
TMPDIR=$(mktemp -d)
trap "rm -rf $TMPDIR" EXIT

subset_reads() {
    local input="$1" n="$2" label="$3"
    echo "Subsetting $n $label reads ($MODE)..."

    if [[ "$MODE" == "paired" ]]; then
        local r1="${input%%,*}" r2="${input##*,}"
        seqtk sample -s$SEED "$r1" "$n" | gzip > "$TMPDIR/${label}_1.fq.gz"
        seqtk sample -s$SEED "$r2" "$n" | gzip > "$TMPDIR/${label}_2.fq.gz"
    else
        seqtk sample -s$SEED "$input" "$n" | gzip > "$TMPDIR/${label}.fq.gz"
    fi
}

subset_reads "$FLU_READS" "$N_FLU" "flu"
subset_reads "$COVID_READS" "$N_COVID" "covid"
if [[ -n "$HUMAN_READS" && "$N_HUMAN" -gt 0 ]]; then
    subset_reads "$HUMAN_READS" "$N_HUMAN" "human"
fi

echo "Mixing into consortium..."
if [[ "$MODE" == "paired" ]]; then
    cat "$TMPDIR"/*_1.fq.gz > "${OUTPUT}_1.fastq.gz"
    cat "$TMPDIR"/*_2.fq.gz > "${OUTPUT}_2.fastq.gz"
    echo "Output: ${OUTPUT}_1.fastq.gz, ${OUTPUT}_2.fastq.gz"
else
    cat "$TMPDIR"/*.fq.gz > "${OUTPUT}.fastq.gz"
    echo "Output: ${OUTPUT}.fastq.gz"
fi

TOTAL=$(( N_HUMAN + N_FLU + N_COVID ))
echo "Done ($TOTAL total reads, mode: $MODE)"
if [[ "$N_HUMAN" -gt 0 ]]; then
    echo "  Human: $N_HUMAN ($(awk "BEGIN{printf \"%.1f\", $N_HUMAN/$TOTAL*100}")%)"
fi
echo "  Flu:   $N_FLU ($(awk "BEGIN{printf \"%.1f\", $N_FLU/$TOTAL*100}")%)"
echo "  COVID: $N_COVID ($(awk "BEGIN{printf \"%.1f\", $N_COVID/$TOTAL*100}")%)"
