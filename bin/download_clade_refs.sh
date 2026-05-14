#!/usr/bin/env bash
set -euo pipefail

OUTDIR="${1:-reference/clade_refs}"
mkdir -p "$OUTDIR"

echo "Downloading flu HA reference..."
curl -sL 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nucleotide&id=CY121680.1&rettype=fasta&retmode=text' > "$OUTDIR/flu_ha_ref.fa"

echo "Downloading flu NA reference..."
curl -sL 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nucleotide&id=CY121682.1&rettype=fasta&retmode=text' > "$OUTDIR/flu_na_ref.fa"

echo "Downloading SARS-CoV-2 reference (Wuhan-Hu-1)..."
curl -sL 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nucleotide&id=NC_045512.2&rettype=fasta&retmode=text' > "$OUTDIR/sarscov2_ref.fa"

cat "$OUTDIR/flu_ha_ref.fa" "$OUTDIR/flu_na_ref.fa" "$OUTDIR/sarscov2_ref.fa" > "$OUTDIR/clade_refs_combined.fa"
echo "Done: $OUTDIR/clade_refs_combined.fa"
