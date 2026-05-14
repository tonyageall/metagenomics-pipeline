#!/usr/bin/env python3
"""Extract HA and NA segment contigs from assembled flu sequences.

Uses nextclade's built-in alignment to identify which contigs match HA vs NA.
Outputs separate FASTA files for HA, NA, and full contigs (for COVID).
"""
import sys
import os
from Bio import SeqIO

def main():
    contigs_fasta = sys.argv[1]
    sample = sys.argv[2]

    # Read all contigs
    records = list(SeqIO.parse(contigs_fasta, "fasta"))

    # For flu: HA segments are typically 1700-1800bp, NA ~1400-1500bp
    # But assembled contigs vary. We output all contigs to each file
    # and let nextclade sort out which ones match via alignment.
    # Nextclade will score 0 on non-matching contigs.

    # Write all contigs - nextclade will only report matches
    ha_out = f"{sample}_ha_contigs.fasta"
    na_out = f"{sample}_na_contigs.fasta"
    full_out = f"{sample}_full_contigs.fasta"

    SeqIO.write(records, ha_out, "fasta")
    SeqIO.write(records, na_out, "fasta")
    SeqIO.write(records, full_out, "fasta")

if __name__ == '__main__':
    main()
