# Reference Databases

These databases are too large for git. Download them using `./download_references.sh` or manually.

## Kraken2 — MinusB (primary, unbiased)

- **Source**: https://genome-idx.s3.amazonaws.com/kraken/k2_minusb_20260226.tar.gz
- **Contents**: RefSeq archaea, viral, plasmid, human, UniVec_Core (everything except bacteria)
- **Size**: 7.9 GB download / 11.1 GB index
- **Date**: February 26, 2026
- **Location**: `reference/kraken2_minusb/`
- **Note**: Bacteria excluded to reduce DB size; bacterial classification uses 16S if needed

## Kraken2 — Viral (lightweight alternative for testing)

- **Source**: https://genome-idx.s3.amazonaws.com/kraken/k2_viral_20260226.tar.gz
- **Contents**: RefSeq viral only
- **Size**: 542 MB download / 600 MB index
- **Date**: February 26, 2026
- **Location**: `reference/kraken2_viral/`

## GATK Resource Bundle (GRCh38)

- **Source**: gs://gcp-public-data--broad-references/hg38/v0/
- **Contents**:
  - Homo_sapiens_assembly38.fasta (+ .fai, .dict)
  - Homo_sapiens_assembly38.dbsnp138.vcf (+ .idx)
  - Mills_and_1000G_gold_standard.indels.hg38.vcf.gz (+ .tbi)
  - 1000G_phase1.snps.high_confidence.hg38.vcf.gz (+ .tbi)
- **Size**: ~13 GB total
- **Location**: `reference/gatk_hg38/`

## Test Reference

- **Source**: https://hgdownload.cse.ucsc.edu/goldenpath/hg38/chromosomes/chr22.fa.gz
- **Contents**: GRCh38 chromosome 22 only (for pipeline logic testing)
- **Size**: 50 MB
- **Location**: `reference/test/chr22.fa`
