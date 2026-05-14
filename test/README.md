# Test Data

FASTQ files are not tracked in git. Download them using the SRA accessions below.

## Accessions

| Source | Accession | Description |
|--------|-----------|-------------|
| Human  | SRR000000 | WGS Illumina paired-end (replace with actual) |
| Flu    | SRR000000 | Influenza A H1N1 (replace with actual) |
| COVID  | SRR000000 | SARS-CoV-2 (replace with actual) |

## Download

```bash
# Install SRA toolkit if needed
# conda install -c bioconda sra-tools

# Download and convert to FASTQ
fastq-dump --split-files --gzip SRR000000 -O test/
```

## Build Test Consortium

```bash
# Single-end (ONT)
./test/build_consortium.sh -h test/human.fq.gz -f test/flu.fq.gz -c test/covid.fq.gz

# Paired-end (Illumina)
./test/build_consortium.sh -h test/human_1.fq.gz,test/human_2.fq.gz \
                           -f test/flu_1.fq.gz,test/flu_2.fq.gz \
                           -c test/covid_1.fq.gz,test/covid_2.fq.gz
```
