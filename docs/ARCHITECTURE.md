# Architecture

## Design Philosophy

This pipeline prioritizes **unbiased characterization** — it classifies everything in a sample without assuming what's present, then applies targeted analysis (clade calling, segment assembly) only when specific pathogens are detected.

Key principles:
- **Pathogen-agnostic classification** — single comprehensive Kraken2 DB covers all domains
- **Targeted assembly from classified reads** — extract reads by taxon before assembly for better segment recovery
- **Modular processes** — each step is independent, resumable, and deployable as a separate Batch job
- **Fail-safe outputs** — unclassified reads are assembled separately for manual inspection

## Pipeline DAG

```
                    ┌─────────────────┐
                    │   Input FASTQ   │
                    │ (ONT or PE)     │
                    └────────┬────────┘
                             │
                    ┌────────▼────────┐
                    │  FILTER_HUMAN   │
                    │  (minimap2)     │
                    └───┬─────────┬───┘
                        │         │
              non-human │         │ human BAM
                        │         │
                        │    ┌────▼──────────┐
                        │    │CHECK_HUMAN_   │
                        │    │DEPTH          │
                        │    └────┬──────────┘
                        │         │ ≥10M reads?
                        │    ┌────▼──────────┐
                        │    │GATK_GENOTYPE  │
                        │    │(HaplotypeCaller│
                        │    │ → GVCF)       │
                        │    └───────────────┘
                        │
               ┌────────▼────────┐
               │    CLASSIFY     │
               │   (Kraken2)     │
               └──┬──────┬───┬──┘
                  │      │   │
         report   │      │   │ unclassified
                  │      │   │
    ┌─────────────┤      │   ├──────────────────┐
    │             │      │   │                  │
    │  segmented? │      │   │    ┌─────────────▼──┐
    │             │      │   │    │ASSEMBLE_       │
    │    ┌────────▼──┐   │   │    │UNCLASSIFIED    │
    │    │ ASSEMBLE  │   │   │    └────────┬───────┘
    │    │(metaSPAdes│   │   │             │
    │    │/rnaSPAdes)│   │   │    ┌────────▼───────┐
    │    └─────┬─────┘   │   │    │  DETECT_BGC    │
    │          │         │   │    │  (antiSMASH)   │
    │          │         │   │    └────────────────┘
    │    ┌─────▼─────┐   │   │
    │    │COUNT_      │   │   │
    │    │HAPLOTYPES  │   │   │
    │    └───────────┘   │   │
    │                    │   │
    │    ┌───────────┐   │   │
    │    │QUANTIFY_  │   │   │
    │    │SALMON     │◄──┘   │
    │    └───────────┘       │
    │                        │
    │  flu/covid detected?   │
    │                        │
    ├────────────────────────┘
    │
    ┌────────▼────────────┐
    │  EXTRACT_AND_CLADE  │
    │                     │
    │  1. Extract reads   │
    │     by Kraken taxid │
    │  2. Assemble        │
    │  3. minimap2 → refs │
    │     (HA/NA/COVID)   │
    │  4. Nextclade       │
    └─────────┬───────────┘
              │
    ┌─────────▼───────────┐
    │  SUMMARIZE_CLADES   │
    │  (clade_summary.tsv)│
    └─────────────────────┘
```

## Tool Selection Rationale

| Step | Tool | Why |
|------|------|-----|
| Human filtering | minimap2 | Fast, handles both ONT and short reads with preset switching |
| Classification | Kraken2 (MinusB) | k-mer based, fast, comprehensive DB covers archaea+viral+human |
| Assembly | metaSPAdes/rnaSPAdes | Handles mixed populations, segmented genomes |
| Segment ID | minimap2 (asm20) | Aligns assembled contigs to HA/NA/COVID references |
| Clade calling | Nextclade v3 | Official tool, maintained datasets for flu subtypes + COVID |
| ORF prediction | Prodigal (meta mode) | Standard for metagenomes |
| Haplotypes | CD-HIT (100% identity) | Fast clustering, counts unique protein variants |
| Quantification | Salmon | Accurate, fast, works on assembled references |
| BGC detection | antiSMASH | Gold standard for biosynthetic gene clusters |
| Host genotyping | GATK HaplotypeCaller | Standard for germline variant calling, GVCF for joint genotyping |

## Clade Calling Strategy

The clade calling uses a **targeted extraction** approach:

1. Kraken2 classifies all reads against an unbiased DB
2. Reads assigned to Influenza (taxid 11320/11520) or SARS-CoV-2 (taxid 2697049) are extracted
3. Extracted reads are assembled in isolation (better coverage per segment)
4. Assembled contigs are mapped against multi-subtype references:
   - HA: H1N1 pdm09, H3N2, B/Victoria, B/Yamagata
   - NA: H1N1 pdm09, H3N2, B/Victoria, B/Yamagata
   - COVID: Wuhan-Hu-1 (NC_045512.2)
5. Contigs mapping to HA refs → Nextclade HA datasets
6. Contigs mapping to NA refs → Nextclade NA datasets
7. COVID contigs → Nextclade sars-cov-2 dataset

This avoids submitting irrelevant contigs to Nextclade and ensures proper segment separation.

## GWAS Integration

When human reads exceed ~0.5x coverage (10M reads at 150bp), the pipeline runs GATK HaplotypeCaller in GVCF mode. The hypothesis: host genotype may correlate with co-infection susceptibility. GVCFs from multiple samples can be joint-genotyped downstream for association testing.

## Deployment Architecture

```
Local:  Docker container → Nextflow (local executor)
AWS:    ECR container → Nextflow (awsbatch executor) → AWS Batch → S3
```

The same `main.nf` runs in both environments. The `-profile aws` flag switches execution to AWS Batch where each process becomes an independent job with auto-scaling spot instances.

## Future: Phase 2 (Spike-in Controls)

- **Zymo mock community** — known composition → absolute quantification by comparing observed vs expected
- **Xeno thermo RNA** — alien RNA spike-in → extraction efficiency = (recovered reads / expected reads)
- These will be additional Nextflow processes that map reads against spike-in references and compute QC metrics
