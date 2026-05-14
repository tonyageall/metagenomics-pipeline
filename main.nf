#!/usr/bin/env nextflow
nextflow.enable.dsl=2

params.reads       = null       // path to FASTQ (single) or glob for paired "sample_{1,2}.fastq.gz"
params.human_ref   = null       // mounted human reference (e.g., GRCh38.fa)
params.outdir      = 'results'
params.kraken2_db  = '/db/kraken2'
params.clade_refs  = '/ref/clade_refs_combined.fa'  // HA + NA + SARS-CoV-2 nucleotide reference
params.min_gwas_reads = 10000000

workflow {
    // Detect input type
    if (params.reads =~ /.*\{1,2\}.*/ || params.reads =~ /.*_R[12].*/) {
        reads_ch = Channel.fromFilePairs(params.reads, checkIfExists: true)
        sequencing_mode = 'illumina'
    } else {
        reads_ch = Channel.fromPath(params.reads, checkIfExists: true)
            .map { f -> [f.baseName.replaceAll(/\.fastq.*/, ''), [f]] }
        sequencing_mode = 'ont'
    }

    // Step 1: Filter human reads
    filtered = FILTER_HUMAN(reads_ch, file(params.human_ref), sequencing_mode)

    // Step 1b: GWAS genotyping if human read depth is sufficient
    human_depth = CHECK_HUMAN_DEPTH(filtered.human_bam)
    gwas_eligible = human_depth.filter { sample, bam, count -> count.text.trim().toLong() >= params.min_gwas_reads }
        .map { sample, bam, count -> [sample, bam] }
    GATK_GENOTYPE(gwas_eligible, file(params.human_ref))

    // Step 2: Classify with Kraken2 (single unbiased DB — covers all domains)
    classified = CLASSIFY(filtered.non_human)

    // Step 2b: Assemble unclassified reads for manual inspection
    ASSEMBLE_UNCLASSIFIED(classified.unclassified, sequencing_mode)

    // Step 3: Assembly for segmented genomes
    to_assemble = classified.report
        .filter { sample, report, reads -> has_segmented(report) }
    assembled = ASSEMBLE(to_assemble, sequencing_mode)

    // Step 4: Extract flu/covid reads by Kraken classification, assemble, and clade-call
    to_clade = classified.report
        .filter { sample, report, reads -> has_nextclade_target(report) }
        .map { sample, report, reads -> [sample, reads] }
        .join(classified.classifications.map { sample, output, reads -> [sample, output] })
    clades = EXTRACT_AND_CLADE(to_clade, sequencing_mode, file(params.clade_refs))

    // Step 4b: Summarize all clade calls into a single TSV
    SUMMARIZE_CLADES(clades.results.map { sample, files -> files }.collect())

    // Step 5: Protein haplotypes
    haplotypes = COUNT_HAPLOTYPES(assembled.contigs)

    // Step 6: Salmon quantification
    QUANTIFY_SALMON(assembled.contigs, filtered.non_human)

    // Step 7: Biosynthetic gene cluster identification (antiSMASH on assembled contigs)
    // Step 7: Biosynthetic gene cluster identification (only if bacteria/fungi detected)
    bgc_input = ASSEMBLE_UNCLASSIFIED.out
        .filter { sample, contigs -> contigs != null }
    DETECT_BGC(bgc_input)
}

// --- PROCESSES ---

process FILTER_HUMAN {
    tag "$sample"
    publishDir "${params.outdir}/filtered", mode: 'copy'

    input:
    tuple val(sample), path(reads)
    path human_ref
    val mode

    output:
    tuple val(sample), path("${sample}_nonhuman*.fastq.gz"), emit: non_human
    tuple val(sample), path("${sample}_human.bam"), emit: human_bam

    script:
    if (mode == 'ont')
        """
        minimap2 -d ref.mmi ${human_ref}
        minimap2 -ax map-ont -t ${task.cpus} ref.mmi ${reads[0]} | \
            samtools sort -@ ${task.cpus} -m 1G -o aligned.bam
        samtools index aligned.bam
        samtools view -b -f 4 aligned.bam | samtools fastq - | gzip > ${sample}_nonhuman.fastq.gz
        samtools view -b -F 4 aligned.bam > ${sample}_human.bam
        """
    else
        """
        minimap2 -d ref.mmi ${human_ref}
        minimap2 -ax sr -t ${task.cpus} ref.mmi ${reads[0]} ${reads[1]} | \
            samtools sort -@ ${task.cpus} -m 1G -o aligned.bam
        samtools index aligned.bam
        samtools view -b -f 4 aligned.bam | \
            samtools fastq -1 ${sample}_nonhuman_1.fastq.gz -2 ${sample}_nonhuman_2.fastq.gz -s /dev/null -
        samtools view -b -F 4 aligned.bam > ${sample}_human.bam
        """
}

process CLASSIFY {
    tag "$sample"
    publishDir "${params.outdir}/classification", mode: 'copy'

    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("${sample}_kraken_report.txt"), path(reads), emit: report
    tuple val(sample), path("${sample}_unclassified*"), emit: unclassified
    tuple val(sample), path("${sample}_kraken_output.txt"), path(reads), emit: classifications

    script:
    def input_flag = reads.size() > 1 ? "--paired ${reads[0]} ${reads[1]}" : "${reads[0]}"
    """
    kraken2 --db ${params.kraken2_db} \
        --report ${sample}_kraken_report.txt \
        --output ${sample}_kraken_output.txt \
        --unclassified-out ${sample}_unclassified#.fastq \
        --threads ${task.cpus} \
        ${input_flag}
    gzip ${sample}_unclassified*.fastq
    """
}

process ASSEMBLE {
    tag "$sample"
    publishDir "${params.outdir}/assembly", mode: 'copy'

    input:
    tuple val(sample), path(report), path(reads)
    val mode

    output:
    tuple val(sample), path("${sample}_contigs.fasta"), emit: contigs

    script:
    if (mode == 'ont')
        """
        rnaspades.py --only-assembler -s ${reads[0]} -o spades_out -t ${task.cpus}
        cp spades_out/transcripts.fasta ${sample}_contigs.fasta
        """
    else
        """
        metaspades.py -1 ${reads[0]} -2 ${reads[1]} -o spades_out -t ${task.cpus}
        cp spades_out/contigs.fasta ${sample}_contigs.fasta
        """
}

process EXTRACT_AND_CLADE {
    tag "$sample"
    publishDir "${params.outdir}/clades", mode: 'copy'

    input:
    tuple val(sample), path(reads), path(kraken_output)
    val mode
    path clade_ref

    output:
    tuple val(sample), path("${sample}_nextclade_*.tsv"), emit: results
    tuple val(sample), path("${sample}_*_contigs.fa"), optional: true, emit: segments

    script:
    def spades_cmd = mode == 'ont' ? "rnaspades.py --only-assembler" : "metaspades.py"
    """
    # Extract flu/covid read IDs from Kraken output
    awk '\$1 == "C"' ${kraken_output} > classified_reads.txt
    grep -E '11320|11520|11552' classified_reads.txt | cut -f2 | sort -u > flu_read_ids.txt || true
    grep '2697049' classified_reads.txt | cut -f2 | sort -u > cov_read_ids.txt || true

    # --- FLU: extract reads, assemble, map to HA/NA refs ---
    if [ -s flu_read_ids.txt ]; then
        seqkit grep -f flu_read_ids.txt ${reads[0]} > flu_r1.fq
        if [ ${reads.size()} -gt 1 ]; then
            seqkit grep -f flu_read_ids.txt ${reads[1]} > flu_r2.fq
            ${spades_cmd} -1 flu_r1.fq -2 flu_r2.fq -o flu_asm -t ${task.cpus} --only-assembler 2>/dev/null || true
        else
            ${spades_cmd} -s flu_r1.fq -o flu_asm -t ${task.cpus} --only-assembler 2>/dev/null || true
        fi

        FLU_CONTIGS=\$(ls flu_asm/contigs.fasta flu_asm/transcripts.fasta 2>/dev/null | head -1)
        if [ -n "\$FLU_CONTIGS" ] && [ -s "\$FLU_CONTIGS" ]; then
            # Map contigs to HA/NA/COVID refs
            minimap2 -ax asm20 ${clade_ref} \$FLU_CONTIGS 2>/dev/null | samtools view -F 4 > flu_mapped.sam

            # HA contigs (match any HA reference: CY121680=H1N1, CY163680=H3N2, CY073893=Vic, CY019707=Yam)
            awk '\$3 ~ /CY121680|CY163680|CY073893|CY019707/' flu_mapped.sam | cut -f1 | sort -u > ha_ids.txt
            if [ -s ha_ids.txt ]; then
                seqkit grep -f ha_ids.txt \$FLU_CONTIGS > ${sample}_ha_contigs.fa
                nextclade run ${sample}_ha_contigs.fa --dataset-name flu_h1n1pdm_ha --output-tsv ${sample}_nextclade_flu_ha.tsv 2>/dev/null || \
                nextclade run ${sample}_ha_contigs.fa --dataset-name flu_h3n2_ha --output-tsv ${sample}_nextclade_flu_ha.tsv 2>/dev/null || \
                nextclade run ${sample}_ha_contigs.fa --dataset-name flu_vic_ha --output-tsv ${sample}_nextclade_flu_ha.tsv 2>/dev/null || \
                nextclade run ${sample}_ha_contigs.fa --dataset-name flu_yam_ha --output-tsv ${sample}_nextclade_flu_ha.tsv 2>/dev/null || true
            fi

            # NA contigs (match any NA reference: CY121682=H1N1, CY163682=H3N2, CY073894=Vic, CY019709=Yam)
            awk '\$3 ~ /CY121682|CY163682|CY073894|CY019709/' flu_mapped.sam | cut -f1 | sort -u > na_ids.txt
            if [ -s na_ids.txt ]; then
                seqkit grep -f na_ids.txt \$FLU_CONTIGS > ${sample}_na_contigs.fa
                nextclade run ${sample}_na_contigs.fa --dataset-name flu_h1n1pdm_na --output-tsv ${sample}_nextclade_flu_na.tsv 2>/dev/null || \
                nextclade run ${sample}_na_contigs.fa --dataset-name flu_h3n2_na --output-tsv ${sample}_nextclade_flu_na.tsv 2>/dev/null || \
                nextclade run ${sample}_na_contigs.fa --dataset-name flu_vic_na --output-tsv ${sample}_nextclade_flu_na.tsv 2>/dev/null || \
                nextclade run ${sample}_na_contigs.fa --dataset-name flu_yam_na --output-tsv ${sample}_nextclade_flu_na.tsv 2>/dev/null || true
            fi
        fi
    fi

    # --- COVID: extract reads, assemble, nextclade full genome ---
    if [ -s cov_read_ids.txt ]; then
        seqkit grep -f cov_read_ids.txt ${reads[0]} > cov_r1.fq
        if [ ${reads.size()} -gt 1 ]; then
            seqkit grep -f cov_read_ids.txt ${reads[1]} > cov_r2.fq
            ${spades_cmd} -1 cov_r1.fq -2 cov_r2.fq -o cov_asm -t ${task.cpus} --only-assembler 2>/dev/null || true
        else
            ${spades_cmd} -s cov_r1.fq -o cov_asm -t ${task.cpus} --only-assembler 2>/dev/null || true
        fi

        COV_CONTIGS=\$(ls cov_asm/contigs.fasta cov_asm/transcripts.fasta 2>/dev/null | head -1)
        if [ -n "\$COV_CONTIGS" ] && [ -s "\$COV_CONTIGS" ]; then
            cp \$COV_CONTIGS ${sample}_cov_contigs.fa
            nextclade run ${sample}_cov_contigs.fa --dataset-name sars-cov-2 --output-tsv ${sample}_nextclade_sars-cov-2.tsv 2>/dev/null || true
        fi
    fi

    # Ensure at least one TSV output
    if ! ls ${sample}_nextclade_*.tsv 1>/dev/null 2>&1; then
        printf "sample_id\\tdataset\\tclade\\n${sample}\\tnone\\tunassigned\\n" > ${sample}_nextclade_none.tsv
    fi
    """
}

process COUNT_HAPLOTYPES {
    tag "$sample"
    publishDir "${params.outdir}/haplotypes", mode: 'copy'

    input:
    tuple val(sample), path(contigs)

    output:
    tuple val(sample), path("${sample}_haplotypes.tsv")

    script:
    """
    # Predict ORFs
    prodigal -i ${contigs} -a ${sample}_proteins.faa -p meta -q

    # Cluster at 100% identity to find unique haplotypes
    cd-hit -i ${sample}_proteins.faa -o ${sample}_clustered -c 1.0 -d 0

    # Count haplotypes per cluster
    count_haplotypes.py ${sample}_proteins.faa ${sample}_clustered.clstr > ${sample}_haplotypes.tsv
    """
}

process QUANTIFY_SALMON {
    tag "$sample"
    publishDir "${params.outdir}/quant", mode: 'copy'

    input:
    tuple val(sample), path(contigs)
    tuple val(sample2), path(reads)

    output:
    tuple val(sample), path("${sample}_quant")

    script:
    def read_flags = reads.size() > 1 ? "-1 ${reads[0]} -2 ${reads[1]}" : "-r ${reads[0]}"
    """
    salmon index -t ${contigs} -i salmon_idx --threads ${task.cpus}
    salmon quant -i salmon_idx -l A ${read_flags} -o ${sample}_quant --threads ${task.cpus}
    """
}

process SUMMARIZE_CLADES {
    publishDir "${params.outdir}/clades", mode: 'copy'

    input:
    path(tsv_files)

    output:
    path("clade_summary.tsv")

    script:
    """
    echo -e "sample_id\tdataset\tclade\tqc_status" > clade_summary.tsv
    for f in ${tsv_files}; do
        if [ -s "\$f" ]; then
            # Extract sample from filename, parse nextclade TSV
            SAMPLE=\$(basename "\$f" | sed 's/_nextclade_.*//')
            DATASET=\$(basename "\$f" | sed 's/.*_nextclade_//' | sed 's/.tsv//')
            tail -n +2 "\$f" | awk -F'\t' -v s="\$SAMPLE" -v d="\$DATASET" '{print s"\t"d"\t"\$2"\t"\$4}' >> clade_summary.tsv 2>/dev/null || true
        fi
    done
    """
}

process DETECT_BGC {
    tag "$sample"
    publishDir "${params.outdir}/bgc", mode: 'copy'

    input:
    tuple val(sample), path(contigs)

    output:
    tuple val(sample), path("${sample}_bgc/"), optional: true

    script:
    """
    antismash ${contigs} \
        --output-dir ${sample}_bgc \
        --genefinding-tool prodigal-m \
        --cb-general --cb-knownclusters \
        --minlength 1000 \
        --cpus ${task.cpus} \
        2>/dev/null || true
    # Remove if empty (no clusters found)
    if [ ! -f ${sample}_bgc/index.html ]; then
        rm -rf ${sample}_bgc
    fi
    """
}

process ASSEMBLE_UNCLASSIFIED {
    tag "$sample"
    publishDir "${params.outdir}/unclassified_assembly", mode: 'copy'

    input:
    tuple val(sample), path(reads)
    val mode

    output:
    tuple val(sample), path("${sample}_unclassified_contigs.fasta"), optional: true

    script:
    if (mode == 'ont')
        """
        rnaspades.py --only-assembler -s ${reads[0]} -o spades_out -t ${task.cpus} || true
        if [ -f spades_out/transcripts.fasta ]; then
            cp spades_out/transcripts.fasta ${sample}_unclassified_contigs.fasta
        fi
        """
    else
        """
        metaspades.py -1 ${reads[0]} -2 ${reads[1]} -o spades_out -t ${task.cpus} || true
        if [ -f spades_out/contigs.fasta ]; then
            cp spades_out/contigs.fasta ${sample}_unclassified_contigs.fasta
        fi
        """
}

// --- HELPER FUNCTIONS ---

def has_segmented(report_path) {
    def taxa = ['Influenza', 'Rotavirus', 'Bunyavirales', 'Orthomyxoviridae']
    report_path.readLines().any { line -> taxa.any { t -> line.contains(t) } }
}

def has_nextclade_target(report_path) {
    def taxa = ['Influenza', 'SARS-CoV-2', 'Betacoronavirus']
    report_path.readLines().any { line -> taxa.any { t -> line.contains(t) } }
}

def has_nextclade_target_from_output(report_path) {
    // Use the kraken REPORT (small file), not the per-read output
    def taxa = ['Influenza', 'SARS-CoV-2', 'Betacoronavirus']
    report_path.readLines().any { line -> taxa.any { t -> line.contains(t) } }
}

// --- GWAS GENOTYPING PROCESSES ---

process CHECK_HUMAN_DEPTH {
    tag "$sample"

    input:
    tuple val(sample), path(bam)

    output:
    tuple val(sample), path(bam), path("${sample}_read_count.txt")

    script:
    """
    samtools view -c ${bam} > ${sample}_read_count.txt
    """
}

process GATK_GENOTYPE {
    tag "$sample"
    publishDir "${params.outdir}/gwas", mode: 'copy'

    input:
    tuple val(sample), path(bam)
    path human_ref

    output:
    tuple val(sample), path("${sample}.g.vcf.gz"), emit: gvcf

    script:
    """
    # Sort, mark duplicates, index
    samtools sort -@ ${task.cpus} ${bam} -o sorted.bam
    gatk MarkDuplicates -I sorted.bam -O dedup.bam -M metrics.txt
    samtools index dedup.bam

    # Create reference dict/index if missing
    if [ ! -f ${human_ref}.fai ]; then samtools faidx ${human_ref}; fi
    REF_DICT=\$(echo ${human_ref} | sed 's/.fa\$/.dict/' | sed 's/.fasta\$/.dict/')
    if [ ! -f \$REF_DICT ]; then gatk CreateSequenceDictionary -R ${human_ref}; fi

    # Call variants
    gatk HaplotypeCaller \
        -R ${human_ref} \
        -I dedup.bam \
        -O ${sample}.g.vcf.gz \
        -ERC GVCF \
        --native-pair-hmm-threads ${task.cpus}
    """
}
