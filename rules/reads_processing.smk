rule fastqc:
    input:
        raw_R1 = f"{RAW_READS_FASTQ}/{{sample}}_R1.fastq.gz",
        raw_R2 = f"{RAW_READS_FASTQ}/{{sample}}_R2.fastq.gz"
    output:
        html_R1 = f"{PROJECTNAME}/{{sample}}/reads_processing/fastqc/{{sample}}_R1_fastqc_before.html",
        html_R2 = f"{PROJECTNAME}/{{sample}}/reads_processing/fastqc/{{sample}}_R2_fastqc_before.html"
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_fastqc.log"
    conda:
        "../envs/fastqc.yaml"
    threads:
        config["fastqc"]["threads"]
    shell:
        """
        fastqc -o `dirname {output.html_R1}` -t {threads} {input.raw_R1} {input.raw_R2} 2>{log}
        """

rule trimmomatic:
    input:
        raw_R1 = f"{RAW_READS_FASTQ}/{{sample}}_R1.fastq.gz",
        raw_R2 = f"{RAW_READS_FASTQ}/{{sample}}_R2.fastq.gz"
    output:
        paired_R1 = f"{PROJECTNAME}/{{sample}}/reads_processing/trimmomatic/{{sample}}_paired_R1.fastq.gz",
        paired_R2 = f"{PROJECTNAME}/{{sample}}/reads_processing/trimmomatic/{{sample}}_paired_R2.fastq.gz",
        unpaired_R1 = f"{PROJECTNAME}/{{sample}}/reads_processing/trimmomatic/{{sample}}_unpaired_R1.fastq.gz",
        unpaired_R2 = f"{PROJECTNAME}/{{sample}}/reads_processing/trimmomatic/{{sample}}_unpaired_R2.fastq.gz"
    params:
        adapter = config['trimmomatic']['adapter']
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_trimmomatic.log"
    conda:
        "../envs/trimmomatic.yaml"
    threads:
        config['trimmomatic']['threads']
    shell:
        """
        trimmomatic PE -threads {threads} \
        {input.raw_R1} {input.raw_R2} \
        {output.paired_R1} {output.unpaired_R1} \
        {output.paired_R2} {output.unpaired_R2} \
        ILLUMINACLIP:{params.adapter}:2:30:10:8:keepBothReads HEADCROP:15 SLIDINGWINDOW:4:25 \
        2>{log}
        """

rule sus_scrofa_bowtie_build:
    input:
        genome = config['genome_Sus_scrofa']
    output:
        index_genome = f"{PROJECTNAME}/{{sample}}/reads_processing/bowtie2/sus_scrofa.1.bt2"
    params:
        index_basename = f"{PROJECTNAME}/{{sample}}/reads_processing/bowtie2/sus_scrofa"
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_sus_scrofa_bowtie_build.log"
    conda:
        "../envs/bowtie2.yaml"
    threads:
        config['bowtie2']['threads']
    shell:
        """
        bowtie2-build --threads {threads} {input.genome} {params.index_basename} 2>{log}
        """

rule align_sus_scrofa_genome:
    input:
        index_genome = f"{PROJECTNAME}/{{sample}}/reads_processing/bowtie2/sus_scrofa.1.bt2",
        paired_R1 = f"{PROJECTNAME}/{{sample}}/reads_processing/trimmomatic/{{sample}}_paired_R1.fastq.gz",
        paired_R2 = f"{PROJECTNAME}/{{sample}}/reads_processing/trimmomatic/{{sample}}_paired_R2.fastq.gz",
        unpaired_R1 = f"{PROJECTNAME}/{{sample}}/reads_processing/trimmomatic/{{sample}}_unpaired_R1.fastq.gz",
        unpaired_R2 = f"{PROJECTNAME}/{{sample}}/reads_processing/trimmomatic/{{sample}}_unpaired_R2.fastq.gz"
    output:
        bam_align = f"{PROJECTNAME}/{{sample}}/reads_processing/bowtie2/{{sample}}_reads.bam"
    params:
        index_basename = f"{PROJECTNAME}/{{sample}}/reads_processing/bowtie2/sus_scrofa"
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_align_sus_scrofa_genome.log"
    conda:
        "../envs/bowtie2.yaml"
    threads:
        config['bowtie2']['threads']
    shell:
        """
        bowtie2 -p {threads} \
        -x {params.index_basename} \
        -1 {input.paired_R1} \
        -2 {input.paired_R2} \
        -r {unpaired_R1},{unpaired_R2} | \
        samtools view -b -@ {threads} - > {output.alignement_host_bam} \
        2>>{log}
        """

rule remove_sus_scrofa_reads:
    input:
        bam_align = f"{PROJECTNAME}/{{sample}}/reads_processing/bowtie2/{{sample}}_reads.bam"
    output:
        filter_R1 = f"{PROJECTNAME}/{{sample}}/reads_processing/{{sample}}_clean_R1.fastq.gz",
        filter_R2 = f"{PROJECTNAME}/{{sample}}/reads_processing/{{sample}}_clean_R2.fastq.gz"
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_remove_sus_scrofa_reads.log"
    conda:
        "../envs/bowtie2.yaml"
    threads:
        config['bowtie2']['threads']
    shell:
        """
        samtools view -b -@ {threads} -f 12 -F 256 \
        {input.bam_align} | \
        samtools sort -n -m 5G -@ {threads} - | \
        samtools fastq -@ {threads} - \
        -1 {output.filter_R1} \
        -2 {output.filter_R2} \
        -n 2>>{log}
        """
