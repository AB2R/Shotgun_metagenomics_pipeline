rule prodigal:
    input:
        clean_metagenome = f"{PROJECTNAME}/{{sample}}/metagenome/filter_metagenome/{{sample}}_clean_metagenome.fa"
    output:
        gene_coords = f"{PROJECTNAME}/{{sample}}/annotation/prodigal/{{sample}}_genes_coords.gbk",
        gene_proteins = f"{PROJECTNAME}/{{sample}}/annotation/prodigal/{{sample}}_genes_proteins.faa",
        gene_nucleotides = f"{PROJECTNAME}/{{sample}}/annotation/prodigal/{{sample}}_genes_nucleotides.fna"
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_prodigal.log"
    conda:
        "../envs/prodigal.yaml"
    shell:
        """
        prodigal -i {input.clean_metagenome} \
        -o {output.gene_coords} \
        -a {output.gene_proteins} \
        -d {output.gene_nucleotides} \
        -p meta \
        2>{log}
        """

rule abricate:
    input:
        gene_nucleotides = f"{PROJECTNAME}/{{sample}}/annotation/prodigal/{{sample}}_genes_nucleotides.fna"
    output:
        ncbi_ARG = f"{PROJECTNAME}/{{sample}}/annotation/abricate/{{sample}}_ARG.ncbi.tab"
    params:
        min_identity = config['abricate']['minid'],
        min_coverage = config['abricate']['mincov']
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_abricate.log"
    conda:
        "../envs/abricate.yaml"
    threads:
        config['abricate']['threads']
    shell:
        """
        abricate --threads {threads} --minid {params.min_identity} --mincov {params.min_coverage} --nopath --db ncbi {input.gene_nucleotides} > {output.ncbi_ARG} 2>{log}
        """

rule bacmet:
    input:
        gene_proteins = f"{PROJECTNAME}/{{sample}}/annotation/prodigal/{{sample}}_genes_proteins.faa"
    output:
        bacmet_result = f"{PROJECTNAME}/{{sample}}/annotation/bacmet/{{sample}}_BRG_MRG_bacmet.txt.table"
    params:
        output_basename = f"{PROJECTNAME}/{{sample}}/annotation/bacmet/{{sample}}_BRG_MRG_bacmet.txt",
        database_path = config["bacmet"]["database_path"],
        bacmet_scan = config["bacmet"]["bacmet_scan"]
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_bacmet.log"
    conda:
        "../envs/blast.yaml"
    threads:
        config['bacmet']['threads']
    shell:
        """
        chmod +x {params.bacmet_scan}
        {params.bacmet_scan} -cpu {threads} -i {input.gene_proteins} -protein -blast -table -counts -o {params.output_basename} -d {params.database_path} 2>{log}
        """

rule mge:
    input:
        gene_nucleotides = f"{PROJECTNAME}/{{sample}}/annotation/prodigal/{{sample}}_genes_nucleotides.fna"
    output:
        mge_result = f"{PROJECTNAME}/{{sample}}/annotation/mge/{{sample}}_result_blast.txt"
    params:
        database = config["mge"]["database"]
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_mge.log"
    conda:
        "../envs/blast.yaml"
    threads:
        config['mge']['threads']
    shell:
        """
        blastn -db {params.database} -query {input.gene_nucleotides} -num_threads {threads} -outfmt 6 > {output.mge_result} 2>{log}
        """

rule genes_bowtie_build:
    input:
        gene_nucleotides = f"{PROJECTNAME}/{{sample}}/annotation/prodigal/{{sample}}_genes_nucleotides.fna"
    output:
        index_genes = f"{PROJECTNAME}/{{sample}}/annotation/prodigal/{{sample}}_genes.1.bt2"
    params:
        genes_basename = f"{PROJECTNAME}/{{sample}}/annotation/prodigal/{{sample}}_genes"
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_genes_bowtie_build.log"
    conda:
        "../envs/bowtie2.yaml"
    threads:
        config['genes_bowtie_build']['threads']
    shell:
        """
        bowtie2-build --threads {threads} {input.gene_nucleotides} {params.genes_basename} 2>{log}
        """

rule reads_sort:
    input:
        filter_R1 = f"{PROJECTNAME}/{{sample}}/reads_processing/{{sample}}_clean_R1.fastq.gz",
        filter_R2 = f"{PROJECTNAME}/{{sample}}/reads_processing/{{sample}}_clean_R2.fastq.gz",
        index_genes = f"{PROJECTNAME}/{{sample}}/annotation/prodigal/{{sample}}_genes.1.bt2"
    output:
        reads_sort_bam = f"{PROJECTNAME}/{{sample}}/annotation/abundance/{{sample}}_sort_reads.bam"
    params:
        genes_basename = f"{PROJECTNAME}/{{sample}}/annotation/prodigal/{{sample}}_genes"
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_reads_abundance.log"
    conda:
        "../envs/bowtie2.yaml"
    threads:
        config['abundance']['threads']
    shell:
        """
        bowtie2 -p {threads} -x {params.genes_basename} -1 {input.filter_R1} -2 {input.filter_R2} | \
        samtools view -b -h -@ {threads} - | \
        samtools sort -@ {threads} -o {output.reads_sort_bam} - 2>>{log}
        """

rule reads_abundance:
    input:
        reads_sort_bam = f"{PROJECTNAME}/{{sample}}/annotation/abundance/{{sample}}_sort_reads.bam"
    output:
        reads_abundance = f"{PROJECTNAME}/{{sample}}/annotation/abundance/{{sample}}_reads_abundance.tab"
    params:
        bam_index = f"{PROJECTNAME}/{{sample}}/annotation/abundance/{{sample}}_sort_reads.bam.bai",
        remove_file = f"{PROJECTNAME}/{{sample}}/annotation/abundance/{{sample}}_sort_reads.bam*"
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_reads_abundance.log"
    conda:
        "../envs/bowtie2.yaml"
    threads:
        config['abundance']['threads']
    shell:
        """
        samtools index -@ {threads} -o {params.bam_index} {input.reads_sort_bam} 2>>{log}
        samtools idxstats -@ {threads} {input.reads_sort_bam} > {output.reads_abundance} 2>>{log}
        rm {params.remove_file}
        """