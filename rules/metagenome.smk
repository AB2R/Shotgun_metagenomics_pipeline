rule megahit:
    input:
        filter_R1 = f"{PROJECTNAME}/{{sample}}/reads_processing/{{sample}}_clean_R1.fastq.gz",
        filter_R2 = f"{PROJECTNAME}/{{sample}}/reads_processing/{{sample}}_clean_R2.fastq.gz"
    output:
        metagenome = f"{PROJECTNAME}/{{sample}}/metagenome/megahit/{{sample}}_metagenome.contigs.fa"
    params:
        min_contig_len = config['megahit']['min-contig-len'],
        options = config['megahit']['others_options'],
        prefix = f"{{sample}}_metagenome",
        output_folder = f"{PROJECTNAME}/{{sample}}/metagenome/megahit/"
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_megahit.log"
    conda:
        "../envs/megahit.yaml"
    singularity:
        "docker://quay.io/biocontainers/megahit:1.2.9--h43eeafb_5"
    threads:
        config['megahit']['threads']
    shell:
        """
        megahit -t {threads} \
        -1 {input.filter_R1} \
        -2 {input.filter_R2} \
        --min-contig-len {params.min_contig_len} \
        {params.options} \
        -o {params.output_folder} \
        --out-prefix {params.prefix} \
        2>{log}
        """

rule build_contig_index:
    input:
        metagenome = f"{PROJECTNAME}/{{sample}}/metagenome/megahit/{{sample}}_metagenome.contigs.fa"
    output:
        contig_index = f"{PROJECTNAME}/{{sample}}/metagenome/megahit/{{sample}}_metagenome_index.1.bt2"
    params:
        index_prefix = f"{PROJECTNAME}/{{sample}}/metagenome/megahit/{{sample}}_metagenome_index"
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_index_contig.log"
    conda:
        "../envs/bowtie2.yaml"
    threads:
        config['bowtie2']['threads']
    shell:
        """
        bowtie2-build --threads {threads} {input.metagenome} {params.index_prefix} 2>{log}
        """

rule contig_coverage:
    input:
        filter_R1 = f"{PROJECTNAME}/{{sample}}/reads_processing/{{sample}}_clean_R1.fastq.gz",
        filter_R2 = f"{PROJECTNAME}/{{sample}}/reads_processing/{{sample}}_clean_R2.fastq.gz",
        contig_index = f"{PROJECTNAME}/{{sample}}/metagenome/megahit/{{sample}}_metagenome_index.1.bt2"
    output:
        contig_coverage = f"{PROJECTNAME}/{{sample}}/metagenome/filter_metagenome/{{sample}}_metagenome.cov"
    params:
        index_prefix = f"{PROJECTNAME}/{{sample}}/metagenome/megahit/{{sample}}_metagenome_index"
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_contig_coverage.log"
    conda:
        "../envs/bowtie2.yaml"
    threads:
        config['bowtie2']['threads']
    shell:
        """
        bowtie2 -p {threads} {params.index_prefix} -1 {input.filter_R1} -2 {input.filter_R2} | \
        samtools view -hbS -@ {threads} - | \
        samtools sort -@ {threads} - | \
        samtools coverage -o {output.contig_coverage} - 2>>{log}
        """

rule filter_contig:
    input:
        contig_coverage = f"{PROJECTNAME}/{{sample}}/metagenome/filter_metagenome/{{sample}}_metagenome.cov"
    output:
        contig_id_list = f"{PROJECTNAME}/{{sample}}/metagenome/filter_metagenome/{{sample}}_metagenome_ID.list"
    params:
        contig_len = config['filter_contig']['contig_len'],
        min_coverage = config['filter_contig']['min_coverage']
    shell:
        """
        awk '$7>={params.min_coverage} && $3>={params.contig_len}' {input.contig_coverage} | \
        awk '{{print $1}}' > {output.contig_id_list}
        """

rule clean_metagenome:
    input:
        contig_id_list = f"{PROJECTNAME}/{{sample}}/metagenome/filter_metagenome/{{sample}}_metagenome_ID.list",
        metagenome = f"{PROJECTNAME}/{{sample}}/metagenome/megahit/{{sample}}_metagenome.contigs.fa"
    output:
        clean_metagenome = f"{PROJECTNAME}/{{sample}}/metagenome/filter_metagenome/{{sample}}_clean_metagenome.fa"
    conda:
        "../envs/bowtie2.yaml"
    shell:
        """
        seqtk subseq {input.metagenome} {input.contig_id_list} > {output.clean_metagenome}
        """