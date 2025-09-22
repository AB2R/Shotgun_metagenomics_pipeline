rule metaphlan:
    input:
        filter_R1 = f"{PROJECTNAME}/{{sample}}/reads_processing/{{sample}}_clean_R1.fastq.gz",
        filter_R2 = f"{PROJECTNAME}/{{sample}}/reads_processing/{{sample}}_clean_R2.fastq.gz"
    output:
        metaphlan_result = f"{PROJECTNAME}/{{sample}}/taxonomy/metaphlan/{{sample}}_metaphlan_profile.txt",
        metaphlan_bowtie2 = f"{PROJECTNAME}/{{sample}}/taxonomy/metaphlan/{{sample}}_metaphlan.bowtie2.bz2"
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_metaphlan.log"
    conda:
        "../envs/metaphlan.yaml"
    threads:
        config['metaphlan']['threads']
    shell:
        """
        metaphlan {input.filter_R1},{input.filter_R2} \
        --mapout {output.metaphlan_bowtie2} \
        --nproc {threads} \
        --input_type fastq \
        -o {output.metaphlan_result} \
        2>{log}
        """

rule kraken2:
    input:
        metagenome = f"{PROJECTNAME}/{{sample}}/metagenome/megahit/{{sample}}_metagenome.contigs.fa"
    output:
        kraken2_result = f"{PROJECTNAME}/{{sample}}/taxonomy/kraken2/{{sample}}_kraken2_output.tsv"
    params:
        database = config['kraken2']['database']
    log:
        f"{PROJECTNAME}/logs/{{sample}}/{{sample}}_kraken2.log"
    conda:
        "../envs/kraken2.yaml"
    threads:
        config['kraken2']['threads']
    shell:
        """
        kraken2 --db {params.database} \
        --threads {threads} \
        --output {output.kraken2_result} \
        --use-names \
        {input.metagenome} \
        2>{log} 
        """