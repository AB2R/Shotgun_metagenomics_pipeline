import os

def makedirectory(project_name):
    """
    Make directory used for the pipeline.

    Args:
        project_name (str): The name of the project.
        samples_list (list): List of samples input in the pipeline.
    """
    if not os.path.exists(project_name):
        os.makedirs(project_name)


def get_list_sample(samples_list):
    """
    Return a list of samples id.

    Args:
        samples_list (list): List of samples input in the pipeline.
    Return:
        list_id_sample (list): List of samples id.
    """
    id_sample = []
    for sample in samples_list:
        id_sample.append(sample['sampleID'])
    return id_sample

def get_all_output_files(config):
    """
    Return a list of files for rule all of the snakemake pipeline.

    Args:
        config (json file): config file of the analysis.
    Return:
        list_files (list): list of files output by the pipeline.
    """
    list_files = []

    for samples in config["samples"]:
        ### Reads processing
        #fastqc
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/reads_processing/fastqc/before_filtering/{sample['SampleID']}_R1_fastqc_before.html")
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/reads_processing/fastqc/before_filtering/{sample['SampleID']}_R2_fastqc_before.html")
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/reads_processing/fastqc/after_filtering/{sample['SampleID']}_R1_fastqc_after.html")
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/reads_processing/fastqc/after_filtering/{sample['SampleID']}_R2_fastqc_after.html")
        #fastp
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/reads_processing/fastp/{sample['SampleID']}_fastp.html")
        #reads filtered
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/reads_processing/reads_filtering/{sample['SampleID']}_clean_filtered_R1.fastq.gz")
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/reads_processing/reads_filtering/{sample['SampleID']}_clean_filtered_R2.fastq.gz")

        ### metagenome
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/metagenome/filter_metagenome/{sample['SampleID']}_clean_metagenome.fa")
        
        ### taxonomy
        #metaphlan
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/taxonomy/metaphlan/{sample['SampleID']}_metaphlan_profile.txt")
        #kraken2
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/taxonomy/kraken2/{sample['SampleID']}_kraken2_output.tsv")

        ### annotation
        #prodigal
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/annotation/prodigal/{sample['SampleID']}_genes_coords.gbk")
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/annotation/prodigal/{sample['SampleID']}_genes_proteins.faa")
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/annotation/prodigal/{sample['SampleID']}_genes_nucleotides.fna")
        #abricate
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/annotation/abricate/{sample['SampleID']}_ARG.ncbi.tab")
        #bacmet
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/annotation/bacmet/{sample['SampleID']}_BRG_MRG_bacmet.txt.table")
        #mge
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/annotation/mge/{sample['SampleID']}_result_blast.txt")
        #reads_abundance
        list_files.append(f"{PROJECTNAME}/{sample['SampleID']}/annotation/abundance/{sample['SampleID']}_reads_abundance.tab")

