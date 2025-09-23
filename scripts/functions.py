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

    for sample in config["samples"]:
        ### Reads processing
        #fastqc
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/reads_processing/fastqc/{sample['sampleID']}_R1_fastqc.html")
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/reads_processing/fastqc/{sample['sampleID']}_R2_fastqc.html")
        #reads filtered
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/reads_processing/{sample['sampleID']}_clean_R1.fastq.gz")
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/reads_processing/{sample['sampleID']}_clean_R2.fastq.gz")

        ### metagenome
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/metagenome/filter_metagenome/{sample['sampleID']}_clean_metagenome.fa")
        
        ### taxonomy
        #metaphlan
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/taxonomy/metaphlan/{sample['sampleID']}_metaphlan_profile.txt")
        #kraken2
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/taxonomy/kraken2/{sample['sampleID']}_kraken2_output.tsv")

        ### annotation
        #prodigal
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/annotation/prodigal/{sample['sampleID']}_genes_coords.gbk")
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/annotation/prodigal/{sample['sampleID']}_genes_proteins.faa")
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/annotation/prodigal/{sample['sampleID']}_genes_nucleotides.fna")
        #abricate
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/annotation/abricate/{sample['sampleID']}_ARG.ncbi.tab")
        #bacmet
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/annotation/bacmet/{sample['sampleID']}_BRG_MRG_bacmet.txt.table")
        #mge
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/annotation/mge/{sample['sampleID']}_result_blast.txt")
        #reads_abundance
        list_files.append(f"{PROJECTNAME}/{sample['sampleID']}/annotation/abundance/{sample['sampleID']}_reads_abundance.tab")

    return list_files

