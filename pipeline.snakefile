### Import configfiles
configfile: "config/config.json"
configfile: "config/config_tools.json"

include: "scripts/functions.py"
PROJECT_NAME = config['project_name']
RAW_READS_FASTQ = config['reads_path_file']

### Import rules
include: "rules/reads_processing.smk"
include: "rules/metagenome.smk"
include: "rules/taxonomy.smk"
include: "rules/annotation.smk"

### Create folders
makedirectory(PROJECTNAME)

rule all:
    input:
        get_all_output_files(config)
