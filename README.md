# Post-Curation-QC-Analysis

## What is this workflow?
The main aim of this snakemake workflow is to produce fasta files for each haplotype of an input population; using an agp file from a completed curation and the scaffolds fasta from a scaffolder (i.e yahs,gphase,haphic)

## Input Data
For this workflow we will need to fill in a config.ini file, and samples.csv file. Examples of both files can be found in the configs folder. 

### <ins>config ini</ins>
The config contains different parameters that are essential to the pipeline running properly. Anything that is commented out is not essential, but can be uncommented and given a value if needed. This workflow does not require you to give paths to individual fastq files, or paired end reads. 

```
cat <<EOF >> config.ini
[PREPARING_HIFI_READS]
# variables which determine if we want to filter hifi reads first or not
filter_hifi_reads = False

[QUALITY_CONTROL]
compleasm_download_path = /gorilla/proj/yantlab/Denzel/SharedData/compleasm_downloads/Lineages_Test

[SLURM_ARGS]
# set mem (inMb), tmpdir, runtime (in minutes), allocation for jobs submitted
cpus_per_task = 16
mem_Mb = 32000
runtime = 120
slurm_partition = pelle
slurm_account = slu2026-1-5
tmpdir = /scratch

EOF
```

### <ins>samples csv</ins>
The csv file contains columns that allow for specific operations to be performed on different populations in the analysis. Columns that should not be left empty are highlighted in bold. An example is provided below, and a description of the expected values in each column.

```
sample,agp,scaffold_fasta,HiFi,HiC1,HiC2,ploidy,chrom,haplomeSize,compleasm_lineage_odb,reference_fasta
PopA,/path/to/agp_file,/path/to/scaffolds_file,/path/to/hifi_reads,/path/to/HiC1/PopA.1.fq.gz,/path/to/HiC2/PopA.2.fq.gz,2,8,210000000,brassicales_odb12,/path/to/reference/fasta

```

`sample` : The name of a population/sample. This name does not have to be present in the file name of the hifi or hic reads

`agp` : The absolute path to an agp file. This can be retrieved from a curated and painted assembly in pretextview.

`scaffold_fasta` : The absolute path to a scaffold fasta produced by a scaffolder (i.e yahs,gphase,haphic)

`HiFi` : The absolute path to a file with hifi reads. Valid file extensions are **.fastq**, .**fastq.gz**, **.fq**, **.fq.gz**, and **.bam**

`HiC1` : There are different types of information that can be provided here. Either a path to a directory containing HiC reads, or a space separated list of file(s) with HiC reads can be given. If a space separated list of files is given, the order of the files for HiC1 and HiC2 does not matter. Where more than one file is provided, the data will be merged. Valid extensions for fastq files are **.fastq.gz** or **.fq.gz**

`HiC2` : There are different types of information that can be provided here. Either a path to a directory containing HiC reads, or a space separated list of file(s) with HiC reads can be given. If a space separated list of files is given, the order of the files for HiC1 and HiC2 does not matter. Where more than one file is provided, the data will be merged. Valid extensions for fastq files are **.fastq.gz** or **.fq.gz**

`ploidy` : The ploidy of the population

`chrom` : The number of chromosomes per haplotype

`haplomeSize` : The expected haplome size (in bp)

`compleasm_lineage_db` : The lineage and odb to use for compleasm

`reference_fasta` : The absolute path to a reference fasta. The number of chromosomes must be the same as the number of chromosomes per haplotype

### <ins>environmental variables</ins>
The workflow needs to be provided some environmental variables.

`SNAKEMAKE_OUTPUTDIR` : The output directory for the analysis

`ANALYSIS_NAME` : The name you want to give the analysis. Some output files will have this name prepended onto them

## <ins>Running The Workflow</ins>
Instructions on how to run the workflow

### <ins> Installing Snakemake </ins>
The workflow uses a specific version of snakemake (8.18.2). Below are instructions on how to install the correct version of snakemake (and associated packages) such that the workflow can be run with SLURM.
```
# create conda env
conda create -n snakemake-tools python=3.13.13

# install snakemake
pip install snakemake==8.18.2
 
# install the slurm executor plugin too
pip install snakemake-executor-plugin-slurm==2.6.0

# install graphiviz for visualising dags
conda install conda-forge::graphviz
```

### <ins> Cloning the repo </ins>
The workflow uses other tools from github as submodules. When this repo is cloned, we also need to init those submodules as well.

```
# clone the post curation pipeline repo
git clone https://github.com/denzelrenner/Post-Curation-QC-Analysis.git

# init the submodules 
git submodule init
git submodule update
```

### <ins>Example Run Script</ins>
Below is an example script for running the pipeline.

```
#!/bin/bash

# source and actiavte envs
source $HOME/.bash_profile

# set environmental vars for the pipeline
OUTPUT_DIR=~/LyrenosaPangenome/YuChengEAA_PostCuration/analysis_pipeline
SNAKEFILE_DIR=~/Software/Snakemake_Pipes/Post-Curation-QC-Analysis
buscoLineage=~/SharedData/compleasm_downloads/Lineages_Test
threads=96

# export environmental vars
export SNAKEMAKE_OUTPUTDIR=$OUTPUT_DIR
export ANALYSIS_NAME="gphaseTest"

# make outputdir
mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

# activate snakemake env
conda activate snakemake-tools

> config.ini
> samples.csv

# create config ini file
cat <<EOF >> config.ini

[PREPARING_HIFI_READS]
# variables which determine if we want to filter hifi reads first or not
filter_hifi_reads = False

[QUALITY_CONTROL]
compleasm_download_path = /gorilla/proj/yantlab/Denzel/SharedData/compleasm_downloads/Lineages_Test

[SLURM_ARGS]
# set mem (inMb), tmpdir, runtime (in minutes), allocation for jobs submitted
cpus_per_task = 16
mem_Mb = 32000
runtime = 120
slurm_partition = pelle
slurm_account = slu2026-1-5
tmpdir = /scratch

EOF

# create samples csv
cat <<EOF >> samples.csv
sample,agp,scaffold_fasta,HiFi,HiC1,HiC2,ploidy,chrom,haplomeSize,compleasm_lineage_odb,reference_fasta
PopA,/path/to/agp_file,/path/to/scaffolds_file,/path/to/hifi_reads,/path/to/HiC1/PopA.1.fq.gz,/path/to/HiC2/PopA.2.fq.gz,2,8,210000000,brassicales_odb12,/path/to/reference/fasta
EOF

# move into directory with snakefile
cd $SNAKEFILE_DIR

# run pipeline
snakemake -p --executor slurm --directory $OUTPUT_DIR --jobs 10 --cores $threads --latency-wait 100 --restart-times 2 --sdm conda --conda-frontend conda

conda deactivate
```
### <ins>Example Command To Run The Script</ins>
There is no need to submit the script as a batch job. Instead we can use `nohup` and `&` to allow snakemake to run as a background process and persist even when you logout of a node.

```
nohup ./example_script.sh > nohup.out 2>&1 &
```

### <ins>Expected Output</ins>
The most important directory from the pipeline is {OUTPUTDIR}/{population}/s2_rename_reorient_fastas/{population}_Haplome{1:ploidy}. It contains the renamed, and reoriented fasta files.

### <ins>Example Pipeline DAG</ins>
Below are some dags showing what the pipeline does.

## Diploid
<img width="2000" height="1067" src="dags/diploid_example.png" />


## Polyploid
<img width="2000" height="1067" src="dags/polyploid_example.png" />

## Rulegraph
<img width="2000" height="1067" src="dags/rulegraph_example.png" />
