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
