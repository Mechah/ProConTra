#!/bin/bash
#
#SBATCH --job-name=halores1_AAI_distance
#SBATCH --cpus-per-task=32
#SBATCH --mem=50GB
#SBATCH --time=01-6:00:00
#SBATCH --mail-type=ALL
#SBATCH --output=log/%x-%j.out
#SBATCH --error=log/%x-%j.err

module load conda prodigal comparem 
conda activate diamond
#gunzip $1*

#1 input folder
#2 output folder
comparem aai_wf $1 $2 --cpus 32 --proteins  
