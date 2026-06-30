#!/bin/bash
#
#SBATCH --job-name=cccv_run
#SBATCH --cpus-per-task=16
#SBATCH --mem=100GB
#SBATCH --time=00-4:00:00
#SBATCH --mail-type=ALL
#SBATCH --output=log/%x-%j.out
#SBATCH --error=log/%x-%j.err

# Script usage
usage() {
  echo "Usage: $0 -g genotype -p phenotype -o output"
  exit 1
}

# Parse command-line arguments
while getopts ":g:p:o:" opt; do
  case $opt in
    g)
      genotype="$OPTARG"
      ;;
    p)
      phenotype="$OPTARG"
      ;;
    o)
      output="$OPTARG"
      ;;
    *)
      usage
      ;;
  esac
done

 # Check if the required arguments are provided
if [ -z "$genotype" ] || [ -z "$phenotype" ] || [ -z "$output" ]; then
    usage
fi


module load conda
conda activate phenotrex

phenotrex cccv xgb --genotype "$genotype"  --phenotype "$phenotype" --out "$output" --folds 5 --replicates 10 --threads 16 --verb

