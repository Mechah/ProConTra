#!/bin/bash

# Script usage
usage() {
  echo "Usage: $0 -g GENOTYPE -p PHENOTYPE -t TAG"
  exit 1
}

# Parse command-line arguments
while getopts ":g:p:t:" opt; do
  case $opt in
    g)
      genotype="$OPTARG"
      ;;
    p)
      phenotype="$OPTARG"
      ;;
    t)
      tag="$OPTARG"
      ;;
    *)
      usage
      ;;
  esac
done

# Check if the required arguments are provided
if [ -z "$genotype" ] || [ -z "$phenotype" ] || [ -z "$tag" ]; then
    usage
fi

# Load conda and activate phenotrex environment
module load conda
conda activate phenotrex

phenotrex cv xgb \
    --genotype "$genotype" \
    --phenotype "$phenotype" \
    --out "${tag}.misclassifications.tsv" \
    --folds 5 \
    --replicates 10 \
    --threads 4 \


