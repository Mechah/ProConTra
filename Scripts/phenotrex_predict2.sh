#!/bin/bash
#full phentrex_run

# Script usage
usage() {
  echo "Usage: $0 -i genotype -c classifier -t TAG"
  exit 1
}

# Parse command-line arguments
while getopts ":i:c:t:" opt; do
  case $opt in
    i)
      genotype="$OPTARG"
      ;;
    c)
      classifier="$OPTARG"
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
if [ -z "$genotype" ] || [ -z "$classifier" ] || [ -z "$tag" ]; then
    usage
fi

# Load conda and activate phenotrex environment
module load conda
conda activate phenotrex

phenotrex predict \
    --genotype "$genotype" \
    --classifier "$classifier" \
    --min_proba 0.5 \
    --out_explain_summary "${tag}.expl_summary.tsv" \
    --out_explain_per_sample "${tag}.expl_per_sample.tsv" \
    --n_max_explained_features 10 \
    --verb > "${tag}_predictions.tsv"

echo "Predictions saved to ${tag}_predictions.tsv"

