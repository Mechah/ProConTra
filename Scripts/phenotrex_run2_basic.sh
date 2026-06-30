#!/bin/bash

phenotype_file=$1
genotype_file=$2
TAG=$3

module load conda
conda activate phenotrex

#checking out Balanced Accuracy
phenotrex cv xgb --genotype ${genotype_file} --phenotype ${phenotype_file} --out ${TAG}.misclassifications_train.tsv --folds 5 --replicates 10 --threads 4

phenotrex train xgb --genotype ${genotype_file} --phenotype ${phenotype_file} --weights --out ${TAG}.pkl

#phenotrex predict --genotype ${genotype_file} --classifier ${TAG}_random.pkl --min_proba 0.5 --out_explain_summary ${TAG}_random.expl_summary.tsv --out_explain_per_sample ${TAG}_random.expl_per_sample.tsv --n_max_explained_features 10 --verb > ${TAG}_random.test_prediction.tsv

