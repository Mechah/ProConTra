#!/bin/bash
#
#SBATCH --job-name=Atacama_pyhmmer_genotype
#SBATCH --cpus-per-task=32
#SBATCH --mem=100GB
#SBATCH --time=00-00:03:00
#SBATCH --mail-type=ALL
#SBATCH --output=log/%x-%j.out
#SBATCH --error=log/%x-%j.err

#3.5min per genome  

module load python3

rm -f $2

for genome in $1/*; do
        TF=$(mktemp)
        /lisc/project/cube/phendb/features/proteins2eggnog.py -i "$genome" -o $TF -t 32
        cat $TF | ../bin/genotype2.py "$genome">>$2
        rm -f $TF
done

sed -i '1s/^/#feature_type:eggNOG5-tax-2\n/' "$2"
