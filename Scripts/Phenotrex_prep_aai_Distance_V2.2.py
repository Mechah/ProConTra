import subprocess
import os   # for directory movement
import itertools
import pandas as pd
import math # to ensure round up
from tqdm import tqdm
import numpy as np


"""
This script will be for performing a distance based separation of the dataset. To provide a better Split in Training and Test set.
20% of the most phylogenetically distant to the rest of the dataset will be used as a Test-Dataset. 
This will be attained by creating a percent-identity-blast matrix where each genome is blasted against each other
"""

def generate_pident_matrix_from_compareM_results(input_tsv, output_csv):
    # 1. Read in the tsv file
    df = pd.read_csv(input_tsv, sep='\t')
    df = df.rename(columns={'#Genome A': 'Genome A'})

    # Create an empty dataframe with the unique genome identifiers
    genomes = sorted(list(set(df['Genome A'].unique()).union(df['Genome B'].unique())))
    matrix = pd.DataFrame(index=genomes, columns=genomes)

    for _, row in df.iterrows():
        matrix.at[row['Genome A'], row['Genome B']] = row['Mean AAI']
        matrix.at[row['Genome B'], row['Genome A']] = row['Mean AAI']  # symmetric

    for genome in genomes:
        matrix.at[genome, genome] = 100

    matrix.to_csv(output_csv)
    return matrix

def filter_bacteria_from_matrix(matrix, taxa_df):
    """
    Filters out rows and columns from the matrix for which the associated assembly_id (positive or negative)
    is not labeled as 'Bacteria'.

    Args:
    - matrix (DataFrame): The AAI matrix.
    - taxa_df (DataFrame): The taxa dataframe with the superkingdom information.

    Returns:
    - DataFrame: Filtered matrix.
    """
    positive_NONE_bacteria_ids = taxa_df[taxa_df['positive_superkingdom'] != 'Bacteria']['assembly_id_positive'].tolist()
    negative_NONE_bacteria_ids = taxa_df[taxa_df['negative_superkingdom'] != 'Bacteria']['assembly_id_negative'].tolist()
    all_NONE_bacteria_ids = set(positive_NONE_bacteria_ids + negative_NONE_bacteria_ids)
    print(all_NONE_bacteria_ids)

    all_NONE_bacteria_ids_protein = {id_ + '_protein' for id_ in all_NONE_bacteria_ids} # to line up with matrix description

    # Filter the matrix
    filtered_matrix = matrix.drop(index=all_NONE_bacteria_ids_protein, columns=all_NONE_bacteria_ids_protein, errors='ignore')
    # `errors='ignore'` won't raise an error if some of the labels are not present in the matrix.
    return filtered_matrix

def filter_and_split_data_on_gcf_id(file_path, train_gcf_ids, test_gcf_ids):
    """
    Filters rows based on GCF ids and then splits the data into train and test sets.
    Args:
    - file_path (str): Path to the input file.
    - train_gcf_ids (list): List of GCF_ids for the training set.
    - test_gcf_ids (list): List of GCF_ids for the test set.
    - gcf_column (str): The name of the column with GCF ids.
    Returns:
    - DataFrame, DataFrame: train and test dataframes.
    """
    df = pd.read_csv(file_path)
    train_df = df.iloc[:,0].isin(train_gcf_ids)
    test_df = df.iloc[:,0].isin(test_gcf_ids)
    base_name = os.path.basename(file_path)

    return train_df, test_df, base_name

def split_and_filter_on_gcf_id(file_path, train_gcf_ids, test_gcf_ids):
    df = pd.read_csv(file_path)

    def filter_row(row):
        pos_id = row['assembly_id_positive']
        neg_id = row['assembly_id_negative']

        # Check if gcf_id from train/test is a substring in pos_id or neg_id
        pos_in_train = any(gcf in pos_id for gcf in train_gcf_ids)
        pos_in_test = any(gcf in pos_id for gcf in test_gcf_ids)
        neg_in_train = any(gcf in neg_id for gcf in train_gcf_ids)
        neg_in_test = any(gcf in neg_id for gcf in test_gcf_ids)

        if pos_in_train and neg_in_train:
            return 'train'
        elif pos_in_test and neg_in_test:
            return 'test'
        elif pos_in_train:
            row['negative_set'] = np.nan
            row['assembly_id_negative'] = np.nan
            row['assembly_level_negative'] = np.nan
            row['negative_superkingdom'] = np.nan
            row['negative_phylum'] = np.nan
            row['negative_class'] = np.nan
            row['negative_order'] = np.nan
            row['negative_family'] = np.nan
            row['negative_taxid'] = np.nan
            return 'train'
        elif pos_in_test:
            row['negative_set'] = np.nan
            row['assembly_id_negative'] = np.nan
            row['assembly_level_negative'] = np.nan
            row['negative_superkingdom'] = np.nan
            row['negative_phylum'] = np.nan
            row['negative_class'] = np.nan
            row['negative_order'] = np.nan
            row['negative_family'] = np.nan
            row['negative_taxid'] = np.nan
            return 'test'
        elif neg_in_train:
            row['positive_set'] = np.nan
            row['assembly_id_positive'] = np.nan
            row['assembly_level_positive'] = np.nan
            row['positive_superkingdom'] = np.nan
            row['positive_phylum'] = np.nan
            row['positive_class'] = np.nan
            row['positive_order'] = np.nan
            row['positive_family'] = np.nan
            row['positive_taxid'] = np.nan
            return 'train'
        elif neg_in_test:
            row['positive_set'] = np.nan
            row['assembly_id_positive'] = np.nan
            row['assembly_level_positive'] = np.nan
            row['positive_superkingdom'] = np.nan
            row['positive_phylum'] = np.nan
            row['positive_class'] = np.nan
            row['positive_order'] = np.nan
            row['positive_family'] = np.nan
            row['positive_taxid'] = np.nan
            return 'test'
        else:
            return 'delete'

    df['split'] = df.apply(filter_row, axis=1)
    train_df = df[df['split'] == 'train'].drop(columns=['split'])
    test_df = df[df['split'] == 'test'].drop(columns=['split'])

    directory = os.path.dirname(file_path)
    base_name = os.path.basename(file_path).replace('.csv', '')

    train_df.to_csv(os.path.join(directory, f"{base_name}_train.csv"), index=False)
    test_df.to_csv(os.path.join(directory, f"{base_name}_test.csv"), index=False)



def split_data_on_gcf_id(file_path, train_80_percent_list, test_20_percent_list):
    """
    Split a given file based on provided GCF_id lists.
    Args:
    - file_path (str): Path to the input file.
    - train_80_percent_list (list): List of GCF_ids for the 80% train set.
    - test_20_percent_list (list): List of GCF_ids for the 20% test set.
    """

    train_80_percent_list = [g.replace("_protein", "") for g in
                             sorted_sum_distance_matrix.head(count_80_percent).index.tolist()]
    test_20_percent_list = [g.replace("_protein", "") for g in
                            sorted_sum_distance_matrix.tail(count_20_percent).index.tolist()]

    with open(file_path, 'r') as infile:
        lines = infile.readlines()

    train_80_percent_lines = []
    test_20_percent_lines = []
    denied_gcf = []

    for line in lines:
        try:
            gcf_id = line.split('\t')[0].split('_')[0] + '_' + line.split('\t')[0].split('_')[1]  # Extract GCF_id
            #if gcf_id in train_80_percent_list:
            if any(gcf_id in item for item in train_80_percent_list):
                train_80_percent_lines.append(line)
            #elif gcf_id in test_20_percent_list:
            elif any(gcf_id in item for item in test_20_percent_list):
                test_20_percent_lines.append(line)
            else:
                denied_gcf.append(gcf_id)
        except IndexError:
            print(f"Error processing line: {line}")

    base_name = os.path.basename(file_path)
    directory = os.path.dirname(file_path)

    with open(os.path.join(directory, f"train_{base_name}"), 'w') as outfile:
        outfile.writelines(train_80_percent_lines)
    with open(os.path.join(directory, f"test_{base_name}"), 'w') as outfile:
        outfile.writelines(test_20_percent_lines)
    with open(os.path.join(directory, f"denied_GCF.txt"), 'w') as outfile:
        for gcf in denied_gcf:
            outfile.write(gcf + '\n')

"""def get_gcf_id(line):
    # Extracts the ID and replaces 'GCF' with 'GCA' if necessary
    parts = line.split('\t').split('_')
    # Ensure that the first part is 'GCA', not 'GCF' or anything else
    parts[0] = 'GCA'
    # Join the first two parts as they form the ID used in sporedata
    return "_".join(parts[:2])
"""
def get_gcf_id(line):
    # This function extracts the GCF id by taking the first two parts of the ID
    return '_'.join(line.split('\t')[0].split('_')[:2])


def split_and_filter_on_gcf_id(file_path, train_gcf_ids, test_gcf_ids):
    # Reducing the training and test set ids to their main identifier
    #train_gcf_ids = ["_".join(gcf.split("_")[:2]) for gcf in train_gcf_ids]
    #test_gcf_ids = ["_".join(gcf.split("_")[:2]) for gcf in test_gcf_ids]
    train_gcf_ids = [get_gcf_id(gcf) for gcf in train_gcf_ids]
    test_gcf_ids = [get_gcf_id(gcf) for gcf in test_gcf_ids]

    df = pd.read_csv(file_path)

    def filter_row(row):
        pos_id_main = "_".join(row['assembly_id_positive'].split("_")[:2])
        neg_id_main = "_".join(row['assembly_id_negative'].split("_")[:2])

        if pos_id_main in train_gcf_ids and neg_id_main in train_gcf_ids:
            return 'train'
        elif pos_id_main in test_gcf_ids and neg_id_main in test_gcf_ids:
            return 'test'
        elif pos_id_main in train_gcf_ids:
            row['negative_set'] = np.nan
            row['assembly_id_negative'] = np.nan
            row['assembly_level_negative'] = np.nan
            row['negative_superkingdom'] = np.nan
            row['negative_phylum'] = np.nan
            row['negative_class'] = np.nan
            row['negative_order'] = np.nan
            row['negative_family'] = np.nan
            row['negative_taxid'] = np.nan
            return 'train'
        elif pos_id_main in test_gcf_ids:
            row['negative_set'] = np.nan
            row['assembly_id_negative'] = np.nan
            row['assembly_level_negative'] = np.nan
            row['negative_superkingdom'] = np.nan
            row['negative_phylum'] = np.nan
            row['negative_class'] = np.nan
            row['negative_order'] = np.nan
            row['negative_family'] = np.nan
            row['negative_taxid'] = np.nan
            return 'test'
        elif neg_id_main in train_gcf_ids:
            row['positive_set'] = np.nan
            row['assembly_id_positive'] = np.nan
            row['assembly_level_positive'] = np.nan
            row['positive_superkingdom'] = np.nan
            row['positive_phylum'] = np.nan
            row['positive_class'] = np.nan
            row['positive_order'] = np.nan
            row['positive_family'] = np.nan
            row['positive_taxid'] = np.nan
            return 'train'
        elif neg_id_main in test_gcf_ids:
            row['positive_set'] = np.nan
            row['assembly_id_positive'] = np.nan
            row['assembly_level_positive'] = np.nan
            row['positive_superkingdom'] = np.nan
            row['positive_phylum'] = np.nan
            row['positive_class'] = np.nan
            row['positive_order'] = np.nan
            row['positive_family'] = np.nan
            row['positive_taxid'] = np.nan
            return 'test'
        else:
            return 'delete'

    df['split'] = df.apply(filter_row, axis=1)
    train_df = df[df['split'] == 'train'].drop(columns=['split'])
    test_df = df[df['split'] == 'test'].drop(columns=['split'])

    directory = os.path.dirname(file_path)
    base_name = os.path.basename(file_path).replace('.csv', '')

    train_df.to_csv(os.path.join(directory, f"{base_name}_train.csv"), index=False)
    test_df.to_csv(os.path.join(directory, f"{base_name}_test.csv"), index=False)

def verify_no_overlap(train_list, test_list):
    set_train = set(train_list)
    set_test = set(test_list)
    overlap = set_train.intersection(set_test)
    if overlap:
        raise ValueError(f"Overlap found between training and testing lists: {overlap}")
    else:
        print("No overlap found between training and testing lists.")


if __name__ == "__main__":

    og_path = "../../results/Desiccation_2/aai_split_v3_tuned"
    taxa_df = pd.read_csv(f'{og_path}/Desc2_Full_refined_BAC_taxa.csv')
    # path_to_Genomes = '../../results/Cryo_3_psychrophile/Second_Run/'

    #pident_matrix = generate_pident_matrix_from_blast_results(f'{og_path}/result.out', f'{og_path}/pident_matrix.tsv')

    aai_matrix = generate_pident_matrix_from_compareM_results(f'{og_path}/aai_summary.tsv',f'{og_path}/aai_matrix.csv')
    filtered_aai_matrix = filter_bacteria_from_matrix(aai_matrix, taxa_df) # filter out all that are not associated with bacteria
    filtered_aai_matrix = aai_matrix

    sorted_sum_distance_matrix = filtered_aai_matrix.sum().sort_values()
    print(sorted_sum_distance_matrix)

    # the most different
    # Create the train and test lists
    count_20_percent = math.floor(0.20 * len(sorted_sum_distance_matrix))
    print(count_20_percent)
    count_80_percent = len(sorted_sum_distance_matrix) - count_20_percent

    # Get the top 20 percent of genomes for the test set with the overall lowest sum of average AAIs
    test_20_percent_list = sorted_sum_distance_matrix.head(count_20_percent).index.tolist()
    print(len(test_20_percent_list))

    # The remaining genomes will be in the training set
    train_80_percent_list = sorted_sum_distance_matrix.tail(count_80_percent).index.tolist()
    print(len(train_80_percent_list))


    # Check the lists
    print("Training genomes:", train_80_percent_list)
    print("Testing genomes:", test_20_percent_list)

    tag = 'desiccation2_master'
    # Generate lists based on 80-20 split
    split_data_on_gcf_id(f'{og_path}/genotype_{tag}.tsv', train_80_percent_list, test_20_percent_list)
    split_data_on_gcf_id(f'{og_path}/phenotype_{tag}.tsv', train_80_percent_list, test_20_percent_list)
    #split_and_filter_on_gcf_id(f'{og_path}/Spor1_proper_master_dataset.csv', train_80_percent_list, test_20_percent_list)




