import pandas as pd
import time
import requests
from ete3 import NCBITaxa
import numpy as np
import pickle
import os
from tqdm import tqdm
from odf.opendocument import load
from odf.table import Table, TableRow, TableCell


def load_filtered_species_df(input_dir, csv_filename):
    return pd.read_csv(os.path.join(input_dir, csv_filename))


def save_filtered_species_set(input_dir, pickle_filename, filtered_species):
    with open(os.path.join(input_dir, pickle_filename), 'wb') as f:
        pickle.dump(filtered_species, f)


def save_filtered_df(input_dir, output_filename, df):
    df.to_csv(os.path.join(input_dir, output_filename), index=False)


def process_pot_neg_df(pot_neg_df, filtered_species_set):
    for index, row in pot_neg_df.iterrows():
        for col in pot_neg_df.columns:
            cell_value = row[col]
            if isinstance(cell_value, str) and cell_value.split(" :")[0] in filtered_species_set:
                pot_neg_df.at[index, col] = np.nan
    return pot_neg_df


def insert_unique_species_into_main_set(main_set, species_list):
    for bit_species in species_list:
        if isinstance(bit_species, str):
            only_species = bit_species.split(" :")[0]
            main_set.add(only_species)
    return main_set


def get_taxid(species_name):
    ncbi = NCBITaxa()
    name_to_taxid = ncbi.get_name_translator([species_name])
    if species_name in name_to_taxid:
        return name_to_taxid[species_name][0]
    else:
        return None


def omnicrobe_habitat_relation_check(ncbi_taxid, habitat_OBT_id_list):
    headers = {'accept': 'application/json', }

    for OBT_habitat in habitat_OBT_id_list:
        params = {
            'type': 'habitat',
            'obtid': f'{OBT_habitat}',
            'taxid': f'ncbi:{ncbi_taxid}',
        }
        response = requests.get('https://omnicrobe.migale.inrae.fr/api/search/relations', params=params, headers=headers)
        relation_output = response.json()
        if relation_output:
            return True
    return False


def omnicrobe_get_OBT(habitat_name_list):
    OBTid_list = []
    headers = {'accept': 'application/json', }
    for h_name in habitat_name_list:
        params = {
            'type': 'habitat',
            's': {h_name},
        }
        response = requests.get('https://omnicrobe.migale.inrae.fr/api/search/obt', params=params, headers=headers)
        OBT_intermediate = response.json()
        OBTid_list.append(OBT_intermediate[0]['id'])
    return OBTid_list


def filter_species_using_omnicrobe(main_set, habitat_OBT_id_list):
    filtered_species_set = set()
    for species in tqdm(main_set, desc='Filtering species using Omnicrobe'):
        print(species)
        ncbi_taxid = get_taxid(species)
        if ncbi_taxid and omnicrobe_habitat_relation_check(ncbi_taxid, habitat_OBT_id_list):
            filtered_species_set.add(species)
    return filtered_species_set


def run_filter_omnicrobe(input_dir, csv_filename, pickle_filename, output_filename, habitat_list):
    pot_neg_df = load_filtered_species_df(input_dir, csv_filename)
    pot_species_to_be_filtered_main_set = set()

    for row_index in range(4, pot_neg_df.shape[0]):
        pot_species_list = pot_neg_df.iloc[row_index, 1:].unique().tolist()
        pot_species_main_set = insert_unique_species_into_main_set(pot_species_to_be_filtered_main_set, pot_species_list)

    print('Finished main_set -> now starting to get filtering candidates process')
    filtered_species_set = filter_species_using_omnicrobe(pot_species_main_set, habitat_list)

    save_filtered_species_set(input_dir, pickle_filename, filtered_species_set)
    print(f"{len(filtered_species_set)} Species to be filtered: {filtered_species_set} ")

    pot_neg_df = process_pot_neg_df(pot_neg_df, filtered_species_set)
    save_filtered_df(input_dir, output_filename, pot_neg_df)


def merge_filter_pickles(input_dir, first_filter, second_filter, output_filename=None):
    with open(os.path.join(input_dir, first_filter), 'rb') as f:
        set1 = pickle.load(f)

    with open(os.path.join(input_dir, second_filter), 'rb') as f:
        set2 = pickle.load(f)

    merged_set = set1.union(set2)

    if not output_filename:
        output_filename = 'filter.pkl'
    save_filtered_species_set(input_dir, output_filename, merged_set)
    print(f"Merged {len(set1)} and {len(set2)} species into {len(merged_set)} unique species.")


def extract_species_from_csv(input_dir, csv_filename):
    df = pd.read_csv(os.path.join(input_dir, csv_filename))

    # Assuming species are present in every column after the first one
    species_set = set()
    for col in df.columns[1:]:
        species_set.update(df[col].dropna().str.split(" :").str[0].unique())

    return species_set

def extract_species_from_given_csv(input_dir, csv_filename):
    df = pd.read_csv(os.path.join(input_dir, csv_filename))
    positive_species = set(df['positive_set'].unique())
    negative_species = set(df['negative_set'].unique())
    return positive_species.union(negative_species)

def save_species_set_to_pickle(input_dir, pickle_filename, species_set):
    with open(os.path.join(input_dir, pickle_filename), 'wb') as f:
        pickle.dump(species_set, f)

def filter_csv_with_species_list(df, species_to_filter):
    for index, row in df.iterrows():
        for col in df.columns:
            cell_value = row[col]
            if isinstance(cell_value, str) and cell_value.split(" :")[0] in species_to_filter:
                df.at[index, col] = np.nan
    return df

def run_filter_list(input_dir, source_csv_filename, given_csv_filename, output_csv_filename):
    species_to_filter = extract_species_from_given_csv(input_dir, given_csv_filename)
    df = pd.read_csv(os.path.join(input_dir, source_csv_filename))
    filtered_df = filter_csv_with_species_list(df, species_to_filter)
    filtered_df.to_csv(os.path.join(input_dir, output_csv_filename), index=False)

def extract_species_from_given_ods(input_dir, ods_filename):
    doc = load(os.path.join(input_dir, ods_filename))

    all_tables = doc.getElementsByType(Table)

    # Assuming species data is in the first table
    main_table = all_tables[0]

    positive_species = set()
    negative_species = set()

    for row in main_table.getElementsByType(TableRow):
        cells = row.getElementsByType(TableCell)
        # Assuming positive species are in the second column and negative species are in the fifth column (0-based index)
        # Adjust the indices if needed
        if cells:
            pos_sp = str(cells[1].getAttribute("office:value"))
            neg_sp = str(cells[4].getAttribute("office:value"))

            if pos_sp not in ["", "positive_set"]:  # ignore headers or empty values
                positive_species.add(pos_sp)
            if neg_sp not in ["", "negative_set"]:
                negative_species.add(neg_sp)

    return positive_species.union(negative_species)


if __name__ == "__main__":
    start_time = time.time()


    input_dir = '../../results/Halophil/Filter'
    #csv_filename = 'New_select/OmniFiltered_12filter.csv'
    pickle_filename_species = 'Halo9_all_species.pkl'
    #habitat_list = ['OBT:000338']

    file_for_filter = 'Pot_species_in_col.csv'
    file_to_filter = 'Halo9_RefSeq_dataset_merge_master.csv'
    output_csv_filename = 'Filtered_with_list.csv'
    run_filter_list(input_dir, file_for_filter, file_to_filter, output_csv_filename)


    # Extract species names from the CSV
    all_species_set = extract_species_from_csv(input_dir, file_for_filter)
    save_filtered_species_set(input_dir, pickle_filename_species, all_species_set)

    """
    # Filter the species set
    filtered_species_set = filter_species_using_omnicrobe(all_species_set, habitat_list)

    # Save the filtered set
    pickle_filename_filtered = 'filtered_species.pkl'
    save_filtered_species_set(input_dir, pickle_filename_filtered, filtered_species_set)
    """

    end_time = time.time()
    elapsed_time = end_time - start_time
    print("\nElapsed time:", elapsed_time / 60, "minutes")

