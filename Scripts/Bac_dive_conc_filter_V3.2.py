import bacdive
import json
import pandas as pd
import time
import requests
import numpy as np
import pickle
import os
from tqdm import tqdm
#from odf.opendocument import load
#from odf.table import Table, TableRow, TableCell
import re
import sys

client = bacdive.BacdiveClient('mustermann@gmail.com', 'password') # need to register in BacDive


def check_species_salt_conc(species_name, nacl_conc_threshold, max_retries = 3):
    results = client.search(taxonomy=species_name)
    NaCl_conc_bool = False
    final_concentration = None
    retry_count = 0

    while retry_count < max_retries:
        try:
            for strain in client.retrieve('halophily'):
                for salt_category, salt_details in strain.items():
                    for halophily in salt_details:
                        if isinstance(halophily, dict) and 'halophily' in halophily:
                            for halophily_detail in halophily['halophily']:
                                if isinstance(halophily_detail, dict) and 'growth' in halophily_detail and halophily_detail['growth'] == 'no':
                                    continue
                                #print(halophily_detail)
                                if isinstance(halophily_detail, dict) and 'concentration' in halophily_detail:
                                    concentration_raw = halophily_detail['concentration']
                                    print(concentration_raw)
                                    concentration_raw2 = concentration_raw.split(' %')[0]
                                    concentrations = re.split(r'[-<]', concentration_raw2)

                                    #print(concentrations)

                                    processed_concentrations = []
                                    for concentration in concentrations:
                                        concentration_value = concentration
                                        if concentration_value == "":
                                            continue

                                        try:  # Add try-except block here
                                            if 'g/L' in concentration:
                                                concentration_value = float(concentration.split('g/L')[0])
                                                concentration_value = (concentration_value / (
                                                            concentration_value + 1000)) * 100
                                            elif 'M' in concentration or 'm' in concentration:
                                                concentration_value = float(re.split(r'[mM]', concentration)[0])
                                                concentration_value = concentration_value * 18.015 / 10
                                            else:
                                                concentration_value = float(concentration)

                                            if len(str(concentration_value)) == 2 and str(concentration_value)[0] == '0' and \
                                                    str(concentration_value)[1].isdigit():
                                                concentration_value = float(str(concentration_value)[1])

                                            processed_concentrations.append(concentration_value)
                                        except ValueError:  # Handle float conversion error
                                            print(
                                                f"Error processing concentration for species '{species_name}' with value '{concentration}'. Skipping this concentration...")

                                    # Assuming you want to use the maximum value from the list
                                    if not processed_concentrations:
                                        print(
                                            f"Warning: No valid concentrations found for species '{species_name}' in current strain. Skipping...")
                                        continue
                                    final_concentration = max(processed_concentrations)
                                    print(f'Max_conc: {final_concentration}')
                                    if final_concentration > nacl_conc_threshold:
                                        NaCl_conc_bool = True
        except KeyError:
            # Handle the case where 'halophily' information is not found
            pass
        except json.JSONDecodeError as e:
            print("Failed to decode JSON. Response content:")
            print(e.doc)
            retry_count += 1
            print(f"Attempt {retry_count}/{max_retries}. Retrying in 60 seconds...")
            time.sleep(60)  # Wait for 60 seconds before retrying
        except Exception as e:
            # Handle other types of exceptions if necessary
            print("An unexpected error occurred:", str(e))
            retry_count += 1
            print(f"Attempt {retry_count}/{max_retries}. Retrying in 60 seconds...")
            time.sleep(60)  # Wait for 60 seconds before retrying
        except requests.exceptions.ConnectTimeout:
            print(f"Connection timed out. Retrying in {100 + retry_count*20} seconds...")
            time.sleep(100 + retry_count*20)

        return NaCl_conc_bool, final_concentration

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

def check_species_temperature(species_name, temp_threshold=10, max_retries=3):
    results = client.search(taxonomy=species_name)
    low_temp_bool = False
    final_lowest_temp = None
    retry_count = 0

    response = client.search(taxonomy=species_name)
    if not response:
        raise ValueError("No data returned from search.")

    while retry_count < max_retries:
        try:
            for strain in client.retrieve('culture temp'):
                for temp_category, temp_details in strain.items():
                    for temperature_info in temp_details:
                        print(temperature_info)
                        # Check if 'culture temp' is a key and temperature_info is a dictionary
                        if isinstance(temperature_info, dict) and 'culture temp' in temperature_info:
                            # Prepare a list to accommodate both single dict and list of dicts
                            temps_list = temperature_info['culture temp'] if isinstance(temperature_info['culture temp'], list) else [temperature_info['culture temp']]
                            for temp_item in temps_list:
                                if temp_item.get('growth', '') == 'no':
                                    continue
                                raw_temp = temp_item.get('temperature', '')
                                if raw_temp:
                                    temps = re.split(r'[-<>]', raw_temp)
                                    processed_temps = [float(temp) for temp in temps if temp]
                                    if processed_temps:
                                        lowest_temp = min(processed_temps)
                                        #print(f"Lowest temp found: {lowest_temp}")
                                        # Always store the lowest temp found
                                        final_lowest_temp = lowest_temp if final_lowest_temp is None else min(final_lowest_temp, lowest_temp)
                                        # Check if this lowest temp is below the threshold
                                        if lowest_temp < temp_threshold:
                                            low_temp_bool = True

        except KeyError as e:
            print(f"KeyError: {str(e)}. Retrying...")
            retry_count += 1
            # Optionally, log the strain data to understand which part causes KeyError
        except json.JSONDecodeError as e:
            print("Failed to decode JSON. Response content:")
            print(e.doc)
            retry_count += 1
            print(f"Attempt {retry_count}/{max_retries}. Retrying in 60 seconds...")
            time.sleep(60)
        except requests.exceptions.RequestException as e:
            # Catches all requests-based exceptions
            print(f"Request error: {str(e)}")
            retry_count += 1
            print(f"Attempt {retry_count}/{max_retries}. Retrying after delay...")
            time.sleep(100 + retry_count*20)
        except Exception as e:
            print("An unexpected error occurred:", str(e))
            # Consider aborting or raising the error after a certain number of retries
            if retry_count >= max_retries - 1:
                print("Maximum retries reached. Exiting.")
                sys.exit(1)
            retry_count += 1
            print(f"Attempt {retry_count}/{max_retries}. Retrying in 60 seconds...")
            time.sleep(60)
        else:
            # If data is successfully processed, break from the loop
            break
    return low_temp_bool, final_lowest_temp


if __name__ == "__main__":
    start_time = time.time()

    # Directory and file paths
    input_dir = '../../results/Cryo_6_glacier/Filter'
    data_csv_filename = 'OmniFiltered_cryo6.1_OG.csv'
    output_csv_filename = 'Filtered_with_BacDive2and*_cryo6.csv'
    filtered_species_pickle_filename = 'filtered_BacDive_species1.pkl'


    # Define the NaCl concentration threshold
    temp_threshold = 10

    # Step 1: Load the DataFrame
    data_df_OG = pd.read_csv(os.path.join(input_dir, data_csv_filename))
    data_df = data_df_OG.iloc[5:, 1:]
    print(data_df.shape)
    all_species_set = set()
    for col in data_df.columns[1:]:
        all_species_set.update(data_df[col].dropna().str.split(" :").str[0].unique())

    # Create a set to store filtered species
    filtered_species_set = set()

    # Step 2: Filter species based on NaCl concentration and extract species below nacl threshold
    species_growth_min_temp = {}

    for species in tqdm(all_species_set, desc='Filtering species based on Temperature'):
        print(species)
        try:
            is_filtered, final_min_temp = check_species_temperature(species, temp_threshold, 3)
            species_growth_min_temp[species] = final_min_temp
            if is_filtered:  # growth below 10°
                print(f"FILTER: {species}")
                filtered_species_set.add(species)
        except ValueError as e:
            print(f"Error for species {species}: {e}. Moving on to the next species.")
            continue  # This skips the rest of the current loop iteration and moves to the next species
    
    
    # Step 3: Save the filtered species set to a pickle file
    save_filtered_species_set(input_dir, filtered_species_pickle_filename, filtered_species_set)

    # Step 4: Load the filtered species set from the pickle file
    with open(os.path.join(input_dir, filtered_species_pickle_filename), 'rb') as f:
        loaded_filtered_species_set = pickle.load(f)

    # Step 5: Filter the DataFrame based on loaded species set
    for index, row in data_df_OG.iterrows():
        for column in data_df_OG.columns:
            cell_value = row[column]
            if isinstance(cell_value, str):
                species_name = cell_value.split(" :")[0]
                if species_name in loaded_filtered_species_set:
                    data_df_OG.at[index, column] = np.nan
                elif species_name in species_growth_min_temp:  # Check if the key exists in the dictionary
                    min_temp_info = species_growth_min_temp[species_name]
                    if min_temp_info is not None and min_temp_info > temp_threshold:
                        print(f"Growth of {species_name} is below the threshold.")
                        data_df_OG.at[index, column] = f"*{cell_value}"
                else:
                    print(f"No temperature information available for {species_name}.")
                    # Handle the case where there is no data (you might want to mark it or log it)

    # Step 6: Save the updated DataFrame
    data_df_OG.to_csv(os.path.join(input_dir, output_csv_filename), index=False)

    end_time = time.time()
    elapsed_time = end_time - start_time
    print("\nElapsed time:", elapsed_time / 60, "minutes")
