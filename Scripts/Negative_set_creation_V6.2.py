import subprocess  # for command access (Blast_species)
import os   # for directory movement
import re   # for get_potential_neg_species
import pandas as pd
#from Bio import SearchIO
import time
import requests
from ete3 import NCBITaxa

def blast_species(species_to_blast, input_dir, DBlocation, output_dir): #  Function which access with subprocess the command_line and blasts against local DB
    if os.path.isdir(output_dir):
        pass
    else:
        os.mkdir(output_dir)
    #needs to be fixed later!!!!!!!!!!!!!!! not fasta.fasta---------> FIXED it now!
    cmd = f'blastn -query {input_dir}/{species_to_blast}_16S.fasta -db {DBlocation} -out {output_dir}/{species_to_blast}.xml -outfmt 5'
    subprocess.run(cmd, shell=True)


# i will need to come back to get_potential_neg_species -> random list is construted each time... i want it to correlate with the evalue or identity score
def get_potential_neg_species(input_xml):#further thoughts ill need to give up on the set and work with lists -> maybe dictionary? with score and species name
    with open(input_xml, 'r') as f:
        data = f.read()
    species_list = set()
    for line in data.split('\n'):
        if '<Hit_def>' in line:
            match = re.search(r'(\w+ \w+)', line)
            if match:
                species_list.add(match.group(1))
    if not species_list:
        return set()
    return species_list


def get_potential_neg_species_V2(input_xml):
    with open(input_xml, 'r') as f:
        data = f.read()

    species_dict = {}  # Dictionary to store species names and highest bit scores

    for line in data.split('\n'):
        if '<Hit_def>' in line: # check for species
            match = re.search(r'(\w+ \w+)', line)
            if match:
                species_name = match.group(1)
                if species_name not in species_dict:  # Initialize bit score for new species
                    species_dict[species_name] = 0.0

        if '<Hsp_bit-score>' in line:
            match = re.search(r'<Hsp_bit-score>(\d+(\.\d+)?)</Hsp_bit-score>', line) # \d means numbers from 0-9 and (\.\d+)? is optional
            if match and species_name:
                bit_score = float(match.group(1))
                species_dict[species_name] = max(bit_score, species_dict[species_name])

    return species_dict


def filter_refseq_data_into_df(refseq_data_path = '../lib/Refseq/assembly_summary_refseq.txt'):
    refseq_df = pd.read_csv(refseq_data_path, sep="\t", low_memory=False, skiprows=1)
    filtered_df = refseq_df[(refseq_df['genome_rep'] == 'Full') &
                                  (refseq_df['version_status'] == 'latest')]
    return filtered_df

def check_ex_refseq(assembly_ref_df, species):
    species_filter_df = assembly_ref_df['organism_name'].str.contains(species)
    if species_filter_df.any():  # check if any row satisfies the condition
        #print(species_filter_df)
        return True
    return False

def get_taxid(species_name):
    ncbi = NCBITaxa()
    name_to_taxid = ncbi.get_name_translator([species_name])

    if species_name in name_to_taxid:
        return name_to_taxid[species_name][0]
    else:
        #print("Species not found.")
        return None

def omnicrobe_habitat_relation_check(ncbi_taxid, habitat_OBT_id_list): # checks if there is any mention on the
    headers = {'accept': 'application/json',}

    for OBT_habitat in habitat_OBT_id_list:

        params = {
            'type': 'habitat',
            'obtid': f'{OBT_habitat}',
            f'taxid': f'ncbi:{ncbi_taxid}',
        }
        response = requests.get('https://omnicrobe.migale.inrae.fr/api/search/relations', params=params, headers=headers)
        relation_output = response.json()
        if relation_output:
            return True
    return False

def omnicrobe_get_OBT(habitat_name_list):
    OBTid_list = []

    headers = {'accept': 'application/json',}
    for h_name in habitat_name_list:
        params = {
            'type': 'habitat',
            f's': {h_name},
        }
        response = requests.get('https://omnicrobe.migale.inrae.fr/api/search/obt', params=params, headers=headers)
        OBT_intermediate = response.json()
        OBTid_list.append(OBT_intermediate[0]['id'])
        #print(OBT_intermediate[0]['id'])
    return OBTid_list

if __name__ == "__main__":

    start_time = time.time()

    input_dir = '../../results/Cryo_6_glacier'
    set_df = pd.read_csv(f'{input_dir}/Glacier_Pos_set_16s_no_dup.csv')
    fasta_path = f'{input_dir}/16S_fasta'
    output_xml = f'{input_dir}/16S_xml'
    DBlocation = '../lib/16S_databank/16S_ribosomal_RNA'
    refseq_df_filtered = filter_refseq_data_into_df('../lib/Refseq/assembly_summary_refseq_Oct.txt')

    #habitat_filter_list = ['salt']
    #OBT_habitat_filter_list = omnicrobe_get_OBT(habitat_filter_list)
    #print(OBT_habitat_filter_list)
    #OBT_habitat_filter_list = ['OBT:001753'] # marine enviroment
    #OBT_habitat_filter_list = ['OBT:000338'] # salt
    #OBT_habitat_filter_list = ['OBT:001753', 'OBT:000338']  # salt and marine environment$
    #OBT_habitat_filter_list = ['OBT:000681','OBT:002709'] # ice, glacier
    #OBT_habitat_filter_list = ['OBT:000592'] # desert


    # Pre-create DataFrame with columns up to p_ne_sp.500
    column_range = range(2, 1001)
    column_names = ['p_ne_sp.' + str(i) for i in column_range]
    set_df = pd.concat([set_df] + [pd.DataFrame(columns=column_names)], axis=1)


    for index, row in set_df.iterrows():
        print(index)
        if not row['16S_name'] == 'None':
            print(row[:5])
            species_to_blast = row['16S_name'].replace(" ", "_")  # get pos_species from current row
            print('Begin Blast for ' + species_to_blast)
            blast_species(species_to_blast, fasta_path, DBlocation, output_xml)  # blast species
            print('Finished Blast for ' + species_to_blast)
            pot_species_dict = get_potential_neg_species_V2(f'{output_xml}/{species_to_blast}.xml')  # get actually set (list) of potential related species
            sorted_pot_species_dict = dict(sorted(pot_species_dict.items(), key=lambda x: x[1], reverse=True))
            print(sorted_pot_species_dict)

            column_tracker = 2
            for species_name, bit_score in sorted_pot_species_dict.items():
                family_relation_list_16S = set_df['16S_name'].apply(lambda x: x.split(" ")[0]).tolist()
                #print("WORKS:" + family_relation_list_16S[0])
                taxid = get_taxid(species_name)
                #print(taxid)
                if taxid:# and not omnicrobe_habitat_relation_check(taxid, OBT_habitat_filter_list): # filter habitat
                    #print('ISSUE:' + species_name.split(" ")[0])
                    if species_name.split(" ")[0] not in family_relation_list_16S and check_ex_refseq(refseq_df_filtered,
                                                                                    species_name) == True and column_tracker <= 1000:  # add a new column with key and value in this row
                        set_df.loc[index, 'p_ne_sp.' + str(column_tracker)] = species_name + " : " + str(
                            bit_score)  # p_ne_sp = potential negative species
                        column_tracker += 1
        else:
            continue

    transposed_df = set_df.set_index('species_name').T.reset_index()
    transposed_df.to_csv(f'{input_dir}/Pot_species_in_col_without_omnif.csv', index=False)
    set_df.to_csv(f'{input_dir}/Pot_neg_candidates_without_omnif.csv', index=False)

    end_time = time.time()
    elapsed_time = end_time - start_time
    print("\nElapsed time:", elapsed_time/60, "minutes")

# TODos -> need to optimize for fragmentation, however it works now =)
