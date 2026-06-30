import pandas as pd
from sklearn.model_selection import train_test_split

def get_gcf_id(line):
    # This function extracts the GCF id by taking the first two parts of the ID
    return '_'.join(line.split('\t')[0].split('_')[:2])

"""
def get_gcf_id(line):
    # Extracts the ID and replaces 'GCF' with 'GCA' if necessary
    parts = line.split('\t')[0].split('_')
    # Ensure that the first part is 'GCA', not 'GCF' or anything else
    parts[0] = 'GCA'
    # Join the first two parts as they form the ID used in sporedata
    return "_".join(parts[:2])"""

# You will have to use this updated function in place of the old `get_gcf_id`
# wherever it's called, like in the split_tsv_on_ids and eliminate_duplicates functions, and also in the synchronization logic.

def split_refseq_csv(filepath):
    df = pd.read_csv(filepath)
    print(f"Original DataFrame size: {df.shape}")
    train_df, test_df = train_test_split(df, test_size=0.2, random_state=42)

    train_ids = set(train_df['assembly_id_positive']).union(set(train_df['assembly_id_negative']))
    test_ids = set(test_df['assembly_id_positive']).union(set(test_df['assembly_id_negative']))

    return train_ids, test_ids

def split_tsv_on_ids(filepath, train_ids, test_ids):
    train_lines = []
    test_lines = []

    with open(filepath, 'r') as infile:
        for line in infile:
            gcf_id = get_gcf_id(line)  # Use the get_gcf_id function
            if gcf_id in train_ids:
                train_lines.append(line)
            elif gcf_id in test_ids:
                test_lines.append(line)

    print(f"Processed {filepath}: Train lines: {len(train_lines)}, Test lines: {len(test_lines)}")  # Debug statement

    return train_lines, test_lines


def eliminate_duplicates(lines):
    seen_ids = set()
    unique_lines = []

    for line in lines:
        gcf_id = line.split('\t')[0].split('_protein.faa.gz')[0]
        if gcf_id not in seen_ids:
            unique_lines.append(line)
            seen_ids.add(gcf_id)

    return unique_lines
def synchronize_ids(train_genotype, train_phenotype, test_genotype, test_phenotype):
    # Extract GCF_ids from lines using the get_gcf_id function for consistency
    train_genotype_ids = {get_gcf_id(line) for line in train_genotype}
    train_phenotype_ids = {get_gcf_id(line) for line in train_phenotype}
    test_genotype_ids = {get_gcf_id(line) for line in test_genotype}
    test_phenotype_ids = {get_gcf_id(line) for line in test_phenotype}

    # Identify ids present in both genotype and phenotype files
    common_train_ids = train_genotype_ids.intersection(train_phenotype_ids)
    common_test_ids = test_genotype_ids.intersection(test_phenotype_ids)

    # Retain only lines with common ids
    train_genotype = [line for line in train_genotype if get_gcf_id(line) in common_train_ids]
    train_phenotype = [line for line in train_phenotype if get_gcf_id(line) in common_train_ids]
    test_genotype = [line for line in test_genotype if get_gcf_id(line) in common_test_ids]
    test_phenotype = [line for line in test_phenotype if get_gcf_id(line) in common_test_ids]

    train_genotype = eliminate_duplicates(train_genotype)
    train_phenotype = eliminate_duplicates(train_phenotype)
    test_genotype = eliminate_duplicates(test_genotype)
    test_phenotype = eliminate_duplicates(test_phenotype)

    return train_genotype, train_phenotype, test_genotype, test_phenotype


def write_to_files(lines, filepath):
    with open(filepath, 'w') as outfile:
        outfile.writelines(lines)

def split_tsv_on_ids(filepath, train_ids, test_ids):
    train_lines = []
    test_lines = []

    with open(filepath, 'r') as infile:
        for line in infile:
            gcf_id = get_gcf_id(line)  # Use the get_gcf_id function
            if gcf_id in train_ids:
                train_lines.append(line)
            elif gcf_id in test_ids:
                test_lines.append(line)

    print(f"Processed {filepath}: Train lines: {len(train_lines)}, Test lines: {len(test_lines)}")  # Debug statement

    return train_lines, test_lines

def split_tsv_on_ids(filepath, train_ids, test_ids):
    train_lines = []
    test_lines = []

    with open(filepath, 'r') as infile:
        for line in infile:
            gcf_id = get_gcf_id(line)  # Updated ID extraction
            if gcf_id in train_ids:
                train_lines.append(line)
            elif gcf_id in test_ids:
                test_lines.append(line)

    return train_lines, test_lines

def eliminate_duplicates(lines):
    seen_ids = set()
    unique_lines = []

    for line in lines:
        gcf_id = get_gcf_id(line)  # Updated ID extraction
        if gcf_id not in seen_ids:
            unique_lines.append(line)
            seen_ids.add(gcf_id)

    return unique_lines

if __name__ == "__main__":
    dir_path = '../../results/PhenDB_Sporulation/random_split'
    train_ids, test_ids = split_refseq_csv(f"{dir_path}/PhenDB_spor_data.csv")
    tag = 'spor1'    

    print(train_ids)
    # Split the phenotype.tsv and genotype.tsv files based on the ids
    train_genotype, test_genotype = split_tsv_on_ids(f'{dir_path}/genotype_{tag}.tsv', train_ids, test_ids)
    train_phenotype, test_phenotype = split_tsv_on_ids(f'{dir_path}/phenotype_{tag}.tsv', train_ids, test_ids)

    # Synchronize genotype and phenotype ids
    train_genotype, train_phenotype, test_genotype, test_phenotype = synchronize_ids(train_genotype, train_phenotype, test_genotype, test_phenotype)

    # Write synchronized data to files
    write_to_files(train_genotype, f"{dir_path}/train_genotype_{tag}.tsv")
    write_to_files(train_phenotype, f"{dir_path}/train_phenotype_{tag}.tsv")
    write_to_files(test_genotype, f"{dir_path}/test_genotype_{tag}.tsv")
    write_to_files(test_phenotype, f"{dir_path}/test_phenotype_{tag}.tsv")
