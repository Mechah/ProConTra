from Bio import Entrez, SeqIO
import pandas as pd
import os

def reduce_species_extended_name(scientific_name):
    split_string = scientific_name.split(" ")
    fused_string = split_string[0] + " " + split_string[1]
    return fused_string

def extract_fasta(species_name, fasta_folder, query_change='default'):
    # simplify the process: one species_name will be used for the Ncbi query from Bipython
    # important!! -> this function takes only the first sequence it gets from the ncbi_output
    if os.path.isdir(fasta_folder):
        pass
    else:
        os.mkdir(fasta_folder)

    if query_change == 'default':
        query = f"16S[All Fields] AND (\"{species_name}\"[Organism] OR \"{species_name}\"[All Fields]) AND srcdb_refseq[PROP] AND biomol_rrna[PROP]"
    else:
        query = f"16S[All Fields] AND (\"{species_name}\"[Organism] OR \"{species_name}\"[All Fields])"

    # search for 16S rRNA sequences for the current species in RefSeq
    handle = Entrez.esearch(db="nucleotide", term=query, retmax=1000)
    record = Entrez.read(handle)

    # download the sequences in FASTA format
    handle = Entrez.efetch(db="nucleotide", id=record["IdList"], rettype="fasta", retmode="text")
    sequences = SeqIO.parse(handle, "fasta")

    # Find the first 16S sequence
    target_sequence = None
    for seq_record in sequences:
        if "16S" in seq_record.description:
            target_sequence = seq_record
            break
    if target_sequence is not None:
        genus = species_name.split(" ")[0]

        if genus in target_sequence.description: #Check if the genus is in the FASTA description to ensure that it is a 16S worth retrieving
            # Save the target sequence to a file
            species_name = species_name.replace(" ", "_")
            tmp_file = f"{species_name}_16S.fasta"
            print(tmp_file)
            with open(f"{fasta_folder}/{tmp_file}", "w") as output_file:
                SeqIO.write(target_sequence, output_file, "fasta")
                return True
        else:
            print(f"The 16S sequence does not match the desired genus for {species_name}")
            return False
    else:
        print(f'found no 16S sequence for {species_name}')
        return False
    handle.close()



if __name__ == "__main__":
    # set your email address for Entrez
    output_path = '../../results/Cryo_6_glacier'
    Entrez.email = "t.m_studies@gmx.at"
    #sp_data = pd.read_csv(f"{output_path}/Desert_pos_set.csv")
    sp_data = pd.read_csv(f"{output_path}/Glacier_pos_set.csv")
    species_list = sp_data["species_name"].tolist()
    #species_list = ['Aspergillus niger CBS 513.88', 'Bacillus sp. JH7', 'Ochrobactrum sp. CGA5']

    for species_name in species_list:
        if "virus" in species_name.lower():
            print(f"Skipped {species_name} because it contains 'virus'.")
            sp_data.loc[sp_data['species_name'] == species_name, '16S_name'] = "None"
            continue
        bool_functioning_fasta = extract_fasta(species_name, f"{output_path}/16S_fasta")
        if bool_functioning_fasta:
            species_name = species_name.replace("/", "_")
            sp_data.loc[sp_data['species_name'] == species_name, '16S_name'] = species_name
        else:
            reduced_species_name = reduce_species_extended_name(species_name)
            bool_functioning_fasta = extract_fasta(reduced_species_name, f"{output_path}/16S_fasta")
            if bool_functioning_fasta:
                species_name = species_name.replace("/", "_")
                sp_data.loc[sp_data['species_name'] == species_name, '16S_name'] = reduced_species_name
            else:
                bool_functioning_fasta = extract_fasta(reduced_species_name, f"{output_path}/16S_fasta", query_change= 'broad_search')
                if bool_functioning_fasta:
                    species_name = species_name.replace("/", "_")
                    sp_data.loc[sp_data['species_name'] == species_name, '16S_name'] = reduced_species_name
                    #toDO maybe still look for OG species_name with broadsearch?
                else:
                    sp_data.loc[sp_data['species_name'] == species_name, '16S_name'] = "None"


    sp_data.to_csv(f"{output_path}/Glacier_Pos_set_16s.csv", index=False)


#ToDO
# get only bacteria? # this is fixed with the initial refseq search in only bacterial refseq data