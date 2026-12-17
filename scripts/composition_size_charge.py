#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Dec 17 18:34:00 2026

@author: morganemotlik
"""

# importing the required libraries/packages
import os
import csv
import statistics
from collections import Counter
from Bio.PDB import MMCIFParser, NeighborSearch

# setting up the chosen folder and output headers
folder_path = "/Users/morganemotlik/Desktop/analysis/structures"
headers = ['STRUCTURE_ID', 'INTERFACE_SIZE', 'CHAIN_A_SIZE', 'CHAIN_B_SIZE', 'CHARGED_AMINOACIDS', 'NEUTRAL_AMINOACIDS', 'MOST_COMMON_AA', 'MISSING_AA', 'AA_COMPOSITION']
structure_ID = []
chain_ID = []
files = sorted(os.listdir(folder_path))
amino_acids = []

# setting up for subsequent charge measurement
charged = ["LYS", "ARG", "ASP", "GLU"]
charged_count = 0

# defining the relevant functions
def structure_chains(structure):
    '''
    function that extracts the model, residues and chains from the .cif file
    '''
    model = structure[0]
    residues = list(model.get_residues())
    chains = list(model.get_chains())
    chain_1 = chains[0]
    chain_2 = chains[1]
    return model, residues, chains, chain_1, chain_2


def chain_atoms(chain_1, chain_2):
    '''
    function that extracts individual amino acids from each of the chains
    '''
    atoms_1 = list(chain_1.get_atoms())
    atoms_2 = list(chain_2.get_atoms())
    neighbor = NeighborSearch(atoms_2)
    
    contacts = set()

    for residue_1 in chain_1.get_residues():
        for atoms_1 in residue_1.get_atoms():
            neighbors = neighbor.search(atoms_1.coord, 5.0, level="R") # 5A threshold for associated residues

            for residue_2 in neighbors:
                contacts.add((residue_1, residue_2))
    
    amino_acids = [r.get_resname() for pair in contacts for r in pair]
    
    return amino_acids

def amino_acid_count(amino_acids):
    '''
    function that calculates the number of each present amino acid type
    '''
    cnt = Counter(amino_acids)
    aa_count = dict(cnt)
    aa_count = ", ".join(f"{key}: {value}" for key, value in cnt.items())
    return aa_count

def most_common(amino_acids):
    '''
    function that calculates which amino acid(s) is/are the most common
    '''
    common = statistics.multimode(amino_acids)
    result_common = ", ".join(common)
    return result_common

def missing(amino_acids):
    '''
    function that identifies which amino acids are missing from each structure
    '''
    AAs = ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLU', 'GLN', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL']
    missing_aa = [x for x in AAs if x not in amino_acids]  
    return missing_aa

def charged_to_neutral(amino_acids):
    '''
    function that counts charged and neutral amino acids in each structure
    '''
    charged_count = sum(1 for i in amino_acids if i in charged)
    neutral_count = len(amino_acids) - charged_count
    return charged_count, neutral_count

def clean(value):
    '''
    function that writes a line in the output file for each structure
    '''
    if isinstance(value, list):
        return ", ".join(map(str, value))
    return str(value).replace("[", "").replace("]", "").replace("'", "")

# write output .csv file
with open('/Users/morganemotlik/Desktop/analysis/output/new_output_cif.csv', "w", newline="", encoding="utf-8") as file:
    writer = csv.writer(file)
    writer.writerow(headers)
    
    for filename in files:
        if filename.endswith(".cif"):
            file_path = os.path.join(folder_path, filename)
            structure_ID = filename[:4]
            # creating a parser for .cif files
            parser = MMCIFParser(QUIET=True) 
            # parsing the .cif file
            structure = parser.get_structure(structure_ID, file_path) 

            # calling relevant functions
            model, residues, chains, chain_1, chain_2 = structure_chains(structure)
            amino_acids = chain_atoms(chain_1, chain_2)
            aa_count = amino_acid_count(amino_acids)
            result_common = most_common(amino_acids)
            missing_aa = missing(amino_acids)     
            charged_count, neutral_count = charged_to_neutral(amino_acids)
            clean('value')
            
            writer.writerow([
                clean(structure_ID),
                len(amino_acids),
                len(chain_1),
                len(chain_2),
                clean(charged_count),
                clean(neutral_count),
                clean(result_common),
                clean(missing_aa),
                clean(aa_count)
                ])
            
    


