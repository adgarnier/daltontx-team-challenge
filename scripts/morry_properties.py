#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Dec 13 18:25:20 2026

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
headers = ['STRUCTURE_ID', 'INTERFACE_SIZE', 'CHARGE', 'MOST_COMMON_AA', 'MISSING_AA', 'AA_COMPOSITION']
files = sorted(os.listdir(folder_path))
structure_ID = []
chain_ID = []
amino_acids = []

# setting up for subsequent charge measurement
positive = ["LYS", "ARG"]
negative = ["ASP", "GLU"]
charge = 0

with open('ouput_cif.csv', "w", newline="", encoding="utf-8") as file:
    writer = csv.writer(file)
    writer.writerow(headers)
    for filename in files:
        if filename.endswith(".cif"):
            file_path = os.path.join(folder_path, filename)
            structure_ID = filename[:4]
        
            # create parser for CIF files
            parser = MMCIFParser(QUIET=True)
            
            # open the CIF file
            structure = parser.get_structure(structure_ID, file_path)
                   
            # ensure you have the proper chain names for each structure
            model = structure[0]
            residues = list(model.get_residues())
            chains = list(model.get_chains())
            chain_1 = chains[0]
            chain_2 = chains[1]
        
            '''
            neighbor search
            '''
            atoms_1 = list(chain_1.get_atoms())
            atoms_2 = list(chain_2.get_atoms())
            neighbor = NeighborSearch(atoms_2)
            
            contacts = set()
        
            for residue_1 in chain_1.get_residues():
                for atom_1 in residue_1.get_atoms():
                    neighbors = neighbor.search(atom_1.coord, 6.0, level="R") # 5A threshold for associated residues
        
                    for residue_2 in neighbors:
                        contacts.add((residue_1, residue_2))
            '''
            converting the set of tuples "contacts" into a more workable version
            '''
            amino_acids = [r.get_resname() for pair in contacts for r in pair]

            '''
            calculating charge
            '''
            for i in positive:
                if i in amino_acids:
                    charge += 1
            for i in negative:
                if i in amino_acids:
                    charge -= 1
    
            '''
            calculating count of each present residue
            '''
            cnt = Counter(amino_acids)
            aa_count = dict(cnt)
            
            '''
            finding most common residues
            '''
            common = statistics.multimode(amino_acids)
    
            '''
            finding missing residues
            '''
            AAs = ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLU', 'GLN', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL']
            missing = [x for x in AAs if x not in amino_acids]
            
            '''
            write a line in the output .csv file for each structure
            '''
             def clean(value):
                if isinstance(value, list):
                    return ", ".join(map(str, value))
                return str(value).replace("[", "").replace("]", "").replace("'", "")
            
            writer.writerow([
                clean(structure_ID),
                len(contacts),
                clean(charge),
                clean(result_common),
                clean(missing),
                clean(aa_count)
            
                ])

