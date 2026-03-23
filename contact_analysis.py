import os
from pathlib import Path
from Bio.PDB import PDBParser, NeighborSearch

def parse_pdb(pdb_path):
    parser = PDBParser()
    structure = parser.get_structure(pdb_path.stem, str(pdb_path))
    return structure

def find_important_residues(structure, cutoff=4):
    # Select only ligand atoms (HETATM) that are N, O, or H and have the residue name 'LG1'
    ligand_atoms = [atom for atom in structure.get_atoms() if atom.element in ['N', 'O', 'H'] and atom.parent.resname == 'LG1']
    # Select only residue atoms (ATOM) that are N, O, or H
    residue_atoms = [atom for atom in structure.get_atoms() if atom.element in ['N', 'O', 'H'] and atom.get_full_id()[3][0] == ' ']

    print(f"Number of ligand atoms: {len(ligand_atoms)}")  # Debugging output to check how many ligand atoms are found
    print(f"Number of residue atoms: {len(residue_atoms)}")  # Debugging output to check residue atoms

    ns = NeighborSearch(residue_atoms)
    important_residues = {}

    for atom in ligand_atoms:
        neighbors = ns.search(atom.coord, cutoff, level='R')
        print(f"Analyzing ligand atom: {atom.name}, {atom.element}, {atom.coord}")  # Details of each ligand atom
        if neighbors:
            print(f"Found {len(neighbors)} neighbors for atom {atom.name}")
        else:
            print("No neighbors found.")
        for res in neighbors:
            if res not in ligand_atoms:  # Exclude ligand atoms themselves
                key = (res.resname, res.id[1])  # Tuple of residue name and number
                if key in important_residues:
                    important_residues[key] += 1
                else:
                    important_residues[key] = 1

    return important_residues

def main():
    root_dir = Path('/Volumes/Transcend/Postdoc/Quinidine_project/Rosetta_Ligand_Results/EAG1_Inhibitors/')
    overall_results = {}

    for drug_folder in os.listdir(root_dir):
        drug_path = root_dir / drug_folder
        if drug_path.is_dir():
            for pocket_folder in os.listdir(drug_path):
                pocket_path = drug_path / pocket_folder
                if pocket_path.is_dir():
                    pocket_residues = {}
                    for pdb_file in os.listdir(pocket_path):
                        if pdb_file.endswith('.pdb'):
                            pdb_path = pocket_path / pdb_file
                            structure = parse_pdb(pdb_path)
                            important_residues = find_important_residues(structure)
                            for key, count in important_residues.items():
                                if key in pocket_residues:
                                    pocket_residues[key] += count
                                else:
                                    pocket_residues[key] = count
                    if pocket_folder not in overall_results:
                        overall_results[pocket_folder] = pocket_residues
                    else:
                        for key, count in pocket_residues.items():
                            if key in overall_results[pocket_folder]:
                                overall_results[pocket_folder][key] += count
                            else:
                                overall_results[pocket_folder][key] = count

    # Output the results to a text file
    with open(str(root_dir) + '/drug_binding_analysis_results.txt', 'w') as file:
        for pocket, residues in overall_results.items():
            file.write(f'Pocket: {pocket}\n')
            if residues:
                sorted_residues = sorted(residues.items(), key=lambda x: x[1], reverse=True)
                for residue, count in sorted_residues:
                    file.write(f'Residue: {residue[0]}{residue[1]}, Frequency: {count}\n')
            else:
                file.write("No significant contacts found.\n")
            file.write("\n")

if __name__ == '__main__':
    main()
