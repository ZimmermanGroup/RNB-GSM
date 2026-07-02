from pathlib import Path

from rdkit import Chem
from atmospheric_reactions.utils import load_stk_mol_list
from rdkit.Chem import Draw


def parse_gsm_xyz_blocks(file_path):
    with open(file_path, "r") as handle:
        text = handle.read()
    blocks = []
    lines = [line.rstrip("\n") for line in text.splitlines() if line.strip() != ""]
    i = 0
    while i < len(lines):
        try:
            atom_count = int(lines[i].strip())
        except ValueError:
            # Skip any non-block lines defensively.
            i += 1
            continue
        if i + 1 >= len(lines):
            break
        try:
            energy = float(lines[i + 1].strip())
        except ValueError:
            # Not a valid GSM block; skip.
            i += 1
            continue
        start = i+2
        end = i + 2 + atom_count
        if end > len(lines):
            break
        block_lines = lines[start:end]
        blocks.append(
            {
                "atom_count": atom_count,
                "energy": energy,
                "xyz_text": "\n".join(block_lines),
                "index": len(blocks),
            }
        )
        i = end
    return blocks


def extract_reactant_ts_product(file_path):
    blocks = parse_gsm_xyz_blocks(file_path)
    if not blocks:
        raise ValueError("No GSM XYZ blocks found in input text.")

    # Reactant: lowest energy block; if ties, pick the earliest one.
    reactant = min(blocks[:3], key=lambda b: (b["energy"], b["index"]))

    # TS: highest energy block.
    ts = max(blocks, key=lambda b: b["energy"])

    # Product: the last block.
    product = blocks[-1]

    return reactant["xyz_text"], ts["xyz_text"], product["xyz_text"]

def prepareReactant(file):

    string=load_stk_mol_list(file)
    mol=string[-1]
    mol=mol.to_rdkit_mol()
    mollist=list(Chem.GetMolFrags(mol=mol,asMols=True))

    return mollist

if __name__ == "__main__":
    file='/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/main/Pentane-test/Iteration-2/Reactant_0/Attack_index_5/Rxn_3/Rxn_31/stringfile.xyz0001'
    # substruc=Chem.MolFromSmiles('ONO')
    # reactant=prepareReactant(file)[0]

    # img = Draw.MolToImage(reactant)
    # img.show()
    reactant_dir=Path("/home/paraspb/Atmospheric/Atmospheric-Reactions/temp")
    reactant, TS, product = extract_reactant_ts_product(file)
    print("Reactant XYZ:\n", reactant)
    print("TS XYZ:\n", TS)
    with open(reactant_dir/"molecule.xyz",'w') as f:
            f.write("$molecule\n")
            f.write("0 1\n")  # Assuming neutral, singlet state

            f.write(reactant)
            f.write("\n")  # Ensure there's a newline after the reactant block
            
            f.write("$end\n")   

    # print("Product XYZ:\n", product)
