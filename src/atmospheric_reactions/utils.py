from pathlib import Path
import ase
from openbabel import pybel as pb
from rdkit.Chem.rdmolfiles import MolToXYZBlock, MolFromMolBlock, MolToMolBlock

import stk
from rdkit import Chem


def load_stk_mol(molecule_path, fmt="xyz"):
    "loads a molecule from a file via pybel into an stk Molecule object"
    pybel_mol = next(pb.readfile(fmt, str(molecule_path)))
    return pybel_mol_to_stk_mol(pybel_mol)


def load_stk_mol_list(molecule_path: Path, fmt="xyz"):
    "loads a list of molecules from a file via pybel into an stk Molecule object"
    pybel_mols = list(pb.readfile(fmt, str(molecule_path)))
    return [pybel_mol_to_stk_mol(pybel_mol) for pybel_mol in pybel_mols]


def pybel_mol_to_rdkit_mol(pybel_mol):
    rdkit_mol = MolFromMolBlock(pybel_mol.write("mol"), removeHs=False)
    try:
        Chem.rdmolops.Kekulize(rdkit_mol)
        return rdkit_mol
    except:
        return rdkit_mol


def rdkit_mol_to_stk_mol(rdkit_mol):
    return stk.BuildingBlock.init_from_rdkit_mol(rdkit_mol)


def pybel_mol_to_stk_mol(pybel_mol):
    return rdkit_mol_to_stk_mol(pybel_mol_to_rdkit_mol(pybel_mol))


def stk_mol_to_pybel_mol(stk_mol, reperceive_bonds=False):
    if reperceive_bonds:
        return pb.readstring("xyz", MolToXYZBlock(stk_mol.to_rdkit_mol()))
    else:
        return pb.readstring("mol", MolToMolBlock(stk_mol.to_rdkit_mol()))


def stk_mol_to_ase_atoms(stk_mol: stk.Molecule) -> ase.Atoms:
    return ase.Atoms(
        positions=list(stk_mol.get_atomic_positions()),
        numbers=[atom.get_atomic_number() for atom in stk_mol.get_atoms()],
    )
