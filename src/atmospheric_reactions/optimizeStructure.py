from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.rdmolfiles import MolToXYZBlock
# from atmospheric_reactions.gsm import stk_se_gsm
from atmospheric_reactions.utils import (
    load_stk_mol,
    load_stk_mol_list,
    stk_mol_to_ase_atoms,
    rdkit_mol_to_stk_mol,
)
# from xtb.ase.calculator import XTB
from tblite.ase import TBLite as XTB
from ase.calculators.qchem import QChem
from ase.optimize import BFGS
from ase.constraints import FixInternals
from atmospheric_reactions.utils import load_stk_mol
import os


def constrained_opt_bond(molecule, atm_ind1, atm_ind2, distance, multiplicity):

    bond1 = [distance, [atm_ind1, atm_ind2]]
    # angle_indices1 = [2, 3, 4]
    # dihedral_indices1 = [2, 3, 4, 5]
    # bondcombo_indices1 = [[6, 7, 1.0], [8, 9, -1.0]]
    # angle1 = [atoms.get_angle(*angle_indices1), angle_indices1]
    # dihedral1 = [atoms.get_dihedral(*dihedral_indices1), dihedral_indices1]
    # bondcombo1 = [0.0, bondcombo_indices1]
    constrains = FixInternals(
        bonds=[bond1],
        # angles_deg=[angle1],
        # dihedrals_deg=[dihedral1],
        # bondcombos=[bondcombo1],
    )
    # stk_mol = load_stk_mol("molecules_at_distance.xyz")
    os.environ['QCSCRATCH'] = os.environ['SLURM_LOCAL_SCRATCH']
    molecule=rdkit_mol_to_stk_mol(molecule)
    ase_atoms = stk_mol_to_ase_atoms(molecule)
    ase_atoms.set_constraint(constrains)
    ase_atoms.calc = QChem(label='Optimization',
              method='B3LYP',
              multiplicity=multiplicity,
              basis='6-31G**',
              nt=8,
              max_scf_cycles='1000',
              SCF_CONVERGENCE='6',
              SCF_ALGORITHM='RCA_DIIS',
              UNRESTRICTED='TRUE')
            #    use calculator accordingly
    # ase_atoms.calc=XTB(method='GFN2-xTB', uhf=(multiplicity -1),max_iterations=500,keywords=['--opt', 'loose'])

    # optimizer = BFGS(ase_atoms)
    # optimizer.run(steps=500,fmax=0.05)
    #  stk_mol_opt = molecule.with_position_matrix(optimizer.atoms.get_positions())
    rdkit_mol = molecule.to_rdkit_mol()
    with open("opt_bond.xyz", "w") as file:
        rdkit_mol = molecule.to_rdkit_mol()
        file.write(MolToXYZBlock(rdkit_mol))

    return rdkit_mol    
    

def constrained_opt_angle(molecule, atm_ind1, atm_ind2, atm_ind3, angle, multiplicity):

    #bond1 = [distance, [atm_ind1, atm_ind2]]
    angle1 = [angle,[atm_ind1, atm_ind2, atm_ind3]]
    # dihedral_indices1 = [2, 3, 4, 5]
    # bondcombo_indices1 = [[6, 7, 1.0], [8, 9, -1.0]]
    # angle1 = [atoms.get_angle(*angle_indices1), angle_indices1]
    # dihedral1 = [atoms.get_dihedral(*dihedral_indices1), dihedral_indices1]
    # bondcombo1 = [0.0, bondcombo_indices1]
    constrains = FixInternals(
        #bonds=[bond1],
        angles_deg=[angle1],
        # dihedrals_deg=[dihedral1],
        # bondcombos=[bondcombo1],
    )
    # stk_mol = load_stk_mol("molecules_at_distance.xyz")
    molecule=rdkit_mol_to_stk_mol(molecule)
    ase_atoms = stk_mol_to_ase_atoms(molecule)
    ase_atoms.set_constraint(constrains)
    # ase_atoms.calc=XTB(method='GFN2-xTB', uhf=(multiplicity-1))
    os.environ['QCSCRATCH'] = os.environ['SLURM_LOCAL_SCRATCH']
    ase_atoms.calc=QChem(method="B3LYP",
                        basis="6-31G**",
                        multiplicity=multiplicity,
                        nt=8,
                        max_scf_cycles='1000',
                        SCF_CONVERGENCE='6',
                        SCF_ALGORITHM='RCA_DIIS',
                        UNRESTRICTED='TRUE',
                        )
    optimizer = BFGS(ase_atoms)
    optimizer.run(steps=500,fmax=0.05)
    stk_mol_opt = molecule.with_position_matrix(optimizer.atoms.get_positions())
    rdkit_mol = molecule.to_rdkit_mol()
    with open("opt_angle.xyz", "w") as file:
        rdkit_mol = molecule.to_rdkit_mol()
        file.write(MolToXYZBlock(rdkit_mol))


    return rdkit_mol   

def generalOpt(molecule, multiplicity):

    # bond1 = [distance, [atm_ind1, atm_ind2]]
    # angle_indices1 = [2, 3, 4]
    # dihedral_indices1 = [2, 3, 4, 5]
    # bondcombo_indices1 = [[6, 7, 1.0], [8, 9, -1.0]]
    # angle1 = [atoms.get_angle(*angle_indices1), angle_indices1]
    # dihedral1 = [atoms.get_dihedral(*dihedral_indices1), dihedral_indices1]
    # bondcombo1 = [0.0, bondcombo_indices1]
    # constrains = FixInternals(
    #     bonds=[bond1],
        # angles_deg=[angle1],
        # dihedrals_deg=[dihedral1],
        # bondcombos=[bondcombo1],
    # )
    # stk_mol = load_stk_mol("molecules_at_distance.xyz")
    molecule=rdkit_mol_to_stk_mol(molecule)
    ase_atoms = stk_mol_to_ase_atoms(molecule)
    # ase_atoms.set_constraint(constrains)
    os.environ['QCSCRATCH'] = os.environ['SLURM_LOCAL_SCRATCH']
    ase_atoms.calc = QChem(label='Optimization',
              method='B3LYP',
              multiplicity=multiplicity,
              basis='6-31G**',
              nt=8,
              max_scf_cycles='1000',
              SCF_CONVERGENCE='6',
              SCF_ALGORITHM='RCA_DIIS',
              UNRESTRICTED='TRUE')
               #use calculator accordingly
    # ase_atoms.calc=XTB(method='GFN2-xTB', uhf=(multiplicity -1),max_iterations=500,keywords=['--opt', 'loose'])

    optimizer = BFGS(ase_atoms)
    optimizer.run(steps=500,fmax=0.05)
    stk_mol_opt = molecule.with_position_matrix(optimizer.atoms.get_positions())
    rdkit_mol = molecule.to_rdkit_mol()
    with open("opt_bond.xyz", "w") as file:
        rdkit_mol = molecule.to_rdkit_mol()
        file.write(MolToXYZBlock(rdkit_mol))

    return rdkit_mol

def generalOptXTB(molecule, multiplicity):

    # bond1 = [distance, [atm_ind1, atm_ind2]]
    # angle_indices1 = [2, 3, 4]
    # dihedral_indices1 = [2, 3, 4, 5]
    # bondcombo_indices1 = [[6, 7, 1.0], [8, 9, -1.0]]
    # angle1 = [atoms.get_angle(*angle_indices1), angle_indices1]
    # dihedral1 = [atoms.get_dihedral(*dihedral_indices1), dihedral_indices1]
    # bondcombo1 = [0.0, bondcombo_indices1]
    # constrains = FixInternals(
    #     bonds=[bond1],
        # angles_deg=[angle1],
        # dihedrals_deg=[dihedral1],
        # bondcombos=[bondcombo1],
    # )
    # stk_mol = load_stk_mol("molecules_at_distance.xyz")
    molecule=rdkit_mol_to_stk_mol(molecule)
    ase_atoms = stk_mol_to_ase_atoms(molecule)
    # ase_atoms.set_constraint(constrains)
    # os.environ['QCSCRATCH'] = os.environ['SLURM_LOCAL_SCRATCH']
    # ase_atoms.calc = QChem(label='Optimization',
    #           method='B3LYP',
    #           multiplicity=multiplicity,
    #           basis='6-31G**',
    #           nt=8,
    #           max_scf_cycles='1000',
    #           SCF_CONVERGENCE='6',
    #           SCF_ALGORITHM='RCA_DIIS',
    #           UNRESTRICTED='TRUE')
               #use calculator accordingly
    # ase_atoms.calc=XTB(method='GFN2-xTB', uhf=(multiplicity -1),max_iterations=500)
    ase_atoms.calc=XTB(method='GFN2-xTB', multiplicity=multiplicity, max_iterations=500)

    optimizer = BFGS(ase_atoms)
    optimizer.run(steps=500,fmax=0.05)
    stk_mol_opt = molecule.with_position_matrix(optimizer.atoms.get_positions())
    rdkit_mol = molecule.to_rdkit_mol()
    with open("initial_Conf.xyz", "w") as file:
        rdkit_mol = molecule.to_rdkit_mol()
        file.write(MolToXYZBlock(rdkit_mol))
    with open("opt_bond.xyz", "w") as file:
        rdkit_mol = molecule.to_rdkit_mol()
        file.write(MolToXYZBlock(rdkit_mol))

    return rdkit_mol

def constrained_opt_dih_BL(molecule, atm_ind1, atm_ind2, atm_ind3, atm_ind4, atm_ind5, distance, multiplicity):



    bond1 = [distance, [atm_ind1, atm_ind3]]
    molecule=rdkit_mol_to_stk_mol(molecule)
    ase_atoms = stk_mol_to_ase_atoms(molecule)
    angle_indices1 = [atm_ind1, atm_ind2, atm_ind3]
    # dihedral_indices1 = [atm_ind5, atm_ind4, atm_ind3, atm_ind2]
    # bondcombo_indices1 = [[6, 7, 1.0], [8, 9, -1.0]]
    angle1 = [ase_atoms.get_angle(*angle_indices1), angle_indices1]
    # dihedral1 = [ase_atoms.get_dihedral(*dihedral_indices1), dihedral_indices1]
    # bondcombo1 = [0.0, bondcombo_indices1]
    constrains = FixInternals(
        bonds=[bond1],
        # angles_deg=[angle1],
        # dihedrals_deg=[dihedral1],
        # bondcombos=[bondcombo1],
    )
    # stk_mol = load_stk_mol("molecules_at_distance.xyz")
    os.environ['QCSCRATCH'] = os.environ['SLURM_LOCAL_SCRATCH']
   
    ase_atoms.set_constraint(constrains)
    qchem_calc = QChem(label='Optimization',
              method='B3LYP',
              multiplicity=multiplicity,
              basis='6-31G**',
              nt=8,
              max_scf_cycles='1000',
              SCF_CONVERGENCE='6',
              SCF_ALGORITHM='RCA_DIIS',
              UNRESTRICTED='TRUE'
              )
    # ase_atoms.calc=XTB(method='GFN2-xTB', uhf=(multiplicity -1),max_iterations=500)
    ase_atoms.calc = qchem_calc
    # qchem_calc.write_input(ase_atoms)
    # qcin_file = 'Optimization.inp'
    # constraint_block = f'''
    #         $opt
    #         CONSTRAINT
    #         bend {atm_ind1 + 1} {atm_ind2 + 1} {atm_ind3 + 1} 95
    #         endconstraint
    #         $end
    #         '''

    # with open(qcin_file, 'a') as f:
    #     f.write(constraint_block)


    optimizer = BFGS(ase_atoms)
    optimizer.run(steps=500,fmax=0.05)
    stk_mol_opt = molecule.with_position_matrix(optimizer.atoms.get_positions())
    rdkit_mol = molecule.to_rdkit_mol()
    with open("opt_bond.xyz", "w") as file:
        rdkit_mol = molecule.to_rdkit_mol()
        file.write(MolToXYZBlock(rdkit_mol))
    


    return rdkit_mol