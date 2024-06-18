from xtb.ase import calculator

from atmospheric_reactions.utils import load_stk_mol
from atmospheric_reactions.gsm import stk_se_gsm

stk_mol = load_stk_mol("test.xyz")

driving_coordinates = [("ADD", 17, 18), ("BREAK", 12, 17)]

stk_se_gsm(
    stk_mol, driving_coordinates=driving_coordinates, ase_calculator=calculator.XTB()
)
