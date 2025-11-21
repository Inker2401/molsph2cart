#!/usr/bin/env python
"""
Read MOLDEN geometry using PySCF and then write a GAMESS output file.

Author: Visagan Ravindran
"""
import argparse
import re
import numpy as np

from ase.calculators.gamess_us import GAMESSUS
from ase import Atoms
from pyscf import gto
from pyscf.tools import molden
# from pyscf.data.nist import BOHR

from hippo_utils import read_hippo_header, write_mol_info

L_LABELS = ('s', 'p', 'd', 'f', 'g', 'h')

# Bohr radius - same as GAMESS for consistency
BOHR = 0.5291772492  # Angstroms


def pyscf2gamess_basis(basis: dict) -> str:
    lines = []
    for sh in basis:
        l_label = L_LABELS[sh[0]]
        exp, ccoeff = sh[1]
        lines.append(f"{l_label}{1:5n}")
        lines.append(f'1 {exp:17.10f} {ccoeff:20.10f}')

    return "\n".join(lines)


def init_gamess(mol: gto.Mole, seedname: str, basis_dict: dict):
    """Write a GAMESS input file from a PySCF molecule"""
    symbols = [atom[0] for atom in mol._atom]
    pos = mol.atom_coords() * BOHR  # Angstroms
    gamess_mol = Atoms(symbols=symbols, positions=pos, pbc=False)

    calc = GAMESSUS(
        label=seedname,
        contrl={
            'scftyp': 'rhf', 'runtyp': 'energy',
            'mult': 1, 'nzvar': 0,
            'units': 'angs', 'nprint': 4,
            'inttyp': 'best',
        },
        system={
            'mwords': 800,
        },
        statpt={'opttol': 1.0E-6},
        guess={'guess': 'huckel', 'prtmo': True, 'mix': True},
        basis=basis_dict
    )

    gamess_mol.calc = calc
    calc.write_input(gamess_mol)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Write the GAMESS output for the Molden file',
        prog='writegamess.py',
        usage='%(prog)s <molden_file>'
    )

    parser.add_argument(
        'molden_file',
        type=str,
        help='MOLDEN containing molecular orbitals in spherical GTOs',
        nargs='?'
    )

    parser.add_argument(
        '--pp',
        action='store_true',
        help='Using pre-processed file instead of Molden format'
    )

    args = parser.parse_args()
    molden_file = args.molden_file

    # Read molden to get basis sets and atomic positions
    if args.pp is True:
        # Using custom pre-processing format to deal with l>=5.
        mol, *_ = read_hippo_header(molden_file, is_cart=False)

        # Strip pp from out-seed.
        out_seed = molden_file.split('.pp')[0]
    else:
        mol, *_ = molden.load(molden_file)
        out_seed = molden_file

    # If MOLDEN is at the start of file name, remove it.
    if out_seed.strip().startswith('MOLDEN'):
        out_seed = out_seed.split('MOLDEN')[1]

    # Tidy up Molden and turn to Cartesian
    ogatoms = mol._atom
    ogbasis = mol._basis

    # Remove number from atoms
    atoms = []
    for atom in ogatoms:
        sp = re.sub(r'\d+$', '', atom[0])
        pos = atom[1]
        atoms.append([sp, pos])

    basis_dict = {re.sub(r'\d+$', '', k): v for k, v in ogbasis.items()}

    # Construct new mol in Cartesian
    mol = gto.Mole()
    mol.atom = atoms
    mol.basis = basis_dict
    mol.unit = 'B'
    mol.cart = True
    mol.build()

    write_mol_info(mol)

    # Get GAMESS style basis set
    gamess_basis = {}
    for sp, basis_data in mol._basis.items():
        gamess_basis[sp] = pyscf2gamess_basis(basis_data)
    init_gamess(mol, out_seed, gamess_basis)
