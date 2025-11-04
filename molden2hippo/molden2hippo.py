#!/usr/bin/env python3
"""
Convert molecular orbitals from spherical to Cartesian GTOs for use in hippo.

The molecular orbitals can be read from a Molden file for l<=4 while using
the molsph2cart utility in pre-processing mode allows the orbitals to be read for higher l.

Author: Visagan Ravindran
"""
import argparse
import numpy as np
from pyscf.gto import mole
from pyscf import scf
from pyscf.tools import molden

from mokit.lib.py2gms import py2gms


def write_mol_info(mol_in: mole.Mole):
    """Write information to STDOUT about molecular data"""
    print('Number of atoms:' + ' '*14 + f'{mol_in.natm:5n}')
    print(' '*22 + 'Atomic Contents(AU)')
    print('iatom  species   mass'+' '*18+'postion')
    pos = mol_in.atom_coords()
    masses = mole.atom_mass_list(mol_in)
    for iatom in range(mol_in.natm):
        symb = mol_in.atom_symbol(iatom)
        x, y, z = pos[iatom]
        print(f'{iatom+1:>5n}     {symb:>3s}   {masses[iatom]:5.2f}',
              (3*'{:14.8f}').format(x, y, z))

    print(f'Number of basis functions: {mol_in.nao_nr():5n}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Write the diagonal of overlap matrix for un-normalised Cartesian GTOs.',
        prog='write_overlap.py',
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
    seedname = args.molden_file

    if args.pp is True:
        raise NotImplementedError
    else:
        # Reading from Molden file
        mol, mo_engs, mo_coeff, mo_occ, *_ = molden.load(seedname)

    # Initialise without running the calculation!
    if mol.cart is True:
        raise AssertionError('molden data should be in spherical basis')

    write_mol_info(mol)

    # Initialise RHF object without calculation.
    mf = scf.RHF(mol)
    mf.mo_coeff = mo_coeff
    mf.mo_occ = mo_occ
    mf.kernel(
        dm0=mf.make_rdm1(mo_coeff, mo_occ)
    )

    py2gms(mf, f'{seedname}.inp')
    print('---------------------------------------------------')
    print(f'GAMESS orbitals has been written to {seedname}.inp')
    print('Run inp2hippo script to generate final hippo file.')
