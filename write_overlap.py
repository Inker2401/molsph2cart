#!/usr/bin/env python3
"""
Auxilliary script to write overlap from PySCF
for molsph2cart.
"""
import argparse
from collections import defaultdict, Counter

import numpy as np
import numpy.typing as npt
from pyscf.tools import molden
from pyscf.gto import Mole

from hippo_utils import read_hippo_header

# Basis set order
gamess_cart_order = {
    0: np.array(['S']),
    1: np.array(['X', 'Y', 'Z']),
    2: np.array(['XX', 'YY', 'ZZ', 'XY', 'XZ', 'YZ']),
    3: np.array(['XXX', 'YYY', 'ZZZ', 'XXY', 'XXZ', 'XYY', 'YYZ', 'XZZ', 'YZZ', 'XYZ']),
    4: np.array([
        'XXXX', 'YYYY', 'ZZZZ',
        'XXXY', 'XXXZ', 'XYYY', 'YYYZ',
        'XZZZ', 'YZZZ', 'XXYY', 'XXZZ',
        'YYZZ', 'XXYZ', 'XYYZ', 'XYZZ'
    ]),
    5: np.array([
        'XXXXX', 'YYYYY', 'ZZZZZ', 'XXXXY', 'XXXXZ', 'XYYYY', 'YYYYZ',
        'XZZZZ', 'YZZZZ', 'XXXYY', 'XXXZZ', 'XXYYY', 'YYYZZ', 'XXZZZ',
        'YYZZZ', 'XXXYZ', 'XYYYZ', 'XYZZZ', 'XXYYZ', 'XXYZZ', 'XYYZZ'
    ])
}

pyscf_cart_order = {0: [], 1: [], 2: [], 3: [], 4: []}
for l in range(5+1):
    basis = []
    for lx in reversed(range(l + 1)):
        for ly in reversed(range(l + 1 - lx)):
            lz = l - lx - ly
            lbl = 'X' * lx + 'Y' * ly + 'Z' * lz
            basis.append(lbl)
    pyscf_cart_order[l] = np.array(basis)
# NOTE: Above script for PySCF orbitals omits 1 for s shell
pyscf_cart_order[0] = np.array(['S'])


def get_nshells(mol: Mole) -> dict:
    """Gets number of shells (primitives) for each atom and angular momentum.

    Parameters
    ----------
    mol : Mole
        molen data

    Returns
    -------
    dict
        number of shells (primitives)
    """

    nshells = defaultdict(Counter)
    for ish in range(mol.nbas):
        iatom = mol.bas_atom(ish)
        l = mol.bas_angular(ish)
        nshells[iatom][l] += 1

    return nshells


def get_sort_indx(arr1: npt.NDArray[np.float64], arr2: npt.NDArray[np.float64]) -> npt.NDArray[np.int64]:
    """Sort the entries of arr according to order of entries in arr2."""
    if arr1.shape != arr2.shape:
        raise IndexError('Arrays do not have the same shape')
    sort_map = {v: i for i, v in enumerate(arr1)}
    indices = np.array([sort_map[txt] for txt in arr2], dtype=int)
    return indices


def sort_ao2gamess(nshells: dict, nao: int) -> npt.NDArray[np.int64]:
    """Sorts the atomic orbitals from PySCF to GAMESS.

    GAMESS uses the same order as PySCF except for subshells where the ordering of subshells is
    different.

    Parameters
    ----------
    nshells : dict
        number of primitives for each atom and angular momentum channel.
    nao : int
        total number of basis functions

    Returns
    -------
    npt.NDArray[np.int64]
        indices that sort orbitals to GAMESS

    """

    ao_indx = np.empty(nao, dtype=int)

    ao_start = 0
    for iatom in nshells:
        for l in nshells[iatom]:
            nsh = nshells[iatom][l]
            if nsh == 0:
                continue  # Empty shell
            ncart = (l+1)*(l+2)//2

            for ish in range(nsh):
                ao_end = ao_start + ncart
                indx = get_sort_indx(
                    pyscf_cart_order[l],
                    gamess_cart_order[l],
                )
                ao_indx[ao_start:ao_end] = ao_start + indx

                ao_start = ao_end
    return ao_indx


def write_overlap_gamess(filename: str,
                         smat: npt.NDArray[np.float64],
                         ao_labels: list,
                         ao_indx: npt.NDArray[np.int64],
                         nblock: int = 5,
                         full_overlap: bool = False
                         ):
    """Write the overlap matrix in GAMESS format.

    Note that since the overlap matrix is a symmetric matrix,
    only the upper/lower) triangular part of the matrix needs to be written
    for use in programs.

    Parameters
    ----------
    filename: str
        filename for overlap matrix
    smat : npt.NDArray[np.float64]
        overlap matrix
    ao_labels : list
        labels for each atomic orbital (basis function)
    ao_indx : list
        index that sorts basis functions into GAMESS.
    nblock : int
        number of blocks of columns.
    full_overlap : bool
        write full overlap instead of only upper triangular.
    """
    nao = len(ao_labels)
    ao_labels = [ao_labels[i] for i in ao_indx]
    smat = smat[ao_indx, :]
    smat = smat[:, ao_indx]
    with open(filename, 'w', encoding='ascii') as f:
        for start in range(0, nao, nblock):
            end = min(start + nblock, nao)

            # Write column labels
            col_header = ' ' * 14
            for j in range(start, end):
                col_header += f'{j+1:21n}'
            f.write(f'{col_header}\n\n')

            # Now write rows in upper triangular part
            for i in range(start, nao):
                iatom, sp, l, cartf = ao_labels[i]
                if cartf == '':
                    # Have S shell which is not given a label
                    cartf = 'S'
                cartf = cartf.upper()
                # Molden read gives atom index in atom name so omit it.
                sp = sp[:-1]

                row = f'{i+1:5d} {sp:>2} {iatom+1:<2d} {cartf:<5s} '

                for j in range(start, end):
                    if full_overlap:
                        row += f'{smat[i, j]:21.12E} '
                    else:
                        if j <= i:
                            row += f'{smat[i, j]:21.12E} '
                        else:
                            row += ' '*18
                f.write(f'{row}\n')
            f.write('\n')


def write_overlp_diag(filename: str,
                      overlp_diag: npt.NDArray[np.float64],
                      ao_labels: list):
    """Write the overlap diagonal to a file."""
    with open(filename, 'w', encoding='ascii') as f:
        for i, n in enumerate(overlp_diag):
            iatom, sp, l, cartf = ao_labels[i]
            if cartf == '':
                # Have S shell which is not given a label
                cartf = 'S'
            cartf = cartf.upper()
            # Molden read gives atom index in atom name so omit it.
            sp = sp[:-1]
            line = f'{i+1:5d} {sp:>2} {iatom+1:<2d} {cartf:<5s} {n:21.12E}'
            f.write(f'{line}\n')


# DEBUG Test sorting works
# for l in range(3+1):
#     indx = get_sort_indx(pyscf_cart_order[l], gamess_cart_order[l])
#     print('l= ', l)
#     print('Expected: ', *gamess_cart_order[l])
#     print('Obtained: ', *pyscf_cart_order[l][indx])
#     print(' ')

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
        '--write-full',
        action='store_true',
        help='Write full normalised overlap matrix in GAMESS style format.'
    )

    parser.add_argument(
        '--pp',
        action='store_true',
        help='Using pre-processed file instead of Molden format'
    )

    args = parser.parse_args()
    molden_file = args.molden_file
    write_overlp_file = args.write_full

    # Read molden to get basis sets and atomic positions
    if args.pp is True:  # Pre-processing 03/11/2025
        # Using custom pre-processing format to deal with l>=5.
        mol, *_ = read_hippo_header(molden_file, is_cart=False)

        # Strip pp from out-seed.
        out_seed = molden_file.split('.pp')[0]
    else:
        mol, *_ = molden.load(molden_file)
        out_seed = molden_file
    if mol.cart is False:
        # Have spherical Molden so create new Mole with Cartesian
        atom_str = mol._atom
        basis_dict = mol._basis
        mol = Mole()

        mol.atom = atom_str
        mol.basis = basis_dict
        mol.cart = True
        mol.unit = 'B'
        mol.build()

    ao_lbls = mol.ao_labels(fmt=False)
    overlp = mol.intor('int1e_ovlp')
    norm = overlp.diagonal()
    print('Number of Cartesian basis functions: ', overlp.shape[0])
    write_overlp_diag(f'{out_seed}.norm', norm, ao_lbls)
    print('Overlap diagonal written to: ', f'{out_seed}.norm')

    if write_overlp_file is True:
        # In PYSCF, un-normalised Cartesians are used.
        # When reading from the Molden file, PySCF divides the coefficients
        # by the square root of the norm to make these un-normalised.
        # Write the overlap in GAMESS style, making sure to normalise the overlap
        # appropriately as a result.
        # See discussion at: https://github.com/pyscf/pyscf/discussions/3027
        overlp_norm = np.einsum('ij,i,j->ij', overlp, 1/np.sqrt(norm),
                                1/np.sqrt(norm))

        # Get sorting for GAMESS and then write overlap.
        mol_nsh = get_nshells(mol)
        sort_indx = sort_ao2gamess(mol_nsh, overlp.shape[0])
        ovlp_file = f'{out_seed}.ovlp'
        write_overlap_gamess(ovlp_file, overlp_norm, ao_lbls, sort_indx,
                             full_overlap=False)
        print(f'Normalised overlap written to {ovlp_file}')
