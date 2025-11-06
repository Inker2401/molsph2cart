#!/usr/bin/env python3
"""
Read the molecular orbitals expanded in a GTO basis set and write the density on a grid.
This is primarily intended to check the transformation between spherical and Cartesian
Gaussians as well as the hippo output.

Copyright (C) 2025 Visagan Ravindran

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
"""
import argparse
import sys
from typing import Tuple

import matplotlib.pyplot as plt
import numpy as np
import numpy.typing as npt
from matplotlib.ticker import ScalarFormatter
from pyscf.gto import mole
from pyscf.tools import molden

VERBOSE = True
CHECK_CART_MOLDEN = False


def get_nsubsh(l: int, is_sph=False) -> int:
    """Calculate number of spherical angular momentum functions for a given l."""
    if isinstance(l, int) is False:
        raise TypeError('l should be an integer.')
    if l < 0:
        raise ValueError('l should be greater than or equal to 0.')
    if is_sph is True:
        return 2*l+1
    else:
        return (l+1)*(l+2)//2


def read_molden(moldenfile: str, verbose: bool = True) -> \
        Tuple[mole.Mole, npt.NDArray[np.float64],
              npt.NDArray[np.float64],
              npt.NDArray[np.float64]]:
    """Read data from a molden file.

    Parameters
    ----------
    moldenfile : str
        file to read.
    verbose : bool
        output information extracted from file.

    Returns
    -------
    mole.Mole
        molden data
    engs: npt.NDArray
        energy of orbitals
    mo_coeffs: npt.NDArray
        coefficients of molecular orbitals (ao,mo)
    occs: npt.NDArray
        occupancies of molecular orbitals
    """

    # Read the molden file.
    mol, engs, mo_coeffs, occs, *_ = molden.load(moldenfile)

    if verbose is True:
        print(f'Read MOLDEN molecular orbitals from: {moldenfile}')
        print('Number of atoms:' + ' '*14 + f'{mol.natm:5n}')
        print('')

        print(' '*22 + 'Atomic Contents(AU)')
        print('iatom  species   mass'+' '*18+'postion')

    pos = mol.atom_coords()
    masses = mole.atom_mass_list(mol)
    for iatom in range(mol.natm):
        symb = mol.atom_symbol(iatom)
        x, y, z = pos[iatom]
        if verbose is True:
            print(f'{iatom+1:>5n}     {symb:>3s}   {masses[iatom]:5.2f}',
                  (3*'{:14.8f}').format(x, y, z))
    if verbose is True:
        print('')
        if mol.cart is True:
            print('Basis type: Cartesian')
        else:
            print('Basis type: Spherical')
        print(f'Number of basis functions: {mol.nao_nr():5n}')

    return mol, engs, mo_coeffs, occs


def calc_grid_dens(mol: mole.Mole, mo_coeffs: npt.NDArray[np.float64],
                   mo_occs: npt.NDArray[np.float64],
                   coords: npt.NDArray[np.float64]) -> Tuple[npt.NDArray[np.float64], np.float64]:
    """Calculate the density on a grid for an decontracted GTO basis.

    The expected shape of the mo_coeffs is (nAO,nMO) where nAO is the number of basis functions
    (atomic orbitals).

    Parameters
    ----------
    mol : mole.Mole
        molen data
    mo_coeffs : npt.NDArray[np.float64]
        molecular orbital coefficients (shape: nAO, nMO)
    mo_occs : npt.NDArray[np.float64]
        molecular orbital occupancies (shape: nMO)
    coords : npt.NDArray[np.float64]
        grid coordinates to find density

    Returns
    -------
    rho_grid: npt.NDArray[np.float64]
        density on the grid
    rho_grid: npt.NDArray[np.float64]
        number of electrons
    """

    # Calculate the density matrix in atomic orbital basis
    dm = np.dot(mo_coeffs * mo_occs, mo_coeffs.T)

    # Calculate the number of electrons. NB: Orbitals are not necessarily orthogonal so need overlap
    nelec = np.trace(dm.T @ mol.intor('int1e_ovlp'))

    # Get atomic orbitals on grid
    if mol.cart is True:
        eval_name = 'GTOval_cart'
    else:
        eval_name = 'GTOval_sph'

    print(f'Evaluating using {eval_name} AOs on grid')
    ao_values = mol.eval_gto(eval_name, coords)
    rho_grid = np.einsum('pi,ij,pj->p', ao_values, dm, ao_values)

    return rho_grid, nelec


def _extract_header(header: list[str], blockname: str, endblock: str = '') -> list[str]:
    """
    Extract contents of a section of the header.

    The contents in the header should be indicated as follows:
    blockname
    <contents>
    endblock
    """

    if endblock == '':
        endblock = f'END_{blockname}'

    contents = []
    in_block, have_block, have_end = False, False, False
    for line in header:
        if line.startswith(blockname):
            in_block = True
            have_block = True
            continue
        elif line.startswith(endblock):
            in_block = False
            have_end = True
            break
        elif in_block is True:
            contents.append(line)

    if have_block is False:
        raise IOError(f'Could not find {blockname} section in header.')
    if have_end is False:
        raise IOError(f'Missing {endblock} for {blockname} section.')

    return contents


def read_hippo_header(hippofile: str, is_cart: bool = True) -> Tuple[mole.Mole,
                                                                     int, int, int,
                                                                     npt.NDArray[np.int64]
                                                                     ]:
    """Parse the header of a hippo input file.

    This file format is also used in pre-processing runs to generate the overlap.

    Parameters
    ----------
    hippofile : str
        file to read
    is_cart : bool
        is Cartesian basis?

    Returns
    -------
    mol: mole.Mole
        molen data
    natoms: int
        number of atoms
    nmo: int
        number of molecular orbitals
    nao: int
        number of atomic orbitals
    npt.NDArray[np.int64]
        number of shells for each atom and angular momentum channel.

    Raises
    ------
    AssertionError
        Number of shells does not match expected number of atomic orbitals.
    IOError
        Missing header section.

    """

    header = []
    with open(hippofile, 'r', encoding='ascii') as f:
        for cur_line in f:
            line = cur_line.strip()
            header.append(line)
            if line.startswith('END_GTO'):
                break

    natoms, nmo, nao = -1, -1, -1
    for line in header:
        if line.startswith('Number of atoms:'):
            natoms = int(line.split()[-1])
        elif line.startswith('Number of MOs:'):
            nmo = int(line.split()[-1])
        elif line.startswith('Number of GTOs:'):
            nao = int(line.split()[-1])

    if natoms == -1:
        raise IOError(f'Missing number of atoms in header of {hippofile}')
    if nmo == -1:
        raise IOError(f'Missing number of MOs in header of {hippofile}')
    if nao == -1:
        raise IOError(f'Missing number of GTOs in header of {hippofile}')

    # Read ATOMS section
    section = _extract_header(header, 'ATOMS')
    if len(section) != natoms:
        raise AssertionError(
            f'Number of atoms in ATOMS section ({len(section)}) ' +
            f'does not match expected number ({natoms}).'
        )

    species = np.empty(natoms, dtype='<U2')
    pos_au = np.empty((natoms, 3))
    for iatom, line in enumerate(section):
        split_ln = line.split()
        species[iatom] = split_ln[1]
        pos_au[iatom, :] = np.array(split_ln[2:])

    # Parse NGTO section to get number of shells for each atom.
    section = _extract_header(header, 'NGTOS')

    anglabels = ['s', 'p', 'd', 'f', 'g', 'h']
    maxshell = 0
    for line in section:
        maxshell = max(maxshell, anglabels.index(line.split()[2]))
    # Increment since we want to include endpoint
    maxshell += 1

    nshells = np.zeros((natoms, maxshell), dtype=np.int32)
    for line in section:
        iatom, cur_atom, anglbl, n = line.split()
        iatom = int(iatom)-1
        l = anglabels.index(anglbl)
        nshells[iatom, l] = n

    # DEBUG Read header
    # print(f'Number of atoms/MOs/GTOs: {natoms=} {nmo=} {nao=}')
    # print(f'Maximum angular momentum: {maxshell}')
    # print(f'Shell info: {nshells=}')

    # Parse GTO section to get exponents and contraction weights.
    section = _extract_header(header, 'GTO')
    max_f = np.max(nshells)
    exps = np.zeros((natoms, maxshell, max_f))
    coeffs = np.zeros((natoms, maxshell, max_f))

    cur_l = -1
    n, end = 0, 0

    for iatom in range(natoms):
        # Make sure to skip initial atom line
        start = end + 1
        end = start + np.sum(nshells[iatom]) * 2
        for line in section[start: end]:
            if line.split()[0] in anglabels:
                # Have shell label
                l = anglabels.index(line.split()[0])
                if cur_l != l:
                    # Reset shell counter
                    n = 0
                    cur_l = l
            else:
                # Have coefficient
                # print(f'{iatom=} {l=} {n=} {line.strip()}')
                exp, coeff = line.split()
                exps[iatom, l, n] = exp
                coeffs[iatom, l, n] = coeff

                # Increment shell counter
                n += 1
        end += 1

    # Check that the number of basis functions is correct.
    is_sph = not is_cart  # Changed from False 03/11/2025 Pre-processing
    nsubsh = [get_nsubsh(l, is_sph) for l in range(maxshell)]
    nsubsh = np.array(nsubsh, dtype=np.int32)
    ncount = 0
    for iatom in range(natoms):
        ncount += np.sum(nshells[iatom] * nsubsh)

    if ncount != nao:
        raise AssertionError(
            'Number of read functions does not match GTO header'
        )

    # Build molecule object containing atoms and basis set
    atom_str = '; '.join([
        f'{sp}{i+1} {p[0]} {p[1]} {p[2]}' for i, (sp, p) in enumerate(zip(species, pos_au))
    ])

    basis_dict = dict.fromkeys([f'{sp}{i+1}' for i, sp in enumerate(species)])
    for iatom, sp in enumerate(species):
        atom_basis = []
        for l in range(maxshell):
            for n in range(nshells[iatom, l]):
                atom_basis.append(
                    [l, [exps[iatom, l, n], coeffs[iatom, l, n]]])
        basis_dict[f'{sp}{iatom+1}'] = atom_basis

    mol = mole.Mole()
    mol.atom = atom_str
    mol.basis = basis_dict
    mol.unit = 'B'
    mol.cart = is_cart  # Pre-processing 03/11/2025 - changed from True to is_cart

    mol.build()

    # Check book-keeping has been done correctly for everything
    assert mol.natm == natoms
    assert mol.nao_nr() == nao

    return mol, natoms, nmo, nao, nshells


def read_hippo(hippofile: str, is_cart: bool = True) -> Tuple[mole.Mole,
                                                              npt.NDArray[np.float64],
                                                              npt.NDArray[np.float64],
                                                              npt.NDArray[np.float64]]:
    """Read data from hippo input file.

    Parameters
    ----------
    hippofile : str
        file to read.
    is_cart : bool
        is Cartesian basis?

    Returns
    -------
    engs: npt.NDArray
        energy of orbitals
    mo_coeffs: npt.NDArray
        coefficients of molecular orbitals (ao,mo)
    occs: npt.NDArray
        occupancies of molecular orbitals
    """
    if is_cart is True:
        print(f'Read Cartesian molecular orbitals from: {hippofile}')
    else:
        print(f'Read spherical molecular orbitals from: {hippofile}')

    mol, natoms, nmo, nao, nshells = read_hippo_header(hippofile,
                                                       is_cart=is_cart)

    # Read the molecular orbitals
    past_header = False
    occs = np.empty(nmo)
    engs = np.empty(nmo)
    mo_coeffs = np.empty((nao, nmo))

    imo = 0
    with open(hippofile, 'r', encoding='ascii') as f:
        for cur_line in f:
            line = cur_line.strip()

            # Skip past the header
            if line.startswith('MOs with PySCF ordering of basis functions'):
                past_header = True
                continue
            if past_header is False:
                continue

            # Past header
            if line.startswith('MO'):
                imo = int(line.split()[1])-1
            elif line.startswith('Spin='):
                # Spin not currently used
                continue
            elif line.startswith('Eng='):
                engs[imo] = float(line.split()[1])
            elif line.startswith('Occ='):
                occs[imo] = float(line.split()[1])
            else:
                # Read molecular orbital coefficients
                iao, x = line.split()
                iao = int(iao) - 1
                x = float(x)
                mo_coeffs[iao, imo] = x

    if past_header is False:
        raise IOError(f'Could not find start of MO header in {hippofile}')
    return mol, engs, mo_coeffs, occs


if __name__ == '__main__':
    plt.rcParams.update({
        # Core Settings
        "text.usetex": False,
        "font.family": "serif",
        "figure.dpi": 120,
        "font.size": 14,
        "axes.labelsize": 16,
        "axes.titlesize": 16,
        "lines.linewidth": 1.75,
        "lines.markersize": 10,

        # Tick formatting
        "xtick.minor.visible": True,
        "xtick.direction": "in",
        "xtick.top": True,
        "xtick.bottom": True,
        "xtick.major.size": 7,
        "xtick.minor.size": 5,

        "ytick.minor.visible": True,
        "ytick.direction": "in",
        "ytick.left": True,
        "ytick.right": True,
        "ytick.major.size": 7,
        "ytick.minor.size": 5,

        # Legend
        "legend.fancybox": False,
        "legend.framealpha": 1.0,
    })

    # Parse arguments
    parser = argparse.ArgumentParser(
        description='Read the molecular orbitals from the MOLDEN file in spherical ' +
        'and Cartesian GTOs and plot the density on a grid',
        prog='molden2grid.py',
        usage='%(prog)s [options] <molden_sph>'
    )
    parser.add_argument(
        'sph_file',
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

    sph_file = args.sph_file
    if sph_file is None:
        parser.print_help()
        sys.exit(0)

    # Strip pp extension so other files remain correct
    seed = sph_file
    if args.pp is True:
        seed = sph_file.split('.pp')[0]

    cart_file = seed+'.cart'
    hippo_file = seed+'.pyscf'
    for filename, label in zip((cart_file, hippo_file),
                               ('spherical Molden', 'Cartesian Molden', 'hippo output')):
        try:
            with open(filename, 'r', encoding='ascii') as f:
                pass
        except FileNotFoundError as exc:
            raise FileNotFoundError(
                f'Could not open {label} file: {filename}'
            ) from exc

    if args.pp is True:
        # Using pre-processing format for orbitals.  03/11/2025 Pre-processing mode
        # It effectively is hippo format but with sphericals GTOs.
        sph_mol, sph_engs, sph_coeffs, sph_occs = read_hippo(sph_file,
                                                             is_cart=False)
    else:
        sph_mol, sph_engs, sph_coeffs, sph_occs = read_molden(sph_file,
                                                              verbose=VERBOSE)
    print('')

    # 30/10/2025: Not needed anymore since we obtain this from the hippo file.
    if CHECK_CART_MOLDEN is True:
        cart_mol, cart_engs, cart_coeffs, cart_occs = read_molden(cart_file,
                                                                  verbose=VERBOSE)
        if not (cart_engs == sph_engs).all():
            raise AssertionError('Cartesian MOs have different energies')
        if not (cart_occs == sph_occs).all():
            raise AssertionError('Cartesian MOs have different energies')

    hippo_mol, hippo_engs, hippo_coeffs, hippo_occs = read_hippo(hippo_file)
    if not (sph_engs == hippo_engs).all():
        raise AssertionError('Hippo MOs have different energies')
    if not (sph_occs == hippo_occs).all():
        raise AssertionError('Hippo MOs have different energies')
    print(f'Number of Cartesian basis functions: {hippo_mol.nao_nr():5n}')
    print(' ')

    # Define the grid along z
    z = np.linspace(-2, 5, 500)  # atomic units
    coords = np.zeros((len(z), 3), dtype=np.float64)
    coords[:, 2] = z

    rho_sph, ne_sph = calc_grid_dens(
        sph_mol, sph_coeffs, sph_occs, coords)
    rho_hippo, ne_hippo = calc_grid_dens(
        hippo_mol, hippo_coeffs, hippo_occs, coords)

    if CHECK_CART_MOLDEN is True:
        rho_cart, ne_cart = calc_grid_dens(
            cart_mol, cart_coeffs, cart_occs, coords)

    # DEBUG Orbital order
    # with open('test.txt', 'w', encoding='ascii') as f:
    #     for lbl in cart_mol.ao_labels():
    #         f.write(lbl+'\n')

    print(f'Number of electrons (Sph.):  {ne_sph:20.10f}')
    print(f'Number of electrons (Cart):  {ne_hippo:20.10f}')
    if CHECK_CART_MOLDEN is True:
        print(f'Number of electrons (Cart Molden):  {ne_cart:20.10f}')

    fig, axs = plt.subplots(2, 1, sharex=True)
    fig.supxlabel(r'$z$')
    axs[0].set_ylabel(r'$\rho(\mathbf{r})$')
    axs[1].set_ylabel(
        r'$\rho_\mathrm{cart}(\mathbf{r}) - \rho_\mathrm{sph}(\mathbf{r})$'
    )
    axs[0].plot(z, rho_sph, 'b-', label='sph. GTOs')
    axs[0].plot(z, rho_hippo, c='red', ls='--', label='cart. GTOs')

    plt.suptitle('LiH spherical vs Cartesian GTOs')
    axs[1].plot(z, rho_hippo-rho_sph, c='red', ls='--')

    if CHECK_CART_MOLDEN is True:
        axs[0].plot(z, rho_cart, c='green', ls='--', label='new Molden')
        axs[1].plot(z, rho_cart-rho_sph, c='green', ls='--')

    tickfmt = ScalarFormatter(useMathText=True)
    tickfmt.set_powerlimits((-2, 2))
    axs[1].yaxis.set_major_formatter(tickfmt)

    axs[0].legend()
    plt.savefig('LiH_sph_vs_cart_GTOs.png')
