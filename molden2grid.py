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
from hippo_utils import *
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
