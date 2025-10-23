import numpy as np
import numpy.typing as npt
import matplotlib.pyplot as plt

from pyscf.gto import mole
from pyscf.tools import molden
from typing import Tuple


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
    mol.Mole
        molden data
    engs: npt.NDArray
        energy of orbitals
    mo_coeffs: npt.NDArray
        coefficients of molecular orbitals (ao,mo)
    occs: npt.NDArray
        occupancies of molecular orbitals
    """

    # Read the molden file.
    print(f'Read molecular orbitals from: {moldenfile}')
    mol, engs, mo_coeffs, occs, *_ = molden.load(moldenfile)

    print('Number of atoms:' + ' '*14 + f'{mol.natm:5n}')
    print('')

    print(' '*22 + 'Atomic Contents(AU)')
    print('iatom  species   mass'+' '*18+'postion')
    pos = mol.atom_coords()
    masses = mole.atom_mass_list(mol)
    for iatom in range(mol.natm):
        symb = mol.atom_symbol(iatom)
        x, y, z = pos[iatom]
        print(f'{iatom+1:>5n}     {symb:>3s}   {masses[iatom]:5.2f}',
              (3*'{:14.8f}').format(x, y, z))
    print('')

    if mol.cart is True:
        print('Basis type: Cartesian')
    else:
        print('Basis type: Spherical')
    print(f'Number of basis functions: {mol.nao_nr():5n}')
    return mol, engs, mo_coeffs, occs


def calc_grid_dens(mol, mo_coeffs, mo_occs, coords):
    # TODO Docstring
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
    plt.style.use('~/xmgrace.mplstyle')

    sph_file = 'MOLDEN_LiH_01.59_cc-pvtz-decon'
    cart_file = 'MOLDEN_LiH_01.59_cc-pvtz-decon.cart'

    sph_mol, sph_engs, sph_coeffs, sph_occs = read_molden(sph_file)
    print('')
    cart_mol, cart_engs, cart_coeffs, cart_occs = read_molden(cart_file)

    if not (sph_engs == cart_engs).all():
        raise AssertionError('MOs have energies differ in bases')
    if not (sph_occs == cart_occs).all():
        raise AssertionError('MOs have occupancies differ in bases')

    # Define the grid along z
    z = np.linspace(-2, 5, 100)  # atomic units
    coords = np.zeros((len(z), 3), dtype=np.float64)
    coords[:, 2] = z

    rho_sph, ne_sph = calc_grid_dens(
        sph_mol, sph_coeffs, sph_occs, coords)
    rho_cart, ne_cart = calc_grid_dens(
        cart_mol, cart_coeffs, cart_occs, coords)
    print(f'Number of electrons (Sph.):  {ne_sph:20.10f}')
    print(f'Number of electrons (Cart.): {ne_cart:20.10f}')

    plt.plot(z, rho_sph, 'b-', label='sph. GTOs')
    plt.plot(z, rho_cart, 'r--', label='cart. GTOs')
    plt.xlabel(r'$z$')
    plt.ylabel(r'$\rho(r)$')
    plt.title('LiF spherical vs Cartesian GTOs')
    plt.savefig('LiF_sph_vs_cart_GTOs.png')
