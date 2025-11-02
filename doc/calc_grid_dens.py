from pyscf.gto import mole


def calc_grid_dens(mol: mole.Mole,
                   mo_coeffs: npt.NDarray[np.float64],
                   mo_occs: npt.NDarray[np.float64],
                   coords: npt.NDarray[np.float64]):
    # Calculate the density matrix in atomic orbital basis
    $\displaystyle \Gamma_{\mu\nu} = \sum_i c_{\mu i} n_i c_{i \nu} \text{ where } c_{i \nu} = c_{\nu i}^\mathrm{T}$
    dm = np.dot(mo_coeffs * mo_occs, mo_coeffs.T)

    # Calculate the number of electrons.
    # NB: Orbitals are not necessarily orthogonal so need overlap
    $\displaystyle N_e = \sum_{\mu}\sum_\nu  \Gamma_{\mu\nu } S_{\mu\nu} = \mathrm{Tr}\; (\Gamma^\mathrm{T} S)$
    nelec = np.trace(dm @ mol.intor('int1e_ovlp'))

    # Get atomic orbitals on grid
    if mol.cart is True:
        eval_name = 'GTOval_cart'
    else:
        eval_name = 'GTOval_sph'

    print(f'Evaluating using {eval_name} AOs on grid')
    ao_values = mol.eval_gto(eval_name, coords)
    rho_grid = np.einsum('pi,ij,pj->p', ao_values, dm, ao_values)

    return rho_grid, nelec
