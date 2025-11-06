from collections import defaultdict
from typing import Tuple
import numpy as np
import numpy.typing as npt
from pyscf.gto import mole

# __all__ == ['get_nsubsh', 'read_hippo_header', 'read_hippo']

LLABELS = ('s', 'p', 'd', 'f', 'g', 'h')


def get_shell_per_atom(mol_in: mole.Mole):
    """Get number of primitives in each atom for each angular momentum l."""
    nshells_per_atom = defaultdict(lambda: defaultdict(int))
    maxl = 0
    for b in mol_in._bas:
        iatom, l = b[0], b[1]
        maxl = max(maxl, l)
        nshells_per_atom[iatom][l] += 1
    return nshells_per_atom, maxl


def write_mol_info(mol_in: mole.Mole):
    """Write information to STDOUT about molecular data"""
    print('Number of atoms:' + ' '*14 + f'{mol_in.natm:5n}')
    print(' '*22 + 'Atomic Contents(AU)')
    print('iatom  species  '+' '*18+'position')
    pos = mol_in.atom_coords()
    for iatom in range(mol_in.natm):
        sp = mol_in.atom_symbol(iatom)
        x, y, z = pos[iatom]
        print(f'{iatom+1:>5n}     {sp:>3s}',
              (3*'{:14.8f}').format(x, y, z))
    print(' ')

    nshells_per_atom, maxl = get_shell_per_atom(mol_in)

    # Print number of shells/primitives in pretty format
    print(' '*22 + 'Number of Shells')
    header = f"{'iatom':5}  {'species':7}".ljust(29)
    print(header, end=' ')
    for l in LLABELS[:maxl+1]:
        print(f"{l:>5}", end=' ')
    print(' ')

    for iatom in range(mol_in.natm):
        atom_sh = nshells_per_atom[iatom]
        sp = mol_in.atom_symbol(iatom)
        line = f'{iatom+1:5d}{" "*5}{sp:2}'.ljust(29)
        print(line, end=' ')
        for l in atom_sh:
            print(f'{nshells_per_atom[l][iatom]:5d}', end=' ')
        print(' ')
    print(f'Number of basis functions: {mol_in.nao:5n}')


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


def _extract_header(header: list[str],
                    blockname: str,
                    endblock: str = '') -> list[str]:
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


def read_hippo_header(hippofile: str,
                      is_cart: bool = True) -> Tuple[mole.Mole,
                                                     int, int, int,
                                                     npt.NDArray[np.int64]
                                                     ]:
    """Parse the header of a hippo input file.

    This file format is also used in pre-processing runs to generate the overlap.

    Parameters
    ----------
    hippofile: str
        file to read
    is_cart: bool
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


def read_hippo(hippofile: str,
               is_cart: bool = True) -> Tuple[mole.Mole,
                                              npt.NDArray[np.float64],
                                              npt.NDArray[np.float64],
                                              npt.NDArray[np.float64]]:
    """Read data from hippo input file.

    Parameters
    ----------
    hippofile: str
        file to read.
    is_cart: bool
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
