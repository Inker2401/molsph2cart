import numpy as np
import numpy.typing as npt
from pyscf.gto import mole

__all__ = ['get_nsubsh', 'get_sort_indx',
           'molden_sph_order', 'pyscf_sph_order',
           'molden_cart_order', 'pyscf_cart_order', 'gamess_cart_order']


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


def get_sort_indx(arr1: npt.NDArray[np.float64], arr2: npt.NDArray[np.float64]) -> npt.NDArray[np.int64]:
    """Sort the entries of arr according to order of entries in arr2."""
    sort_map = {v: i for i, v in enumerate(arr2)}
    indices = np.array([sort_map[a] for a in arr1], dtype=np.int64)
    return indices


# Define basis set orderings
_LMAX = 3
molden_sph_order = {
    0: ['S'],
    1: ['p+1', 'p-1', 'p+0'],  # px, py, pz
    2: ['d+0', 'd+1', 'd-1', 'd+2', 'd-2'],  # dz^2, dxz, dyz, d(x^2-y^2), dxy
    # fz^3, fxz^2, fyz^2, fz(x^2-y^2), fxyz, fx(x^2-3y^2), fy(3x^3-y^2)
    3: ['f+0', 'f+1', 'f-1', 'f+2', 'f-2', 'f+3', 'f-3'],
    4: ['g+0', 'g+1', 'g-1', 'g+2', 'g-2', 'g+3', 'g-3', 'g+4', 'g-4']
}

pyscf_sph_order = {
    0: ['S'],
    1: ['p+1', 'p-1', 'p+0'],  # px, py, pz
    2: ['d-2', 'd-1', 'd+0', 'd+1', 'd+2'],  # dxy, dyz, dz^2, dxz, d(x^2-y^2)
    # fy(3x^2-y^2), fxyz, fyz^2, fz^3, fxz^2, fz(x^2-y^2), fx(x^2-3y^2)
    3: ['f-3', 'f-2', 'f-1', 'f+0', 'f+1', 'f+2', 'f+3'],
    4: ['g-4', 'g-3', 'g-2', 'g-1', 'g+0', 'g+1', 'g+2', 'g+3', 'g+4']
}

molden_cart_order = {
    0: ['S'],
    1: ['x', 'y', 'z'],
    2: ['xx', 'yy', 'zz', 'xy', 'xz', 'yz'],
    3: ['xxx', 'yyy', 'zzz', 'xyy', 'xxy', 'xxz', 'xzz', 'yzz', 'yyz', 'xyz'],
    4: ['xxxx', 'yyyy', 'zzzz',
        'xxxy', 'xxxz', 'xyyy', 'yyyz',
        'xzzz', 'yzzz', 'xxyy', 'xxzz',
        'yyzz', 'xxyz', 'xyyz', 'xyzz']
}

gamess_cart_order = {
    0: ['S'],
    1: ['x', 'y', 'z'],
    2: ['xx', 'yy', 'zz', 'xy', 'xz', 'yz'],
    3: ['xxx', 'yyy', 'zzz', 'xxy', 'xxz', 'xyy', 'yyz', 'xzz', 'yzz', 'xyz']
}

pyscf_cart_order = {0: [], 1: [], 2: [], 3: [], 4: []}
for l in range(_LMAX+1):
    basis = []
    for lx in reversed(range(l + 1)):
        for ly in reversed(range(l + 1 - lx)):
            lz = l - lx - ly
            lbl = 'x' * lx + 'y' * ly + 'z' * lz
            basis.append(lbl)
    pyscf_cart_order[l] = np.array(basis)
# NOTE: Above script for PySCF orbitals omits 1 for s shell
pyscf_cart_order[0] = np.array(['S'])

for l in range(1, _LMAX+1):
    assert len(molden_sph_order[l]) == get_nsubsh(l, is_sph=True)
    assert len(pyscf_sph_order[l]) == get_nsubsh(l, is_sph=True)
    assert len(molden_cart_order[l]) == get_nsubsh(l, is_sph=False)
    assert len(gamess_cart_order[l]) == get_nsubsh(l, is_sph=False)

    molden_sph_order[l] = np.array(molden_sph_order[l])
    pyscf_sph_order[l] = np.array(pyscf_sph_order[l])
    molden_cart_order[l] = np.array(molden_cart_order[l])
    gamess_cart_order[l] = np.array(gamess_cart_order[l])
