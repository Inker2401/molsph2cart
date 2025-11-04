# molden2hippo

This program reads the molecular orbitals in spherical Gaussian-type orbitals (GTOs)
from a (Molden)[https://www.theochem.ru.nl/molden/molden_format.html] file
and converts them to Cartesian GTOs with GAMESS ordering of basis functions
for use in hippo.

**NOTE** Spin-polarised (unrestricted) calculations and contracted basis sets are not currently supported!

## Pre-Requisites
This program makes use of the (Molkit)[https://gitlab.com/jxzou/mokit/-/tree/master] program
to perform the transformations and write the molecular orbitals.
For further details, consult the (documentation)[https://doc.mokit.xyz/chap2_install.html]

Note that following Python requirements
* Python < 3.10.0
* Numpy < 1.26.0
* (PySCF)[https://pyscf.org/user/install.html].

## Usage


```molden2hippo.py <moldenfile>```

This will produce a file `<moldenfile>.hippo` with a similar format to the Molden file
with but with basis functions ordered as expected for GAMESS.
This file can then be read into hippo.

For systems with $\ell\geq 0$, run

```molsph2cart -pp <moldenfile>```

This will produce `<moldenfile>.pp` which you should then pass as the argument to `molden2hippo.py`.
