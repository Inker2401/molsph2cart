# molsph2cart

This program reads a (Molden)[https://www.theochem.ru.nl/molden/molden_format.html]
where the molecular orbitals are expressed using the spherical representation
of Gaussian-type orbitals (GTOs) and then performs a conversion to get them
in a Cartesian representation or Cartesian GTOs.

## Installiaton
### Pre-Requisites
To compile this program, you must have:
* a Fortran-2008 compliant compiler. The program supports `gfortran` out of the box.
* an implementation of `Make`. Compilation tested with GNU Make 4.4.1,
* optional but recommended: an implementation of LAPACK (for instance, openBLAS).

In addition, to make use of the Python script `molden2grid.py` and `write_overlap.py`, you must
install (PySCF)[https://pyscf.org/user/install.html].

### Compilation
If you are using `gfortran`, simply running `make` will compile the program.
You may wish to set `BUILDL:=fast` to enable compiler optimisations for faster
execution, but it is not strictly necessary.
More detailed instructions are given below (see if you are using a different Fortran compiler)

1. First, set the `F90` to the name of your compiler executable.
2. Optional: Set the `LINALG` library you are going to use.

   If `LINALG:=none` is specified, then the analytic forms of the transformation matrices along with the Fortran intrinsic `MATMUL` will be used instead of the `dgemm` from LAPACK.

3. If using a different compiler from `gfortran`, you will need to adjust or remove some compilation flags from `FFLAGS_FAST` and `FFLAGS_DEBUG` depending on the value of `BUILD`.

4. From the root of the project directory, execute

```
    make
```


## Usage
First, you will need to get the diagonals of the overlap matrix for un-normalised Cartesian GTOs in your system and put them in a file `<moldenfile>.norm`
where `<moldenfile>` is a Molden file containing molecular orbitals in a spherical GTO basis to be transformed.

**IMPORTANT: The order of basis functions in `<moldenfile>.norm` must be the same as PySCF!**

A script to do this via PySCF is available via

```
write_overlap.py <moldenfile>
```


The main utility is `molsph2cart` and executed via

```
molsph2cart <moldenfile>
```

An explanation of the Molden file format is provided
(here)[https://www.theochem.ru.nl/molden/molden_format.html].

Upon successful execution, 4 output files will have been produced:

1. Molden file with Cartesian GTOs `<moldenfile>.cart`

2. Hippo format `<moldenfile>.hippo` - this will write the molecular orbitals with GAMESS ordering of atomic orbital GTOs for use with the HIPPO code.

3. PySCF format `<moldenfile>.pyscf` - identical format to `<moldenfile>.hippo` but the atomic orbitals are ordered per the conventions in PySCF as detailed [here](https://pyscf.org/user/gto.html#ordering-of-basis-functions)

4. Optional: GAMESS-like output of orbitals `<moldenfile>.gamess` - this will contain an output of molecular orbitals similar to the natural orbitals in the GAMESS code.
   To enable production of this file, set `debug_gamess` in `src/molsph2cart.f90` to `.true.` and recompile.

### Density on a Grid
The molecular orbitals are represented by the coefficients of each GTO basis function in a LCAO expansion.

However, the density can be obtained on a grid using the included
`molden2grid.py` script.

### Full Normalised Overlap
The full overlap for normalised Cartesian GTOs can be written by using by invoking the `write_overlap.py` with `--write-full`.

```
write_overlap.py --write-full <moldenfile>
```

## Unsupported Features
* Note that currently only uncontracted basis sets are supported, as contracted basis sets are not presently implemented.
  You can verify the basis set is contracted by verifying all coefficients after the exponent are equal to 1.

* Spin-polarised (open-shell/unrestricted) calculations are not currently implemented.

## Licence
Copyright (C) 2025 V Ravindran

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
