# SOLUTION TO ONE-DIMENSIONAL SCHRODINGER EQUATION

 This program solves the one dimensional Schrodinger Equation for different potentials.
 The program solves for the infintie square well, harmonic oscillator, and Woods-saxon
 potentials. 
 The program computes and compares the numerical and analytical energies of the first
 three energy levels for the inifinite square well and the harmonic oscillator.
 The associated wave functions are also computed and the program returns their
 normalized wave functions. The probability densities for the first three energy states
 are written in files : `infinite_well_wf.dat`, `harmonic_oscillator_wf.dat`, `woods_saxon_wf.dat`
 The program also computes the first three energy states as a function of radius from 2 fm
 to 10 fm for the Woods-Saxon potential, which are then written into the file `woods_saxon_ener.dat`.

 ## Included Parameters
 |Type | Value | Unit|
 |-----|-------|-----|
| mass|  939| MeV|
|hbar| 197.3| Mev fm|
|rmin|2| fm|
|rmax|10|fm|
|V0| 50|MeV|
|a|0.2|fm|

## User Inputs

The user provides inputs for the following:
1. Length: describes half length of the box
2. Number of points: number of evaluations, used for discretizing box
3. Radius: radius for Woods-Saxon potential

## File Descriptions
- `main.f90`: calls subroutines to solve schrodinger equaiton for the infinite well, harmonic oscillator and woods-saxon potentials, normalized probability densities are written to files
- `read_write.f90`: contains subroutines to take user input for solving schrodinger equation, write probability densities to files, compute energies as a function of radius for woods saxon and write them to file, contains subroutine to print numerical and analytical energies
- `qm_solver.f90`: contains subroutines to solve the infinite well, harmonic oscillator and woods-saxon potentials
- `eigen_solver.f90`: contains subroutines to solve the eigenvalue problem and return eigenvalues and eigenvectors
- `hamiltonian.f90`: contains subroutines to construct hamiltonians for infinite well, harmonic oscillator, and woods-saxon potentials
- `plots.ipynb` : file that takes results from `infinite_well_wf.dat`, `harmonic_oscillator_wf.dat`, `woods_saxon_wf.dat`, and `woods_saxon_ener.dat` and plots the energy states as a function of position for each energy state
- `types.f90` : file declares and defines variable types
- `makefile` : code to compile all fortran files

## Running the Code

To compile, type in terminal:

`$ make`

The code will then compile and create the program 'woods_saxon'.

To run the program, type in terminal: `$ ./woods_saxon`

The program will then write the probability densities in `infinite_well_wf.dat`, `harmonic_oscillator_wf.dat`,
and `woods_saxon_wf.dat`

The program will also write the three energies for the woods-saxon potential as a function of radius in `woods_saxon_ener.dat`

To view the plots, open 'plots.ipynb' and select `Run All`. Note: you may need to chose compiler for python.

To clear output files, type in terminal:

`$ make clean`