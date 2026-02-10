!-----------------------------------------------------------------------------
!! Program: schrodinger_solution
!! By: Malida Hecht
!!
!! This program solves the one dimensional Schrodinger Equation for different potentials.
!! The program solves for the infintie square well, harmonic oscillator, and Woods-saxon
!! potentials. 
!! The program computes and compares the numerical and analytical energies of the first
!! three energy levels for the inifinite square well and the harmonic oscillator.
!! The associated wave functions are also computed and the program returns their
!! normalized wave functions. The probability densities for the first three energy states
!! are written in a file.
!! The program also computes the first three energy states as a function of radius from 2 fm
!! to 10 fm for the Woods-Saxon potential.
!-----------------------------------------------------------------------------
program schrodinger_solution 

use types
use read_write, only : read_input, write_probability_density, print_energies, write_woods_saxon_energies
use qm_solver, only: sample_box, solve_infinite_well, analytic_infinite_well, solve_harmonic_oscillator,&
    analytic_harmonic_oscillator, solve_woods_saxon
implicit none

integer :: n_points
real(dp) :: length, radius, dx

integer, parameter :: n_energies = 3
real(dp) :: energies(1:n_energies), analytic_energies(1:n_energies)
real(dp), allocatable :: wave_functions(:,:)
real(dp), allocatable :: x_vector(:)
real(dp), parameter :: r_min = 2._dp, r_max = 10._dp

call read_input(n_points, length, radius)

! Discretize box

call sample_box(length, n_points, dx,  x_vector)

! Solving particle in a box
call solve_infinite_well(n_points, length,dx, energies, wave_functions)
call analytic_infinite_well(length, n_energies, analytic_energies)
call print_energies('Infinite Well', energies, analytic_energies,n_energies)
call write_probability_density('infinite_well_wf.dat', x_vector, wave_functions)

! Solving harmonic oscillator
call solve_harmonic_oscillator(n_points, dx, x_vector,  energies,  wave_functions)
call analytic_harmonic_oscillator(n_energies, analytic_energies)
call print_energies('Harmonic oscillator', energies, analytic_energies, n_energies)
call write_probability_density('harmonic_oscillator_wf.dat', x_vector, wave_functions)

! Solving Woods Saxon
call solve_woods_saxon(n_points, radius,dx, x_vector, energies, wave_functions)
call write_probability_density('woods_saxon_wf.dat', x_vector, wave_functions)

! Woods Saxon Energies as a function of radius
call write_woods_saxon_energies('woods_saxon_ener.dat', n_points, r_min, r_max,dx,x_vector)

end program schrodinger_solution