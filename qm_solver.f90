!-----------------------------------------------------------------------
!Module: qm_solver
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This module solves the Schrodinger Equation for the Infinite Well,
!! Harmonic Oscillator and Woods-Saxon Potentials. 
!! The first three energy states and their corresponding normalized 
!! wave functions are returned in arrays energies and wave_functions.
!! The module contains the subroutines needed to compute the energies and
!! wave functions analytically and numerically, as well as normalizing the 
!! wave function. 
!!----------------------------------------------------------------------
!! Included subroutines:
!!
!! 
!! sample_box
!! solve_infinite_well
!! first_three
!! analytic_infinte_well
!! solve_harmonic_oscillator
!! analytic_harmonic_oscillator
!! solve_woods_saxon
!! normalize
!!----------------------------------------------------------------------
module qm_solver
use types
use hamiltonian, only : KE_Hamiltonian, HO_diagonals, WS_diagonals
use eigen_solver, only : solve_eigs, solve_energies
implicit none

private
public solve_infinite_well, sample_box, analytic_infinite_well, solve_harmonic_oscillator, &
    analytic_harmonic_oscillator, solve_woods_saxon, woods_saxon_radius

REAL(dp) :: hbar, mass, a, V0
parameter ( hbar = 197.3 , mass  = 939., a = 0.2, V0 = 50.)

contains

!-----------------------------------------------------------------------
!! Subroutine: sample_box
!-----------------------------------------------------------------------
!! by: Malida Hecht
!!
!! This subroutine creates a discretized box from -L to L, and stores the 
!! discretized x-values in an array.
!!The subroutine also passes dx for use in other subroutines.
!!----------------------------------------------------------------------
!! Input:
!!
!! length       real        Length L of box of length 2L, specified by user
!! n_points     integer     Number of discretized points to divide box length
!-----------------------------------------------------------------------
!! Output:
!! x_vector    array        Array of size n_points containing x-values of the box
!! dx          real         Step size/ interval size
!-----------------------------------------------------------------------
subroutine sample_box(length, n_points, dx, x_vector)

    implicit none 

    REAL(dp),   INTENT(IN)    :: length
    INTEGER,    INTENT(IN)    :: n_points
    REAL(dp),   INTENT(OUT) , ALLOCATABLE  :: x_vector(:)
    INTEGER :: i
    REAL(dp), INTENT(OUT):: dx

    ! Allocate array
    IF (allocated(x_vector)) THEN
        deallocate(x_vector)
        allocate(x_vector(1:n_points))
    ELSE
        allocate(x_vector(1:n_points))
    END IF

    ! construct step size dx
    dx = (2 * length) / (n_points - 1)

    !construct x-vector
    do i = 1, n_points
        x_vector(i) = -length + dx * (i - 1)
    end do
    

end subroutine sample_box

!-----------------------------------------------------------------------
!! Subroutine: solve_infinite_well
!-----------------------------------------------------------------------
!! by: Malida Hecht
!!
!! This subroutine solves the infinite well, and returns the first three
!! energy eigenstates and their corresponding normalized  wave functions.
!! V(x) = 0.
!!----------------------------------------------------------------------
!! Input:
!! n_points     integer     number of  energy state
!! length       real        length of box
!! dx           real        step size for x_vector
!-----------------------------------------------------------------------
!! Output:
!! wave_functions     array  2D array of normalized wave functions
!! energies           array 1D array of first three energy levels
!-----------------------------------------------------------------------
subroutine solve_infinite_well(n_points, length, dx, energies,  wave_functions)

    implicit none

    INTEGER, INTENT(IN) :: n_points
    REAL(dp), INTENT(IN) :: length, dx
    REAL(dp), INTENT(OUT):: energies(:)
    REAL(dp), INTENT(OUT), allocatable:: wave_functions(:,:)
    REAL(dp), allocatable:: diagonal(:), off_diagonal(:), full_energies(:), wf(:,:)


    ! Allocate Arrays 
    IF (ALLOCATED(diagonal)) THEN
        DEALLOCATE(diagonal); ALLOCATE(diagonal(1:n_points))
    ELSE   
        ALLOCATE(diagonal(1:n_points))
    END IF

    IF (ALLOCATED(off_diagonal)) THEN
        DEALLOCATE(off_diagonal); ALLOCATE(off_diagonal(1:n_points - 1))
    ELSE   
        ALLOCATE(off_diagonal(1:n_points - 1))
    END IF

    IF (ALLOCATED(full_energies)) THEN
        DEALLOCATE(full_energies);    ALLOCATE(full_energies(1:n_points))
    ELSE   
        ALLOCATE(full_energies(1:n_points))
    END IF

    IF (ALLOCATED(wf)) THEN
        DEALLOCATE(wf); ALLOCATE(wf(1:n_points,1:n_points))
    ELSE   
        ALLOCATE(wf(1:n_points,1:n_points))
    END IF

    ALLOCATE(wave_functions(1:n_points,1:3))
    
    ! Construct Hamiltonian
    CALL KE_Hamiltonian(dx, diagonal, off_diagonal)

    ! Solve Eigenvalue Problem
    CALL solve_eigs(diagonal, off_diagonal, full_energies, wf)

    ! Get First Three Energies and Corresponding Wave Functions
    CALL first_three(energies, full_energies, wf, wave_functions)


    ! Normalize Wave Functions
    CALL normalize(wave_functions,dx, n_points)



end subroutine solve_infinite_well



!-----------------------------------------------------------------------
!! Subroutine: first_three
!-----------------------------------------------------------------------
!! by: Malida Hecht
!!
!! This subroutine stores only the first three energy states and their
!! corresponding wave functions
!!----------------------------------------------------------------------
!! Input:
!! wf                   array       NxN array containing wave functions
!! full energies        array       1xN array containing eigen energies
!-----------------------------------------------------------------------
!! Output:
!! energies             array       1x3 array containing first three energy states
!! wave_functions       array       Nx3 array containing first three wave functions
!!                                   of assosciated eigenstates
!-----------------------------------------------------------------------
subroutine first_three(energies, full_energies, wf, wave_functions)

    IMPLICIT NONE 
    REAL(dp), INTENT(IN) :: full_energies(:), wf(:,:)
    REAL(dp), INTENT(OUT) :: energies(:), wave_functions(:,:)
    INTEGER :: i 

    DO i = 1,3

        energies(i) = full_energies(i)
        wave_functions(:,i) = wf(:,i)
    
    END DO

end subroutine first_three

!-----------------------------------------------------------------------
!! Subroutine: analytic_infinite_well
!-----------------------------------------------------------------------
!! by: Malida Hecht
!!
!! This subroutine solves the three lowest energies for the particle in
!! the box analytically:
!! E_i  = (i^2 hbar^2 pi^2)  / (8 m L^2)  
!! where i = {1,2,3}
!!----------------------------------------------------------------------
!! Input:
!! length       real        length of box
!! n_energies   integer     number of points
!-----------------------------------------------------------------------
!! Output:
!! analytic_energies    array   1x3 array of first three analytic energies
!!                              for the infinite well
!-----------------------------------------------------------------------
subroutine analytic_infinite_well(length, n_energies, analytic_energies)
    implicit none
    REAL(dp), INTENT(IN) :: length
    INTEGER, INTENT(IN) :: n_energies
    REAL(dp), INTENT(OUT) ::analytic_energies(:)
    INTEGER :: i

    DO i = 1, n_energies

        analytic_energies(i) = ( i**2._dp * hbar**2._dp * pi**2._dp ) / ( 8._dp * mass * length**2._dp)
        
    END DO
    

end subroutine analytic_infinite_well

!-----------------------------------------------------------------------
!! Subroutine: solve_harmonic_oscillator
!-----------------------------------------------------------------------
!! by: Malida Hecht
!!
!! This subroutine solves the schrodinger equation for the harmonic
!! oscillator  and returns the first three eigen energies and their
!! associated normalized wave functions.
!!----------------------------------------------------------------------
!! Input:
!! n_points     integer     number of  energy state
!! x_vector     array       array containing x-values
!! dx           real        step size for x_vector
!-----------------------------------------------------------------------
!! Output:
!! wave_functions     array     2D array of normalized wave functions
!! energies           array     1D array of first three energy levels
!-----------------------------------------------------------------------
subroutine solve_harmonic_oscillator(n_points, dx, x_vector, energies,  wave_functions)
    implicit none

    INTEGER, INTENT(IN) :: n_points
    REAL(dp), INTENT(IN) ::  x_vector(:), dx
    REAL(dp), INTENT(OUT):: energies(:)
    REAL(dp), INTENT(OUT), ALLOCATABLE :: wave_functions(:,:) 
    REAL(dp), allocatable:: diagonal(:), off_diagonal(:), lambdas(:), PE_diag(:), full_energies(:), wf(:,:)

    ! Check Allocation Statuses

    ! Allocate Diagonal Array
    IF (ALLOCATED(diagonal)) THEN
        DEALLOCATE(diagonal); ALLOCATE(diagonal(1:n_points))
    ELSE   
        ALLOCATE(diagonal(1:n_points))
    END IF
    ! Allocate off-diagonal array
    IF (ALLOCATED(off_diagonal)) THEN
        DEALLOCATE(off_diagonal); ALLOCATE(off_diagonal(1:n_points - 1))
    ELSE   
        ALLOCATE(off_diagonal(1:n_points - 1))
    END IF

    ! Allocate Energy Array
    IF (ALLOCATED(full_energies)) THEN  
        DEALLOCATE(full_energies); ALLOCATE(full_energies(1:n_points))
    ELSE   
        ALLOCATE(full_energies(1:n_points))
    END IF

    ! Allocate Potential Energy Array
     IF (ALLOCATED(PE_diag)) THEN
        DEALLOCATE(PE_diag); ALLOCATE(PE_diag(1:n_points))
    ELSE   
        ALLOCATE(PE_diag(1:n_points))
    END IF

    ! Allocate wf array
    IF (ALLOCATED(wf)) THEN
        DEALLOCATE(wf); ALLOCATE(wf(1:n_points,1:n_points))
    ELSE   
        ALLOCATE(wf(1:n_points,1:n_points))
    END IF

    !allocate wave functions array
    ALLOCATE(wave_functions(1:n_points,1:3))

    ! Construct Kinetic Energy
    CALL KE_Hamiltonian( dx, diagonal, off_diagonal)

    ! Calculate Potential energy contribution
    CALL HO_diagonals(x_vector, n_points, PE_diag)

    ! Construct full hamiltonian (PE + KE) diagonal array

    IF (size(diagonal)== size(PE_diag)) THEN !check that diagonal arrays are same dimension
        diagonal = diagonal + PE_diag ! Construct full hamiltonian
    ELSE
        PRINT *,  'ERROR: Diagonal arrays are not same size!'
        STOP 
    END IF
   

    CALL solve_eigs(diagonal, off_diagonal, full_energies, wf)

    ! store only first three energies and associated wave functions
    CALL first_three(energies, full_energies, wf, wave_functions)

    ! Noramlize wave function
    CALL normalize(wave_functions,dx, n_points)

    

end subroutine solve_harmonic_oscillator

!-----------------------------------------------------------------------
!! Subroutine: analytic_harmonic_oscillator
!-----------------------------------------------------------------------
!! by: Malida Hecht
!!
!! Computes the first three energy levels for the Harmonic Oscillator given
!! bby E_i = (i - 1/2) hbar^2 / m
!!----------------------------------------------------------------------
!! Input:
!! n_energies       integer         number of energy states for array (3)
!-----------------------------------------------------------------------
!! Output:
!! analytic_energies    array       1x3 array containing three lowest analytical
!!                                  eigen energies for the harmonic oscillator
!-----------------------------------------------------------------------
subroutine analytic_harmonic_oscillator( n_energies, analytic_energies)
    implicit none
    
    INTEGER, INTENT(IN) :: n_energies
    REAL(dp), INTENT(OUT) ::analytic_energies(:)
    INTEGER :: i

   
    DO i = 1, n_energies

        analytic_energies(i) = ( i - 0.5_dp) * hbar**2._dp / mass
        
    END DO


end subroutine analytic_harmonic_oscillator

!-----------------------------------------------------------------------
!! Subroutine: solve_woods_saxon
!-----------------------------------------------------------------------
!! by: Malida Hecht
!!
!! This subroutine solves the Schrodinger Equation for the Woods-Saxon potential.
!!
!! The subroutine the first three energies and their associated PROBABILITY
!! DENSITIES (normalized to 1).
!!
!!
!!----------------------------------------------------------------------
!! Input:
!! n_points     integer     number of  energy state
!! x_vector     array       array containing discretized x-values
!! dx           real        step size for x_vector
!! radius       real        radius for woods-saxon potential; defined by user
!-----------------------------------------------------------------------
!! Output:
!! wave_functions     array     2D array of normalized wave functions
!! energies           array     1D array of first three energy levels
!-----------------------------------------------------------------------
subroutine solve_woods_saxon(n_points, radius, dx, x_vector, energies, wave_functions)
    implicit none


    INTEGER, INTENT(IN) :: n_points
    REAL(dp), INTENT(IN) :: x_vector(:), radius,dx
    REAL(dp), INTENT(OUT):: energies(:)
    REAL(dp), INTENT(OUT), ALLOCATABLE :: wave_functions(:,:) 
    REAL(dp), allocatable:: diagonal(:), off_diagonal(:), lambdas(:), PE_diag(:), full_energies(:), wf(:,:)


    ! Check Allocation Statuses
    

    ! Diagonal Array for Hamiltonian
    IF (ALLOCATED(diagonal)) THEN
        DEALLOCATE(diagonal)
        ALLOCATE(diagonal(1:n_points))
    ELSE   
        ALLOCATE(diagonal(1:n_points))
    END IF

    ! Off Diagonal Array for Hamiltonian
    IF (ALLOCATED(off_diagonal)) THEN
        DEALLOCATE(off_diagonal); ALLOCATE(off_diagonal(1:n_points - 1))
    ELSE   
        ALLOCATE(off_diagonal(1:n_points - 1))
    END IF

    ! Dummy array for DSTEV subroutine, gives all N eigevnvalues
    IF (ALLOCATED(full_energies)) THEN  
        DEALLOCATE(full_energies);  ALLOCATE(full_energies(1:n_points))
    ELSE   
        ALLOCATE(full_energies(1:n_points))
    END IF

    ! Dummy array to construct potential energy contribution to diagonal
    ! for Hamiltonian

    IF (ALLOCATED(PE_diag)) THEN
        DEALLOCATE(PE_diag);  ALLOCATE(PE_diag(1:n_points))
    ELSE   
        ALLOCATE(PE_diag(1:n_points))
    END IF

    ! N x N Dummy array for DSTEV that holds all wavefunctions (eigenvectors) 
    
    IF (ALLOCATED(wf)) THEN
        DEALLOCATE(wf); ALLOCATE(wf(1:n_points,1:n_points))
    ELSE   
        ALLOCATE(wf(1:n_points,1:n_points))
    END IF

    ! N x 3 Array of First Three Wave Functions
    ALLOCATE(wave_functions(1:n_points,1:3))

    ! Construct Kinetic Energy
    CALL KE_Hamiltonian( dx, diagonal, off_diagonal)

    ! Construct diagonal array for potential energy contribution to hamiltonian
    CALL WS_diagonals(x_vector,  n_points, PE_diag,radius)

    IF (size(diagonal) == size(PE_diag)) THEN !check that diagonal arrays are same dimension
        diagonal = diagonal + PE_diag ! Construct full hamiltonian
    ELSE
        PRINT *,  'ERROR: Diagonal arrays are not same size!'
        STOP 
    END IF
   

    CALL solve_eigs(diagonal, off_diagonal, full_energies, wf)

    ! Store only first three eenrgy levels and associated wavefunctions

    CALL first_three(energies, full_energies,wf, wave_functions)

    ! Normalize wave functions 
    CALL normalize(wave_functions,dx, n_points)

end subroutine solve_woods_saxon

!-----------------------------------------------------------------------
!! Subroutine: woods_saxon_radius
!-----------------------------------------------------------------------
!! by: Malida Hecht
!!
!! This subroutine solves the schrodinger equation for the Woods-Saxon
!! potential and only returns the first three energies
!!----------------------------------------------------------------------
!! Input:
!! dx           real        step size
!! x_vector     array       vector containing x-values
!! radius       real        radius for woods-saxon potential
!! n_points     integer     number of points (size of array. energy evals)
!-----------------------------------------------------------------------
!! Output:
!! energies     array       array containing first three eigenstates of
!!                          Woods-Saxon potential
!-----------------------------------------------------------------------

subroutine woods_saxon_radius(n_points,x_vector,dx,radius,energies)
    REAL(dp), INTENT(IN) ::  dx, x_vector(:), radius
    INTEGER, INTENT(IN):: n_points
    REAL(dp), INTENT(OUT) :: energies(:)
    REAL(dp), allocatable:: diagonal(:), off_diagonal(:), lambdas(:), PE_diag(:), full_energies(:)
    INTEGER :: i

    ! Check Allocation Statuses

    ! Diagonal Array for Hamiltonian
    IF (ALLOCATED(diagonal)) THEN
        DEALLOCATE(diagonal); ALLOCATE(diagonal(1:n_points))
    ELSE   
        ALLOCATE(diagonal(1:n_points))
    END IF

    ! Off Diagonal Array for Hamiltonian
    IF (ALLOCATED(off_diagonal)) THEN
        DEALLOCATE(off_diagonal);  ALLOCATE(off_diagonal(1:n_points - 1))
    ELSE   
        ALLOCATE(off_diagonal(1:n_points - 1))
    END IF

    ! Dummy array for DSTEV subroutine, gives all N eigevnvalues
    IF (ALLOCATED(full_energies)) THEN  
        DEALLOCATE(full_energies);   ALLOCATE(full_energies(1:n_points))
    ELSE   
        ALLOCATE(full_energies(1:n_points))
    END IF

    ! Dummy array to construct potential energy contribution to diagonal
    ! for Hamiltonian

    IF (ALLOCATED(PE_diag)) THEN
        DEALLOCATE(PE_diag);  ALLOCATE(PE_diag(1:n_points))
    ELSE   
        ALLOCATE(PE_diag(1:n_points))
    END IF


     ! Construct Kinetic Energy
    CALL KE_Hamiltonian( dx, diagonal, off_diagonal)

    ! Construct diagonal array for potential energy contribution to hamiltonian
    CALL WS_diagonals(x_vector,  n_points, PE_diag, radius)

    IF (size(diagonal)== size(PE_diag)) THEN !check that diagonal arrays are same dimension
        diagonal = diagonal + PE_diag ! Construct full hamiltonian
    ELSE
        PRINT *,  'ERROR: Diagonal arrays are not same size!'
        STOP 
    END IF
  

    CALL solve_energies(diagonal, off_diagonal, full_energies)

    do i  = 1,3 
         energies(i) = full_energies(i)
    end do
        


end subroutine woods_saxon_radius
!-----------------------------------------------------------------------
!! Subroutine: normalize
!-----------------------------------------------------------------------
!! by:
!!
!! This subroutine renormalizes the wavefunction such that
!! int(psi^2 dx) = 1, in discretized form, this is SUM( Psi*Psi*dx) = 1
!! The subroutine returns the normalized wave function 
!!----------------------------------------------------------------------
!! Input:
!! wave_functions   array       unnormalized wave functions
!! dx               real        step size
!! n_points         integer     number of evaluations/ bin size
!-----------------------------------------------------------------------
!! Output:
!! wave_functions      array    normalized wavefunctions
!-----------------------------------------------------------------------
subroutine normalize(wave_functions,dx, n_points)
    implicit none
    INTEGER, INTENT(IN) :: n_points
    REAL(dp), INTENT(IN) :: dx
    REAL(dp), INTENT(INOUT) :: wave_functions(:,:)
    REAL(dp) :: A ,s
    REAL(dp) , allocatable :: wavefunctions(:)
    INTEGER :: i , j


    if (allocated(wavefunctions)) then 
        deallocate(wavefunctions)
        allocate(wavefunctions(1:n_points))
    else
        allocate(wavefunctions(1:n_points))
    end if

    DO i = 1, 3

        DO j = 1, n_points

            wavefunctions(j) =  wave_functions(j,i) **2._dp

        END DO

        s = SUM(wavefunctions*dx)

        A =SQRT(1._dp / s)

        DO j = 1, n_points

            wave_functions(j,i) =A* wave_functions(j,i) 

        END DO
    END DO


end subroutine normalize

end module qm_solver