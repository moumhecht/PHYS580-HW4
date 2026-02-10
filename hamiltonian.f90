!-----------------------------------------------------------------------
!Module: hamiltonian
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This module contains the subroutines needed 
!!----------------------------------------------------------------------
!! Included subroutines:
!!
!! KE_hamiltonian
!! HO_diagonals
!! WS_diagonals
!!----------------------------------------------------------------------
!! Included Functions:
!!
!! Harmonic_Oscillator
!! Woods_Saxon
!!----------------------------------------------------------------------
module hamiltonian
use types
implicit none

! This is a good place to define subroutines and functions to calculate 
! the different contributions to the hamiltonian; the diagonal and 
! off-diagonal elements of the kinetic energy, and the diagonal elements
! for the different potentials

! Since more than one subroutine in this module will use the value for
! hbar and mass, it would be a good idea to define them here as 
! parameters
REAL(dp) :: hbar, mass, a, V0
parameter ( hbar = 197.3 , mass  = 939., a = 0.2, V0 = 50.)

private
public KE_Hamiltonian, HO_diagonals, WS_diagonals
contains

!------------------------------------------------------------------------
!Subroutine: KE_Hamiltonian
!------------------------------------------------------------------------
! BY: MALIDA HECHT
!
! Creates the kinetic energy cotnribution to the hamiltonian
! Two arrays are produced, a 1xN and 1x(N-1) array for the diagonal
! and off diagonal elements of the hamiltonian
! the diagonal components are given by hbar^2/(m * dx^2)
! and the off diagonal components are given by -0.5 hbar^2/ (m* dx^2)
!------------------------------------------------------------------------
! INPUT
! dx        real        spacing of discretized box
!------------------------------------------------------------------------
! OUTPUT
! diag      array       array containing the diagonal elements of kinetic energy
!                       contribution for the hamiltonian
! offdiag   array       array containing off-diagonal elements of kinetic energy
!                       contribution to the hamiltonian
!------------------------------------------------------------------------


subroutine KE_Hamiltonian( dx, diag, offdiag)

    implicit none 

    REAL(dp), INTENT(OUT) :: diag(:), offdiag(:)
    REAL(dp), INTENT(IN)::   dx
    INTEGER :: i

    ! KE contributes to diagonal hbar^2 / m /dx^2
    diag = hbar**2._dp / mass / dx**2._dp
    !print*, diag
    
    ! KE contributes to off diagonal - 0.5 hbar^2 / m /dx^2
    offdiag = (-0.5_dp * hbar**2._dp) / mass / dx**2._dp
    !print*, offdiag


end subroutine KE_Hamiltonian

!------------------------------------------------------------------------
!Function: Harmonic_Oscillator
!------------------------------------------------------------------------
! BY: MALIDA HECHT
!
! Defines Function for the Harmonic Oscillator Potential Energy
! PE = hbar^2 x^2 / 2m
!------------------------------------------------------------------------
! input
! x     real        position
! -----------------------------------------------------------------------
! output
! v     real        PE for harmonic oscillator
!------------------------------------------------------------------------

REAL(dp) FUNCTION Harmonic_Oscillator(x) result(v)

    REAL(dp), INTENT (IN) :: x

    v = (hbar**2._dp * x**2._dp) / (2._dp * mass )

END FUNCTION Harmonic_Oscillator


!------------------------------------------------------------------------
!Subroutine: HO_diagonals
!------------------------------------------------------------------------
! BY: MALIDA HECHT
!
! Creates the Hamiltonian for the Potential Energy from the Harmonic Oscillator
! in a 1xN array to be summed with the diagonal elements of the kinetic energy
! contribution for the hamiltonian
!------------------------------------------------------------------------
! INPUT
! x_vector      array       vector containing x-values
! n_points      array       number of energy states/evaluations/bins
!------------------------------------------------------------------------
! OUTPUT
! PE_diag       array       array containing potential energy contribution
!                           to hamiltonian given by the harmonic oscillator
!                           potential
!------------------------------------------------------------------------

SUBROUTINE HO_diagonals(x_vector,  n_points, PE_diag)

    implicit none

    REAL(dp), INTENT(IN) :: x_vector(:)
    INTEGER, INTENT(IN) :: n_points
    REAL(dp), INTENT(OUT) :: PE_diag(:)
    INTEGER :: i


    do i = 1, n_points

        PE_diag (i) = Harmonic_Oscillator(x_vector(i))

    end do

END SUBROUTINE HO_diagonals


!------------------------------------------------------------------------
!Subroutine: WS_diagonals
!------------------------------------------------------------------------
! BY: MALIDA HECHT
!
! Creates the Hamiltonian for the Potential Energy from the Woods Saxon 
! Potentials
!------------------------------------------------------------------------
! INPUT
! x_vector      array       vector containing x-values
! n_points      array       number of energy states/evaluations/bins
! radius        real        radius for woods-saxon potential
!------------------------------------------------------------------------
! OUTPUT
! PE_diag       array       array containing potential energy contribution
!                           to hamiltonian given by the woods-saxon
!                           potential
!------------------------------------------------------------------------

SUBROUTINE WS_diagonals(x_vector,  n_points, PE_diag,radius)
    implicit none


    REAL(dp), INTENT(IN) :: x_vector(:),  radius
    INTEGER, INTENT(IN) :: n_points
    REAL(dp),  INTENT(OUT) :: PE_diag(:)
    INTEGER :: i


    do i = 1, n_points

        PE_diag (i) = Woods_Saxon(x_vector(i),radius)

    end do

END SUBROUTINE WS_diagonals

!------------------------------------------------------------------------
! Function: Woods_Saxon
!------------------------------------------------------------------------
! BY: MALIDA HECHT
!
! Calculates the Potential Energy from the Woods Saxon 
! Potentials
! V = -V0 / (1 + EXP( (|x| - R) / A) )
!------------------------------------------------------------------------
! INPUT
! x             real    position for woods-saxon potential           
! radius        real    radius for woods-saxon potential
! -----------------------------------------------------------------------
! OUTPUT
! v     real    woods saxon potential at specified x and r
!------------------------------------------------------------------------
REAL(dp) FUNCTION Woods_Saxon(x,radius) result(v)

    REAL(dp), INTENT (IN) :: x, radius

    v = -V0 / (1._dp + EXP((ABS(x) -radius)/a))

END FUNCTION Woods_Saxon

    
end module hamiltonian