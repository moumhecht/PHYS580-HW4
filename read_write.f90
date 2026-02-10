!-----------------------------------------------------------------------
!Module: read_write
!-----------------------------------------------------------------------
!! Malida Hecht
!!
!! Contains subroutines and functions related to reading input from the
!! user and  writing output into a text file
!!----------------------------------------------------------------------
!! Included subroutines:
!!
!! read_input
!! write_probability_density
!! print_energies
!! write_woods_saxon_energies
!!----------------------------------------------------------------------
!! Included functions:
!!
!! read_real
!! read_integer
!-----------------------------------------------------------------------
module read_write
use types
use qm_solver, only: woods_saxon_radius
implicit none

private
public :: read_input, write_probability_density, print_energies, write_woods_saxon_energies

contains

!-----------------------------------------------------------------------
!! Subroutine: read_input
!-----------------------------------------------------------------------
!! By: Malida hecht
!!
!! Displays a message describing what the program does and the expected
!! input. 
!! 
!! Prompts user to provide inputs for number of points (used for discretizing box),
!! length of the box, and radius for the Woods-Saxon Potential
!!----------------------------------------------------------------------
!! Output:
!!
!! n_points     integer     number of grid points the discretized wave function
!! length       real        length of the box
!! radius       real        radius of the Woods-Saxon potential
!-----------------------------------------------------------------------
subroutine read_input(n_points,length, radius)
    implicit none
    REAL (dp), INTENT(OUT) :: length, radius !size of box
    INTEGER, INTENT(OUT) :: n_points

    !Print to screen what program does
    print *, ' This program solves the schrodinger equation for the infinite well,'
    print *, ' Harmonic Oscillator and Woods-Saxon Potentials.'
    print *, ' The program takes your input for length (half-length) of the box'
    print *, ' Number of points used to discretize the box, and the radius for'
    print *, ' The Woods-Saxon potential, and returns the first three energy states'
    print *, ' and their associated normalized wave functions of each potential.'
    print *, ' The probability densities are written in the files.'
    print *, ' This program also computes the three lowest energies of the Woods Saxon'
    print *, ' potential as a funciton of radius.'
    print *, ''
    print *, ''


    !Read User Input
    length = read_real('Size of Box L')
    
    n_points = read_integer('Number of Lattice Points N')
    radius = read_real('Radius of Saxon-Woods Potential R')

    ! Print User Input to Terminal
    print *, ''
    print *, 'You have provided the following inputs:'
    print *, 'L = ', length
    print *, 'n= ', n_points
    print *, 'radius = ', radius
    print *, ''
    
end subroutine read_input


!-----------------------------------------------------------------------
!! Subroutine: write_probability_density
!-----------------------------------------------------------------------
!! By: Malida hecht
!!
!! This subroutine writes the x_values and probability densities for the 
!! first three energy states to a specified file, defined by input when
!! calling the subroutine
!!----------------------------------------------------------------------
!! Input
!! file_name        string      defines name of file
!! x_vector         array       array containing x-values
!! wave_functions   array       array contianing probability densities (psi^2)
!!
!!----------------------------------------------------------------------

subroutine write_probability_density(file_name, x_vector, wave_functions)
    implicit none
    character(len=*), intent(in) :: file_name
    real(dp), intent(in) :: x_vector(:), wave_functions(:,:)
    integer :: unit, i 

    open(newunit=unit,file=trim(file_name))

    !Write headers in file
    write(unit,'(4a28)') 'x', 'ground state', '1st excited', '2nd excited'

    do i  = 1, size(x_vector)
        write(unit,'(4e25.8)') x_vector(i), wave_functions(i,1)**2._dp, wave_functions(i,2)**2._dp, wave_functions(i,3)**2._dp
    end do
    ! ...
    close(unit)
    
end subroutine write_probability_density


!-----------------------------------------------------------------------
!! Subroutine: print_energies
!-----------------------------------------------------------------------
!! By: Malida hecht
!!
!! This subroutine prints the first three numerical and analytical energies
!! to terminal.
!!----------------------------------------------------------------------
!! Input
!! name          string      defines potential used for schrodinger equation
!! numerical     array       array containing first three numerical energies
!! analytic      array       array contianing first three 
!! n_energies    integer     number of energies for print (3)
!!
!!----------------------------------------------------------------------

subroutine print_energies(name, numerical, analytic,n_energies)
    implicit none
    character(len=*), intent(in) :: name
    real(dp), intent(out) :: numerical(:), analytic(:)
    integer :: i
    integer, intent(in):: n_energies

    !verify arrays are same size

    if (size(numerical) /= size(analytic)) then
        print*, "ERROR: arrays size don't match in print_energies"
        stop
    endif

    print*, 'Comparing numerical and anlytic solutions in'
    print*, trim(name)
    print*, ''
    print'(a9,2a15)', 'number', 'numerical', 'analytic'
    
    do i = 1, n_energies

        print *, i , numerical(i), analytic(i)

    end do
end subroutine print_energies

!-----------------------------------------------------------------------
!! Subroutine: write_woods_saxon_energies
!-----------------------------------------------------------------------
!! By: Malida hecht
!!
!! This subroutine writes the first three energy levels as a function
!! of radius for the Woods-Saxon Potential to a file
!!----------------------------------------------------------------------
!! Input
!! file_name        string      defines name of file
!! n_points         array       array containing x-values
!! r_min            real        minimum radius for woods-saxon potential
!! r_max            real        maximum radius for woods-saxon potential
!! dx               real        step size for discretization of box
!! x_vector         array       vector of x-values
!!
!!----------------------------------------------------------------------

subroutine write_woods_saxon_energies(file_name, n_points, r_min, r_max,dx,x_vector)
    implicit none
    character(len=*), intent(in) :: file_name
    integer, intent(in) :: n_points
    real(dp), intent(in) ::  r_min, r_max, dx, x_vector(:)
    real(dp):: energies(1:3)
    integer :: unit , i
    real(dp) :: dr , r


    dr = (r_max - r_min) / (n_points-1)

    r = r_min !i initialize 

    ! open file
    open(newunit=unit,file=trim(file_name))
    write(unit,'(4a28)') 'radius', 'ground state', '1st excited', '2nd excited'

    do i = 1, n_points

        call woods_saxon_radius(n_points,x_vector,dx,r,energies)

        write(unit,*) r, energies(1), energies(2), energies(3)

    ! update
        r = r + dr

    end do

    close(unit)
    ! ... 
end subroutine write_woods_saxon_energies


!-----------------------------------------------------------------------
!! Function: read_real
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This function takes a string, and prompts the user to input a value for 
!! each variable stored.
!! The input is then passed to check if it is a real number, and then is checked
!! to make sure that it is nonzero and positive. 
!! If the input is not a positive number, the user will be prompted to provide another
!! input.
!!----------------------------------------------------------------------
!! Input:
!!
!! name     character   A string with a brief description of the value being asked for
!!----------------------------------------------------------------------
!! Output:
!!
!! x        real        A positive non negative number given by the user
!-----------------------------------------------------------------------
real(dp) function read_real(name) result(x)
    implicit none
    character(len=*), intent(in) :: name
    character(len=120) :: string
    integer :: ierror

    print *,  ''
    print *, 'Provide a nonzero positive value for the '//trim(name)//':'

    ! Use the do loop from assignment 01 to get an input from the user.
    ! Also, modify accordingly to make sure that the input is a non zero 
    ! positive number (there's no box with height H = -4.5 or width W = 0)

    ! Remember to declare above the type for `string` and `ierror`



     do
        read(*,'(a)', iostat=ierror) string
        if(string /= '') then
            read(string, *, iostat=ierror) x
            if (ierror == 0) then
                if (x .GT. 0) exit !checks for positive number, will send prompt to provide a new input
                print *,  "'"//trim(string)//"'"//' is not a positive number, please provide a positive number'
            else 
                print *, "'"//trim(string)//"'"//' is not a number, please provide a number'
            endif
        else
            print *, 'that was an empty input, please provide a number'
        endif
    enddo

    

end function read_real

!-----------------------------------------------------------------------
!! Function: read_integer
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This function prompts the user to provide a positive integer. The function 
!! takes the input and verifies that it is nonzero and positive and returns the
!! value to a stored input.
!!----------------------------------------------------------------------
!! Input:
!!
!! name     character   A string with a brief description of the value being asked for
!!----------------------------------------------------------------------
!! Output:
!!
!! x        integer     A positive non negative number given by the user
!-----------------------------------------------------------------------
integer function read_integer(name) result(x)
    implicit none
    character(len=*), intent(in) :: name
    character(len=120) :: string
    integer :: ierror

    print *, ''
    print *, 'Provide a nonzero positive value for the '//trim(name)//':'

    ! Here you can use the same structure that you used in read_real.
    ! The fact that we declared x as an integer will take care of 
    ! checking that the number is an actual integer

    ! Also, put checks to make sure that the user gives positive non zero integers
    ! You can't integrate with -17 grid points! 

    ! Remember to declare above what type of variables string and ierror are
    
     do
        read(*,'(a)', iostat=ierror) string
        if(string /= '') then
            read(string, *, iostat=ierror) x
            if  (ierror == 0 ) then
                if (x .GT. 0 ) exit !checks for positive number, if it is not positive user will get prompt
                print *,  "'"//trim(string)//"'"//' is not a nonzero positive integer, please provide a nonzero positive integer'
            else 
                print *, "'"//trim(string)//"'"//' is not a number, please provide a number'
            endif
        else
            print *, 'that was an empty input, please provide a number'
        endif
    enddo
end function read_integer



end module read_write
