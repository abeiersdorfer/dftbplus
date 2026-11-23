!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

!> Reference charges of the atoms and of their shells (getRefCharges/setRefCharges,
!! getRefShellCharges/setRefShellCharges, getNShellsOnAtoms) for an H2O molecule read from
!! dftb_in.hsd. The test cases differ in the SCC model of the input: shell resolved with distinct
!! Hubbard U of the O shells, shell resolved with equal U and shell resolved third order, atom
!! resolved.
program test_refshellcharges
  use dftbplus, only : getDftbPlusApiVersion, getDftbPlusBuild, TDftbPlus, TDftbPlus_init,&
      & TDftbPlusInput
  ! Only needed for the internal test system
  use dftbp_common_file, only : closeFile, openFile, TFileDescr
  use dftbp_io_taggedoutput, only : TTaggedWriter, TTaggedWriter_init
  implicit none (type, external)

  integer, parameter :: dp = kind(1.0d0)

  integer, parameter :: nAtom = 3

  ! Reference charges of the atoms: O gains 0.6 electrons, the first H loses 0.1
  real(dp), parameter :: atomZ0(nAtom) = [6.6_dp, 0.9_dp, 1.0_dp]

  ! Reference charges of the shells (O s, O p, H s, H s): same atomic sums as atomZ0, but the
  ! change of O all in its s shell
  real(dp), parameter :: shellZ0(4) = [2.6_dp, 4.0_dp, 0.9_dp, 1.0_dp]

  call main_()

contains

  !! Main test routine
  !!
  !! All non-constant variables must be defined here to ensure that they are all explicitely
  !! deallocated before the program finishes  (avoiding residual memory that tools like valgrind
  !! notice).
  !!
  subroutine main_()

    type(TDftbPlus) :: dftbp
    type(TDftbPlusInput) :: input
    type(TTaggedWriter) :: taggedWriter
    type(TFileDescr) :: autotestTag

    integer :: nShells(nAtom)
    real(dp) :: merminEnergies(3), grossCharges(nAtom, 3)
    real(dp) :: refCharges(nAtom, 3), refShellCharges(4, 3)

    character(:), allocatable :: DftbVersion
    integer :: major, minor, patch

    call getDftbPlusBuild(DftbVersion)
    write(*,*)'DFTB+ build: ' // "'" // trim(DftbVersion) // "'"
    call getDftbPlusApiVersion(major, minor, patch)
    write(*,"(1X,A,1X,I0,'.',I0,'.',I0)")'API version:', major, minor, patch

    call TDftbPlus_init(dftbp)
    call dftbp%getInputFromFile("dftb_in.hsd", input)
    call dftbp%setupCalculator(input)

    call dftbp%getNShellsOnAtoms(nShells)
    print "(A,3I3)", 'Obtained nr. of shells:', nShells
    if (sum(nShells) /= size(refShellCharges, dim=1)) then
      error stop "Unexpected total number of shells"
    end if

    ! Reference charges of the neutral atoms
    call evaluate_(dftbp, 1, merminEnergies, grossCharges, refCharges, refShellCharges)

    ! One reference charge per atom: split over the shells of the atom
    call dftbp%setRefCharges(atomZ0)
    call evaluate_(dftbp, 2, merminEnergies, grossCharges, refCharges, refShellCharges)

    ! One reference charge per shell
    call dftbp%setRefShellCharges(shellZ0)
    call evaluate_(dftbp, 3, merminEnergies, grossCharges, refCharges, refShellCharges)

    ! Write file for internal test system
    call TTaggedWriter_init(taggedWriter)
    call openFile(autotestTag, "autotest.tag", mode="w")
    call taggedWriter%write(autotestTag%unit, "nr_of_shells", nShells)
    call taggedWriter%write(autotestTag%unit, "ref_charges", refCharges)
    call taggedWriter%write(autotestTag%unit, "ref_shell_charges", refShellCharges)
    call taggedWriter%write(autotestTag%unit, "mermin_energies", merminEnergies)
    call taggedWriter%write(autotestTag%unit, "gross_atomic_charges", grossCharges)
    call closeFile(autotestTag)

  end subroutine main_


  !! Reference charges, energy and charges of the current reference charges
  subroutine evaluate_(dftbp, iCase, merminEnergies, grossCharges, refCharges, refShellCharges)
    type(TDftbPlus), intent(inout) :: dftbp
    integer, intent(in) :: iCase
    real(dp), intent(inout) :: merminEnergies(:), grossCharges(:,:)
    real(dp), intent(inout) :: refCharges(:,:), refShellCharges(:,:)

    call dftbp%getRefCharges(refCharges(:, iCase))
    call dftbp%getRefShellCharges(refShellCharges(:, iCase))
    call dftbp%getEnergy(merminEnergies(iCase))
    call dftbp%getGrossCharges(grossCharges(:, iCase))
    print "(A,I0)", 'Case ', iCase
    print "(A,3F15.10)", 'Obtained reference charges:', refCharges(:, iCase)
    print "(A,4F15.10)", 'Obtained reference shell charges:', refShellCharges(:, iCase)
    print "(A,F15.10)", 'Obtained Mermin Energy:', merminEnergies(iCase)
    print "(A,3F15.10)", 'Obtained gross charges:', grossCharges(:, iCase)

  end subroutine evaluate_

end program test_refshellcharges
