!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

!> Dipole correction for a slab (two water molecules in a periodic cell) driven through the API.
!!
!! Usage: test_dipolecorr <mode>
!!   slab                 energy, gradients, electrostatic potential and its gradient (checked
!!                        against the finite differences of the potential), reference charges moved
!!                        between atoms and a lattice change along the normal
!!   shadow               the shadow potential (XLBOMD) expressions of energy, gradients and stress
!!                        at the converged charges equal the standard ones
!!   refuse_net_charge    reference charges with a net change (expected to stop with an error)
!!   refuse_ext_charges   external point charges (expected to stop with an error)
!!   refuse_blurred_ext_charges  external point charges with blur widths (expected to stop with an
!!                        error)
!!   refuse_tilted_normal lattice change tilting the normal vector (expected to stop with an error)
!!   refuse_z_in_plane    lattice change giving an in-plane vector a z component (expected to stop
!!                        with an error)
!!   init <file>          only initialises a calculator from <file> (for expected errors)
program test_dipolecorr
  use dftbplus, only : getDftbPlusApiVersion, getDftbPlusBuild, TDftbPlus, TDftbPlus_destruct,&
      & TDftbPlus_init, TDftbPlusInput
  ! Only needed for the internal test system
  use dftbp_common_constants, only : AA__Bohr
  use dftbp_common_file, only : closeFile, openFile, TFileDescr
  use dftbp_io_taggedoutput, only : TTaggedWriter, TTaggedWriter_init
  implicit none (type, external)

  integer, parameter :: dp = kind(1.0d0)

  integer, parameter :: nAtom = 6

  !> Coordinates of the slab (as in dftb_in.hsd, Angstrom)
  real(dp), parameter :: coordsAA(3, nAtom) = reshape([&
      & 5.00_dp, 5.00_dp, 5.30_dp,&
      & 5.76_dp, 5.10_dp, 5.89_dp,&
      & 4.24_dp, 4.90_dp, 5.89_dp,&
      & 2.00_dp, 7.00_dp, 6.40_dp,&
      & 2.50_dp, 7.60_dp, 7.00_dp,&
      & 1.30_dp, 7.30_dp, 5.90_dp], [3, nAtom])

  !> Lattice vectors of the slab (as in dftb_in.hsd, Angstrom); the correction layer is at z = 0
  real(dp), parameter :: latVecsAA(3, 3) = reshape([&
      & 10.0_dp, 0.0_dp, 0.0_dp,&
      & 0.0_dp, 10.0_dp, 0.0_dp,&
      & 0.0_dp, 0.0_dp, 12.0_dp], [3, 3])

  !> Points for the electrostatic potential (Bohr), away from the atoms and the correction layer
  real(dp), parameter :: locations(3, 3) = reshape([&
      & 3.0_dp, 4.0_dp, 5.0_dp,&
      & 12.0_dp, 9.0_dp, 17.0_dp,&
      & 6.0_dp, 15.0_dp, 20.0_dp], [3, 3])

  !> Step of the finite differences of the potential (Bohr) and tolerance of the comparison
  real(dp), parameter :: delta = 1.0e-4_dp
  real(dp), parameter :: tolPotGrad = 1.0e-7_dp

  !> Tolerances of the shadow potential expressions against the standard ones at the converged
  !! charges (SCCTolerance 1e-10): energy, gradients, stress (atomic units)
  real(dp), parameter :: tolShadowEnergy = 1.0e-9_dp
  real(dp), parameter :: tolShadowGradients = 1.0e-8_dp
  real(dp), parameter :: tolShadowStress = 1.0e-10_dp

  call main_()

contains

  !! Main test routine
  !!
  !! All non-constant variables must be defined here to ensure that they are all explicitely
  !! deallocated before the program finishes  (avoiding residual memory that tools like valgrind
  !! notice).
  !!
  subroutine main_()

    character(100) :: mode, fileName
    character(:), allocatable :: DftbVersion
    integer :: major, minor, patch

    call getDftbPlusBuild(DftbVersion)
    write(*,*)'DFTB+ build: ' // "'" // trim(DftbVersion) // "'"
    call getDftbPlusApiVersion(major, minor, patch)
    write(*,"(1X,A,1X,I0,'.',I0,'.',I0)")'API version:', major, minor, patch

    call get_command_argument(1, mode)
    select case (trim(mode))
    case ("slab")
      call testSlab_()
    case ("shadow")
      call testShadow_()
    case ("refuse_net_charge", "refuse_ext_charges", "refuse_blurred_ext_charges",&
        & "refuse_tilted_normal", "refuse_z_in_plane")
      call testRefusal_(trim(mode))
    case ("init")
      call get_command_argument(2, fileName)
      call testInit_(trim(fileName))
    case default
      error stop "Unknown mode"
    end select

  end subroutine main_


  !! Energy, gradients, potential and its gradient of the slab; energy after a lattice change along
  !! the slab normal
  subroutine testSlab_()

    type(TDftbPlus) :: dftbp
    real(dp) :: energy, gradients(3, nAtom), charges(nAtom), latVecs(3, 3), energyStretched
    real(dp) :: pot(size(locations, dim=2)), potGrads(3, size(locations, dim=2))
    real(dp) :: potFd(3, size(locations, dim=2)), refCharges(nAtom), energyMoved

    call initCalculator_(dftbp, "dftb_in.hsd")
    call dftbp%getEnergy(energy)
    call dftbp%getGradients(gradients)
    call dftbp%getGrossCharges(charges)
    call dftbp%getElStatPotential(pot, locations, potGrads)
    call getPotentialGradientFd_(dftbp, potFd)
    print "(A,*(E14.6))", "Potential gradient:", potGrads
    print "(A,*(E14.6))", "Finite differences:", potFd
    if (maxval(abs(potGrads - potFd)) > tolPotGrad) then
      error stop "Gradient of the electrostatic potential differs from its finite differences"
    end if

    ! Reference charge moved from one molecule to the other (as by a potentiostat): still neutral
    call dftbp%getRefCharges(refCharges)
    refCharges(1) = refCharges(1) + 0.1_dp
    refCharges(4) = refCharges(4) - 0.1_dp
    call dftbp%setRefCharges(refCharges)
    call dftbp%getEnergy(energyMoved)
    refCharges(1) = refCharges(1) - 0.1_dp
    refCharges(4) = refCharges(4) + 0.1_dp
    call dftbp%setRefCharges(refCharges)

    ! Cell stretched along the slab normal: still a valid cell for the correction
    latVecs(:,:) = latVecsAA * AA__Bohr
    latVecs(3, 3) = 1.02_dp * latVecs(3, 3)
    call dftbp%setGeometry(coordsAA * AA__Bohr, latVecs)
    call dftbp%getEnergy(energyStretched)
    call TDftbPlus_destruct(dftbp)

    call writeTag_(energy=energy, gradients=gradients, grossCharges=charges, potentials=pot,&
        & potentialGradients=potGrads, energyStretched=energyStretched, energyMoved=energyMoved)

  end subroutine testSlab_


  !! Energy, gradients and stress of the shadow potential (XLBOMD) expressions evaluated at the
  !! converged charges of the standard calculation: equal to the standard ones up to the SCC
  !! tolerance (the linearised functional differs from the standard one in second order of the
  !! difference of the output and input charges)
  subroutine testShadow_()

    type(TDftbPlus) :: dftbp
    real(dp) :: energy, gradients(3, nAtom), stress(3, 3)
    real(dp) :: energyShadow, gradientsShadow(3, nAtom), stressShadow(3, 3)
    real(dp) :: diffs(3)

    call initCalculator_(dftbp, "dftb_in.hsd")
    call dftbp%getEnergy(energy)
    call dftbp%getGradients(gradients)
    call dftbp%getStressTensor(stress)
    ! The same geometry evaluated again, starting from the converged charges
    call dftbp%setShadowForces(.true.)
    call dftbp%setGeometry(coordsAA * AA__Bohr, latVecsAA * AA__Bohr)
    call dftbp%getEnergy(energyShadow)
    call dftbp%getGradients(gradientsShadow)
    call dftbp%getStressTensor(stressShadow)
    call TDftbPlus_destruct(dftbp)

    diffs(:) = [abs(energyShadow - energy), maxval(abs(gradientsShadow - gradients)),&
        & maxval(abs(stressShadow - stress))]
    print "(A,3ES10.2)", "Shadow minus standard (energy, gradients, stress):", diffs
    if (diffs(1) > tolShadowEnergy) then
      error stop "Shadow energy differs from the standard energy"
    end if
    if (diffs(2) > tolShadowGradients) then
      error stop "Shadow gradients differ from the standard gradients"
    end if
    if (diffs(3) > tolShadowStress) then
      error stop "Shadow stress differs from the standard stress"
    end if

  end subroutine testShadow_


  !! Changes which the correction does not cover; the evaluation after them must stop
  subroutine testRefusal_(mode)
    character(*), intent(in) :: mode

    type(TDftbPlus) :: dftbp
    real(dp) :: energy, refCharges(nAtom), latVecs(3, 3)

    call initCalculator_(dftbp, "dftb_in.hsd")
    call dftbp%getEnergy(energy)
    latVecs(:,:) = latVecsAA * AA__Bohr
    select case (mode)
    case ("refuse_net_charge")
      call dftbp%getRefCharges(refCharges)
      refCharges(1) = refCharges(1) + 0.1_dp
      call dftbp%setRefCharges(refCharges)
    case ("refuse_ext_charges")
      call dftbp%setExternalCharges(reshape([5.0_dp, 5.0_dp, 15.0_dp], [3, 1]), [0.5_dp])
    case ("refuse_blurred_ext_charges")
      call dftbp%setExternalCharges(reshape([5.0_dp, 5.0_dp, 15.0_dp], [3, 1]), [0.5_dp],&
          & blurWidths=[0.1_dp])
    case ("refuse_tilted_normal")
      latVecs(1, 3) = 0.5_dp
      call dftbp%setGeometry(coordsAA * AA__Bohr, latVecs)
    case ("refuse_z_in_plane")
      latVecs(3, 1) = 0.5_dp
      call dftbp%setGeometry(coordsAA * AA__Bohr, latVecs)
    end select
    call dftbp%getEnergy(energy)
    call TDftbPlus_destruct(dftbp)
    print "(A)", "Not refused: " // mode

  end subroutine testRefusal_


  !! Only initialises a calculator (expected to stop with an error)
  subroutine testInit_(fileName)
    character(*), intent(in) :: fileName

    type(TDftbPlus) :: dftbp

    call initCalculator_(dftbp, fileName)
    call TDftbPlus_destruct(dftbp)
    print "(A)", "Initialised from " // fileName

  end subroutine testInit_


  !! Central finite differences of the electrostatic potential at the test points
  subroutine getPotentialGradientFd_(dftbp, potFd)
    type(TDftbPlus), intent(inout) :: dftbp
    real(dp), intent(out) :: potFd(:,:)

    real(dp) :: shifted(3, size(locations, dim=2)), potPlus(size(locations, dim=2))
    real(dp) :: potMinus(size(locations, dim=2))
    integer :: ii

    do ii = 1, 3
      shifted(:,:) = locations
      shifted(ii, :) = shifted(ii, :) + delta
      call dftbp%getElStatPotential(potPlus, shifted)
      shifted(ii, :) = shifted(ii, :) - 2.0_dp * delta
      call dftbp%getElStatPotential(potMinus, shifted)
      potFd(ii, :) = (potPlus - potMinus) / (2.0_dp * delta)
    end do

  end subroutine getPotentialGradientFd_


  !! Initialises a calculator from an input file
  subroutine initCalculator_(dftbp, fileName)
    type(TDftbPlus), intent(out) :: dftbp
    character(*), intent(in) :: fileName

    type(TDftbPlusInput) :: input

    call TDftbPlus_init(dftbp)
    call dftbp%getInputFromFile(fileName, input)
    call dftbp%setupCalculator(input)

  end subroutine initCalculator_


  !! Writes the autotest tag file
  subroutine writeTag_(energy, gradients, grossCharges, potentials, potentialGradients,&
      & energyStretched, energyMoved)
    real(dp), intent(in) :: energy, gradients(:,:), grossCharges(:), potentials(:)
    real(dp), intent(in) :: potentialGradients(:,:), energyStretched, energyMoved

    type(TTaggedWriter) :: taggedWriter
    type(TFileDescr) :: autotestTag

    call TTaggedWriter_init(taggedWriter)
    call openFile(autotestTag, "autotest.tag", mode="w")
    call taggedWriter%write(autotestTag%unit, "mermin_energy", energy)
    call taggedWriter%write(autotestTag%unit, "forces", -gradients)
    call taggedWriter%write(autotestTag%unit, "gross_atomic_charges", grossCharges)
    call taggedWriter%write(autotestTag%unit, "potential", potentials)
    call taggedWriter%write(autotestTag%unit, "potential_gradients", potentialGradients)
    call taggedWriter%write(autotestTag%unit, "mermin_energy_2", energyStretched)
    call taggedWriter%write(autotestTag%unit, "mermin_energy_3", energyMoved)
    call closeFile(autotestTag)

  end subroutine writeTag_

end program test_dipolecorr
