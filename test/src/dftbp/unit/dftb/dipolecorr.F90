!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include "fortuno_serial.fypp"

!> Tests of the dipole correction for slabs: the cells it accepts and refuses, the net charges it
!! refuses; the stress against the strain derivative of the energy (finite differences) and the
!! forces against its coordinate derivative, for the standard and for the linearised (XLBOMD)
!! expressions; the gradient of the potential.
module test_dftb_dipolecorr
  use fortuno_serial, only : suite => serial_suite_item, test_list
  use dftbp_common_accuracy, only : dp
  use dftbp_common_status, only : TStatus
  use dftbp_dftb_dipolecorr, only : ensureCorrRequirements, TDipoleCorr, TDipoleCorr_init,&
      & TDipoleCorrInput
  $:FORTUNO_SERIAL_IMPORTS()
  implicit none (type, external)

  private
  public :: tests

  !> Slab cell: the third lattice vector is the slab normal (along z), the others lie in the plane
  real(dp), parameter :: slabCell(3, 3) = reshape([&
      & 10.0_dp, 0.0_dp, 0.0_dp,&
      & 0.0_dp, 11.0_dp, 0.0_dp,&
      & 0.0_dp, 0.0_dp, 12.0_dp], [3, 3])

  !> Number of atoms of the test slab
  integer, parameter :: nAtom = 5

  !> Lattice vectors of the test slab (the slab normal is the third vector, along z; the second
  !! in-plane vector is not orthogonal to the first)
  real(dp), parameter :: latVecs0(3, 3) = reshape([11.0_dp, 0.0_dp, 0.0_dp, 0.7_dp, 9.0_dp, 0.0_dp,&
      & 0.0_dp, 0.0_dp, 20.0_dp], [3, 3])

  !> Coordinates of the atoms, around the middle of the cell
  real(dp), parameter :: coords0(3, nAtom) = reshape([1.0_dp, 2.0_dp, 8.5_dp, 4.3_dp, 7.1_dp,&
      & 9.2_dp, 9.9_dp, 0.4_dp, 10.6_dp, 6.2_dp, 3.3_dp, 11.9_dp, 2.8_dp, 5.5_dp, 12.4_dp],&
      & [3, nAtom])

  !> Net charges of the atoms (neutral cell): input (stored) and output charges
  real(dp), parameter :: dQIn(nAtom) = [0.31_dp, -0.42_dp, 0.05_dp, 0.27_dp, -0.21_dp]
  real(dp), parameter :: dQOut(nAtom) = [0.29_dp, -0.37_dp, 0.02_dp, 0.30_dp, -0.24_dp]

  !> Step of the finite differences (strain, coordinates in bohr) and tolerance of the comparison
  !! (relative to the largest component)
  real(dp), parameter :: delta = 1.0e-5_dp
  real(dp), parameter :: relTol = 1.0e-8_dp

contains


  $:TEST("acceptsSlabCell")
    type(TDipoleCorrInput) :: input
    type(TStatus) :: errStatus

    call ensureCorrRequirements(input, errStatus, latVecs=slabCell)
    @:ASSERT(.not. errStatus%hasError())
  $:END_TEST()


  !> The slab normal may be any of the lattice vectors, here the first one
  $:TEST("acceptsNormalAsFirstVector")
    type(TDipoleCorrInput) :: input
    type(TStatus) :: errStatus

    input%iNormalVec = 1
    call ensureCorrRequirements(input, errStatus, latVecs=slabCell(:, [3, 1, 2]))
    @:ASSERT(.not. errStatus%hasError())
  $:END_TEST()


  $:TEST("refusesInPlaneVectorWithZComponent")
    type(TDipoleCorrInput) :: input
    type(TStatus) :: errStatus
    real(dp) :: latVecs(3, 3)

    latVecs(:,:) = slabCell
    latVecs(3, 1) = 0.5_dp
    call ensureCorrRequirements(input, errStatus, latVecs=latVecs)
    @:ASSERT(errStatus%hasError())
  $:END_TEST()


  $:TEST("refusesTiltedNormalVector")
    type(TDipoleCorrInput) :: input
    type(TStatus) :: errStatus
    real(dp) :: latVecs(3, 3)

    latVecs(:,:) = slabCell
    latVecs(1, 3) = 0.3_dp
    call ensureCorrRequirements(input, errStatus, latVecs=latVecs)
    @:ASSERT(errStatus%hasError())
  $:END_TEST()


  !> Changes of the lattice vectors during a run (geometry driver, API) are checked as well
  $:TEST("refusesLatticeUpdateWithInPlaneZComponent")
    type(TDipoleCorrInput) :: input
    type(TDipoleCorr) :: dipoleCorr
    type(TStatus) :: errStatus
    real(dp) :: latVecs(3, 3)

    call TDipoleCorr_init(dipoleCorr, input)
    call dipoleCorr%updateLatVecs(slabCell, errStatus)
    @:ASSERT(.not. errStatus%hasError())
    latVecs(:,:) = slabCell
    latVecs(3, 2) = 0.5_dp
    call dipoleCorr%updateLatVecs(latVecs, errStatus)
    @:ASSERT(errStatus%hasError())
  $:END_TEST()


  !> Net charges: refused above the tolerance of the electron count (1e-7)
  $:TEST("netChargeThreshold")
    type(TDipoleCorrInput) :: input
    type(TStatus) :: errStatus
    real(dp), parameter :: accepted(3) = [0.0_dp, 5.0e-8_dp, -5.0e-8_dp]
    real(dp), parameter :: refused(2) = [2.0e-7_dp, -0.5_dp]
    integer :: ii

    do ii = 1, size(accepted)
      call ensureCorrRequirements(input, errStatus, netCharge=accepted(ii))
      @:ASSERT(.not. errStatus%hasError())
    end do
    do ii = 1, size(refused)
      call ensureCorrRequirements(input, errStatus, netCharge=refused(ii))
      @:ASSERT(errStatus%hasError())
      @:ASSERT(index(errStatus%message, "charge neutral") > 0)
    end do
  $:END_TEST()


  $:TEST("stressAgainstStrainDerivative")
    real(dp) :: st(3, 3), stFd(3, 3)

    call getStress_(.false., st)
    call getFiniteDifferenceStress_(.false., stFd)
    @:ASSERT(maxval(abs(st)) > 1.0e-8_dp)
    @:ASSERT(maxval(abs(st - stFd)) < relTol * maxval(abs(st)))
  $:END_TEST()


  !> The linearised energy is the energy of the input charges plus the potential of the input
  !! charges times the change of the charges: E[n] + sum_A (q_A - n_A) V_A[n]
  $:TEST("xlbomdEnergyIsLinearisation")
    type(TDipoleCorr) :: dipoleCorr
    real(dp) :: energyIn(nAtom), energyXl(nAtom), shifts(nAtom), energyRef

    call setUp_(latVecs0, coords0, dipoleCorr)
    energyIn(:) = 0.0_dp
    call dipoleCorr%addEnergyPerAtom(dQIn, energyIn)
    call dipoleCorr%getShiftPerAtom(shifts)
    energyRef = sum(energyIn) + sum((dQOut - dQIn) * shifts)
    energyXl(:) = 0.0_dp
    call dipoleCorr%addEnergyPerAtomXlbomd(dQIn, dQOut, energyXl)
    @:ASSERT(abs(sum(energyXl) - sum(energyIn)) > 1.0e-6_dp)
    @:ASSERT(abs(sum(energyXl) - energyRef) < 1.0e-14_dp * abs(energyRef))
  $:END_TEST()


  !> Forces of the linearised energy against its central finite differences in the coordinates
  !! at fixed input and output charges
  $:TEST("xlbomdForcesAgainstFiniteDifferences")
    type(TDipoleCorr) :: dipoleCorr
    real(dp) :: forces(3, nAtom), forcesFd(3, nAtom), coords(3, nAtom)
    integer :: iAt, ii

    call setUp_(latVecs0, coords0, dipoleCorr)
    forces(:,:) = 0.0_dp
    call dipoleCorr%addForceDcXlbomd(forces, dQIn, dQOut)
    do iAt = 1, nAtom
      do ii = 1, 3
        coords(:,:) = coords0
        coords(ii, iAt) = coords0(ii, iAt) + delta
        forcesFd(ii, iAt) = getXlEnergy_(coords)
        coords(ii, iAt) = coords0(ii, iAt) - delta
        forcesFd(ii, iAt) = (forcesFd(ii, iAt) - getXlEnergy_(coords)) / (2.0_dp * delta)
      end do
    end do
    @:ASSERT(maxval(abs(forces)) > 1.0e-4_dp)
    @:ASSERT(maxval(abs(forces - forcesFd)) < relTol * maxval(abs(forces)))
  $:END_TEST()


  $:TEST("xlbomdStressAgainstStrainDerivative")
    real(dp) :: st(3, 3), stFd(3, 3)

    call getStress_(.true., st)
    call getFiniteDifferenceStress_(.true., stFd)
    @:ASSERT(maxval(abs(st)) > 1.0e-8_dp)
    @:ASSERT(maxval(abs(st - stFd)) < relTol * maxval(abs(st)))
  $:END_TEST()


  !> The linearised expressions equal the standard ones for output charges equal to the input
  $:TEST("xlbomdEqualsStandardForEqualCharges")
    type(TDipoleCorr) :: dipoleCorr
    real(dp) :: energy(nAtom), energyXl(nAtom), forces(3, nAtom), forcesXl(3, nAtom)
    real(dp) :: st(3, 3), stXl(3, 3)

    call setUp_(latVecs0, coords0, dipoleCorr)
    energy(:) = 0.0_dp
    energyXl(:) = 0.0_dp
    call dipoleCorr%addEnergyPerAtom(dQIn, energy)
    call dipoleCorr%addEnergyPerAtomXlbomd(dQIn, dQIn, energyXl)
    @:ASSERT(maxval(abs(energy - energyXl)) < 1.0e-14_dp * maxval(abs(energy)))
    forces(:,:) = 0.0_dp
    forcesXl(:,:) = 0.0_dp
    call dipoleCorr%addForceDc(forces, dQIn)
    call dipoleCorr%addForceDcXlbomd(forcesXl, dQIn, dQIn)
    @:ASSERT(maxval(abs(forces - forcesXl)) < 1.0e-14_dp * maxval(abs(forces)))
    st(:,:) = 0.0_dp
    stXl(:,:) = 0.0_dp
    call dipoleCorr%addStressDc(st)
    call dipoleCorr%addStressDcXlbomd(stXl, dQIn)
    @:ASSERT(maxval(abs(st - stXl)) < 1.0e-14_dp * maxval(abs(st)))
  $:END_TEST()


  !> Gradient of the potential against the finite differences of the potential (away from the
  !! correction layer at z = 0)
  $:TEST("potentialGradientAgainstFiniteDifferences")
    type(TDipoleCorr) :: dipoleCorr
    real(dp), parameter :: points(3, 2) = reshape([2.0_dp, 3.0_dp, 4.0_dp,&
        & 7.0_dp, 1.0_dp, 17.0_dp], [3, 2])
    real(dp) :: gradients(3, 2), gradientsFd(3, 2), shifted(3, 2), potPlus(2), potMinus(2)
    integer :: ii

    call setUp_(latVecs0, coords0, dipoleCorr)
    gradients(:,:) = 0.0_dp
    call dipoleCorr%addPotentialGradient(gradients)
    do ii = 1, 3
      shifted(:,:) = points
      shifted(ii, :) = points(ii, :) + delta
      call dipoleCorr%getPotential(shifted, potPlus)
      shifted(ii, :) = points(ii, :) - delta
      call dipoleCorr%getPotential(shifted, potMinus)
      gradientsFd(ii, :) = (potPlus - potMinus) / (2.0_dp * delta)
    end do
    @:ASSERT(maxval(abs(gradients)) > 1.0e-4_dp)
    @:ASSERT(maxval(abs(gradients - gradientsFd)) < 1.0e-10_dp)
  $:END_TEST()


  !> Returns the tests of this module
  function tests()
    type(test_list) :: tests

    tests = test_list([&
        suite("dipolecorr", test_list([&
            $:TEST_ITEMS()
        ]))&
    ])
    $:STOP_ON_MISSING_TEST_ITEMS()

  end function tests


  !> Dipole correction of the test slab with the input charges
  subroutine setUp_(latVecs, coords, dipoleCorr)
    real(dp), intent(in) :: latVecs(:,:)
    real(dp), intent(in) :: coords(:,:)
    type(TDipoleCorr), intent(out) :: dipoleCorr

    type(TDipoleCorrInput) :: inp
    type(TStatus) :: errStatus

    call TDipoleCorr_init(dipoleCorr, inp)
    call dipoleCorr%updateLatVecs(latVecs, errStatus)
    @:ASSERT(.not. errStatus%hasError())
    call dipoleCorr%updateCoords(coords)
    call dipoleCorr%updateCharges(dQIn, errStatus)
    @:ASSERT(.not. errStatus%hasError())

  end subroutine setUp_


  !> Linearised (XLBOMD) energy of the correction of the test slab for given coordinates
  function getXlEnergy_(coords) result(energy)
    real(dp), intent(in) :: coords(:,:)
    real(dp) :: energy

    type(TDipoleCorr) :: dipoleCorr
    real(dp) :: energyPerAtom(nAtom)

    call setUp_(latVecs0, coords, dipoleCorr)
    energyPerAtom(:) = 0.0_dp
    call dipoleCorr%addEnergyPerAtomXlbomd(dQIn, dQOut, energyPerAtom)
    energy = sum(energyPerAtom)

  end function getXlEnergy_


  !> Energy of the correction for a strained cell (diagonal strain component iComp)
  function getEnergy_(isXlbomd, iComp, strain) result(energy)
    logical, intent(in) :: isXlbomd
    integer, intent(in) :: iComp
    real(dp), intent(in) :: strain
    real(dp) :: energy

    type(TDipoleCorr) :: dipoleCorr
    real(dp) :: latVecs(3, 3), coords(3, nAtom), energyPerAtom(nAtom)

    latVecs(:,:) = latVecs0
    coords(:,:) = coords0
    latVecs(iComp, :) = (1.0_dp + strain) * latVecs(iComp, :)
    coords(iComp, :) = (1.0_dp + strain) * coords(iComp, :)
    call setUp_(latVecs, coords, dipoleCorr)
    energyPerAtom(:) = 0.0_dp
    if (isXlbomd) then
      call dipoleCorr%addEnergyPerAtomXlbomd(dQIn, dQOut, energyPerAtom)
    else
      call dipoleCorr%addEnergyPerAtom(dQIn, energyPerAtom)
    end if
    energy = sum(energyPerAtom)

  end function getEnergy_


  !> Stress as minus the strain derivative of the energy divided by the volume (diagonal elements)
  subroutine getFiniteDifferenceStress_(isXlbomd, st)
    logical, intent(in) :: isXlbomd
    real(dp), intent(out) :: st(:,:)

    real(dp) :: vol
    integer :: ii

    vol = latVecs0(1, 1) * latVecs0(2, 2) * latVecs0(3, 3)
    st(:,:) = 0.0_dp
    do ii = 1, 3
      st(ii, ii) = -(getEnergy_(isXlbomd, ii, delta) - getEnergy_(isXlbomd, ii, -delta))&
          & / (2.0_dp * delta * vol)
    end do

  end subroutine getFiniteDifferenceStress_


  !> Stress of the correction from its stress routines
  subroutine getStress_(isXlbomd, st)
    logical, intent(in) :: isXlbomd
    real(dp), intent(out) :: st(:,:)

    type(TDipoleCorr) :: dipoleCorr

    call setUp_(latVecs0, coords0, dipoleCorr)
    st(:,:) = 0.0_dp
    if (isXlbomd) then
      call dipoleCorr%addStressDcXlbomd(st, dQOut)
    else
      call dipoleCorr%addStressDc(st)
    end if

  end subroutine getStress_

end module test_dftb_dipolecorr
