!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include "fortuno_serial.fypp"

module test_dftb_coulomb
  use fortuno_serial, only : suite => serial_suite_item, test_list
  use dftbp_common_accuracy, only : dp
  use dftbp_common_constants, only : pi
  use dftbp_common_environment, only : TEnvironment
  use dftbp_common_status, only : TStatus
  use dftbp_geometry_boundarycond, only : boundaryCondsEnum, TBoundaryConds
  use dftbp_dftb_coulomb, only : TCoulombInput, TCoulomb, TCoulomb_init
  use dftbp_dftb_periodic, only : getCellTranslations, TNeighbourList, TNeighbourlist_init,&
      & updateNeighbourListAndSpecies
  use dftbp_math_simplealgebra, only : invert33, determinant33
  use dftbp_type_commontypes, only : TOrbitals
  $:FORTUNO_SERIAL_IMPORTS()
  implicit none (type, external)

  private
  public :: tests

  !> Lattice vectors (columns) of a triclinic cell holding three point charges, and their positions
  real(dp), parameter :: stressLatVecs(3, 3) = reshape([8.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 9.0_dp,&
      & 0.0_dp, 0.5_dp, 1.0_dp, 10.0_dp], [3, 3])
  real(dp), parameter :: stressCoords(3, 3) = reshape([1.0_dp, 1.0_dp, 1.0_dp, 4.0_dp, 5.0_dp,&
      & 3.0_dp, 6.0_dp, 2.0_dp, 7.0_dp], [3, 3])

  !> Input charges n and output charges q of the linearised (XLBOMD, shadow) form, both neutral
  real(dp), parameter :: shadowInCharges(3) = [0.7_dp, -0.2_dp, -0.5_dp]
  real(dp), parameter :: shadowOutCharges(3) = [0.9_dp, -0.3_dp, -0.6_dp]

  !> Components of the stress tensor checked against the strain derivatives of the energy
  integer, parameter :: strainComps(2, 3) = reshape([1, 1, 3, 3, 1, 2], [2, 3])

  !> Tolerance of the comparison of stress tensors
  real(dp), parameter :: stressTol = 1.0e-9_dp

contains


  $:TEST("coulombderivcluster")
    type(TCoulombInput) :: input
    type(TCoulomb) :: coulomb
    type(TEnvironment) :: env
    type(TNeighbourList) :: neighbourList
    type(TOrbitals) :: orb
    type(TStatus) :: errStatus
    integer, parameter :: nAtom = 2, nSpecies = 1, nShell = 1
    integer, parameter :: species0(nAtom) = 1
    ! x aligned pair
    real(dp), parameter :: coords0(3,nAtom) = reshape([0.0,0.0,0.0,1.0,0.0,0.0],[3,nAtom])
    real(dp), parameter :: qAtom(nAtom) = [+1.0_dp, -1.0_dp]
    real(dp), parameter :: rCellVec(3,1) = 0.0_dp
    real(dp), parameter :: cutOff = 2.0_dp
    real(dp), allocatable :: coords(:,:), invR(:, :, :)
    integer, allocatable :: img2centcell(:), iCellVec(:), species(:)
    integer :: nAllAtom, iAt, iCart

    input%ewaldAlpha = 0.0_dp
    input%tolEwald = 1E-9_dp
    input%boundaryCond = boundaryCondsEnum%cluster

    ! Set up indexing for s-orbitals on the atoms
    allocate(orb%nShell(nSpecies))
    orb%nShell(:) = 1
    allocate(orb%nOrbSpecies(nSpecies))
    orb%nOrbSpecies(:) = 1
    allocate(orb%nOrbAtom(nAtom))
    orb%nOrbAtom(:) = 1
    orb%mShell = maxval(orb%nShell)
    orb%mOrb = maxval(orb%nOrbSpecies)
    orb%nOrbAtom(:) = orb%nOrbSpecies(1)
    orb%nOrb = sum(orb%nOrbAtom)
    allocate(orb%angShell(orb%mShell, nSpecies))
    orb%angShell(:,:) = 0
    allocate(orb%iShellOrb(orb%mOrb, nSpecies))
    orb%iShellOrb(:,:) = 1
    allocate(orb%posShell(orb%mShell+1, nSpecies))
    orb%posShell(1,:) = 1
    orb%posShell(2,:) = 2

    call TNeighbourlist_init(neighbourList, nAtom, 1)

    allocate(coords(3,nAtom))
    allocate(img2CentCell(nAtom))
    allocate(iCellVec(nAtom))
    allocate(species(nAtom))

    call updateNeighbourListAndSpecies(env, coords, species, img2CentCell, iCellVec, neighbourList,&
        & nAllAtom, coords0, species0, cutOff, rCellVec, errStatus)
    @:ASSERT(.not.errStatus%hasError())

    call TCoulomb_init(coulomb, input, env, nAtom)
    call coulomb%updateCoords(env, neighbourList, coords, species)

    call coulomb%updateCharges(env, orb, species, qAtom)

    allocate(invR(nAtom, 3, nAtom), source=0.0_dp)
    do iAt = 1, nAtom
      do iCart = 1, 3
        call coulomb%invRPrime(iCart, iAt, invR(:, iCart, iAt))
      end do
    end do
    write(*,*)
    do iAt = 1, nAtom
      write(*,"(2F20.12)")invR
    end do
    @:ASSERT(all(abs(invR - reshape([-1,+1,0,0,0,0,+1,-1,0,0,0,0],[nAtom, 3,nAtom]))&
        & < epsilon(1.0_dp)))

  $:END_TEST()


  $:TEST("coulombderivperiodic")
    type(TBoundaryConds) :: boundaryConds
    type(TCoulombInput) :: input
    type(TCoulomb) :: coulomb
    type(TEnvironment) :: env
    type(TNeighbourList) :: neighbourList
    type(TOrbitals) :: orb
    type(TStatus) :: errStatus
    integer, parameter :: nAtom = 2, nSpecies = 1, nShell = 1
    integer, parameter :: species0(nAtom) = 1
    ! x aligned pair
    !real(dp), parameter :: coords0(3,nAtom) = reshape([0.0_dp,0.0_dp,0.0_dp,1.0_dp,0.0_dp,0.0_dp],&
    !    & [3,nAtom])
    real(dp), parameter :: coords0(3,nAtom) = reshape([0.0_dp,0.0_dp,0.0_dp,1.1_dp,0.0_dp,0.0_dp],&
        & [3,nAtom])
    real(dp), parameter :: qAtom(nAtom) = [+1, -1], cutOff = 50.0_dp
    real(dp), allocatable :: coords(:,:), invR(:, :, :), cellVecs(:,:), rCellVecs(:,:)
    real(dp), parameter :: latVecs(3,3) = reshape([2,0,0,0,1,0,0,0,1],[3,3])
    integer, allocatable :: img2centcell(:), iCellVec(:), species(:)
    integer :: nAllAtom, iAt, iCart
    real(dp) :: invLatVecs(3,3), recVecs(3,3), vol, V(nAtom)

    input%ewaldAlpha = 0.0_dp
    input%tolEwald = 1E-9_dp
    input%boundaryCond = boundaryCondsEnum%pbc3d

    ! Set up indexing for s-orbitals on the atoms
    allocate(orb%nShell(nSpecies))
    orb%nShell(:) = 1
    allocate(orb%nOrbSpecies(nSpecies))
    orb%nOrbSpecies(:) = 1
    allocate(orb%nOrbAtom(nAtom))
    orb%nOrbAtom(:) = 1
    orb%mShell = maxval(orb%nShell)
    orb%mOrb = maxval(orb%nOrbSpecies)
    orb%nOrbAtom(:) = orb%nOrbSpecies(1)
    orb%nOrb = sum(orb%nOrbAtom)
    allocate(orb%angShell(orb%mShell, nSpecies))
    orb%angShell(:,:) = 0
    allocate(orb%iShellOrb(orb%mOrb, nSpecies))
    orb%iShellOrb(:,:) = 1
    allocate(orb%posShell(orb%mShell+1, nSpecies))
    orb%posShell(1,:) = 1
    orb%posShell(2,:) = 2

    call TNeighbourlist_init(neighbourList, nAtom, 1)

    allocate(coords(3,nAtom))
    allocate(img2CentCell(nAtom))
    allocate(iCellVec(nAtom))
    allocate(species(nAtom))

    invLatVecs(:,:) = latVecs
    call invert33(invLatVecs)
    invLatVecs(:,:) = transpose(invLatVecs)
    recVecs(:,:) = 2.0_dp * pi * invLatVecs
    vol = abs(determinant33(latVecs))
    write(*,*)'Volume', vol

    call TCoulomb_init(coulomb, input, env, nAtom)
    call coulomb%updateLatVecs(latVecs, recVecs, vol)

    call getCellTranslations(cellVecs, rCellVecs, latVecs, invLatVecs, cutOff, boundaryConds)

    call updateNeighbourListAndSpecies(env, coords, species, img2CentCell, iCellVec, neighbourList,&
        & nAllAtom, coords0, species0, cutOff, rCellVecs, errStatus)
    @:ASSERT(.not.errStatus%hasError())

    call coulomb%updateCoords(env, neighbourList, coords0, species0)
    call coulomb%updateCharges(env, orb, species, qAtom)
    call coulomb%updateShifts(env, orb, species, neighbourList%iNeighbour, img2CentCell)
    V(:) = 0.0_dp
    call coulomb%addShiftPerAtom(V)
    write(*,*)'V',V

    allocate(invR(nAtom, 3, nAtom), source=0.0_dp)
    do iAt = 1, nAtom
      do iCart = 1, 3
        call coulomb%invRPrime(env, iCart, iAt, invR(:, iCart, iAt))
      end do
    end do
    write(*,*)
    do iAt = 1, nAtom
      write(*,"(2F20.12)")invR
    end do

    #! @:ASSERT(all(abs(invR - reshape([-1,+1,0,0,0,0,+1,-1,0,0,0,0],[nAtom, 3,nAtom]))&
    !    & < epsilon(1.0_dp)))

    #!@:ASSERT(.false.)

  $:END_TEST()


  !> Stress of the linearised (XLBOMD, shadow) Ewald energy 2 E[q, n] - E[n, n] of a neutral cell
  !! with input charges n and output charges q equals the strain derivative of that energy
  $:TEST("shadowStressNeutralCell")
    real(dp) :: energy, stress(3, 3)
    integer :: iComp

    call getEnergyAndStress_(stressLatVecs, stressCoords, shadowInCharges, 0.2_dp, energy, stress,&
        & outCharges=shadowOutCharges)
    do iComp = 1, size(strainComps, dim=2)
      associate (ii => strainComps(1, iComp), jj => strainComps(2, iComp))
        @:ASSERT(abs(stress(ii, jj) - getStrainDerivative_(stressLatVecs, stressCoords,&
            & shadowInCharges, 0.2_dp, ii, jj, outCharges=shadowOutCharges)) < stressTol)
      end associate
    end do
  $:END_TEST()


  !> Linearised (shadow) energy and stress of a neutral cell are independent of the Ewald parameter
  $:TEST("shadowStressNeutralCellAlpha")
    real(dp) :: energy1, energy2, stress1(3, 3), stress2(3, 3)

    call getEnergyAndStress_(stressLatVecs, stressCoords, shadowInCharges, 0.2_dp, energy1, stress1,&
        & outCharges=shadowOutCharges)
    call getEnergyAndStress_(stressLatVecs, stressCoords, shadowInCharges, 0.3_dp, energy2, stress2,&
        & outCharges=shadowOutCharges)
    @:ASSERT(abs(energy1 - energy2) < 1.0e-9_dp)
    @:ASSERT(all(abs(stress1 - stress2) < stressTol))
  $:END_TEST()


  function tests()
    type(test_list) :: tests

    tests = test_list([&
        suite("coulomb", test_list([&
            $:TEST_ITEMS()
        ]))&
    ])
    $:STOP_ON_MISSING_TEST_ITEMS()

  end function tests


  !> Energy and stress tensor of point charges in a periodic cell from the Ewald sum; with
  !! outCharges those of the linearised (XLBOMD) form around the input charges
  subroutine getEnergyAndStress_(latVecs, coords, charges, alpha, energy, stress, outCharges)

    !> Lattice vectors (columns)
    real(dp), intent(in) :: latVecs(:,:)

    !> Positions of the charges
    real(dp), intent(in) :: coords(:,:)

    !> Charges
    real(dp), intent(in) :: charges(:)

    !> Ewald parameter
    real(dp), intent(in) :: alpha

    !> Electrostatic energy
    real(dp), intent(out) :: energy

    !> Stress tensor
    real(dp), intent(out) :: stress(:,:)

    !> Output charges of the linearised form (charges are then its input charges)
    real(dp), intent(in), optional :: outCharges(:)

    type(TCoulombInput) :: input
    type(TCoulomb) :: coulomb
    type(TEnvironment) :: env
    type(TNeighbourList) :: neighbourList
    type(TOrbitals) :: orb
    real(dp) :: invLatVecs(3, 3), recVecs(3, 3), energies(size(charges))
    integer :: species(size(charges)), iNeighbour(0:0, size(charges)), img2CentCell(size(charges))
    integer :: iAt

    input%ewaldAlpha = alpha
    input%tolEwald = 1.0e-12_dp
    input%boundaryCond = boundaryCondsEnum%pbc3d
    invLatVecs(:,:) = latVecs
    call invert33(invLatVecs)
    recVecs(:,:) = 2.0_dp * pi * transpose(invLatVecs)
    species(:) = 1
    iNeighbour(:,:) = 0
    img2CentCell(:) = [(iAt, iAt = 1, size(charges))]

    call TCoulomb_init(coulomb, input, env, size(charges))
    call coulomb%updateLatVecs(latVecs, recVecs, abs(determinant33(latVecs)))
    call coulomb%updateCoords(env, neighbourList, coords, species)
    call coulomb%updateCharges(env, orb, species, charges)
    call coulomb%updateShifts(env, orb, species, iNeighbour, img2CentCell)
    energies(:) = 0.0_dp
    stress(:,:) = 0.0_dp
    if (present(outCharges)) then
      call coulomb%addEnergy(energies, dQOut=spread(outCharges, 1, 1),&
          & dQOutAtom=outCharges, dQOutShell=spread(outCharges, 1, 1))
      call coulomb%addStress(env, coords, species, iNeighbour, img2CentCell, stress,&
          & dQOutAtom=outCharges)
    else
      call coulomb%addEnergy(energies)
      call coulomb%addStress(env, coords, species, iNeighbour, img2CentCell, stress)
    end if
    energy = sum(energies)

  end subroutine getEnergyAndStress_


  !> Component of the stress tensor as the central finite difference strain derivative of the
  !! energy, -1/V dE/d(strain_ij)
  function getStrainDerivative_(latVecs, coords, charges, alpha, ii, jj, outCharges) result(stress)

    !> Lattice vectors (columns)
    real(dp), intent(in) :: latVecs(:,:)

    !> Positions of the charges
    real(dp), intent(in) :: coords(:,:)

    !> Charges
    real(dp), intent(in) :: charges(:)

    !> Ewald parameter
    real(dp), intent(in) :: alpha

    !> Component of the strain
    integer, intent(in) :: ii, jj

    !> Output charges of the linearised form (charges are then its input charges)
    real(dp), intent(in), optional :: outCharges(:)

    !> Component of the stress tensor
    real(dp) :: stress

    real(dp), parameter :: delta = 1.0e-5_dp
    real(dp) :: strain(3, 3), energyPlus, energyMinus, dummyStress(3, 3)
    integer :: kk

    strain(:,:) = 0.0_dp
    do kk = 1, 3
      strain(kk, kk) = 1.0_dp
    end do
    strain(ii, jj) = strain(ii, jj) + delta
    call getEnergyAndStress_(matmul(strain, latVecs), matmul(strain, coords), charges, alpha,&
        & energyPlus, dummyStress, outCharges=outCharges)
    strain(ii, jj) = strain(ii, jj) - 2.0_dp * delta
    call getEnergyAndStress_(matmul(strain, latVecs), matmul(strain, coords), charges, alpha,&
        & energyMinus, dummyStress, outCharges=outCharges)
    stress = -(energyPlus - energyMinus) / (2.0_dp * delta * abs(determinant33(latVecs)))

  end function getStrainDerivative_


end module test_dftb_coulomb
