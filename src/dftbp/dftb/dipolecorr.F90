!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'
#:include 'error.fypp'

!> Implements a dipole correction for neutral supercell calculations
module dftbp_dftb_dipolecorr
  use dftbp_common_accuracy, only : dp, elecTolMax
  use dftbp_common_constants, only : pi
  use dftbp_common_status, only : TStatus
  use dftbp_math_simplealgebra, only : determinant33
  implicit none (type, external)

  private
  public :: TDipoleCorr, TDipoleCorr_init, TDipoleCorrInput, ensureCorrRequirements

  !> Input settings for correction
  type :: TDipoleCorrInput

    !> Index of the lattice vector, which is normal to the slab
    integer :: iNormalVec = 3

    !> Index of the vector component, which represents the normal direction
    integer :: iNormalComp = 3

    !> Position of the dipole correction layer
    real(dp) :: z0 = 0.0_dp

  end type TDipoleCorrInput


  !> Type containing correction parameters
  type, extends(TDipoleCorrInput) :: TDipoleCorr
    private
    !> Cell length along normal direction
    real(dp) :: cellHeight_ = 0.0_dp
    !> Cell volume
    real(dp) :: cellVol_ = 0.0_dp
    !> Z components of atomic coodinates
    real(dp), allocatable :: zCoords_(:)
    !> Z component of dipole moment on plane
    real(dp) :: dipoleZ_ = 0.0_dp
  contains
    procedure :: updateLatVecs => TDipoleCorr_updateLatVecs
    procedure :: updateCoords => TDipoleCorr_updateCoords
    procedure :: updateCharges => TDipoleCorr_updateCharges
    procedure :: getShiftPerAtom => TDipoleCorr_getShiftPerAtom
    procedure :: getPotential => TDipoleCorr_getPotential
    procedure :: addPotentialGradient => TDipoleCorr_addPotentialGradient
    procedure :: addEnergyPerAtom => TDipoleCorr_addEnergyPerAtom
    procedure :: addForceDc => TDipoleCorr_addForceDc
    procedure :: addStressDc => TDipoleCorr_addStressDc
    procedure :: addEnergyPerAtomXlbomd => TDipoleCorr_addEnergyPerAtomXlbomd
    procedure :: addForceDcXlbomd => TDipoleCorr_addForceDcXlbomd
    procedure :: addStressDcXlbomd => TDipoleCorr_addStressDcXlbomd
  end type TDipoleCorr

contains


  !> Check fulfillment of the requirements for using the dipole correction as implemented
  subroutine ensureCorrRequirements(this, errStatus, latVecs, netCharge)

    !> Instance
    class(TDipoleCorrInput), intent(in) :: this

    !> Error status
    type(TStatus), intent(out) :: errStatus

    !> Lattice vectors
    real(dp), intent(in), optional :: latVecs(:,:)

    !> System charge
    real(dp), intent(in), optional :: netCharge

    real(dp) :: proj(3), vec(3)

    @:ASSERT(present(latVecs) .or. present(netCharge))

    if (present(latVecs)) then
      ! components of the lattice vectors along the normal direction
      proj(:) = abs(latVecs(this%iNormalComp, :))
      if (count(proj > 1E-12_dp) /= 1 .or. proj(this%iNormalVec) < 1E-12_dp) then
        @:RAISE_ERROR(errStatus, -1, "Dipole correction only applicable if only one lattice vector&
            & (the slab normal vector) has non-zero z-component")
      end if
      ! components of the slab normal vector apart of the normal direction
      vec(:) = latVecs(:, this%iNormalVec)
      vec(this%iNormalComp) = 0.0_dp
      if (any(abs(vec) > 1E-12_dp)) then
        @:RAISE_ERROR(errStatus, -1, "Dipole correction only applicable if the slab normal vector&
            & has vanishing components apart of the normal direction")
      end if
    end if

    if (present(netCharge)) then
      if (abs(netCharge) > elecTolMax) then
        @:RAISE_ERROR(errStatus, -1, "Dipole correction only applicable for charge neutral systems")
      end if
    end if

  end subroutine ensureCorrRequirements


  !> Initialise type
  subroutine TDipoleCorr_init(this, inp)

    !> Instance
    type(TDipoleCorr), intent(out) :: this

    !> Input settings
    type(TDipoleCorrInput), intent(in) :: inp

    this%iNormalVec = inp%iNormalVec
    this%iNormalComp = inp%iNormalComp
    this%z0 = inp%z0

  end subroutine TDipoleCorr_init


  !> Modify lattice vectors of the system
  subroutine TDipoleCorr_updateLatVecs(this, latVecs, errStatus)

    !> Instance
    class(TDipoleCorr), intent(inout) :: this

    !> Lattice vectors
    real(dp), intent(in) :: latVecs(:,:)

    !> Error status
    type(TStatus), intent(out) :: errStatus

    call ensureCorrRequirements(this, errStatus, latvecs=latVecs)
    @:PROPAGATE_ERROR(errStatus)
    this%cellHeight_ = latVecs(this%iNormalComp, this%iNormalVec)
    this%cellVol_ = abs(determinant33(latVecs))

  end subroutine TDipoleCorr_updateLatVecs


  !> Modify atomic coordinates of the system
  subroutine TDipoleCorr_updateCoords(this, coords0)

    !> Instance
    class(TDipoleCorr), intent(inout) :: this

    !> Central cell coordinates
    real(dp), intent(in) :: coords0(:,:)

    this%zCoords_ = foldedZCoords_(coords0, this%iNormalComp, this%z0, this%cellHeight_)

  end subroutine TDipoleCorr_updateCoords


  !> Modify atomic charges of the system
  subroutine TDipoleCorr_updateCharges(this, dQAtom, errStatus)

    !> Instance
    class(TDipoleCorr), intent(inout) :: this

    !> Atomic charges
    real(dp), intent(in) :: dQAtom(:)

    !> Error status
    type(TStatus), intent(out) :: errStatus

    integer :: nAtom

    call ensureCorrRequirements(this, errStatus, netCharge=sum(dQAtom))
    @:PROPAGATE_ERROR(errStatus)
    nAtom = size(dQAtom)
    this%dipoleZ_ = sum((this%zCoords_ - (this%z0 + this%cellHeight_ / 2.0_dp)) * dQAtom)

  end subroutine TDipoleCorr_updateCharges


  !> Return atomic site potential shifts
  subroutine TDipoleCorr_getShiftPerAtom(this, shiftPerAtom)

    !> Instance
    class(TDipoleCorr), intent(in) :: this

    !> Resulting shifts
    real(dp), intent(out) :: shiftPerAtom(:)

    shiftPerAtom(:) = dipoleCorrectionPot_(this%zCoords_, this%z0, this%dipoleZ_, this%cellVol_,&
        & this%cellHeight_)

  end subroutine TDipoleCorr_getShiftPerAtom


  !> Get z-component of electrostatic potential at specified coordinates
  subroutine TDipoleCorr_getPotential(this, coords0, potentials)

    !> Instance
    class(TDipoleCorr), intent(in) :: this

    !> Sites to obtain potential
    real(dp), intent(in) :: coords0(:,:)

    !> Resulting potentials at sites
    real(dp), intent(out) :: potentials(:)

    real(dp), allocatable :: zCoords_(:)

    zCoords_ = foldedZCoords_(coords0, this%iNormalComp, this%z0, this%cellHeight_)
    potentials(:) = dipoleCorrectionPot_(zCoords_, this%z0, this%dipoleZ_, this%cellVol_,&
        & this%cellHeight_)

  end subroutine TDipoleCorr_getPotential


  !> Adds the gradient of the potential of the correction at arbitrary points: constant along the
  !! normal direction (apart from the jump at the correction layer)
  subroutine TDipoleCorr_addPotentialGradient(this, gradients)

    !> Instance
    class(TDipoleCorr), intent(in) :: this

    !> Gradient of the potential at each point
    real(dp), intent(inout) :: gradients(:,:)

    gradients(this%iNormalComp, :) = gradients(this%iNormalComp, :)&
        & + 4.0_dp * pi / this%cellVol_ * this%dipoleZ_

  end subroutine TDipoleCorr_addPotentialGradient


  !> Adds energy contributions to each atom from the correction
  subroutine TDipoleCorr_addEnergyPerAtom(this, deltaQAtom, energyPerAtom)

    !> Instance
    class(TDipoleCorr), intent(in) :: this

    !> Atomic charges
    real(dp), intent(in) :: deltaQAtom(:)

    !> Energy associated with each atom
    real(dp), intent(inout) :: energyPerAtom(:)

    energyPerAtom(:) = energyPerAtom &
        & + 0.5_dp * deltaQAtom * dipoleCorrectionPot_(this%zCoords_, this%z0, this%dipoleZ_,&
        & this%cellVol_, this%cellHeight_)

  end subroutine TDipoleCorr_addEnergyPerAtom


  !> Adds force contributions to each atom from the correction
  subroutine TDipoleCorr_addForceDc(this, forces, deltaQAtom)

    !> Instance
    class(TDipoleCorr), intent(in) :: this

    !> Forces acting on each atom
    real(dp), intent(inout) :: forces(:,:)

    !> Atomic charges
    real(dp), intent(in) :: deltaQAtom(:)

    forces(this%iNormalComp, :) = &
        & forces(this%iNormalComp, :) + 4.0_dp * pi / this%cellVol_ * this%dipoleZ_ * deltaQAtom

  end subroutine TDipoleCorr_addForceDc


  !> Adds stress contributions from the correction: of the energy E = 2 pi D^2 / V at fixed
  !! charges (see addEnergyStress_)
  subroutine TDipoleCorr_addStressDc(this, st)

    !> Instance
    class(TDipoleCorr), intent(in) :: this

    !> Stress tensor
    real(dp), intent(inout) :: st(:,:)

    call addEnergyStress_(st, this%iNormalComp, 2.0_dp * pi * this%dipoleZ_**2 / this%cellVol_,&
        & this%cellVol_)

  end subroutine TDipoleCorr_addStressDc


  !> Energy of the functional linearised around the input charges n (extended Lagrangian / shadow
  !! potential): 1/2 sum_A (2 q_A - n_A) V_A[n], with q the output charges. The stored dipole is
  !! that of the input charges (updateCharges is called with n in this mode). Reduces to
  !! addEnergyPerAtom for q = n.
  subroutine TDipoleCorr_addEnergyPerAtomXlbomd(this, dQInAtom, dQOutAtom, energyPerAtom)

    !> Instance
    class(TDipoleCorr), intent(in) :: this

    !> Net input charge of each atom
    real(dp), intent(in) :: dQInAtom(:)

    !> Net output charge of each atom
    real(dp), intent(in) :: dQOutAtom(:)

    !> Energy associated with each atom
    real(dp), intent(inout) :: energyPerAtom(:)

    energyPerAtom(:) = energyPerAtom + 0.5_dp * (2.0_dp * dQOutAtom - dQInAtom)&
        & * dipoleCorrectionPot_(this%zCoords_, this%z0, this%dipoleZ_, this%cellVol_,&
        & this%cellHeight_)

  end subroutine TDipoleCorr_addEnergyPerAtomXlbomd


  !> Derivative of the linearised functional E = 4 pi / V (D[q] D[n] - 1/2 D[n]^2) with respect to
  !! the atomic coordinates at fixed input (n) and output (q) charges, D[x] = sum_A (z_A - z_c) x_A:
  !! dE/dz_A = 4 pi / V (D[n] (q_A - n_A) + D[q] n_A). Reduces to addForceDc for q = n.
  subroutine TDipoleCorr_addForceDcXlbomd(this, forces, dQInAtom, dQOutAtom)

    !> Instance
    class(TDipoleCorr), intent(in) :: this

    !> Forces acting on each atom (derivatives of the energy with respect to the coordinates)
    real(dp), intent(inout) :: forces(:,:)

    !> Net input charge of each atom
    real(dp), intent(in) :: dQInAtom(:)

    !> Net output charge of each atom
    real(dp), intent(in) :: dQOutAtom(:)

    real(dp) :: dipoleOut

    dipoleOut = sum((this%zCoords_ - (this%z0 + this%cellHeight_ / 2.0_dp)) * dQOutAtom)
    forces(this%iNormalComp, :) = forces(this%iNormalComp, :) + 4.0_dp * pi / this%cellVol_&
        & * (this%dipoleZ_ * (dQOutAtom - dQInAtom) + dipoleOut * dQInAtom)

  end subroutine TDipoleCorr_addForceDcXlbomd


  !> Adds the stress of the linearised functional E = 4 pi / V (D[q] D[n] - 1/2 D[n]^2) at fixed
  !! input (n) and output (q) charges. Reduces to addStressDc for q = n.
  subroutine TDipoleCorr_addStressDcXlbomd(this, st, dQOutAtom)

    !> Instance
    class(TDipoleCorr), intent(in) :: this

    !> Stress tensor
    real(dp), intent(inout) :: st(:,:)

    !> Net output charge of each atom
    real(dp), intent(in) :: dQOutAtom(:)

    real(dp) :: dipoleOut

    dipoleOut = sum((this%zCoords_ - (this%z0 + this%cellHeight_ / 2.0_dp)) * dQOutAtom)
    call addEnergyStress_(st, this%iNormalComp, 4.0_dp * pi / this%cellVol_&
        & * (dipoleOut * this%dipoleZ_ - 0.5_dp * this%dipoleZ_**2), this%cellVol_)

  end subroutine TDipoleCorr_addStressDcXlbomd


  ! Internal routines

  !> Folds z component of atomic coordinates with respect to the correction plane
  pure function foldedZCoords_(coords0, iNormalComp, z0, cellHeight_) result(zCoords_)

    !> Atomic coordinates for central cell atoms
    real(dp), intent(in) :: coords0(:,:)

    !> Cartesian component to fold
    integer, intent(in) :: iNormalComp

    !> Plane position to fold with respect to
    real(dp), intent(in) :: z0

    !> Length of cell normal to plane
    real(dp), intent(in) :: cellHeight_

    real(dp) :: zCoords_(size(coords0, dim=2))

    zCoords_(:) = modulo(coords0(iNormalComp, :) - z0, cellHeight_) + z0

  end function foldedZCoords_


  !> Potential from dipole correction
  pure function dipoleCorrectionPot_(zCoords_, z0, dipoleZ_, cellVol_, cellHeight_) result(pot)

    !> Z part of charge coordinates
    real(dp), intent(in) :: zCoords_(:)

    !> Plane distance along z
    real(dp), intent(in) :: z0

    !> Dipole moment along z
    real(dp), intent(in) :: dipoleZ_

    !> Cell volume
    real(dp), intent(in) :: cellVol_

    !> Cell length
    real(dp), intent(in) :: cellHeight_

    !> Resulting potentials at atom sites
    real(dp) :: pot(size(zCoords_))

    pot(:) = 4.0_dp * pi / cellVol_ * dipoleZ_ * (zCoords_ - (z0 + cellHeight_ / 2.0_dp))

  end function dipoleCorrectionPot_


  !> Adds the stress which belongs to an energy of the correction, proportional to the product of
  !! two dipole moments along the normal direction divided by the volume V (E = 2 pi D^2 / V, or
  !! its linearised form). A strain e along the normal direction scales the dipole moments and V by
  !! (1 + e), giving dE/de = E, a strain along a direction in the plane of the slab scales only V,
  !! giving dE/de = -E (shear strains within the plane change neither). The stress is -1/V dE/de.
  pure subroutine addEnergyStress_(st, iNormalComp, energy, cellVol)

    !> Stress tensor
    real(dp), intent(inout) :: st(:,:)

    !> Cartesian component of the normal direction
    integer, intent(in) :: iNormalComp

    !> Energy of the correction
    real(dp), intent(in) :: energy

    !> Cell volume
    real(dp), intent(in) :: cellVol

    integer :: ii

    do ii = 1, 3
      if (ii == iNormalComp) then
        st(ii, ii) = st(ii, ii) - energy / cellVol
      else
        st(ii, ii) = st(ii, ii) + energy / cellVol
      end if
    end do

  end subroutine addEnergyStress_

end module dftbp_dftb_dipolecorr
