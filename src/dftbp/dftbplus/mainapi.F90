!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Main module for the DFTB+ API
module dftbp_dftbplus_mainapi
  use, intrinsic :: iso_fortran_env, only : int64
  use dftbp_common_accuracy, only : dp, lc, mc
  use dftbp_common_coherence, only : checkExactCoherence, checkToleranceCoherence
  use dftbp_common_environment, only : TEnvironment
  use dftbp_common_status, only : TStatus
  use dftbp_geometry_boundarycond, only : boundaryCondsEnum
  use dftbp_dftb_periodic, only : setNeighbourListOrig => setNeighbourList
  use dftbp_dftb_spin, only : qm2ud
  use dftbp_dftbplus_forcetypes, only : forceTypes
  use dftbp_dftbplus_initprogram, only : getMinSccIters, initElectronNumber, initReferenceCharges,&
      & TDftbPlusMain, updateReferenceShellCharges
  use dftbp_dftbplus_main, only : processPerturbations, processGeometry
  use dftbp_dftb_orbitalequiv, only : OrbitalEquiv_reduce
  use dftbp_dftbplus_qdepextpotproxy, only : TQDepExtPotProxy
  use dftbp_io_message, only : error, warning
  use dftbp_timedep_timeprop, only : doTdStep, finalizeDynamics, initializeDynamics
  use dftbp_type_densedescr, only : TDenseDescr
#:if WITH_SCALAPACK
  use dftbp_dftbplus_initprogram, only : getDenseDescBlacs
  use dftbp_extlibs_scalapackfx, only : scalafx_getlocalshape
#:endif
  implicit none (type, external)

  private
  public :: checkSpeciesNames, doOneTdStep, finalizeTimeProp, getAtomicMasses, getCM5Charges
  public :: getCutOff, getElStatPotential, getEnergy, getExtChargeGradients, getGradients
  public :: getGrossCharges, getInputCharges, getLocalKS, getRefCharges, getRefChargesFromAtoms
  public :: getRefChargesFromShells, getRefShellCharges, getSccIterations
  public :: getStressTensor, getTdForces
  public :: initializeTimeProp, nrOfAtoms, nrOfKPoints, nrOfLocalKS, nrOfSpin, setElectronNumber
  public :: setExternalCharges, setExternalEfield, setExternalPotential, setGeometry
  public :: setInputCharges, setNeighbourList, setQDepExtPotProxy, setRefCharges, setSccIterations
  public :: setShadowForces, setStressEvaluation, setMdStep, clearMdStep, isXlbomdPropagated
  public :: setTdCoordsAndVelos
  public :: setTdElectricField, updateDataDependentOnSpeciesOrdering, getChargeDerivatives


  !> Record changes made to the forces routines, if requested, so they can be reset back afterwards
  type TGenericForceChanges
    !> Are settings modified from the DFTB+ init stage
    logical :: areModified = .false.
    !> Is eRho allocated
    logical :: isERhoPrimAllocated
    !> Is the force/derivative array allocated
    logical :: areDerivsAllocated
    !> Are forces on external charges allocated
    logical :: areChrgForcesAllocated
    !> Default for the force evaluation method
    integer :: iForceType
    !> Were forces requested
    logical :: areForcesRequested
  end type TGenericForceChanges


contains

  !> Sets up the atomic geometry
  subroutine setGeometry(env, main, coords, latVecs, coordOrigin)

    !> Instance of computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Atom coordinates
    real(dp), intent(in) :: coords(:,:)

    !> Lattice vectors, if periodic
    real(dp), intent(in), optional :: latVecs(:,:)

    !> Coordinate origin, if periodic. If absent in that case, set to 0,0,0
    real(dp), intent(in), optional :: coordOrigin(:)

    ! Check data is consistent across MPI processes
  #:block DEBUG_CODE

    character(*), parameter :: routine = 'setGeometry'

    call checkToleranceCoherence(env, coords, "coords in "//routine, tol=1.e-10_dp)
    if (present(latVecs)) then
      call checkToleranceCoherence(env, latVecs, "latVecs in "//routine, tol=1.e-10_dp)
      call checkExactCoherence(env, main%tFracCoord, "tFracCoord in "//routine)
    endif
    if (present(coordOrigin)) then
      call checkToleranceCoherence(env, coordOrigin, "coordOrigin in "//routine, tol=1.e-10_dp)
    endif

  #:endblock DEBUG_CODE

    @:ASSERT(size(coords,1) == 3)

    main%coord0(:,:) = coords
    main%tCoordsChanged = .true.
    if (present(latVecs)) then
      main%latVec(:,:) = latVecs
      main%tLatticeChanged = .true.
      if (present(coordOrigin)) then
        main%origin = coordOrigin
      else
        main%origin = [0.0_dp,0.0_dp,0.0_dp]
      end if
    else
      main%tLatticeChanged = .false.
      @:ASSERT(.not.present(coordOrigin))
    end if

  end subroutine setGeometry


  !> Explicitly set the neighbour list instead of calculating it in DFTB+
  subroutine setNeighbourList(env, main, nNeighbour, iNeighbour, neighDist, cutOff,&
      & coordNeighbours, neighbour2CentCell)

    !> Instance of computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), target, intent(inout) :: main

    !> Number of neighbours of an atom in the central cell
    integer, intent(in) :: nNeighbour(:)

    !> References to the neighbour atoms for an atom in the central cell
    integer, intent(in) :: iNeighbour(:,:)

    !> Distances to the neighbour atoms for an atom in the central cell
    real(dp), intent(in) :: neighDist(:,:)

    !> Cutoff distance used for this neighbour list
    real(dp), intent(in) :: cutOff

    !> Coordinates of all neighbours
    real(dp), intent(in) :: coordNeighbours(:,:)

    !> Mapping between neighbour reference and atom index in the central cell
    integer, intent(in) :: neighbour2CentCell(:)

    @:ASSERT(size(nNeighbour) == main%nAtom)
    @:ASSERT(size(neighbour2CentCell) == size(coordNeighbours, dim=2))

    if (allocated(main%electronDynamics)) then
      call error("Not implemented: Cannot set the neighbour list when time propagation is enabled")
    end if
    if (main%tLocalCurrents) then
      call error("Not implemented: Cannot set the neighbour list when local bond-currents should be&
          & computed")
    end if

    call setNeighbourListOrig(main%neighbourList, env, nNeighbour, iNeighbour, neighDist, cutOff,&
        & main%coord0, main%species0, coordNeighbours, neighbour2CentCell, main%rCellVec,&
        & main%nAllAtom, main%img2CentCell, main%iCellVec, main%coord, main%species)
    main%areNeighSetExternal = .true.
    main%tCoordsChanged = .true.

  end subroutine setNeighbourList


  !> Returns the free energy of the system at finite temperature
  subroutine getEnergy(env, main, merminEnergy)

    !> Instance of computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Resulting energy
    real(dp), intent(out) :: merminEnergy

    integer :: iDet

    call recalcGeometry(env, main)
    iDet = size(main%dftbEnergy)
    merminEnergy = main%dftbEnergy(iDet)%EMermin

  end subroutine getEnergy


  !> Get forces on atoms
  subroutine getGradients(env, main, gradients)

    !> Instance of computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Resulting gradients wrt atom positions
    real(dp), intent(out) :: gradients(:,:)

    type(TGenericForceChanges) :: oldSettings

    @:ASSERT(size(gradients,1) == 3)

    if (.not. main%tForces) then
      call genericGradientInit(env, main, oldSettings)
    end if

    call recalcGeometry(env, main)
    gradients(:,:) = main%derivs

    if (oldSettings%areModified) then
      call resetGradientSettings(main, oldSettings)
      main%tForces = .false.
    end if

  end subroutine getGradients


  !> Get stress tensor for unit cell
  !!
  !! A geometry that was evaluated without the stress (switched off with setStressEvaluation, or
  !! not requested at the initialisation) is evaluated a second time.
  subroutine getStressTensor(env, main, stress)

    !> Instance of computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Resulting stress tensor
    real(dp), intent(out) :: stress(:,:)

    type(TGenericForceChanges) :: oldSettings

    @:ASSERT(all(shape(stress) == [3,3]))

    if (.not. main%tPeriodic) then
      call error("Stress tensor currently not available for this boundary condition")
      ! check for excited state periodic ?
    end if

    if (.not. (main%tCoordsChanged .or. main%tLatticeChanged .or. main%isStressOfGeometry)) then
      if (isXlbomdPropagated(main)) then
        call error("getStressTensor: the stress of this geometry was not evaluated, and evaluating&
            & it again would not repeat the MD step (SCC charges propagated by DFTB+); switch the&
            & stress on with setStressEvaluation before the geometry is evaluated")
      end if
      main%tCoordsChanged = .true.
    end if

    if (.not. main%tStress .and. (main%tCoordsChanged .or. main%tLatticeChanged)) then
      call genericGradientInit(env, main, oldSettings)
      main%tLatticeChanged = .true.
      main%tStress = .true.
    end if

    call recalcGeometry(env, main)
    stress(:,:) = main%totalStress

    if (oldSettings%areModified) then
      call resetGradientSettings(main, oldSettings)
      main%tStress = .false.
    end if

  end subroutine getStressTensor


  !> Generic initialisation for analytical first derivative data structures
  subroutine genericGradientInit(env, main, oldSettings)

    !> Instance of computational environment
    type(TEnvironment), intent(inout) :: env

    !> DFTB+ instance
    type(TDftbPlusMain), intent(inout) :: main

    !> Previous settings before being changed
    type(TGenericForceChanges), intent(out) :: oldSettings

    if (allocated(main%reks) .or. main%isHybridXc .or. main%deltaDftb%isNonAufbau .or. main%tNegf)&
        & then
      call error("Derivatives currently not available for this calculation type via API&
          & initialisation")
    end if

    @:ASSERT(.not.oldSettings%areModified)
    oldSettings%areModified = .true.

    oldSettings%isERhoPrimAllocated = allocated(main%ERhoPrim)
    if (.not.oldSettings%isERhoPrimAllocated) then
      allocate(main%ERhoPrim(size(main%rhoPrim, dim=1)), source=0.0_dp)
    end if

    oldSettings%areDerivsAllocated = allocated(main%derivs)
    if (.not.oldSettings%areDerivsAllocated) then
      allocate(main%derivs(3, main%nAtom), source=0.0_dp)
    end if

    oldSettings%areChrgForcesAllocated = allocated(main%chrgForces)
    if (main%tExtChrg .and. .not. oldSettings%areChrgForcesAllocated) then
      allocate(main%chrgForces(3, main%nExtChrg), source=0.0_dp)
    end if

    oldSettings%iForceType = main%forceType
    main%forceType = forceTypes%orig
    oldSettings%areForcesRequested = main%tForces
    main%tForces = .true.

    ! mark coordinates as tainted, forcing re-evaluation
    main%tCoordsChanged = .true.

    call warning(env%stdOut,&
        & ["Generic derivatives settings initialised inside API and property requested.",&
        & "For more control, setup forces at calculation initialisation.              "])

  end subroutine genericGradientInit


  !> Put derivative-related memory and settings back to original state
  subroutine resetGradientSettings(main, oldSettings)

    !> DFTB+ instance
    type(TDftbPlusMain), intent(inout) :: main

    !> Previous settings
    type(TGenericForceChanges), intent(inout) :: oldSettings

    if (.not.oldSettings%areModified) return

    if (.not.oldSettings%isERhoPrimAllocated .and. allocated(main%ERhoPrim))&
        & deallocate(main%ERhoPrim)
    if (.not.oldSettings%areDerivsAllocated .and. allocated(main%derivs)) deallocate(main%derivs)
    if (.not.oldSettings%areChrgForcesAllocated .and. allocated(main%chrgForces))&
        & deallocate(main%chrgForces)
    main%forceType = oldSettings%iForceType
    main%tForces = oldSettings%areForcesRequested

    oldSettings%areModified = .false.

  end subroutine resetGradientSettings


  !> Get the gross (Mulliken projected) charges for atoms wrt neutral atoms
  subroutine getGrossCharges(env, main, atomCharges)

    !> Instance of computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Resulting charges
    real(dp), intent(out) :: atomCharges(:)

    call recalcGeometry(env, main)
    atomCharges(:) = sum(main%q0(:, :, 1) - main%qOutput(:, :, 1), dim=1)

    !> Pass to the charges of the excited state if relevant
    if (main%isLinResp) then
      atomCharges(:) = atomCharges(:) + main%dQAtomEx(:)
    end if

  end subroutine getGrossCharges


  !> Get the CM5 charges
  subroutine getCM5Charges(env, main, atomCharges)

    !> Instance of computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Resulting charges
    real(dp), intent(out) :: atomCharges(:)

    !> Handle the case that CM5 was not added in the input
    if (.not. allocated(main%cm5Cont)) then
      call error("CM5 analysis has not been carried out.")
    end if

    call recalcGeometry(env, main)
    if (.not. allocated(main%cm5Cont%cm5)) then
      call error("CM5 could not be calculated.")
    end if
    atomCharges(:) = sum(main%q0(:, :, 1) - main%qOutput(:, :, 1), dim=1) + main%cm5Cont%cm5

    !> Pass to the charges of the excited state if relevant
    if (main%isLinResp) then
      atomCharges(:) = atomCharges + main%dQAtomEx
    end if

  end subroutine getCM5Charges


  !> Get the reference charges for neutral atoms (shell resolved)
  subroutine getRefCharges(main, q0)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> Reference charges (atomic orbitals, atoms, spin channels)
    real(dp), intent(out) :: q0(:,:,:)

    q0(:,:,:) = main%q0

  end subroutine getRefCharges


  !> Set the reference charges for neutral atoms (shell resolved)
  !!
  !! The SCC input populations are shifted by the change of the reference charges, so that the net
  !! charges the next SCC cycle starts from are unchanged. Exception: populations read from file
  !! (ReadInitialCharges) belong to the reference charges of the run that wrote the file, while the
  !! instance is initialised with those of the neutral atoms. The first call after reading hands
  !! over the reference charges of the restart and leaves the populations as read; shifting them
  !! would start the SCC with the change of the reference charges missing from every net charge.
  !!
  !! The populations stored by the extended Lagrangian integrator (Xlbomd block in the Hamiltonian,
  !! MD driven through the API) are deliberately not shifted: the input it propagates for the next
  !! step keeps its populations, so the change of the reference charges enters the net charges of
  !! that input. This equals an integrator of populations outside DFTB+ that sets the input before
  !! the reference charges. Shifting the history to keep its net charges instead moves the
  !! propagated charges away from that by up to 1e-3 e per step when a potentiostat changes the
  !! reference charges of electrode atoms every step.
  subroutine setRefCharges(env, main, q0)

    !> Computational enviroment instance
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Reference charges (atomic orbitals, atoms, spin channels)
    real(dp), intent(in) :: q0(:,:,:)

    real(dp), allocatable :: qInpUpDown(:,:,:)

    ! Check data is consistent across MPI processes
  #:block DEBUG_CODE

    character(*), parameter :: routine = 'setRefCharges'

    call checkExactCoherence(env, q0, "Reference charges in "//routine)

  #:endblock DEBUG_CODE

    if (allocated(main%qInput)) then
      if (main%isQInputAsRead) then
        main%isQInputAsRead = .false.
      else
        main%qInput(:,:,:) = main%qInput + q0 - main%q0
        ! The reduced input charges of the mixer are in the up/down representation
        qInpUpDown = main%qInput
        if (main%nSpin == 2) then
          call qm2ud(qInpUpDown)
        end if
        call OrbitalEquiv_reduce(qInpUpDown, main%iEqOrbitals, main%orb,&
            & main%qInpRed(1:main%nIneqOrb))
      end if
    end if
    main%q0(:,:,:) = q0

    call updateReferenceShellCharges(main%qShell0, main%q0, main%orb, main%nAtom, main%species0)

    ! force a recalculation, as internal electrostatic potential and energies have changed
    main%tCoordsChanged = .true.
    if (main%tPeriodic) then
      main%tLatticeChanged = .true.
    end if
    call recalcGeometry(env, main)

  end subroutine setRefCharges


  !> Orbital resolved reference charges from one reference charge (effective Z) per atom
  !!
  !! In shell resolved SCC the shells of an atom enter separately, so the change of each atom's
  !! reference charge is distributed over its shells in proportion to the shell occupations of the
  !! neutral atom (the reference occupations of its species); each group of shells with a common
  !! Hubbard U thereby receives its neutral share, and a shell that is empty in the neutral atom
  !! stays unchanged. Within a shell the change is spread equally over the orbitals. Otherwise only
  !! the atomic sum enters and, as before, the reference charge is placed on the first orbital of
  !! the atom.
  subroutine getRefChargesFromAtoms(main, atomZ0, q0)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> Reference charge of each atom
    real(dp), intent(in) :: atomZ0(:)

    !> Reference charges (atomic orbitals, atoms, spin channels)
    real(dp), intent(out) :: q0(:,:,:)

    integer :: iAt, iSp, iSh, iOrbStart, iOrbEnd
    real(dp) :: dZ, n0Atom

    @:ASSERT(size(atomZ0) == main%nAtom)

    if (.not. main%isShellResolvedScc) then
      q0(:,:,:) = 0.0_dp
      q0(1,:,1) = atomZ0
      return
    end if

    q0(:,:,:) = main%q0
    do iAt = 1, main%nAtom
      iSp = main%species0(iAt)
      dZ = atomZ0(iAt) - sum(main%q0(:, iAt, 1))
      n0Atom = sum(main%referenceN0(:main%orb%nShell(iSp), iSp))
      if (abs(n0Atom) <= epsilon(1.0_dp)) then
        q0(1, iAt, 1) = q0(1, iAt, 1) + dZ
        cycle
      end if
      do iSh = 1, main%orb%nShell(iSp)
        iOrbStart = main%orb%posShell(iSh, iSp)
        iOrbEnd = main%orb%posShell(iSh + 1, iSp) - 1
        q0(iOrbStart:iOrbEnd, iAt, 1) = q0(iOrbStart:iOrbEnd, iAt, 1)&
            & + dZ * main%referenceN0(iSh, iSp) / (n0Atom * real(iOrbEnd - iOrbStart + 1, dp))
      end do
    end do

  end subroutine getRefChargesFromAtoms


  !> Orbital resolved reference charges from the reference charges of the shells, spread equally
  !! over the orbitals of each shell
  subroutine getRefChargesFromShells(main, shellZ0, q0)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> Reference charge of each shell: the shells of the first atom in the order of the basis, then
    !! those of the second atom, etc.
    real(dp), intent(in) :: shellZ0(:)

    !> Reference charges (atomic orbitals, atoms, spin channels)
    real(dp), intent(out) :: q0(:,:,:)

    integer :: iAt, iSp, iSh, iOrbStart, iOrbEnd, ind

    if (size(shellZ0) /= sum(main%orb%nShell(main%species0))) then
      call error("Reference shell charges: wrong number of shells")
    end if

    q0(:,:,:) = main%q0
    ind = 0
    do iAt = 1, main%nAtom
      iSp = main%species0(iAt)
      do iSh = 1, main%orb%nShell(iSp)
        ind = ind + 1
        iOrbStart = main%orb%posShell(iSh, iSp)
        iOrbEnd = main%orb%posShell(iSh + 1, iSp) - 1
        q0(iOrbStart:iOrbEnd, iAt, 1) = shellZ0(ind) / real(iOrbEnd - iOrbStart + 1, dp)
      end do
    end do

  end subroutine getRefChargesFromShells


  !> Reference charges of the shells: the shells of the first atom in the order of the basis, then
  !! those of the second atom, etc.
  subroutine getRefShellCharges(main, shellZ0)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> Reference charge of each shell
    real(dp), intent(out) :: shellZ0(:)

    integer :: iAt, nShell, ind

    if (size(shellZ0) /= sum(main%orb%nShell(main%species0))) then
      call error("Reference shell charges: wrong number of shells")
    end if

    ind = 0
    do iAt = 1, main%nAtom
      nShell = main%orb%nShell(main%species0(iAt))
      shellZ0(ind + 1 : ind + nShell) = main%qShell0(:nShell, iAt)
      ind = ind + nShell
    end do

  end subroutine getRefShellCharges


  !> Net atomic charges of the current SCC input, sum over orbitals of (q0 - qInput).
  !!
  !! These are the charges the next SCC cycle starts from (after a converged cycle: the input
  !! charges of its last iteration). Does not trigger a calculation.
  subroutine getInputCharges(main, atomCharges)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> Net atomic charges (electron excess negative)
    real(dp), intent(out) :: atomCharges(:)

    if (.not. allocated(main%qInput)) then
      call error("getInputCharges: no SCC input charges available")
    end if
    atomCharges(:) = sum(main%q0(:,:,1) - main%qInput(:,:,1), dim=1)

  end subroutine getInputCharges


  !> Sets the net atomic charges from which the next SCC cycle starts (SCC charge
  !! extrapolation/prediction).
  !!
  !! The change of each atom's population is distributed over its orbitals in proportion to the
  !! reference occupation q0, so this is exact for models where only the atomic charge enters the
  !! SCC (no shell resolved SCC). Does not trigger a calculation; the reference charges q0 are
  !! unchanged. Refused while DFTB+ propagates the input charges itself (Xlbomd/XlbomdFast in the
  !! Hamiltonian), as setSccIterations is.
  subroutine setInputCharges(env, main, atomCharges)

    !> Computational enviroment instance
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Net atomic charges (electron excess negative)
    real(dp), intent(in) :: atomCharges(:)

    integer :: iAt
    real(dp) :: q0Sum, dPop

  #:block DEBUG_CODE

    character(*), parameter :: routine = 'setInputCharges'

    call checkExactCoherence(env, atomCharges, "Input charges in "//routine)

  #:endblock DEBUG_CODE

    if (.not. (main%tSccCalc .and. allocated(main%qInput) .and. allocated(main%uniqHubbU))) then
      call error("setInputCharges: requires an SCC calculation")
    end if
    if (main%nSpin /= 1 .or. allocated(main%qBlockIn) .or. allocated(main%qiBlockIn)) then
      call error("setInputCharges: only spin unpolarised calculations without block charges are&
          & supported")
    end if
    if (main%isShellResolvedScc) then
      call error("setInputCharges: unsupported for shell resolved models")
    end if
    if (isXlbomdPropagated(main)) then
      call error("setInputCharges: the SCC input charges are set by the extended Lagrangian&
          & propagation (Xlbomd/XlbomdFast in the Hamiltonian)")
    end if

    do iAt = 1, size(atomCharges)
      q0Sum = sum(main%q0(:, iAt, 1))
      dPop = (q0Sum - atomCharges(iAt)) - sum(main%qInput(:, iAt, 1))
      if (abs(q0Sum) > epsilon(1.0_dp)) then
        main%qInput(:, iAt, 1) = main%qInput(:, iAt, 1) + dPop * main%q0(:, iAt, 1) / q0Sum
      else
        main%qInput(1, iAt, 1) = main%qInput(1, iAt, 1) + dPop
      end if
    end do
    call OrbitalEquiv_reduce(main%qInput, main%iEqOrbitals, main%orb,&
        & main%qInpRed(1:main%nIneqOrb))

    ! net charges set by the caller are kept by the next setRefCharges, also directly after reading
    ! charges from file
    main%isQInputAsRead = .false.

  end subroutine setInputCharges


  !> Maximal number of SCC iterations per geometry and whether a cycle that is not converged after
  !! them is an error
  subroutine getSccIterations(main, maxSccIter, isSccConvRequired)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> Maximal number of SCC iterations
    integer, intent(out) :: maxSccIter

    !> Is SCC convergence required (an unconverged cycle stops the program) or only warned about?
    logical, intent(out) :: isSccConvRequired

    maxSccIter = main%maxSccIter
    isSccConvRequired = main%isSccConvRequired

  end subroutine getSccIterations


  !> Sets the maximal number of SCC iterations per geometry and whether convergence is required.
  !!
  !! Meant for predictor-corrector MD drivers that run a fixed, small number of SCC iterations per
  !! step from extrapolated charges (setInputCharges). Energies and forces of an unconverged cycle
  !! are evaluated with the output charges of its last iteration. Refused above MaxSCCIterations of
  !! the input (the charge mixer keeps that many iterations).
  subroutine setSccIterations(main, maxSccIter, isSccConvRequired)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Maximal number of SCC iterations
    integer, intent(in) :: maxSccIter

    !> Is SCC convergence required?
    logical, intent(in) :: isSccConvRequired

    character(lc) :: msg

    if (.not. main%tSccCalc) then
      call error("setSccIterations: requires an SCC calculation")
    end if
    if (maxSccIter < 1) then
      call error("setSccIterations: at least one SCC iteration is needed")
    end if
    if (maxSccIter > main%maxSccIterInput) then
      write(msg, "(A,I0,A)") "setSccIterations: at most MaxSCCIterations of the input (",&
          & main%maxSccIterInput, ") SCC iterations, the charge mixer keeps that many"
      call error(trim(msg))
    end if
    if (isXlbomdPropagated(main)) then
      call error("setSccIterations: the SCC iterations are set by the extended Lagrangian&
          & propagation of the input (Xlbomd/XlbomdFast in the Hamiltonian)")
    end if
    main%maxSccIter = maxSccIter
    main%minSccIter = min(getMinSccIters(main%tSccCalc, allocated(main%dftbU), main%nSpin),&
        & maxSccIter)
    main%isSccConvRequired = isSccConvRequired
    main%isSccIterSetByApi = .true.

  end subroutine setSccIterations


  !> Switches the extended-Lagrangian (shadow potential) energy and force expressions on or off.
  !!
  !! With them, the potentials stay at the input charges n of the last SCC iteration and energy and
  !! forces are those of the functional linearised around n, evaluated with the output charges q of
  !! that iteration (the expressions DFTB+ uses for its own XLBOMD). The forces of an unconverged
  !! cycle are then the exact derivative of that functional at fixed n, instead of carrying an error
  !! of first order in q - n. Meant for a driver that propagates the charges itself
  !! (setInputCharges, setSccIterations); DFTB+'s own XLBOMD integrator is not used. Refused for the
  !! settings XLBOMD is refused for at the initialisation.
  subroutine setShadowForces(main, isShadow)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Use the shadow potential expressions?
    logical, intent(in) :: isShadow

    if (allocated(main%xlbomdIntegrator)) then
      call error("setShadowForces: DFTB+'s own XLBOMD is active")
    end if
    if (isShadow) then
      if (.not. main%tSccCalc) then
        call error("setShadowForces: requires an SCC calculation")
      end if
      call main%ensureXlbomdReqs("setShadowForces: ")
    end if
    main%isXlbomd = isShadow

  end subroutine setShadowForces


  !> Switches the evaluation of the stress tensor with every geometry off or back on.
  !!
  !! A periodic calculation with forces evaluates the stress with every geometry. A driver that
  !! needs it for some geometries only (or never) can switch it off for the others; energy and
  !! forces are not affected. Switching on restores the setting of the initialisation, i.e. it has
  !! no effect if the stress was not evaluated then. getStressTensor after a geometry evaluated
  !! without the stress evaluates it a second time, as for an instance initialised without stress;
  !! while DFTB+ propagates the SCC charges (Xlbomd/XlbomdFast in the Hamiltonian) it stops with an
  !! error instead, as a second evaluation would not repeat the MD step.
  subroutine setStressEvaluation(main, isEvaluated)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Evaluate the stress with every geometry (if the calculation was initialised with it)?
    logical, intent(in) :: isEvaluated

    main%tStress = isEvaluated .and. main%isStressAvailable

  end subroutine setStressEvaluation


  !> Sets the number of the MD step that the next evaluation of a geometry belongs to.
  !!
  !! Used by the extended Lagrangian propagation of the SCC charges for an MD driven through the API
  !! (Xlbomd/XlbomdFast in the Hamiltonian), without effect otherwise. Relative to the last
  !! evaluated step, the same number evaluates that step again as before (e.g. the set-up of a
  !! continued run), unless the geometry has changed since (then it starts the propagation over),
  !! the next number advances the propagation, any other number starts it over with converged SCC
  !! cycles. An evaluation without a step number set before it is a converged SCC cycle that leaves
  !! the propagation untouched. A driver passes the number before every evaluation.
  subroutine setMdStep(main, iMdStep)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Number of the MD step
    integer(int64), intent(in) :: iMdStep

    if (isXlbomdPropagated(main)) then
      call main%xlbomdIntegrator%setMdStep(iMdStep)
    end if

  end subroutine setMdStep


  !> Forgets the MD steps evaluated so far: the next evaluation with a step number starts the
  !! extended Lagrangian propagation of the SCC charges (Xlbomd/XlbomdFast in the Hamiltonian) over
  !! with converged SCC cycles, also if its number is the same as or the next after the last one.
  !! Without effect otherwise. For a driver whose geometry changed outside its MD since the last
  !! step, e.g. by a minimisation between two MD runs.
  subroutine clearMdStep(main)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    if (isXlbomdPropagated(main)) then
      call main%xlbomdIntegrator%clearMdStep()
    end if

  end subroutine clearMdStep


  !> Whether DFTB+ propagates the SCC input charges of an MD driven through the API itself
  !! (extended Lagrangian, Xlbomd/XlbomdFast in the Hamiltonian).
  function isXlbomdPropagated(main) result(isPropagated)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> True if the input charges are propagated
    logical :: isPropagated

    isPropagated = .false.
    if (allocated(main%xlbomdIntegrator)) then
      isPropagated = main%xlbomdIntegrator%isDrivenExternally()
    end if

  end function isXlbomdPropagated


  !> Updates the number of electrons to set a net charge
  subroutine setElectronNumber(env, main, nrChrg, nrSpinPol)

    !> Computational enviroment instance
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Total charge
    real(dp), intent(in) :: nrChrg

    !> Spin polarisation
    real(dp), intent(in) :: nrSpinPol

    ! Check data is consistent across MPI processes
  #:block DEBUG_CODE

    character(*), parameter :: routine = 'setElectronNumber'

    call checkExactCoherence(env, nrChrg, "Reference net charge in "//routine)
    call checkExactCoherence(env, nrSpinPol, "Spin polarisation in "//routine)

  #:endblock DEBUG_CODE

    call initElectronNumber(main%q0, nrChrg, nrSpinPol, main%nSpin, main%orb, main%nEl0, main%nEl)

    ! force a recalculation, as internal electrostatic potential and energies have changed
    main%tCoordsChanged = .true.
    if (main%tPeriodic) then
      main%tLatticeChanged = .true.
    end if

  end subroutine setElectronNumber


  !>  Get electrostatic potential at specified points
  subroutine getElStatPotential(env, main, pot, locations, gradients)

    !> Instance of computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Resulting potentials
    real(dp), intent(out) :: pot(:)

    !> Sites to calculate potential
    real(dp), intent(in) :: locations(:,:)

    !> Gradient of the potential at the the locations [3,size(pot)]
    real(dp), intent(out), optional :: gradients(:,:)

    ! Default potential softening
    real(dp) :: epsSoften = 1E-6

    call main%scc%getInternalElStatPotential(pot, env, locations, gradients=gradients,&
        & epsSoften=epsSoften)

  end subroutine getElStatPotential


  !> Sets up an external population independent electrostatic potential.
  !!
  !! Sign convention: charge of electron is considered to be positive.
  !!
  subroutine setExternalPotential(main, atomPot, shellPot, potGrad)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Atomic external potential
    real(dp), intent(in), optional :: atomPot(:)

    !> Shell resolved electrostatic potential
    real(dp), intent(in), optional :: shellPot(:,:)

    !> Gradient of the electrostatic potential
    real(dp), intent(in), optional :: potGrad(:,:)

    ! Using explicit allocation instead of F2003 automatic ones in order to stop eventual
    ! shape mismatches already at this point rather than later deep in the main code
    if (present(atomPot)) then
      if (.not. allocated(main%refExtPot%atomPot)) then
        allocate(main%refExtPot%atomPot(main%nAtom, main%nSpin))
      end if
      @:ASSERT(all(shape(atomPot) == [main%nAtom]))
      main%refExtPot%atomPot(:,1) = atomPot
    end if
    if (present(shellPot)) then
      if (.not. allocated(main%refExtPot%shellPot)) then
        allocate(main%refExtPot%shellPot(main%orb%mShell, main%nAtom,&
            & main%nSpin))
      end if
      @:ASSERT(all(shape(shellPot) == [main%orb%mShell, main%nAtom]))
      main%refExtPot%shellPot(:,:,1) = shellPot
    end if
    if (present(potGrad)) then
      if (.not. allocated(main%refExtPot%potGrad)) then
        allocate(main%refExtPot%potGrad(3, main%nAtom))
      end if
      @:ASSERT(all(shape(potGrad) == [3, main%nAtom]))
      main%refExtPot%potGrad(:,:) = potGrad
    end if
    main%isExtField = .true.

    ! work around for lack (at the moment) for a flag to re-calculate ground state even if
    ! geometries are unchanged.
    main%tCoordsChanged = .true.

  end subroutine setExternalPotential


  !> Sets up an external electric field.
  subroutine setExternalEfield(main, EfieldStr, EfieldVec)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Electric field amplitude
    real(dp), intent(in) :: EfieldStr

    !> Unitary electric field vector. Shape: (3)
    real(dp), intent(in) :: EfieldVec(:)

    if (.not. allocated(main%eField)) then
      call error('External electric fields not available, you must initialise the "ElectricField"&
          & keyword in your calculator.')
    end if
    if (.not. allocated(main%eField)) then
      call error('External electric fields not available, you must initialise the "External"&
          & keyword in your calculator within the "ElectricField" block.')
    end if
    main%eField%EFieldStrength  = EfieldStr
    main%eField%EfieldVector(:) = EfieldVec(:)
    ! work around for lack (at the moment) for a flag to re-calculate ground state even if
    ! geometries are unchanged.
    main%tCoordsChanged = .true.

  end subroutine setExternalEfield


  !> Sets up a generator for external population dependant potentials
  subroutine setQDepExtPotProxy(main, extPotProxy)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Generator for the external population dependant potential
    type(TQDepExtPotProxy), intent(in) :: extPotProxy

    main%qDepExtPot = extPotProxy
    ! the stress of the geometry evaluated last is without this potential
    main%isStressOfGeometry = .false.

  end subroutine setQDepExtPotProxy


  !> Sets up external point charges
  subroutine setExternalCharges(main, chargeCoords, chargeQs, blurWidths)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Coordinates of the external charges
    real(dp), intent(in) :: chargeCoords(:,:)

    !> Charges of the external point charges (sign convention: electron is negative)
    real(dp), intent(in) :: chargeQs(:)

    !> Widths of the Gaussian for each charge used for blurring (0.0 = no blurring)
    real(dp), intent(in), optional :: blurWidths(:)

    @:ASSERT(all(shape(chargeCoords) == [3,size(chargeQs)]))
  #:block DEBUG_CODE
    if (present(blurWidths)) then
      @:ASSERT(size(chargeQs) == size(blurWidths))
    end if
  #:endblock DEBUG_CODE

    main%tExtChrg = .true.
    if (main%tForces) then
      if ( allocated(main%chrgForces) ) then
         if ( size(main%chrgForces,2) /= size(chargeQs) ) then
            deallocate(main%chrgForces)
         end if
      end if
      if (.not. allocated(main%chrgForces)) then
        allocate(main%chrgForces(3, size(chargeQs)))
      end if
    end if
    call main%scc%setExternalCharges(chargeCoords, chargeQs, blurWidths=blurWidths)
    main%nExtChrg = size(chargeQs)
    ! flag ground state for recalculation as external charge geometries changed:
    main%tCoordsChanged = .true.
    if (main%tPeriodic) then
      main%tLatticeChanged = .true.
    end if

  end subroutine setExternalCharges


  !> Returns the gradient acting on the external point charges from the DFTB charges
  subroutine getExtChargeGradients(env, main, chargeGradients)

    !> Instance of computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Gradients
    real(dp), intent(out) :: chargeGradients(:,:)

    type(TGenericForceChanges) :: oldSettings

    @:ASSERT(main%tExtChrg)
    @:ASSERT(all(shape(chargeGradients) == [3, main%nExtChrg]))

    if (.not.main%tForces .or. .not.allocated(main%chrgForces)) then
      call genericGradientInit(env, main, oldSettings)
      if (main%tPeriodic) main%tLatticeChanged = .true.
    end if

    call recalcGeometry(env, main)
    chargeGradients(:,:) = main%chrgForces

    if (oldSettings%areModified) then
      call resetGradientSettings(main, oldSettings)
    end if

  end subroutine getExtChargeGradients


  !> Obtains number of atoms in the system
  function nrOfAtoms(main)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> Resulting atom count
    integer :: nrOfAtoms

    nrOfAtoms = main%nAtom

  end function nrOfAtoms


  !> Obtains number of spin channels in the system
  function nrOfSpin(main)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> Spin channel count (1 for spin free, 2 conventional z-spin, 4 non-collinear)
    integer :: nrOfSpin

    nrOfSpin = main%nSpin

  end function nrOfSpin


  !> Obtains number of k-points in the system (1 if not a repeating structure)
  function nrOfKPoints(main)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> Number of k-points present
    integer :: nrOfKPoints

    nrOfKPoints = main%nKPoint

  end function nrOfKPoints


  !> Obtains number of (k-point,spin chanel) pairs in current process group
  function nrOfLocalKS(main)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> K-points and spin on the local processor group
    integer :: nrOfLocalKS

    nrOfLocalKS = main%parallelKS%nLocalKS

  end function nrOfLocalKS


  !> Get (k-point,spin chanel) pairs in current process group
  subroutine getLocalKS(main, localKS)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> The (K, S) tuples of the local processor group (localKS(1:2,iKS))
    !! Usage: iK = localKS(1, iKS); iS = localKS(2, iKS)
    integer, intent(out) :: localKS(:,:)

    localKS(:,:) = main%parallelKS%localKS

  end subroutine getLocalKS


  !> Check that the order of speciesName remains constant Keeping speciesNames constant avoids the
  !! need to reset all of atomEigVal, referenceN0, speciesMass and SK parameters
  !!
  !! Even if nAtom is not conserved, it should be possible to know the total number of species
  !! types, nTypes, in a simulation and hence always keep speciesName constant
  function checkSpeciesNames(env, main, inputSpeciesName) result(tSpeciesNameChanged)

    !> Instance of computational environment
    type(TEnvironment), intent(in) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Labels of atomic species from external program
    character(len=*), intent(in) :: inputSpeciesName(:)

    !> Has speciesName changed?
    logical :: tSpeciesNameChanged

  #:block DEBUG_CODE

    ! Index over species
    integer :: ii

    ! Species index as string
    character(mc) :: i_str

    do ii = 1, size(inputSpeciesName)
      write(i_str, '(I0)') ii
      call checkExactCoherence(env, inputSpeciesName(ii), &
          & "inputSpeciesName element "//trim(i_str)//", in checkSpeciesNames")
    enddo

  #:endblock DEBUG_CODE

    tSpeciesNameChanged = any(main%speciesName /= inputSpeciesName)

  end function checkSpeciesNames


  !> When order of atoms changes, update arrays containing atom type indices,
  !! and all subsequent dependencies.
  !! Updated data returned via module use statements
  subroutine updateDataDependentOnSpeciesOrdering(env, main, inputSpecies)

    !> Instance of computational environment
    type(TEnvironment), intent(in) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Types of the atoms (nAllAtom)
    integer, intent(in) :: inputSpecies(:)

    !> Error status
    type(TStatus) :: errStatus

    ! Check data is consistent across MPI processes
  #:block DEBUG_CODE

    character(*), parameter :: routine = 'updateDataDependentOnSpeciesOrdering'

    call checkExactCoherence(env, main%nAtom, "nAtom in "//routine)
    call checkExactCoherence(env, inputSpecies, "inputSpecies in "//routine)
    call checkExactCoherence(env, main%tSccCalc, "tSccCalc in" //routine)
    call checkExactCoherence(env, main%nSpin, "nSpin in "//routine)
    call checkExactCoherence(env, main%hamiltonianType, "hamiltonianType in "//routine)

  #:endblock DEBUG_CODE

    if(size(inputSpecies) /= main%nAtom)then
      call error(["Number of atoms must be kept constant in a simulation.   ",&
          & "Instead call destruct and then fully re-initialize DFTB+."])
    endif

    if (main%atomOrderMatters) then
      call error("This DftbPlus instance can not cope with atom reordering (by initialization)")
    end if

    main%species0 = inputSpecies
    main%mass = updateAtomicMasses(main)
    main%orb%nOrbAtom = updateAtomicOrbitals(main)

    ! if atom species change, dense matrix indexing needs updating
    call main%getDenseDescCommon()

    ! Used in partial charge initialisation
    call main%setEquivalencyRelations()
  #:if WITH_SCALAPACK
    call updateBLACSDecomposition(env, main)
    call reallocateHSArrays(env, main, main%denseDesc, main%HSqrCplx,&
        & main%SSqrCplx, main%eigVecsCplx, main%HSqrReal, main%SSqrReal,&
        & main%eigVecsReal)
  #:endif

    ! If atomic order changes, partial charges need to be initialised, else wrong charge will be
    ! associated with each atom
    call initReferenceCharges(main%species0, main%orb, main%referenceN0, main%nSpin, main%q0,&
        & main%qShell0)
    call initElectronNumber(main%q0, main%nrChrg, main%nrSpinPol, main%nSpin, main%orb,&
        & main%nEl0, main%nEl)
    call main%initializeCharges(env, errStatus)
    if (errStatus%hasError()) then
      call error(errStatus%message)
    end if
    main%isStressOfGeometry = .false.

  end subroutine updateDataDependentOnSpeciesOrdering


  !> After calculation of the ground state, this subroutine initializes the variables
  !! and the initial step of the propagators for electron and nuclear dynamics
  subroutine initializeTimeProp(env, main, dt, tdFieldThroughAPI, tdCoordsAndVelosThroughAPI)

    !> Instance of computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Time step
    real(dp), intent(in) :: dt

    !> Field will be provided through the API?
    logical, intent(in) :: tdFieldThroughAPI

    !> Coords and velocities will be provided at each step through the API?
    logical, intent(in) :: tdCoordsAndVelosThroughAPI

    type(TStatus) :: errStatus

    if (allocated(main%electronDynamics)) then
      main%electronDynamics%tdFieldThroughAPI = tdFieldThroughAPI
      if (tdCoordsAndVelosThroughAPI) then
        if (main%electronDynamics%tIons) then
          main%electronDynamics%tdCoordsAndVelosThroughAPI = tdCoordsAndVelosThroughAPI
        else
          call error("Setting coordinates and velocities at each step is allowed only for&
              & simulations with ion dynamics enabled")
        end if
      end if

      main%electronDynamics%dt = dt
      main%electronDynamics%iCall = 1
      call initializeDynamics(main%electronDynamics, main%boundaryCond, main%coord0, main%orb,&
          & main%neighbourList, main%nNeighbourSK, main%symNeighbourList, main%nNeighbourCamSym,&
          & main%denseDesc%iAtomStart, main%iSparseStart, main%img2CentCell, main%skHamCont,&
          & main%skOverCont, main%ints, env, main%coord, main%H0, main%spinW, main%tDualSpinOrbit,&
          & main%xi, main%thirdOrd, main%dftbU, main%onSiteElements, main%refExtPot,&
          & main%solvation, main%eFieldScaling, main%hybridXc, main%referenceN0, main%q0,&
          & main%repulsive, main%iAtInCentralRegion, main%densityMatrix, main%eigvecsReal,&
          & main%eigvecsCplx, main%filling, main%qDepExtPot, main%tFixEf, main%Ef, main%latVec,&
          & main%invLatVec, main%iCellVec, main%rCellVec, main%cellVec, main%species, errStatus)
      if (errStatus%hasError()) then
        call error(errStatus%message)
      end if
    else
      call error("Electron dynamics not enabled, please initialize the calculator&
          & including the ElectronDynamics block")
    end if

  end subroutine initializeTimeProp


  !> Finalizes the dynamics (releases memory, closes eventual open files)
  subroutine finalizeTimeProp(env, main)

    !> Instance of computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    if (allocated(main%electronDynamics)) then
      call finalizeDynamics(main%electronDynamics, env)
    end if

  end subroutine finalizeTimeProp


  !> After calling initializeTimeProp, this subroutine performs one timestep of
  !! electron and nuclear (if IonDynamics enabled) dynamics.
  subroutine doOneTdStep(env, main, iStep, dipole, energy, atomNetCharges,&
      & coordOut, force, occ)

    !> DFTB+ computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Present step of dynamics
    integer, intent(in) :: iStep

    !> Dipole moment
    real(dp), optional, intent(out) :: dipole(:,:)

    !> Total energy
    real(dp), optional, intent(out) :: energy

    !> Negative gross charge
    real(dp), optional, intent(out) :: atomNetCharges(:,:)

    !> Atomic coordinates
    real(dp), optional, intent(out) :: coordOut(:,:)

    !> Forces (3, nAtom)
    real(dp), optional, intent(out) :: force(:,:)

    !> Molecular orbital projected populations
    real(dp), optional, intent(out) :: occ(:)

    type(TStatus) :: errStatus

    if (main%electronDynamics%tPropagatorsInitialized) then
      call doTdStep(main%electronDynamics, main%boundaryCond, iStep, main%coord0, main%orb,&
          & main%neighbourList, main%nNeighbourSK, main%symNeighbourList, main%nNeighbourCamSym,&
          & main%denseDesc%iAtomStart, main%iSparseStart, main%img2CentCell, main%skHamCont,&
          & main%skOverCont, main%ints, env, main%coord, main%q0, main%referenceN0, main%spinW,&
          & main%tDualSpinOrbit, main%xi, main%thirdOrd, main%dftbU, main%onSiteElements,&
          & main%refExtPot, main%solvation, main%eFieldScaling, main%hybridXc, main%repulsive,&
          & main%iAtInCentralRegion, main%tFixEf, main%Ef, main%electronicSolver, main%qDepExtPot,&
          & errStatus)

      if (errStatus%hasError()) then
        call error(errStatus%message)
      end if

      if (present(dipole)) then
        dipole(:,:) = main%electronDynamics%dipole
      end if
      if (present(energy)) then
        energy = main%electronDynamics%energy%etotal
      end if
      if (present(atomNetCharges)) then
        atomNetCharges(:,:) = main%electronDynamics%deltaQ
      end if
      if (present(coordOut)) then
        coordOut(:,:) = main%coord0
      end if
      if (present(force)) then
        force(:,:) = main%electronDynamics%totalForce
      end if
      if (present(occ)) then
        occ(:) = main%electronDynamics%occ
      end if
    else
      call error("Propagators for dynamics not initialized, please call initializeTimeProp()&
          & first.")
    end if

  end subroutine doOneTdStep


  !> Sets electric field for td propagation
  subroutine setTdElectricField(main, field)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    ! electric field components
    real(dp), intent(in) :: field(3)

    main%electronDynamics%presentField(:) = field
    main%electronDynamics%tdFieldIsSet = .true.

  end subroutine setTdElectricField


  !> Sets coordinates and velos for td propagation
  subroutine setTdCoordsAndVelos(main, coords, velos)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    ! coordinates
    real(dp), intent(in) :: coords(3, main%nAtom)

    ! velocities
    real(dp), intent(in) :: velos(3, main%nAtom)

    main%electronDynamics%coordNew(:,:) = coords
    main%electronDynamics%movedVelo(:,:) = velos(:, main%electronDynamics%indMovedAtom)
    main%electronDynamics%tdCoordsAndVelosAreSet = .true.

  end subroutine setTdCoordsAndVelos


  !> Gets atomic forces from time dependent propagation
  subroutine getTdForces(main, forces)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Forces (3, nAtom)
    real(dp), intent(out) :: forces(:,:)

    forces(:,:) = main%electronDynamics%totalForce

  end subroutine getTdForces


  !> Obtains mass for each atom in the system
  subroutine getAtomicMasses(main, outMass)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    real(dp), intent(out) :: outMass(main%nAtom)

    outMass = main%mass

  end subroutine getAtomicMasses


  !> Returns the cutoff distance for interactions
  function getCutOff(main) result(cutOff)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    !> Cutoff distance
    real(dp) :: cutOff

    cutOff = main%cutOff%mCutOff

  end function getCutOff


  !> Get the derivatives of Mulliken charges for atoms w.r.t. coordinates of atoms and of external
  !! point charges
  subroutine getChargeDerivatives(env, main, dqdx, dxAtoms, dqdxExt, dxExtCharges)

    !> DFTB+ computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance
    type(TDftbPlusMain), intent(inout) :: main

    !> Output: charge derivatives w.r.t. coordinates of atoms
    real(dp), optional, intent(out) :: dqdx(:,:,:)

    !> Output: charge derivatives w.r.t. coordinates of atoms
    integer, optional, intent(in) :: dxAtoms(:)

    !> Output: charge derivatives w.r.t. coordinates of external point charges
    real(dp), optional, intent(out) :: dqdxExt(:,:,:)

    !> List of MM atoms to calculate the derivatives of charges w.r.t. coordinates of those MM atoms
    integer, optional, intent(in) :: dxExtCharges(:)

    type(TStatus) :: errStatus
    logical :: oldAtomCoordPerturb, oldExtChargeDeriv
    integer, allocatable :: dxAtomsTmp(:), dxExtChargesTmp(:)
    type(TGenericForceChanges) :: oldSettings

    @:ASSERT(present(dqdx) .or. .not.present(dxAtoms))
    @:ASSERT(present(dqdxExt) .or. .not.present(dxExtCharges))

    if (present(dqdx)) then

      if (main%boundaryCond%iBoundaryCondition /= boundaryCondsEnum%cluster) then
        call error("Coordinate derivative perturbations not currently available for these boundary&
            & conditions")
      end if

      if (.not. main%tForces) then
        call genericGradientInit(env, main, oldSettings)
        call recalcGeometry(env, main)
      end if

      if (present(dxAtoms)) then
        if (allocated(main%atomsPerturbWRT)) call move_alloc(main%atomsPerturbWRT, dxAtomsTmp)
        main%atomsPerturbWRT = dxAtoms
        @:ASSERT(all(shape(dqdx) == [main%nAtom,3,size(dxAtoms)]))
      else
        @:ASSERT(all(shape(dqdx) == [main%nAtom,3,main%nAtom]))
      end if

      oldAtomCoordPerturb = main%isAtomCoordPerturb
      main%isAtomCoordPerturb = .true.

    end if

    if (present(dqdxExt)) then

      if (main%nExtChrg < 1) then
        call error("No external charges present, so cannot calculate derivatives with respect to&
            & them")
      end if

      if (present(dxExtCharges)) then
        if (allocated(main%extChrgPerturbWRT)) call move_alloc(main%extChrgPerturbWRT,&
            & dxExtChargesTmp)
        main%extChrgPerturbWRT = dxExtCharges
        @:ASSERT(all(shape(dqdxExt) == [main%nAtom,3,size(dxExtCharges)]))
      else
        @:ASSERT(all(shape(dqdxExt) == [main%nAtom,3,main%nExtChrg]))
      end if

      oldExtChargeDeriv = main%isExtChargeDeriv
      main%isExtChargeDeriv = .true.

    end if

    ! run the perturbation calculation(s)
    call processPerturbations(env, main, errStatus)

    if (errStatus%hasError()) then
      call error(errStatus%message)
    end if

    if (present(dqdx)) then
      dqdx(:,:,:) = -main%dqdx
      if (present(dxAtoms)) deallocate(main%atomsPerturbWRT)
      if (allocated(dxAtomsTmp)) call move_alloc(dxAtomsTmp, main%atomsPerturbWRT)
      main%isAtomCoordPerturb = oldAtomCoordPerturb

      if (oldSettings%areModified) then
        call resetGradientSettings(main, oldSettings)
        main%tForces = .false.
      end if

    end if

    if (present(dqdxExt)) then
      dqdxExt(:,:,:) = -main%dqdxExt
      if (present(dxExtCharges)) deallocate(main%extChrgPerturbWRT)
      if (allocated(dxExtChargesTmp)) call move_alloc(dxExtChargesTmp, main%extChrgPerturbWRT)
      main%isExtChargeDeriv = oldExtChargeDeriv
    end if

  end subroutine getChargeDerivatives


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!  Private routines
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Update order of nr. atomic orbitals for each atom, orb%nOrbAtom
  function updateAtomicOrbitals(main) result(nOrbAtomReordered)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> Nr. of orbitals for each atom (nAtom)
    integer, allocatable :: nOrbAtomReordered(:)

    @:ASSERT(main%nAtom == size(main%species0))
    allocate(nOrbAtomReordered(main%nAtom))
    nOrbAtomReordered(:) = main%orb%nOrbSpecies(main%species0(:))

  end function updateAtomicOrbitals


  !> Update atomic masses
  function updateAtomicMasses(main) result(massReordered)

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> List of atomic masses (nAtom)
    real(dp), allocatable :: massReordered(:)

    @:ASSERT(size(main%speciesMass) == maxval(main%species0))
    allocate(massReordered(main%nAtom))
    massReordered = main%speciesMass(main%species0)

  end function updateAtomicMasses

#:if WITH_SCALAPACK

  !> Update dense matrix descriptor for H and S in BLACS decomposition
  subroutine updateBLACSDecomposition(env, main)

    !> Instance of computational environment
    type(TEnvironment), intent(in) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main


    ! Specificaly, denseDesc uses orb%nOrbAtom
    call main%getDenseDescCommon()
    call getDenseDescBlacs(env, env%blacs%rowBlockSize, env%blacs%columnBlockSize,&
        & main%denseDesc, main%isSparseReorderRequired)

  end subroutine updateBLACSDecomposition


  !> Reassign Hamiltonian, overlap and eigenvector arrays
  !!
  !! If nAtom is constant and one is running without BLACS, this should not be required
  !! hence preprocessed out.
  !! May require extending if ((nAtom not constant) and (not BLACS))
  subroutine reallocateHSArrays(env, main, denseDesc, HSqrCplx, SSqrCplx, eigVecsCplx, HSqrReal,&
      & SSqrReal, eigVecsReal)

    !> Instance of computational environment
    type(TEnvironment), intent(in) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(in) :: main

    !> Dense matrix descriptor for H and S
    type(TDenseDescr), intent(in) :: denseDesc

    !> Square dense hamiltonian storage for cases with k-points
    complex(dp), allocatable, intent(inout) :: HSqrCplx(:,:)

    !> Square dense overlap storage for cases with k-points
    complex(dp), allocatable, intent(inout) :: SSqrCplx(:,:)

    !> Complex eigenvectors
    complex(dp), allocatable, intent(inout) :: eigvecsCplx(:,:,:)

    !> Square dense hamiltonian storage
    real(dp), allocatable, intent(inout) :: HSqrReal(:,:)

    !> Square dense overlap storage
    real(dp), allocatable, intent(inout) :: SSqrReal(:,:)

    !> Real eigenvectors
    real(dp), allocatable, intent(inout) :: eigvecsReal(:,:,:)

    ! Local variables
    integer :: nLocalRows, nLocalCols, nLocalKS

    !Retrieved from index array for spin and k-point index
    nLocalKS = size(main%parallelKS%localKS, dim=2)

    !Get nLocalRows and nLocalCols
    call scalafx_getlocalshape(env%blacs%orbitalGrid, denseDesc%blacsOrbSqr, nLocalRows, nLocalCols)

    if (main%t2Component .or. .not. main%tRealHS) then
      ! Complex
      if( (size(HSqrCplx,1) /= nLocalRows) .or. (size(HSqrCplx,2) /= nLocalCols) )then
        deallocate(HSqrCplx)
        deallocate(SSqrCplx)
        deallocate(eigVecsCplx)
        allocate(HSqrCplx(nLocalRows, nLocalCols))
        allocate(SSqrCplx(nLocalRows, nLocalCols))
        allocate(eigVecsCplx(nLocalRows, nLocalCols, nLocalKS))
      endif
    else
      ! Real
      if( (size(HSqrReal,1) /= nLocalRows) .or. (size(HSqrReal,2) /= nLocalCols) )then
        deallocate(HSqrReal)
        deallocate(SSqrReal)
        deallocate(eigVecsReal)
        allocate(HSqrReal(nLocalRows, nLocalCols))
        allocate(SSqrReal(nLocalRows, nLocalCols))
        allocate(eigVecsReal(nLocalRows, nLocalCols, nLocalKS))
      endif

    end if

  end subroutine reallocateHSArrays

#:endif

  !> Re-evaluate the energy/forces if the geometry changes
  subroutine recalcGeometry(env, main)

    !> Instance of computational environment
    type(TEnvironment), intent(inout) :: env

    !> Instance of DFTB+ calculator
    type(TDftbPlusMain), intent(inout) :: main

    logical :: tStopScc, tExitGeoOpt

    !> Status of operation
    type(TStatus) :: errStatus

    if (main%tLatticeChanged .or. main%tCoordsChanged) then
      call processGeometry(main, env, 1, 1, .false., tStopScc, tExitGeoOpt, errStatus)
      if (errStatus%hasError()) then
        call error(errStatus%message)
      end if
      main%tLatticeChanged = .false.
      main%tCoordsChanged = .false.
      main%isStressOfGeometry = main%tStress
      ! the SCC input charges are no longer the populations read from file
      main%isQInputAsRead = .false.
    end if

  end subroutine recalcGeometry

end module dftbp_dftbplus_mainapi
