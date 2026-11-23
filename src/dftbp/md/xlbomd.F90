!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Implements the Extended Lagrangian Born-Oppenheimer MD.
!> Aradi et al. Extended lagrangian density functional tight-binding molecular dynamics for
!> molecules and solids. J. Chem. Theory Comput. 11:3357-3363, 2015
module dftbp_md_xlbomd
  use, intrinsic :: iso_fortran_env, only : int64
  use dftbp_common_accuracy, only : dp, tolSameDist
  use dftbp_common_environment, only : TEnvironment
  use dftbp_common_file, only : closeFile, fileExists, openFile, TFileDescr, TOpenOptions
  use dftbp_io_message, only : error, warning
  use dftbp_math_simplealgebra, only : invert33
  use dftbp_md_extlagrangian, only : ExtLagrangian, ExtLagrangian_init, ExtLagrangianInp
  implicit none (type, external)

  private
  public :: TXLBOMDInp, TXLBOMD, Xlbomd_init, getChargesChecksum


  !> Input for the Xlbomd driver.
  type :: TXLBOMDInp

    !> Number of generation to consider during the integration (5, 6, 7)
    integer :: nKappa

    !> Scaling factor (only for fast Xlbomd, otherwise 1.0)
    real(dp) :: scale

    !> SCC parameter override: minimal SCC iterations per timestep
    integer :: minSCCIter

    !> SCC parameter override: maximal SCC iterations per timestep
    integer :: maxSCCIter

    !> SCC parameter override: scc tolerance
    real(dp) :: sccTol

    !> Number of time steps to precede the actual start of the XL integrator
    integer :: nPreSteps

    !> Number of full SCC steps after the XL integrator has been started. Those
    !> steps are used to fill up the integrator.
    integer :: nFullSCCSteps

    !> Number of transient steps (during which prediction is corrected)
    integer :: nTransientSteps

    !> Are the MD steps driven from outside (API), identified by step numbers passed in?
    logical :: isDriverExternal = .false.

  end type TXLBOMDInp


  !> Kinds of geometry evaluation of an externally driven MD
  type :: TXlbomdStepKindEnum

    !> No step number given: converged SCC, the propagation is not touched
    integer :: untracked = 0

    !> Next step: the propagation advances
    integer :: advance = 1

    !> Any other step: the propagation starts over
    integer :: restart = 2

    !> Step read from a history file: the state is the one after it, evaluating it again changes
    !! nothing but the output
    integer :: resumed = 3

  end type TXlbomdStepKindEnum


  !> Kinds of geometry evaluation of an externally driven MD
  type(TXlbomdStepKindEnum), parameter :: stepKinds = TXlbomdStepKindEnum()


  !> Identifier at the start of a history file
  character(len=8), parameter :: historyMagic = "DFTBXLHI"

  !> Version of the history file format
  integer, parameter :: historyVersion = 2


  !> Contains the data for the Xlbomd driver.
  type :: TXLBOMD
    private
    type(ExtLagrangian) :: extLagr
    integer :: nKappa
    integer :: minSCCIter, maxSCCIter, minSCCIter0, maxSCCIter0
    real(dp) :: sccTol, sccTol0
    integer :: iStep
    integer :: iStartXl, nPreSteps, nTransientSteps, nFullSCCSteps

    !> Output unit for human readable messages
    integer :: output

    !> External driver: MD steps identified by step numbers
    logical :: isDriverExternal = .false.

    !> Step number passed for the next evaluation, and whether there is one
    integer(int64) :: iMdStepNext = 0_int64
    logical :: isMdStepSet = .false.

    !> Step number of the last evaluation with a step number, and whether there was one
    integer(int64) :: iMdStepLast = 0_int64
    logical :: hasMdStepLast = .false.

    !> Kind of the current evaluation, and of the last one with a step number
    integer :: stepKind = stepKinds%untracked
    integer :: stepKindLast = stepKinds%untracked

    !> Input and output charges of the last evaluation with a step number
    real(dp), allocatable :: qInLast(:), qOutLast(:)

    !> Coordinates and lattice vectors (periodic geometries) of the last evaluation with a step
    !! number, if evaluated in this run (not after reading the history file)
    real(dp), allocatable :: coordsLast(:,:), latVecsLast(:,:)

    !> Layout of the charge vector in the history file: species and number of elements of each atom
    integer, allocatable :: historySpecies(:), historyNrElems(:)

    !> State at the start of the last evaluation with a step number (to evaluate it again)
    type(ExtLagrangian) :: extLagrSaved
    integer :: iStepSaved
    real(dp), allocatable :: qOutLastSaved(:), qInSaved(:)

  contains
    procedure :: setDefaultSCCParameters
    procedure :: isActive
    procedure :: getSCCParameters
    procedure :: getNextCharges
    procedure :: isDrivenExternally
    procedure :: setMdStep
    procedure :: clearMdStep
    procedure :: startMdStep
    procedure :: finishMdStep
    procedure :: isShadowStep
    procedure, private :: isGeometryOfLastStep
    procedure :: setHistoryLayout
    procedure :: writeHistory
    procedure :: readHistory
  end type TXLBOMD

contains


  !> Initializes the Xlbomd instance.
  subroutine Xlbomd_init(this, env, input, nElems)

    !> Instance.
    type(TXLBOMD), intent(out) :: this

    !> Environment
    type(TEnvironment), intent(in) :: env

    !> Basic input parameters.
    type(TXLBOMDInp), intent(in) :: input

    !> Nr. of elements in the charge vector
    integer, intent(in) :: nElems

    type(ExtLagrangianInp) :: extLagrInp

    @:ASSERT(input%scale >= 0.0_dp)
    @:ASSERT(input%minSCCIter >= 1)
    @:ASSERT(input%maxSCCIter >= 1 .and. input%maxSCCIter >= input%minSCCIter)
    @:ASSERT(input%sccTol > 0.0_dp)

    extLagrInp%nTimeSteps = input%nKappa
    extLagrInp%nElems = nElems
    ! External drivers: start and total charge as in Niklasson et al.
    extLagrInp%isStartPropagated = input%isDriverExternal
    extLagrInp%isSumConserved = input%isDriverExternal
    call ExtLagrangian_init(this%extLagr, extLagrInp)

    call this%extLagr%setPreconditioner(scale=input%scale)

    this%nKappa = input%nKappa
    this%iStep = 1
    this%nTransientSteps = input%nTransientSteps
    this%nPreSteps = input%nPreSteps
    this%nFullSCCSteps = input%nFullSCCSteps
    this%iStartXl = this%nPreSteps + input%nFullSCCSteps - input%nKappa

    this%minSCCIter = input%minSCCIter
    this%maxSCCIter = input%maxSCCIter
    this%sccTol = input%sccTol

    this%output = env%stdOut
    this%isDriverExternal = input%isDriverExternal
    if (this%isDriverExternal) then
      allocate(this%qInLast(nElems), source=0.0_dp)
      allocate(this%qOutLast(nElems), source=0.0_dp)
      allocate(this%qOutLastSaved(nElems), source=0.0_dp)
      allocate(this%qInSaved(nElems), source=0.0_dp)
    end if

  end subroutine Xlbomd_init


  !> Delivers charges for the next time step.
  subroutine getNextCharges(this, qCurrent, qNext)

    !> Instance.
    class(TXLBOMD), intent(inout) :: this

    !> Charges for current time step.
    real(dp), intent(in) :: qCurrent(:)

    !> Charges for next time step.
    real(dp), intent(out) :: qNext(:)

    ! Not only at the start step: a history file written before the start in a run with more
    ! PreSteps continues the step count beyond the start of a run with fewer
    if (this%iStep >= this%iStartXl .and. .not. this%extLagr%isTurnedOn()) then
      call this%extLagr%turnOn(this%nTransientSteps)
    end if
    call this%extLagr%getNextInput(qCurrent, qNext)
    this%iStep = this%iStep + 1

  end subroutine getNextCharges


  !> Sets default SCC parameters to return, if no override is done.
  subroutine setDefaultSCCParameters(this, minSCCIter, maxSCCIter, sccTol)

    !> Instance.
    class(TXLBOMD), intent(inout) :: this

    !> Minimal number of SCC iterations.
    integer, intent(in) :: minSCCIter

    !> Maximal number of SCC iterations.
    integer, intent(in) :: maxSCCIter

    !> SCC tolerance.
    real(dp), intent(in) :: sccTol

    this%minSCCIter0 = minSCCIter
    this%maxSCCIter0 = maxSCCIter
    this%sccTol0 = sccTol

  end subroutine setDefaultSCCParameters


  !> Signals whether XLBOMD integration is active.
  function isActive(this)

    !> Instance.
    class(TXLBOMD), intent(in) :: this

    !> True if XLBOMD integration is active (no SCC convergence needed)
    logical :: isActive

    isActive = this%extLagr%needsConvergedValues()

  end function isActive


  !> Returns the SCC parameters to be used when the integrator is active.
  subroutine getSCCParameters(this, minSCCIter, maxSCCIter, sccTol)

    !> Instance.
    class(TXLBOMD), intent(in) :: this

    !> Minimal number of SCC cycles.
    integer, intent(out) :: minSCCIter

    !> Maximal number of SCC cycles
    integer, intent(out) :: maxSCCIter

    !> Tolerance for SCC convergence.
    real(dp), intent(out) :: sccTol

    if (this%extLagr%needsConvergedValues()&
        & .or. (this%isDriverExternal .and. this%stepKind == stepKinds%untracked)) then
      minSCCIter = this%minSCCIter0
      maxSCCIter = this%maxSCCIter0
      sccTol = this%sccTol0
    else
      minSCCIter = this%minSCCIter
      maxSCCIter = this%maxSCCIter
      sccTol = this%sccTol
    end if

  end subroutine getSCCParameters


  !> Whether the MD steps are driven from outside (API), identified by step numbers.
  pure function isDrivenExternally(this)

    !> Instance.
    class(TXLBOMD), intent(in) :: this

    !> True for an external driver
    logical :: isDrivenExternally

    isDrivenExternally = this%isDriverExternal

  end function isDrivenExternally


  !> Sets the number of the MD step evaluated next (external driver).
  !!
  !! The same number as the last evaluated step evaluates that step again exactly as before (e.g.
  !! the set-up of a continued run), unless the geometry is another one, the next number advances
  !! the propagation, any other number starts it over with converged steps. An evaluation without
  !! a step number set before it runs a converged SCC cycle and leaves the propagation untouched.
  subroutine setMdStep(this, iMdStep)

    !> Instance.
    class(TXLBOMD), intent(inout) :: this

    !> Number of the MD step
    integer(int64), intent(in) :: iMdStep

    this%iMdStepNext = iMdStep
    this%isMdStepSet = .true.

  end subroutine setMdStep


  !> Forgets the MD steps evaluated so far (external driver): the next evaluation with a step
  !! number starts the propagation over with converged steps, whatever its number.
  !!
  !! For a driver whose geometry changed outside its MD since the last step (e.g. a minimisation
  !! between two runs). Until that evaluation no history file is written.
  subroutine clearMdStep(this)

    !> Instance.
    class(TXLBOMD), intent(inout) :: this

    @:ASSERT(this%isDriverExternal)

    if (this%hasMdStepLast) then
      write(this%output, "(A,I0,A)") "XLBOMD: MD steps up to step ", this%iMdStepLast,&
          & " cleared: the next step starts the propagation over with converged steps"
    end if
    this%hasMdStepLast = .false.

  end subroutine clearMdStep


  !> Starts the evaluation of a geometry of an externally driven MD.
  !!
  !! Decides from the step number whether the propagation advances, repeats the last step or
  !! starts over, and provides the input charges of the SCC cycle. Afterwards, getSCCParameters
  !! and isShadowStep tell how to run the cycle. The last step evaluated again at another geometry
  !! (moved atoms, other lattice vectors) starts the propagation over: the geometry was changed
  !! outside the MD, the propagated input belongs to the old one.
  subroutine startMdStep(this, qInput, isTracked, coords, latVecs)

    !> Instance.
    class(TXLBOMD), intent(inout) :: this

    !> Input charges of the SCC cycle (reduced by equivalences). On entry the current input of
    !! the calculator, which is kept for a converged start.
    real(dp), intent(inout) :: qInput(:)

    !> Whether the evaluation has a step number (otherwise the input is unchanged)
    logical, intent(out) :: isTracked

    !> Coordinates of the atoms
    real(dp), intent(in) :: coords(:,:)

    !> Lattice vectors (columns), for periodic geometries
    real(dp), intent(in), optional :: latVecs(:,:)

    @:ASSERT(this%isDriverExternal)

    isTracked = this%isMdStepSet
    if (.not. isTracked) then
      this%stepKind = stepKinds%untracked
      return
    end if
    this%isMdStepSet = .false.

    if (this%hasMdStepLast .and. this%iMdStepNext == this%iMdStepLast) then
      ! Same step again: back to the state at its start, then as before (at another geometry:
      ! started over)
      this%extLagr = this%extLagrSaved
      this%iStep = this%iStepSaved
      this%qOutLast(:) = this%qOutLastSaved
      qInput(:) = this%qInSaved
      if (this%isGeometryOfLastStep(coords, latVecs)) then
        this%stepKind = this%stepKindLast
      else
        this%stepKind = stepKinds%restart
        write(this%output, "(A,I0,A)") "XLBOMD: MD step ", this%iMdStepNext, " evaluated again at&
            & another geometry: the propagation starts over with converged steps"
      end if
    else
      if (this%hasMdStepLast .and. this%iMdStepNext == this%iMdStepLast + 1_int64) then
        this%stepKind = stepKinds%advance
      else
        this%stepKind = stepKinds%restart
      end if
      this%extLagrSaved = this%extLagr
      this%iStepSaved = this%iStep
      this%qOutLastSaved(:) = this%qOutLast
      this%qInSaved(:) = qInput
    end if

    select case (this%stepKind)
    case (stepKinds%advance)
      call this%getNextCharges(this%qOutLast, qInput)
    case (stepKinds%restart)
      call this%extLagr%reset()
      this%iStep = 1
    end select

    this%iMdStepLast = this%iMdStepNext
    this%hasMdStepLast = .true.
    this%stepKindLast = this%stepKind
    this%qInLast(:) = qInput
    this%coordsLast = coords
    if (present(latVecs)) then
      this%latVecsLast = latVecs
    end if

  end subroutine startMdStep


  !> Whether a geometry is that of the last evaluation with a step number: no lattice vector and
  !! no atom moved by more than tolSameDist, apart from atoms moved by lattice vectors (as a driver
  !! that wraps atoms into the cell does). True if that geometry is unknown (state read from the
  !! history file).
  function isGeometryOfLastStep(this, coords, latVecs) result(isSame)

    !> Instance.
    class(TXLBOMD), intent(in) :: this

    !> Coordinates of the atoms
    real(dp), intent(in) :: coords(:,:)

    !> Lattice vectors (columns), for periodic geometries
    real(dp), intent(in), optional :: latVecs(:,:)

    !> True for the same geometry
    logical :: isSame

    real(dp), allocatable :: shifts(:,:)
    real(dp) :: invLatVecs(3, 3)

    isSame = .true.
    if (.not. allocated(this%coordsLast)) return
    @:ASSERT(all(shape(coords) == shape(this%coordsLast)))
    @:ASSERT(present(latVecs) .eqv. allocated(this%latVecsLast))

    shifts = coords - this%coordsLast
    if (present(latVecs)) then
      if (any(abs(latVecs - this%latVecsLast) > tolSameDist)) then
        isSame = .false.
        return
      end if
      ! Fractional shifts without their integer part
      call invert33(invLatVecs, latVecs)
      shifts(:,:) = matmul(invLatVecs, shifts)
      shifts(:,:) = matmul(latVecs, shifts - anint(shifts))
    end if
    isSame = all(norm2(shifts, dim=1) <= tolSameDist)

  end function isGeometryOfLastStep


  !> Finishes the evaluation of a geometry of an externally driven MD.
  subroutine finishMdStep(this, qOutput)

    !> Instance.
    class(TXLBOMD), intent(inout) :: this

    !> Output charges of the last SCC iteration (reduced by equivalences)
    real(dp), intent(in) :: qOutput(:)

    @:ASSERT(this%isDriverExternal)

    if (this%stepKind /= stepKinds%untracked) then
      this%qOutLast(:) = qOutput
    end if

  end subroutine finishMdStep


  !> Whether the current evaluation of an externally driven MD is a propagated step, which uses
  !! the extended Lagrangian (shadow potential) energy and force expressions.
  function isShadowStep(this)

    !> Instance.
    class(TXLBOMD), intent(in) :: this

    !> True on propagated steps
    logical :: isShadowStep

    isShadowStep = this%stepKind /= stepKinds%untracked&
        & .and. .not. this%extLagr%needsConvergedValues()

  end function isShadowStep


  !> Sets the layout of the charge vector, which a history file must match (external driver).
  !!
  !! The elements of the vector belong to the atoms in order, a number of them to each atom (one
  !! per orbital equivalence of the atom).
  subroutine setHistoryLayout(this, species, iEqOrbitals, nOrbAtom)

    !> Instance.
    class(TXLBOMD), intent(inout) :: this

    !> Species of each atom
    integer, intent(in) :: species(:)

    !> Index of the vector element of each orbital of each atom (orbital equivalences)
    integer, intent(in) :: iEqOrbitals(:,:)

    !> Number of orbitals of each atom
    integer, intent(in) :: nOrbAtom(:)

    integer :: iAt, iOrb, nOrb

    @:ASSERT(this%isDriverExternal)
    @:ASSERT(size(nOrbAtom) == size(species))

    this%historySpecies = species
    allocate(this%historyNrElems(size(species)), source=0)
    do iAt = 1, size(species)
      nOrb = nOrbAtom(iAt)
      do iOrb = 1, nOrb
        if (all(iEqOrbitals(1:iOrb-1, iAt) /= iEqOrbitals(iOrb, iAt))) then
          this%historyNrElems(iAt) = this%historyNrElems(iAt) + 1
        end if
      end do
    end do
    @:ASSERT(sum(this%historyNrElems) == size(this%qOutLast))

  end subroutine setHistoryLayout


  !> Writes the history of the propagation to a file (external driver).
  !!
  !! Written are the layout of the charge vector, the number of integration steps, the number of
  !! the last MD step with a step number and whether it was propagated, the checksum of the charges
  !! written to the charge restart file with it, the state of the integrator with its stored vectors
  !! (newest first), and the input and output charges of that step. Nothing is written before the
  !! first evaluation with a step number.
  subroutine writeHistory(this, fileName, chargesChecksum)

    !> Instance.
    class(TXLBOMD), intent(in) :: this

    !> Name of the file
    character(*), intent(in) :: fileName

    !> Checksum (getChargesChecksum) of the charges written to the charge restart file with it
    integer(int64), intent(in) :: chargesChecksum

    type(TFileDescr) :: fd
    integer :: iErr, nElems

    @:ASSERT(this%isDriverExternal)
    @:ASSERT(allocated(this%historyNrElems))

    if (.not. this%hasMdStepLast) return
    nElems = size(this%qOutLast)
    call openFile(fd, fileName, options=TOpenOptions(access="stream"), mode="wb", ioStat=iErr)
    if (iErr == 0) then
      write(fd%unit, iostat=iErr) historyMagic, historyVersion, size(this%historySpecies), nElems,&
          & this%historySpecies, this%historyNrElems, this%nKappa, this%iMdStepLast,&
          & merge(1, 0, .not. this%extLagr%needsConvergedValues()), this%iStep, chargesChecksum
    end if
    if (iErr == 0) call this%extLagr%writeState(fd%unit, iErr)
    if (iErr == 0) write(fd%unit, iostat=iErr) this%qInLast, this%qOutLast
    call closeFile(fd)
    if (iErr /= 0) then
      call error("Failure while writing the XLBOMD history file '" // fileName // "'")
    end if

  end subroutine writeHistory


  !> Reads the history of the propagation written by writeHistory (external driver).
  !!
  !! The propagation then continues as if the last MD step of the file had just been evaluated: the
  !! first evaluation with a step number evaluates that step again or advances to the next one, any
  !! other step number starts the propagation over. A missing or unreadable file, or one written
  !! with other charges than those read from the charge restart file, leaves the integrator as it is
  !! (converged start-up); a file of another layout of the charge vector or number of integration
  !! steps is an error.
  subroutine readHistory(this, fileName, chargesChecksum)

    !> Instance.
    class(TXLBOMD), intent(inout) :: this

    !> Name of the file
    character(*), intent(in) :: fileName

    !> Checksum (getChargesChecksum) of the charges read from the charge restart file
    integer(int64), intent(in) :: chargesChecksum

    type(TFileDescr) :: fd
    type(ExtLagrangian) :: extLagr
    character(len=len(historyMagic)) :: magic
    integer :: iErr, version, nAtom, nElems, nKappa, iShadow, iStep
    integer(int64) :: iMdStep, checksum
    integer, allocatable :: species(:), nrElems(:)
    real(dp), allocatable :: qIn(:), qOut(:)
    character(len=400) :: msg

    @:ASSERT(this%isDriverExternal)
    @:ASSERT(allocated(this%historyNrElems))

    if (.not. fileExists(fileName)) then
      write(this%output, "(3A)") "XLBOMD history file '", fileName,&
          & "' not found: the propagation starts with converged steps"
      return
    end if

    call openFile(fd, fileName, options=TOpenOptions(access="stream"), mode="rb", ioStat=iErr)
    if (iErr == 0) read(fd%unit, iostat=iErr) magic, version
    if (iErr == 0) then
      if (magic /= historyMagic .or. version /= historyVersion) iErr = -1
    end if
    if (iErr == 0) read(fd%unit, iostat=iErr) nAtom, nElems
    if (iErr == 0) then
      ! Readable layout: it must match
      if (nAtom /= size(this%historySpecies) .or. nElems /= size(this%qOutLast)) then
        write(msg, "(3A,I0,A,I0,A,I0,A,I0,A)") "XLBOMD history file '", fileName,&
            & "' is for ", nAtom, " atoms with ", nElems, " charges, this calculation has ",&
            & size(this%historySpecies), " atoms with ", size(this%qOutLast), " charges (shell&
            & resolution changed?). Remove the file to start the propagation with converged steps."
        call closeFile(fd)
        call error(msg)
      end if
      allocate(species(nAtom), nrElems(nAtom))
      read(fd%unit, iostat=iErr) species, nrElems, nKappa
    end if
    if (iErr == 0) then
      if (any(species /= this%historySpecies) .or. any(nrElems /= this%historyNrElems)) then
        call closeFile(fd)
        call error("XLBOMD history file '" // fileName // "' does not match the species or the&
            & charges per atom of this calculation (shell resolution changed?). Remove the file to&
            & start the propagation with converged steps.")
      end if
      if (nKappa /= this%nKappa) then
        write(msg, "(3A,I0,A,I0,A)") "XLBOMD history file '", fileName, "' is for ", nKappa,&
            & " integration steps, this calculation uses ", this%nKappa, ". Remove the file to&
            & start the propagation with converged steps."
        call closeFile(fd)
        call error(msg)
      end if
      read(fd%unit, iostat=iErr) iMdStep, iShadow, iStep, checksum
    end if
    if (iErr == 0) then
      if (checksum /= chargesChecksum) then
        call closeFile(fd)
        call warning(this%output, "XLBOMD history file '" // fileName // "' was not written with&
            & the charges read from the charge restart file (copied from another step or run, or&
            & written before the MD steps were cleared?): the propagation starts with converged&
            & steps")
        return
      end if
    end if
    if (iErr == 0) then
      extLagr = this%extLagr
      call extLagr%readState(fd%unit, iErr)
    end if
    if (iErr == 0) then
      allocate(qIn(nElems), qOut(nElems))
      read(fd%unit, iostat=iErr) qIn, qOut
    end if
    if (iErr == 0) then
      if (iShadow /= merge(1, 0, .not. extLagr%needsConvergedValues())) iErr = -1
    end if
    call closeFile(fd)
    if (iErr /= 0) then
      call warning(this%output, "XLBOMD history file '" // fileName // "' unreadable or&
          & inconsistent: the propagation starts with converged steps")
      return
    end if

    ! State after the last step of the file; evaluating that step again only redoes its output
    this%extLagr = extLagr
    this%extLagrSaved = extLagr
    this%iStep = iStep
    this%iStepSaved = iStep
    this%qInLast(:) = qIn
    this%qInSaved(:) = qIn
    this%qOutLast(:) = qOut
    this%qOutLastSaved(:) = qOut
    this%iMdStepLast = iMdStep
    this%hasMdStepLast = .true.
    this%stepKindLast = stepKinds%resumed
    write(this%output, "(3A,I0,A)") "XLBOMD history read from '", fileName, "': the propagation&
        & continues after MD step ", iMdStep, " or repeats it"

  end subroutine readHistory


  !> Checksum of SCC charges in the order of the charge restart file (spin channels, atoms, orbitals
  !! of each atom): the bit patterns of the values, each rotated into a 64-bit sum by exclusive or.
  !! Equal charges give equal checksums; the charges read back from a binary restart file are those
  !! written.
  pure function getChargesChecksum(qq, nOrbAtom) result(checksum)

    !> Charges (orbitals, atoms, spin channels)
    real(dp), intent(in) :: qq(:,:,:)

    !> Number of orbitals of each atom
    integer, intent(in) :: nOrbAtom(:)

    !> Checksum
    integer(int64) :: checksum

    integer :: iSpin, iAt, iOrb

    checksum = 0_int64
    do iSpin = 1, size(qq, dim=3)
      do iAt = 1, size(nOrbAtom)
        do iOrb = 1, nOrbAtom(iAt)
          checksum = ieor(ishftc(checksum, 7), transfer(qq(iOrb, iAt, iSpin), checksum))
        end do
      end do
    end do

  end function getChargesChecksum

end module dftbp_md_xlbomd
