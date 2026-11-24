!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#! Fypp preprocessing required as this can be compiled either as serial or MPI parallel
#:set WITH_MPI = defined('WITH_MPI')

!> Extended Lagrangian (XLBOMD) propagation of the SCC charges by DFTB+ for an MD driven through the
!! API (Xlbomd/XlbomdFast block in the Hamiltonian of dftb_in.hsd): a velocity Verlet MD of an H2O
!! molecule passes its step numbers with setMdStep.
!!
!! Usage: test_xlbomd <mode>
!!   steps                 step identity: advance, repeated step, untracked evaluation, jump
!!   propagated            isXlbomdPropagated with and without the Xlbomd block, MD without it
!!   refuse_scc_iterations setSccIterations while DFTB+ propagates (expected to stop with an error)
!!   refuse_input_charges  setInputCharges while DFTB+ propagates (expected to stop with an error)
!!   history               restarts from the history file xlbomd_history.bin (and charges.bin)
!!   refcharges            reference charges changed during the propagation (history unshifted)
!!   presteps              restart with fewer PreSteps than the history file was written with
!!   forces                input without Driver and PrintForces: the same MD as with them
!!   geometry              a repeated step number at another geometry starts the propagation over
!!   clear                 clearMdStep: the next step starts the propagation over
!!   init <file>           only initialises a calculator from <file> (for expected errors)
!!
!! Built with MPI, the tester runs on one process: it initialises MPI and passes its communicator
!! to each calculator it creates.
program test_xlbomd
  use, intrinsic :: iso_fortran_env, only : int64
#:if WITH_MPI
  ! No explicit import list, as some mpi modules miss symbols
  use mpi
#:endif
  use dftbplus, only : getDftbPlusApiVersion, getDftbPlusBuild, TDftbPlus, TDftbPlus_destruct,&
      & TDftbPlus_init, TDftbPlusInput
  ! Only needed for the internal test system
  use dftbp_common_file, only : closeFile, openFile, TFileDescr
  use dftbp_io_taggedoutput, only : TTaggedWriter, TTaggedWriter_init
#:if WITH_MPI
  ! No enforcement of explicit externals, as some mpi modules miss symbols
  implicit none
#:else
  implicit none (type, external)
#:endif

  integer, parameter :: dp = kind(1.0d0)

  integer, parameter :: nAtom = 3

  !> Integration steps (K) of the Xlbomd blocks in the inputs: K + 1 converged steps after a
  !! (re)start of the propagation, then propagated steps with one SCC iteration
  integer, parameter :: nConvergedSteps = 6

  !> Number of steps of the MD runs
  integer, parameter :: nSteps = 16

  !> Last step before the restart in the history test (a propagated step)
  integer, parameter :: iStepRestart = 9

  !> Time step (atomic units)
  real(dp), parameter :: timeStep = 20.0_dp

  !> SCC error (largest change of a net atomic charge in the last SCC iteration) above which a step
  !! counts as propagated (one SCC iteration; converged steps have SCCTolerance = 1e-10)
  real(dp), parameter :: propagatedSccError = 1.0e-7_dp

  !> Tolerance for energies, gradients and charges that must agree (the same steps evaluated
  !! twice, continued MD against MD in one piece)
  real(dp), parameter :: tolerance = 1.0e-10_dp

  !> MD state: coordinates, velocities and gradients (atomic units)
  type :: TMdState
    real(dp) :: coords(3, nAtom), velos(3, nAtom), gradients(3, nAtom)
  end type TMdState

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
  #:if WITH_MPI
    integer :: providedThreading, ierr

    ! One MPI environment for all calculators of the test, which are created one after the other
    call mpi_init_thread(MPI_THREAD_FUNNELED, providedThreading, ierr)
  #:endif

    call getDftbPlusBuild(DftbVersion)
    write(*,*)'DFTB+ build: ' // "'" // trim(DftbVersion) // "'"
    call getDftbPlusApiVersion(major, minor, patch)
    write(*,"(1X,A,1X,I0,'.',I0,'.',I0)")'API version:', major, minor, patch

    call get_command_argument(1, mode)
    select case (trim(mode))
    case ("steps")
      call testSteps_()
    case ("propagated")
      call testPropagated_()
    case ("refuse_scc_iterations", "refuse_input_charges")
      call testRefusal_(trim(mode))
    case ("history")
      call testHistory_()
    case ("refcharges")
      call testRefCharges_()
    case ("presteps")
      call testPreSteps_()
    case ("forces")
      call testForces_()
    case ("geometry")
      call testGeometry_()
    case ("clear")
      call testClear_()
    case ("init")
      call get_command_argument(2, fileName)
      call testInit_(trim(fileName))
    case default
      error stop "Unknown mode"
    end select

  #:if WITH_MPI
    call mpi_finalize(ierr)
  #:endif

  end subroutine main_


  !! Step identity: a repeated step number evaluates the step again as before, an evaluation
  !! without a step number is converged and leaves the propagation untouched, a jump of the step
  !! number starts the propagation over with converged steps.
  subroutine testSteps_()

    type(TDftbPlus) :: dftbp
    type(TMdState) :: state
    real(dp) :: energies(nSteps), sccErrors(nSteps), energy, sccError, coords(3, nAtom)
    real(dp) :: energiesJump(nSteps), sccErrorsJump(nSteps), energies2(nSteps), sccErrors2(nSteps)
    real(dp) :: gradients(3, nAtom), gradientsReplay(3, nAtom), charges(nAtom), chargesReplay(nAtom)

    ! Reference: the steps evaluated once each, in order
    call initCalculator_(dftbp, "dftb_in.hsd")
    call startMd_(dftbp, state, energies(1), sccErrors(1))
    call runMd_(dftbp, state, 1, nSteps - 1, energies(2:), sccErrors(2:))
    call dftbp%getGradients(gradients)
    call dftbp%getGrossCharges(charges)
    call checkSchedule_("steps once each", sccErrors, nConvergedSteps)
    call TDftbPlus_destruct(dftbp)

    ! Same MD, interrupted after step iStepRestart by an evaluation of the same step number and
    ! by an evaluation without a step number at another geometry
    call initCalculator_(dftbp, "dftb_in.hsd")
    call startMd_(dftbp, state, energy, sccError)
    call runMd_(dftbp, state, 1, iStepRestart, energies2(2:), sccErrors2(2:))
    call evaluate_(dftbp, state%coords, iStepRestart, energy, sccError)
    call dftbp%getGradients(gradientsReplay)
    print "(A,I0,A,E12.4)", "Step ", iStepRestart, " again: energy change ",&
        & energy - energies(iStepRestart + 1)
    if (abs(energy - energies(iStepRestart + 1)) > tolerance&
        & .or. abs(sccError - sccErrors(iStepRestart + 1)) > tolerance) then
      error stop "Repeated step differs from its first evaluation"
    end if
    coords(:,:) = state%coords
    coords(3, 1) = coords(3, 1) + 0.05_dp
    call evaluate_(dftbp, coords, -1, energy, sccError)
    print "(A,E12.4)", "Evaluation without step number: SCC error ", sccError
    if (sccError > propagatedSccError) then
      error stop "Evaluation without step number not converged"
    end if
    call runMd_(dftbp, state, iStepRestart + 1, nSteps - iStepRestart - 1,&
        & energies2(iStepRestart + 2:), sccErrors2(iStepRestart + 2:))
    call dftbp%getGradients(gradientsReplay)
    call dftbp%getGrossCharges(chargesReplay)
    print "(A,E12.4)", "Largest energy change against the steps evaluated once:",&
        & maxval(abs(energies2(iStepRestart + 2:) - energies(iStepRestart + 2:)))
    if (any(abs(energies2(iStepRestart + 2:) - energies(iStepRestart + 2:)) > tolerance)&
        & .or. any(abs(gradientsReplay - gradients) > tolerance)&
        & .or. any(abs(chargesReplay - charges) > tolerance)) then
      error stop "Propagation changed by a repeated step or an evaluation without step number"
    end if

    ! Jump of the step number: the propagation starts over, K + 1 converged steps
    call runMd_(dftbp, state, nSteps + 10, nSteps, energiesJump, sccErrorsJump)
    call checkSchedule_("after a jump of the step number", sccErrorsJump, nConvergedSteps)
    call TDftbPlus_destruct(dftbp)

    call writeTag_(energies=energies, sccErrors=sccErrors, gradients=gradients,&
        & grossCharges=charges, energiesJump=energiesJump, sccErrorsJump=sccErrorsJump)

  end subroutine testSteps_


  !! Whether DFTB+ propagates: with and without the Xlbomd block. Without it, the MD steps passed
  !! with setMdStep are converged SCC cycles.
  subroutine testPropagated_()

    type(TDftbPlus) :: dftbp
    type(TMdState) :: state
    integer :: isPropagated(2)
    real(dp) :: energies(nSteps), sccErrors(nSteps)

    call initCalculator_(dftbp, "dftb_in.hsd")
    isPropagated(1) = merge(1, 0, dftbp%isXlbomdPropagated())
    call TDftbPlus_destruct(dftbp)

    call initCalculator_(dftbp, "dftb_in.noxl.hsd")
    isPropagated(2) = merge(1, 0, dftbp%isXlbomdPropagated())
    call startMd_(dftbp, state, energies(1), sccErrors(1))
    call runMd_(dftbp, state, 1, nSteps - 1, energies(2:), sccErrors(2:))
    call checkSchedule_("without Xlbomd block", sccErrors, nSteps)
    call TDftbPlus_destruct(dftbp)
    print "(A,2I2)", "Propagated with / without Xlbomd block:", isPropagated

    call writeTag_(isPropagated=isPropagated, energies=energies)

  end subroutine testPropagated_


  !! A driver must not set the SCC iterations or the input charges while DFTB+ propagates them.
  subroutine testRefusal_(mode)
    character(*), intent(in) :: mode

    type(TDftbPlus) :: dftbp
    type(TMdState) :: state
    real(dp) :: energy, sccError, charges(nAtom)

    call initCalculator_(dftbp, "dftb_in.hsd")
    call startMd_(dftbp, state, energy, sccError)
    select case (mode)
    case ("refuse_scc_iterations")
      call dftbp%setSccIterations(1, .false.)
    case ("refuse_input_charges")
      call dftbp%getInputCharges(charges)
      call dftbp%setInputCharges(charges)
    end select
    call TDftbPlus_destruct(dftbp)
    print "(A)", "Not refused: " // mode

  end subroutine testRefusal_


  !! Restarts from the files charges.bin and xlbomd_history.bin written in the steps before
  subroutine testHistory_()

    type(TDftbPlus) :: dftbp
    type(TMdState) :: state, stateRestart, statePrevious
    real(dp) :: energies(nSteps), sccErrors(nSteps), energy, sccError
    real(dp) :: energiesCont(nSteps), sccErrorsCont(nSteps), energiesReplay(nSteps)
    real(dp) :: sccErrorsMissing(nSteps), sccErrorsOther(nSteps), sccErrorsCut(nSteps)
    real(dp) :: maxEnergyChange(2)
    integer :: nCont

    nCont = nSteps - iStepRestart - 1

    ! Reference: MD in one piece
    call initCalculator_(dftbp, "dftb_in.hsd")
    call startMd_(dftbp, state, energies(1), sccErrors(1))
    call runMd_(dftbp, state, 1, nSteps - 1, energies(2:), sccErrors(2:))
    call checkSchedule_("in one piece", sccErrors, nConvergedSteps)
    call TDftbPlus_destruct(dftbp)

    ! First part, up to step iStepRestart. Keeps the files of that step and charges.bin of the
    ! step before it.
    call initCalculator_(dftbp, "dftb_in.hsd")
    call startMd_(dftbp, state, energy, sccError)
    call runMd_(dftbp, state, 1, iStepRestart - 1, energiesCont, sccErrorsCont)
    statePrevious = state
    call copyFile_("charges.bin", "charges.previous.bin")
    call runMd_(dftbp, state, iStepRestart, 1, energiesCont, sccErrorsCont)
    stateRestart = state
    call TDftbPlus_destruct(dftbp)
    call copyFile_("charges.bin", "charges.restart.bin")
    call copyFile_("xlbomd_history.bin", "xlbomd_history.restart.bin")

    ! Continued from the files: as in one piece
    call initCalculator_(dftbp, "dftb_in.restart.hsd")
    state = stateRestart
    call runMd_(dftbp, state, iStepRestart + 1, nCont, energiesCont, sccErrorsCont)
    call TDftbPlus_destruct(dftbp)
    maxEnergyChange(1) = maxval(abs(energiesCont(:nCont) - energies(iStepRestart + 2:)))
    print "(A,E12.4)", "Continued: largest energy change against one piece:", maxEnergyChange(1)
    call checkSchedule_("continued", sccErrorsCont(:nCont), 0)

    ! Continued from the files, starting with the last step of the files again
    call restoreFiles_(.true.)
    call initCalculator_(dftbp, "dftb_in.restart.hsd")
    state = stateRestart
    call evaluate_(dftbp, state%coords, iStepRestart, energy, sccError)
    call runMd_(dftbp, state, iStepRestart + 1, nCont, energiesReplay, sccErrorsCont)
    call TDftbPlus_destruct(dftbp)
    maxEnergyChange(2) = max(abs(energy - energies(iStepRestart + 1)),&
        & maxval(abs(energiesReplay(:nCont) - energies(iStepRestart + 2:))))
    print "(A,E12.4)", "Last step again, continued: largest energy change against one piece:",&
        & maxEnergyChange(2)

    if (any(maxEnergyChange > tolerance)) then
      error stop "Continued MD differs from the MD in one piece"
    end if

    ! History file missing: converged start-up
    call restoreFiles_(.false.)
    call deleteFile_("xlbomd_history.bin")
    call continueMd_("missing history file", stateRestart, iStepRestart, sccErrorsMissing)

    ! History file written with other charges (charges.bin of the step before): converged start-up
    call restoreFiles_(.true.)
    call copyFile_("charges.previous.bin", "charges.bin")
    call continueMd_("other charges.bin", statePrevious, iStepRestart - 1, sccErrorsOther)

    ! History file cut: converged start-up
    call restoreFiles_(.true.)
    call copyFile_("xlbomd_history.restart.bin", "xlbomd_history.bin", 40)
    call continueMd_("cut history file", stateRestart, iStepRestart, sccErrorsCut)

    ! Files of the last step for runs testing refused history files
    call restoreFiles_(.true.)

    call writeTag_(energies=energies, sccErrors=sccErrors, energiesJump=energiesCont(:nCont),&
        & maxEnergyChange=maxEnergyChange, sccErrorsMissing=sccErrorsMissing,&
        & sccErrorsOther=sccErrorsOther, sccErrorsCut=sccErrorsCut)

  end subroutine testHistory_


  !! Reference charges changed while DFTB+ propagates: the populations of the propagation (its
  !! history and the input of the last step) are kept, so the change enters the net charges of the
  !! input. After step iStepRestart the reference charges change (per atom: O + 0.3; per shell:
  !! O p + 0.2, second H - 0.1). The input of the next step, and of step iStepRestart evaluated
  !! again, then has the populations of the same MD without the change: its net atomic charges
  !! differ from those by the change of the reference charges of each atom.
  subroutine testRefCharges_()

    real(dp), parameter :: atomZ0(nAtom) = [6.3_dp, 1.0_dp, 1.0_dp]
    real(dp), parameter :: shellZ0(4) = [2.0_dp, 4.2_dp, 1.0_dp, 0.9_dp]
    real(dp), parameter :: atomZ0OfShellZ0(nAtom) = [6.2_dp, 1.0_dp, 0.9_dp]

    type(TDftbPlus) :: dftbp
    type(TMdState) :: state
    real(dp) :: energies(nSteps), sccErrors(nSteps), energy, sccError
    real(dp) :: inputCharges(nAtom, 2), chargeChanges(nAtom, 4), energiesChanged(2)
    integer :: iCase

    ! Reference: MD without a change, input charges of steps iStepRestart and iStepRestart + 1
    call initCalculator_(dftbp, "dftb_in.hsd")
    call startMd_(dftbp, state, energies(1), sccErrors(1))
    call runMd_(dftbp, state, 1, iStepRestart, energies(2:), sccErrors(2:))
    call dftbp%getInputCharges(inputCharges(:, 1))
    call runMd_(dftbp, state, iStepRestart + 1, 1, energies(iStepRestart + 2:),&
        & sccErrors(iStepRestart + 2:))
    call dftbp%getInputCharges(inputCharges(:, 2))
    call checkSchedule_("without change", sccErrors(:iStepRestart + 2), nConvergedSteps)
    call TDftbPlus_destruct(dftbp)

    ! Cases 1, 2: per-atom change, next step / same step again; 3, 4: the same, per-shell change
    do iCase = 1, 4
      call initCalculator_(dftbp, "dftb_in.hsd")
      call startMd_(dftbp, state, energy, sccError)
      call runMd_(dftbp, state, 1, iStepRestart, energies(2:), sccErrors(2:))
      if (iCase <= 2) then
        call dftbp%setRefCharges(atomZ0)
      else
        call dftbp%setRefShellCharges(shellZ0)
      end if
      if (mod(iCase, 2) == 1) then
        call runMd_(dftbp, state, iStepRestart + 1, 1, energies(iStepRestart + 2:),&
            & sccErrors(iStepRestart + 2:))
        sccError = sccErrors(iStepRestart + 2)
        energiesChanged((iCase + 1) / 2) = energies(iStepRestart + 2)
      else
        call evaluate_(dftbp, state%coords, iStepRestart, energy, sccError)
      end if
      if (sccError <= propagatedSccError) then
        error stop "Step after the change of the reference charges not propagated"
      end if
      call dftbp%getInputCharges(chargeChanges(:, iCase))
      chargeChanges(:, iCase) = chargeChanges(:, iCase) - inputCharges(:, 1 + mod(iCase, 2))
      call TDftbPlus_destruct(dftbp)
    end do

    print "(A)", "Change of the net input charges (O, H, H) by the change of the reference charges:"
    print "(A,4(3F8.4,2X))", "per atom next/again, per shell next/again:", chargeChanges
    if (any(abs(chargeChanges(:, 1:2) - spread(atomZ0 - [6.0_dp, 1.0_dp, 1.0_dp], 2, 2))&
        & > tolerance) .or. any(abs(chargeChanges(:, 3:4)&
        & - spread(atomZ0OfShellZ0 - [6.0_dp, 1.0_dp, 1.0_dp], 2, 2)) > tolerance)) then
      error stop "Populations of the propagation changed by the change of the reference charges"
    end if

    call writeTag_(inputChargeChanges=chargeChanges, energiesJump=energiesChanged)

  end subroutine testRefCharges_


  !! Restart with fewer PreSteps than the history file was written with: the steps up to
  !! iStepRestart run with PreSteps = 20 (dftb_in.hsd), so the history file is written before the
  !! integrator is turned on; the MD continued from the files with PreSteps = 0
  !! (dftb_in.restart.hsd) turns it on with its first step and propagates after K + 1 converged
  !! steps, the last step of the files being the first of them.
  subroutine testPreSteps_()

    type(TDftbPlus) :: dftbp
    type(TMdState) :: state
    real(dp) :: energies(iStepRestart + 1), sccErrors(iStepRestart + 1)
    real(dp) :: energiesCont(nSteps), sccErrorsCont(nSteps)

    call initCalculator_(dftbp, "dftb_in.hsd")
    call startMd_(dftbp, state, energies(1), sccErrors(1))
    call runMd_(dftbp, state, 1, iStepRestart, energies(2:), sccErrors(2:))
    call TDftbPlus_destruct(dftbp)
    call checkSchedule_("PreSteps = 20", sccErrors, size(sccErrors))

    call initCalculator_(dftbp, "dftb_in.restart.hsd")
    call runMd_(dftbp, state, iStepRestart + 1, nSteps, energiesCont, sccErrorsCont)
    call TDftbPlus_destruct(dftbp)
    call checkSchedule_("continued with PreSteps = 0", sccErrorsCont, nConvergedSteps - 1)

    call writeTag_(energies=energies, sccErrors=sccErrors, energiesJump=energiesCont,&
        & sccErrorsJump=sccErrorsCont)

  end subroutine testPreSteps_


  !! The forces are evaluated with every geometry while DFTB+ propagates the charges, also if the
  !! input asks for none (no Driver, no PrintForces: dftb_in.hsd): the MD equals the one with them
  !! (dftb_in.forces.hsd). Getting the gradients does not evaluate the geometry a second time, which
  !! would be a converged SCC cycle with forces of the converged charges instead of the shadow
  !! forces of the propagated step.
  subroutine testForces_()

    type(TDftbPlus) :: dftbp
    type(TMdState) :: state
    real(dp) :: energies(nSteps, 2), sccErrors(nSteps, 2), gradients(3, nAtom, 2)
    real(dp) :: charges(nAtom, 2)
    character(*), parameter :: inputs(2) = [character(18) :: "dftb_in.forces.hsd", "dftb_in.hsd"]
    integer :: iInp

    do iInp = 1, 2
      call initCalculator_(dftbp, trim(inputs(iInp)))
      call startMd_(dftbp, state, energies(1, iInp), sccErrors(1, iInp))
      call runMd_(dftbp, state, 1, nSteps - 1, energies(2:, iInp), sccErrors(2:, iInp))
      call dftbp%getGradients(gradients(:,:, iInp))
      call dftbp%getGrossCharges(charges(:, iInp))
      call TDftbPlus_destruct(dftbp)
      call checkSchedule_(trim(inputs(iInp)), sccErrors(:, iInp), nConvergedSteps)
    end do
    print "(A,E12.4)", "Largest energy change without forces in the input:",&
        & maxval(abs(energies(:, 2) - energies(:, 1)))
    if (any(abs(energies(:, 2) - energies(:, 1)) > tolerance)&
        & .or. any(abs(gradients(:,:, 2) - gradients(:,:, 1)) > tolerance)&
        & .or. any(abs(charges(:, 2) - charges(:, 1)) > tolerance)) then
      error stop "MD without forces in the input differs from the MD with them"
    end if

    call writeTag_(energies=energies(:, 2), sccErrors=sccErrors(:, 2), gradients=gradients(:,:, 2),&
        & grossCharges=charges(:, 2))

  end subroutine testForces_


  !! The same step number again at another geometry starts the propagation over with converged
  !! steps: the molecule (dftb_in.hsd) with an atom moved, the periodic cell (dftb_in.periodic.hsd)
  !! with other lattice vectors. At the same geometry, also with an atom moved by a lattice vector,
  !! the step is evaluated again as before.
  subroutine testGeometry_()

    !> Lattice vectors of dftb_in.periodic.hsd
    real(dp), parameter :: latVecs(3, 3) = reshape([16.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 16.0_dp,&
        & 0.0_dp, 0.0_dp, 0.0_dp, 16.0_dp], [3, 3])

    type(TDftbPlus) :: dftbp
    type(TMdState) :: state
    real(dp) :: energies(iStepRestart + 1), sccErrors(iStepRestart + 1)
    real(dp) :: energiesCont(nSteps - iStepRestart), sccErrorsCont(nSteps - iStepRestart)
    real(dp) :: energiesPer(iStepRestart + 1), sccErrorsPer(iStepRestart + 1)
    real(dp) :: coords(3, nAtom), energyAgain, sccErrorsAgain(2), energyChange(1)

    ! Molecule: step iStepRestart again with an atom moved, then the MD continues
    call initCalculator_(dftbp, "dftb_in.hsd")
    call startMd_(dftbp, state, energies(1), sccErrors(1))
    call runMd_(dftbp, state, 1, iStepRestart, energies(2:), sccErrors(2:))
    coords(:,:) = state%coords
    coords(3, 1) = coords(3, 1) + 0.05_dp
    call evaluate_(dftbp, coords, iStepRestart, energiesCont(1), sccErrorsCont(1))
    call runMd_(dftbp, state, iStepRestart + 1, nSteps - iStepRestart - 1, energiesCont(2:),&
        & sccErrorsCont(2:))
    call TDftbPlus_destruct(dftbp)
    call checkSchedule_("molecule", sccErrors, nConvergedSteps)
    call checkSchedule_("step again with an atom moved, continued", sccErrorsCont,&
        & nConvergedSteps)

    ! Periodic cell: step iStepRestart again with an atom moved by a lattice vector (evaluated
    ! as before), then with other lattice vectors (converged)
    call initCalculator_(dftbp, "dftb_in.periodic.hsd")
    call startMd_(dftbp, state, energiesPer(1), sccErrorsPer(1), latVecs)
    call runMd_(dftbp, state, 1, iStepRestart, energiesPer(2:), sccErrorsPer(2:))
    coords(:,:) = state%coords
    coords(:, 2) = coords(:, 2) + latVecs(:, 1)
    call evaluate_(dftbp, coords, iStepRestart, energyAgain, sccErrorsAgain(1))
    energyChange(1) = energyAgain - energiesPer(iStepRestart + 1)
    call evaluate_(dftbp, state%coords, iStepRestart, energyAgain, sccErrorsAgain(2),&
        & latVecs=1.02_dp * latVecs)
    call TDftbPlus_destruct(dftbp)
    call checkSchedule_("periodic", sccErrorsPer, nConvergedSteps)
    print "(A,E12.4,A,E12.4)", "Step again with an atom moved by a lattice vector: SCC error",&
        & sccErrorsAgain(1), ", energy change", energyChange(1)
    print "(A,E12.4)", "Step again with other lattice vectors: SCC error", sccErrorsAgain(2)
    if (sccErrorsAgain(1) <= propagatedSccError .or. abs(energyChange(1)) > tolerance) then
      error stop "Step again with an atom moved by a lattice vector differs from its first&
          & evaluation"
    end if
    if (sccErrorsAgain(2) > propagatedSccError) then
      error stop "Step again with other lattice vectors not converged"
    end if

    call writeTag_(energies=energies, sccErrors=sccErrors, energiesJump=energiesCont,&
        & sccErrorsJump=sccErrorsCont, maxEnergyChange=energyChange)

  end subroutine testGeometry_


  !! After clearMdStep (a driver whose geometry changed outside its MD, e.g. by a minimisation), the
  !! next step starts the propagation over with converged steps, also the step after the last one;
  !! so does the last step evaluated again.
  subroutine testClear_()

    type(TDftbPlus) :: dftbp
    type(TMdState) :: state
    real(dp) :: energies(iStepRestart + 1), sccErrors(iStepRestart + 1)
    real(dp) :: energiesCont(nSteps), sccErrorsCont(nSteps), energy, sccErrorAgain

    call initCalculator_(dftbp, "dftb_in.hsd")
    call startMd_(dftbp, state, energies(1), sccErrors(1))
    call runMd_(dftbp, state, 1, iStepRestart, energies(2:), sccErrors(2:))
    call dftbp%clearMdStep()
    call runMd_(dftbp, state, iStepRestart + 1, nSteps, energiesCont, sccErrorsCont)
    call dftbp%clearMdStep()
    call evaluate_(dftbp, state%coords, iStepRestart + nSteps, energy, sccErrorAgain)
    call TDftbPlus_destruct(dftbp)
    call checkSchedule_("before clearMdStep", sccErrors, nConvergedSteps)
    call checkSchedule_("next steps after clearMdStep", sccErrorsCont, nConvergedSteps)
    print "(A,E12.4)", "Last step again after clearMdStep: SCC error", sccErrorAgain
    if (sccErrorAgain > propagatedSccError) then
      error stop "Last step again after clearMdStep not converged"
    end if

    call writeTag_(energies=energies, sccErrors=sccErrors, energiesJump=energiesCont,&
        & sccErrorsJump=sccErrorsCont)

  end subroutine testClear_


  !! Only initialises a calculator (expected to stop with an error)
  subroutine testInit_(fileName)
    character(*), intent(in) :: fileName

    type(TDftbPlus) :: dftbp

    call initCalculator_(dftbp, fileName)
    call TDftbPlus_destruct(dftbp)
    print "(A)", "Initialised from " // fileName

  end subroutine testInit_


  !! MD continued after step iStep from the files present, expected to start with converged steps
  subroutine continueMd_(label, stateStart, iStep, sccErrors)
    character(*), intent(in) :: label
    type(TMdState), intent(in) :: stateStart
    integer, intent(in) :: iStep
    real(dp), intent(out) :: sccErrors(:)

    type(TDftbPlus) :: dftbp
    type(TMdState) :: state
    real(dp) :: energies(size(sccErrors))

    call initCalculator_(dftbp, "dftb_in.restart.hsd")
    state = stateStart
    call runMd_(dftbp, state, iStep + 1, size(sccErrors), energies, sccErrors)
    call TDftbPlus_destruct(dftbp)
    call checkSchedule_(label, sccErrors, nConvergedSteps)

  end subroutine continueMd_


  !! Checks that the first nConverged steps are converged and the others propagated
  subroutine checkSchedule_(label, sccErrors, nConverged)
    character(*), intent(in) :: label
    real(dp), intent(in) :: sccErrors(:)
    integer, intent(in) :: nConverged

    integer :: iStep

    print "(3A)", "Steps (", label, "), C = converged, P = propagated:"
    print "(*(A))", (merge("P", "C", sccErrors(iStep) > propagatedSccError),&
        & iStep = 1, size(sccErrors))
    print "(A,*(E9.2))", "SCC errors:", sccErrors
    do iStep = 1, size(sccErrors)
      if ((sccErrors(iStep) > propagatedSccError) .neqv. (iStep > nConverged)) then
        error stop "Unexpected sequence of converged and propagated steps"
      end if
    end do

  end subroutine checkSchedule_


  !! Initialises a calculator from an input file
  subroutine initCalculator_(dftbp, fileName)
    type(TDftbPlus), intent(out) :: dftbp
    character(*), intent(in) :: fileName

    type(TDftbPlusInput) :: input

  #:if WITH_MPI
    call TDftbPlus_init(dftbp, mpiComm=MPI_COMM_WORLD)
  #:else
    call TDftbPlus_init(dftbp)
  #:endif
    call dftbp%getInputFromFile(fileName, input)
    call dftbp%setupCalculator(input)

  end subroutine initCalculator_


  !! Step 0 of the MD: geometry of dftb_in.hsd (in Bohr), at rest. The lattice vectors of a
  !! periodic input must be passed: a geometry set without them keeps the cell of the last
  !! evaluation (none before the first).
  subroutine startMd_(dftbp, state, energy, sccError, latVecs)
    type(TDftbPlus), intent(inout) :: dftbp
    type(TMdState), intent(out) :: state
    real(dp), intent(out) :: energy, sccError
    real(dp), intent(in), optional :: latVecs(:,:)

    state%coords(:,:) = reshape([&
        & 0.0_dp, -1.32280_dp, 0.0_dp,&
        & 0.0_dp, 0.0_dp, 1.43619_dp,&
        & 0.0_dp, 0.0_dp, -1.49288_dp], [3, nAtom])
    state%velos(:,:) = 0.0_dp
    call evaluate_(dftbp, state%coords, 0, energy, sccError, latVecs)
    call dftbp%getGradients(state%gradients)

  end subroutine startMd_


  !! Velocity Verlet steps iStepFirst, iStepFirst + 1, ... (nStep steps)
  subroutine runMd_(dftbp, state, iStepFirst, nStep, energies, sccErrors)
    type(TDftbPlus), intent(inout) :: dftbp
    type(TMdState), intent(inout) :: state
    integer, intent(in) :: iStepFirst, nStep
    real(dp), intent(out) :: energies(:), sccErrors(:)

    real(dp) :: masses(nAtom), gradients(3, nAtom)
    integer :: iStep, iAt

    call dftbp%getAtomicMasses(masses)
    do iStep = 1, nStep
      do iAt = 1, nAtom
        state%coords(:, iAt) = state%coords(:, iAt) + timeStep * state%velos(:, iAt)&
            & - 0.5_dp * timeStep**2 * state%gradients(:, iAt) / masses(iAt)
      end do
      call evaluate_(dftbp, state%coords, iStepFirst + iStep - 1, energies(iStep), sccErrors(iStep))
      call dftbp%getGradients(gradients)
      do iAt = 1, nAtom
        state%velos(:, iAt) = state%velos(:, iAt)&
            & - 0.5_dp * timeStep * (state%gradients(:, iAt) + gradients(:, iAt)) / masses(iAt)
      end do
      state%gradients(:,:) = gradients
    end do

  end subroutine runMd_


  !! Evaluates a geometry as MD step iStep (no step number, if negative), with new lattice vectors
  !! if present. The SCC error is the largest change of a net atomic charge in the last SCC
  !! iteration.
  subroutine evaluate_(dftbp, coords, iStep, energy, sccError, latVecs)
    type(TDftbPlus), intent(inout) :: dftbp
    real(dp), intent(in) :: coords(:,:)
    integer, intent(in) :: iStep
    real(dp), intent(out) :: energy, sccError
    real(dp), intent(in), optional :: latVecs(:,:)

    real(dp) :: chargesIn(nAtom), chargesOut(nAtom)

    call dftbp%setGeometry(coords, latVecs)
    if (iStep >= 0) then
      call dftbp%setMdStep(int(iStep, kind=int64))
    end if
    call dftbp%getEnergy(energy)
    call dftbp%getGrossCharges(chargesOut)
    call dftbp%getInputCharges(chargesIn)
    sccError = maxval(abs(chargesOut - chargesIn))

  end subroutine evaluate_


  !! Puts the files of the restart step back (only charges.bin, if not withHistory)
  subroutine restoreFiles_(withHistory)
    logical, intent(in) :: withHistory

    call copyFile_("charges.restart.bin", "charges.bin")
    if (withHistory) then
      call copyFile_("xlbomd_history.restart.bin", "xlbomd_history.bin")
    end if

  end subroutine restoreFiles_


  !! Copies a file (only its first nBytes bytes, if present)
  subroutine copyFile_(source, dest, nBytes)
    character(*), intent(in) :: source, dest
    integer, intent(in), optional :: nBytes

    character(len=:), allocatable :: buffer
    integer :: fileSize, unit

    inquire(file=source, size=fileSize)
    if (present(nBytes)) fileSize = min(fileSize, nBytes)
    allocate(character(len=fileSize) :: buffer)
    open(newunit=unit, file=source, access="stream", form="unformatted", status="old",&
        & action="read")
    read(unit) buffer
    close(unit)
    open(newunit=unit, file=dest, access="stream", form="unformatted", status="replace",&
        & action="write")
    write(unit) buffer
    close(unit)

  end subroutine copyFile_


  !! Deletes a file
  subroutine deleteFile_(fileName)
    character(*), intent(in) :: fileName

    integer :: unit

    open(newunit=unit, file=fileName, status="old")
    close(unit, status="delete")

  end subroutine deleteFile_


  !! Writes the file for the internal test system
  subroutine writeTag_(energies, sccErrors, gradients, grossCharges, energiesJump, sccErrorsJump,&
      & isPropagated, maxEnergyChange, sccErrorsMissing, sccErrorsOther, sccErrorsCut,&
      & inputChargeChanges)
    real(dp), intent(in), optional :: energies(:), sccErrors(:), gradients(:,:), grossCharges(:)
    real(dp), intent(in), optional :: energiesJump(:), sccErrorsJump(:), maxEnergyChange(:)
    real(dp), intent(in), optional :: sccErrorsMissing(:), sccErrorsOther(:), sccErrorsCut(:)
    real(dp), intent(in), optional :: inputChargeChanges(:,:)
    integer, intent(in), optional :: isPropagated(:)

    type(TTaggedWriter) :: taggedWriter
    type(TFileDescr) :: autotestTag

    call TTaggedWriter_init(taggedWriter)
    call openFile(autotestTag, "autotest.tag", mode="w")
    if (present(energies)) then
      call taggedWriter%write(autotestTag%unit, "md_energies", energies)
    end if
    if (present(sccErrors)) then
      call taggedWriter%write(autotestTag%unit, "md_propagated", propagated_(sccErrors))
    end if
    if (present(gradients)) then
      call taggedWriter%write(autotestTag%unit, "forces", -gradients)
    end if
    if (present(grossCharges)) then
      call taggedWriter%write(autotestTag%unit, "gross_atomic_charges", grossCharges)
    end if
    if (present(energiesJump)) then
      call taggedWriter%write(autotestTag%unit, "md_energies_2", energiesJump)
    end if
    if (present(sccErrorsJump)) then
      call taggedWriter%write(autotestTag%unit, "md_propagated_2", propagated_(sccErrorsJump))
    end if
    if (present(isPropagated)) then
      call taggedWriter%write(autotestTag%unit, "xlbomd_propagated", isPropagated)
    end if
    if (present(maxEnergyChange)) then
      call taggedWriter%write(autotestTag%unit, "restart_energy_diff", maxEnergyChange)
    end if
    if (present(sccErrorsMissing)) then
      call taggedWriter%write(autotestTag%unit, "md_propagated_nohis",&
          & propagated_(sccErrorsMissing))
    end if
    if (present(sccErrorsOther)) then
      call taggedWriter%write(autotestTag%unit, "md_propagated_other", propagated_(sccErrorsOther))
    end if
    if (present(sccErrorsCut)) then
      call taggedWriter%write(autotestTag%unit, "md_propagated_cut", propagated_(sccErrorsCut))
    end if
    if (present(inputChargeChanges)) then
      call taggedWriter%write(autotestTag%unit, "input_charge_diffs", inputChargeChanges)
    end if
    call closeFile(autotestTag)

  end subroutine writeTag_


  !! 1 for propagated steps, 0 for converged ones
  pure function propagated_(sccErrors) result(isPropagated)
    real(dp), intent(in) :: sccErrors(:)
    integer :: isPropagated(size(sccErrors))

    isPropagated(:) = merge(1, 0, sccErrors > propagatedSccError)

  end function propagated_

end program test_xlbomd
