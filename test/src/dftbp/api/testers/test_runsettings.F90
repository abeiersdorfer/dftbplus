!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#! Fypp preprocessing required as this can be compiled either as serial or MPI parallel
#:set WITH_MPI = defined('WITH_MPI')

!> Settings changed through the API between evaluations (setStressEvaluation, setSccIterations,
!! setShadowForces, setRefCharges after reading the charges) for an H2O molecule.
!!
!! Usage: test_runsettings <mode>
!!   stress            stress switched on after an evaluation without it: stress of that geometry
!!   stress_xl         stress of a step of the extended Lagrangian propagation of DFTB+, switched on
!!                     for that step only
!!   refuse_stress_xl  stress of a propagated step evaluated without it (expected to stop with an
!!                     error)
!!   refuse_scc_iterations_max  more SCC iterations than MaxSCCIterations of the input (expected
!!                     to stop with an error)
!!   readcharges       reference charges set after an evaluation from charges read from file: the
!!                     net charges of the SCC input are kept
!!   shadow            shadow potential energy and forces of one SCC iteration
!!   refuse_shadow <file>  shadow potential expressions for an input they do not cover (expected
!!                     to stop with an error)
!!
!! Built with MPI, the tester runs on one process: it initialises MPI and passes its communicator
!! to each calculator it creates.
program test_runsettings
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

  !> Tolerance for stress components that must agree (the same geometry evaluated by two
  !! calculators, SCCTolerance = 1e-10)
  real(dp), parameter :: stressTolerance = 1.0e-9_dp

  !> Lattice vectors of the periodic inputs (Bohr, columns)
  real(dp), parameter :: latVecs(3, 3) = reshape([16.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 16.0_dp, 0.0_dp,&
      & 0.0_dp, 0.0_dp, 16.0_dp], [3, 3])

  !> Geometry of the inputs (Bohr)
  real(dp), parameter :: coords0(3, nAtom) = reshape([0.0_dp, -1.32280_dp, 0.0_dp,&
      & 0.0_dp, 0.0_dp, 1.43619_dp, 0.0_dp, 0.0_dp, -1.49288_dp], [3, nAtom])

  !> MD steps of the extended Lagrangian tests: K + 1 = 6 converged steps (IntegrationSteps = 5),
  !! then propagated ones
  integer, parameter :: nSteps = 10

  !> Step of the extended Lagrangian tests whose stress is asked for (a propagated one)
  integer, parameter :: iStepStress = 7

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
    case ("stress")
      call testStress_()
    case ("stress_xl")
      call testStressXl_()
    case ("refuse_stress_xl")
      call testRefuseStressXl_()
    case ("refuse_scc_iterations_max")
      call testRefuseSccIterationsMax_()
    case ("readcharges")
      call testReadCharges_()
    case ("shadow")
      call testShadow_()
    case ("refuse_shadow")
      call get_command_argument(2, fileName)
      call testRefuseShadow_(trim(fileName))
    case default
      error stop "Unknown mode"
    end select

  #:if WITH_MPI
    call mpi_finalize(ierr)
  #:endif

  end subroutine main_


  !! Stress switched on after a geometry was evaluated without it: getStressTensor returns the
  !! stress of that geometry (as a calculator that evaluated it with the stress), not the one of
  !! an earlier geometry.
  subroutine testStress_()

    type(TDftbPlus) :: dftbp
    real(dp) :: coords(3, nAtom), energy, stress1(3, 3), stress2(3, 3), stressRef(3, 3)

    coords(:,:) = coords0
    coords(3, 1) = coords(3, 1) + 0.1_dp

    ! Reference: the second geometry evaluated with the stress
    call initCalculator_(dftbp, "dftb_in.hsd")
    call dftbp%setGeometry(coords, latVecs)
    call dftbp%getStressTensor(stressRef)
    call TDftbPlus_destruct(dftbp)

    call initCalculator_(dftbp, "dftb_in.hsd")
    call dftbp%setGeometry(coords0, latVecs)
    call dftbp%getStressTensor(stress1)
    call dftbp%setStressEvaluation(.false.)
    call dftbp%setGeometry(coords, latVecs)
    call dftbp%getEnergy(energy)
    call dftbp%setStressEvaluation(.true.)
    call dftbp%getStressTensor(stress2)
    call TDftbPlus_destruct(dftbp)

    print "(A,E12.4)", "Stress of the first geometry against the reference:",&
        & maxval(abs(stress1 - stressRef))
    print "(A,E12.4)", "Stress switched on after the evaluation against the reference:",&
        & maxval(abs(stress2 - stressRef))
    if (maxval(abs(stress2 - stressRef)) > stressTolerance) then
      error stop "Stress switched on after the evaluation is not the stress of the geometry"
    end if

    call writeTag_(stress=stress2)

  end subroutine testStress_


  !! Extended Lagrangian propagation by DFTB+ with the stress switched on for one propagated step:
  !! its stress, also when asked for again after the stress was switched off, leaves energy and
  !! gradients of the step as they were.
  subroutine testStressXl_()

    type(TDftbPlus) :: dftbp
    real(dp) :: energies(0:nSteps), energy, stress(3, 3), stressAgain(3, 3)
    real(dp) :: gradients(3, nAtom), gradientsAgain(3, nAtom)
    integer :: iStep

    call initCalculator_(dftbp, "dftb_in.hsd")
    call dftbp%setStressEvaluation(.false.)
    do iStep = 0, nSteps
      if (iStep == iStepStress) call dftbp%setStressEvaluation(.true.)
      call evaluateStep_(dftbp, iStep, energies(iStep))
      if (iStep == iStepStress) then
        call dftbp%getGradients(gradients)
        call dftbp%getStressTensor(stress)
        call dftbp%setStressEvaluation(.false.)
        call dftbp%getStressTensor(stressAgain)
        call dftbp%getGradients(gradientsAgain)
        call dftbp%getEnergy(energy)
      end if
    end do
    call TDftbPlus_destruct(dftbp)

    print "(A,I0,A,E12.4)", "Step ", iStepStress, ": stress asked for again, change",&
        & maxval(abs(stressAgain - stress))
    print "(A,E12.4,A,E12.4)", "  gradient change", maxval(abs(gradientsAgain - gradients)),&
        & ", energy change", energy - energies(iStepStress)
    if (any(stressAgain /= stress) .or. any(gradientsAgain /= gradients)&
        & .or. energy /= energies(iStepStress)) then
      error stop "Stress asked for again changed the step"
    end if

    call writeTag_(stress=stress, energies=energies)

  end subroutine testStressXl_


  !! Extended Lagrangian propagation by DFTB+ with the stress switched off: the stress of a
  !! propagated step (expected to stop with an error, a second evaluation is not the step)
  subroutine testRefuseStressXl_()

    type(TDftbPlus) :: dftbp
    real(dp) :: energy, stress(3, 3)
    integer :: iStep

    call initCalculator_(dftbp, "dftb_in.hsd")
    call dftbp%setStressEvaluation(.false.)
    do iStep = 0, iStepStress
      call evaluateStep_(dftbp, iStep, energy)
    end do
    call dftbp%getStressTensor(stress)
    call TDftbPlus_destruct(dftbp)
    print "(A)", "Stress of a propagated step evaluated without it not refused"

  end subroutine testRefuseStressXl_


  !! More SCC iterations per geometry than the charge mixer keeps (MaxSCCIterations of the input;
  !! expected to stop with an error)
  subroutine testRefuseSccIterationsMax_()

    type(TDftbPlus) :: dftbp
    integer :: maxSccIter
    logical :: isSccConvRequired

    call initCalculator_(dftbp, "dftb_in.hsd")
    call dftbp%getSccIterations(maxSccIter, isSccConvRequired)
    call dftbp%setSccIterations(maxSccIter + 1, isSccConvRequired)
    call TDftbPlus_destruct(dftbp)
    print "(A)", "SCC iterations above MaxSCCIterations not refused"

  end subroutine testRefuseSccIterationsMax_


  !! Reference charges set after a geometry was evaluated: the net charges of the SCC input are
  !! kept, also when the input charges were read from file before that evaluation. Seen through
  !! the input charges of a cycle limited to one SCC iteration (not mixed).
  subroutine testReadCharges_()

    character(*), parameter :: inputs(2) = [character(18) :: "dftb_in.hsd", "dftb_in.read.hsd"]

    type(TDftbPlus) :: dftbp
    real(dp) :: energy, z0(nAtom), chargesBefore(nAtom), chargesAfter(nAtom), changes(2)
    integer :: iInput

    ! dz0 keeps the total charge
    real(dp), parameter :: dz0(nAtom) = [0.1_dp, -0.05_dp, -0.05_dp]

    ! the first input writes charges.bin, the second reads it
    do iInput = 1, size(inputs)
      call initCalculator_(dftbp, trim(inputs(iInput)))
      call dftbp%getEnergy(energy)
      call dftbp%getInputCharges(chargesBefore)
      call dftbp%getRefCharges(z0)
      call dftbp%setSccIterations(1, .false.)
      call dftbp%setRefCharges(z0 + dz0)
      call dftbp%getInputCharges(chargesAfter)
      call TDftbPlus_destruct(dftbp)
      changes(iInput) = maxval(abs(chargesAfter - chargesBefore))
      print "(3A,E12.4)", "Net SCC input charges changed by setRefCharges (", trim(inputs(iInput)),&
          & "):", changes(iInput)
    end do
    if (any(changes > 1.0e-10_dp)) then
      error stop "setRefCharges changed the net charges of the SCC input"
    end if

    call writeTag_(inputCharges=chargesAfter)

  end subroutine testReadCharges_


  !! Shadow potential expressions for one SCC iteration from the converged charges of the geometry:
  !! energy and gradients of the converged cycle (the shadow functional is exact to second order)
  subroutine testShadow_()

    type(TDftbPlus) :: dftbp
    real(dp) :: energy, energyShadow, gradients(3, nAtom), gradientsShadow(3, nAtom)

    call initCalculator_(dftbp, "dftb_in.hsd")
    call dftbp%setGeometry(coords0)
    call dftbp%getEnergy(energy)
    call dftbp%getGradients(gradients)
    call dftbp%setShadowForces(.true.)
    call dftbp%setSccIterations(1, .false.)
    call dftbp%setGeometry(coords0)
    call dftbp%getEnergy(energyShadow)
    call dftbp%getGradients(gradientsShadow)
    call TDftbPlus_destruct(dftbp)

    print "(A,E12.4,A,E12.4)", "Shadow against converged: energy", energyShadow - energy,&
        & ", gradients", maxval(abs(gradientsShadow - gradients))
    if (abs(energyShadow - energy) > 1.0e-10_dp&
        & .or. maxval(abs(gradientsShadow - gradients)) > 1.0e-8_dp) then
      error stop "Shadow potential differs from the converged cycle"
    end if

    call writeTag_(energies=[energyShadow])

  end subroutine testShadow_


  !! Shadow potential expressions for an input they do not cover (expected to stop with an error)
  subroutine testRefuseShadow_(fileName)
    character(*), intent(in) :: fileName

    type(TDftbPlus) :: dftbp

    call initCalculator_(dftbp, fileName)
    call dftbp%setShadowForces(.true.)
    call TDftbPlus_destruct(dftbp)
    print "(2A)", "Shadow potential expressions not refused for ", fileName

  end subroutine testRefuseShadow_


  !! Evaluates MD step iStep (positive) of a trajectory along which the O atom moves along z
  subroutine evaluateStep_(dftbp, iStep, energy)
    type(TDftbPlus), intent(inout) :: dftbp
    integer, intent(in) :: iStep
    real(dp), intent(out) :: energy

    real(dp) :: coords(3, nAtom)

    coords(:,:) = coords0
    coords(3, 1) = coords(3, 1) + 0.01_dp * real(iStep, dp)
    call dftbp%setGeometry(coords, latVecs)
    call dftbp%setMdStep(int(iStep, kind=int64))
    call dftbp%getEnergy(energy)

  end subroutine evaluateStep_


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


  !! Writes the file for the internal test system
  subroutine writeTag_(stress, energies, inputCharges)
    real(dp), intent(in), optional :: stress(:,:), energies(:), inputCharges(:)

    type(TTaggedWriter) :: taggedWriter
    type(TFileDescr) :: autotestTag

    call TTaggedWriter_init(taggedWriter)
    call openFile(autotestTag, "autotest.tag", mode="w")
    if (present(stress)) then
      call taggedWriter%write(autotestTag%unit, "stress", stress)
    end if
    if (present(energies)) then
      call taggedWriter%write(autotestTag%unit, "md_energies", energies)
    end if
    if (present(inputCharges)) then
      call taggedWriter%write(autotestTag%unit, "input_charges", inputCharges)
    end if
    call closeFile(autotestTag)

  end subroutine writeTag_

end program test_runsettings
