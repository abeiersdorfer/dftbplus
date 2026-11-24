/*------------------------------------------------------------------------------------------------*/
/*  DFTB+: general package for performing fast atomistic simulations                              */
/*  Copyright (C) 2006 - 2026  DFTB+ developers group                                             */
/*                                                                                                */
/*  See the LICENSE file for terms of usage and distribution.                                     */
/*------------------------------------------------------------------------------------------------*/

/**
 * C API of the shell reference charges and of the extended Lagrangian (XLBOMD) propagation of the
 * SCC charges by DFTB+ for an MD driven through the API: an H2O molecule with shell resolved SCC
 * and an XlbomdFast block in the Hamiltonian (dftb_in.hsd), moved by velocity Verlet steps whose
 * step numbers are passed with dftbp_set_md_step; after dftbp_clear_md_step the next step starts
 * the propagation over.
 *
 * Use it with the input in the xlbomdc/ folder.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#ifdef WITH_MPI
#include <mpi.h>
#endif
#include "dftbplus.h"
#include "testhelpers.h"

#define NR_OF_ATOMS 3
#define NR_OF_SHELLS 4

/* K + 1 converged steps after the start of the propagation (IntegrationSteps K = 5) */
#define NR_CONVERGED_STEPS 6
#define NR_STEPS 10

/* Time step (atomic units) */
#define TIME_STEP 20.0

/* SCC error above which a step counts as propagated (converged steps: SCCTolerance = 1e-10) */
#define PROPAGATED_SCC_ERROR 1.0e-7


/* Stops the test with a message, if the condition does not hold */
void check(int condition, const char *message)
{
  if (!condition) {
    printf("Test failed: %s\n", message);
    exit(1);
  }
}


/* Evaluates the geometry as MD step "step"; returns the largest change of a net atomic charge in
   the last SCC iteration */
double evaluate(DftbPlus *calculator, const double *coords, long long step, double *energy,
                double *gradients, double *charges)
{
  double input_charges[NR_OF_ATOMS], scc_error;
  int ii;

  dftbp_set_coords(calculator, coords);
  dftbp_set_md_step(calculator, step);
  dftbp_get_energy(calculator, energy);
  dftbp_get_gradients(calculator, gradients);
  dftbp_get_gross_charges(calculator, charges);
  dftbp_get_input_charges(calculator, input_charges);
  scc_error = 0.0;
  for (ii = 0; ii < NR_OF_ATOMS; ++ii) {
    scc_error = fmax(scc_error, fabs(charges[ii] - input_charges[ii]));
  }
  return scc_error;
}


int main(int argc, char *argv[])
{
  DftbPlus calculator;
  DftbPlusInput input;

  /* Coordinates in row major format, atomic units */
  double coords[3 * NR_OF_ATOMS] = {
    0.0, -1.32280, 0.0,
    0.0, 0.0, 1.43619,
    0.0, 0.0, -1.49288
  };
  double velos[3 * NR_OF_ATOMS] = {0.0};

  const int nr_shells_expected[NR_OF_ATOMS] = {2, 1, 1};
  const double shell_charges_neutral[NR_OF_SHELLS] = {2.0, 4.0, 1.0, 1.0};
  /* The change of 0.6 on O is split over its shells by their neutral occupations (2:4) */
  double ref_charges[NR_OF_ATOMS] = {6.6, 0.9, 1.0};
  const double shell_charges_expected[NR_OF_SHELLS] = {2.2, 4.4, 0.9, 1.0};

  int nr_shells[NR_OF_ATOMS];
  double shell_charges[NR_OF_SHELLS], ref_charges_obtained[NR_OF_ATOMS];
  double masses[NR_OF_ATOMS], gradients[3 * NR_OF_ATOMS], gradients_new[3 * NR_OF_ATOMS];
  double charges[NR_OF_ATOMS], energy, energy_again, scc_error, scc_error_again;
  double charges_next[NR_OF_ATOMS], energy_next, scc_error_next;
  int ii, step;

#ifdef WITH_MPI
  MPI_Init(&argc, &argv);
  dftbp_init_mpi(&calculator, NULL, MPI_Comm_c2f(MPI_COMM_WORLD));
#else
  dftbp_init(&calculator, NULL);
#endif
  dftbp_get_input_from_file(&calculator, "dftb_in.hsd", &input);
  dftbp_process_input(&calculator, &input);
  dftbp_input_final(&input);

  check(dftbp_is_xlbomd_propagated(&calculator) == 1, "DFTB+ does not propagate the charges");

  /* Shells and their reference charges */
  dftbp_get_nr_shells(&calculator, nr_shells);
  printf("Obtained nr. of shells: %d %d %d\n", nr_shells[0], nr_shells[1], nr_shells[2]);
  for (ii = 0; ii < NR_OF_ATOMS; ++ii) {
    check(nr_shells[ii] == nr_shells_expected[ii], "Wrong number of shells");
  }
  dftbp_get_ref_shell_charges(&calculator, shell_charges);
  for (ii = 0; ii < NR_OF_SHELLS; ++ii) {
    check(fabs(shell_charges[ii] - shell_charges_neutral[ii]) < 1.0e-12,
          "Wrong reference shell charges of the neutral atoms");
  }
  dftbp_set_ref_charges(&calculator, ref_charges);
  dftbp_get_ref_shell_charges(&calculator, shell_charges);
  printf("Obtained reference shell charges: %15.10f %15.10f %15.10f %15.10f\n", shell_charges[0],
         shell_charges[1], shell_charges[2], shell_charges[3]);
  for (ii = 0; ii < NR_OF_SHELLS; ++ii) {
    check(fabs(shell_charges[ii] - shell_charges_expected[ii]) < 1.0e-12,
          "Wrong split of the reference charges over the shells");
  }
  dftbp_set_ref_shell_charges(&calculator, shell_charges_neutral);
  dftbp_get_ref_charges(&calculator, ref_charges_obtained);
  printf("Obtained reference charges: %15.10f %15.10f %15.10f\n", ref_charges_obtained[0],
         ref_charges_obtained[1], ref_charges_obtained[2]);
  check(fabs(ref_charges_obtained[0] - 6.0) < 1.0e-12
        && fabs(ref_charges_obtained[1] - 1.0) < 1.0e-12
        && fabs(ref_charges_obtained[2] - 1.0) < 1.0e-12,
        "Wrong reference charges after setting the shell reference charges");

  /* Velocity Verlet MD, starting at rest */
  dftbp_get_masses(&calculator, masses);
  scc_error = evaluate(&calculator, coords, 0, &energy, gradients, charges);
  for (step = 1; step < NR_STEPS; ++step) {
    for (ii = 0; ii < 3 * NR_OF_ATOMS; ++ii) {
      coords[ii] += TIME_STEP * velos[ii]
          - 0.5 * TIME_STEP * TIME_STEP * gradients[ii] / masses[ii / 3];
    }
    scc_error = evaluate(&calculator, coords, step, &energy, gradients_new, charges);
    printf("Step %d: energy %18.12f, SCC error %10.3e\n", step, energy, scc_error);
    check((scc_error > PROPAGATED_SCC_ERROR) == (step >= NR_CONVERGED_STEPS),
          "Unexpected converged or propagated step");
    for (ii = 0; ii < 3 * NR_OF_ATOMS; ++ii) {
      velos[ii] -= 0.5 * TIME_STEP * (gradients[ii] + gradients_new[ii]) / masses[ii / 3];
      gradients[ii] = gradients_new[ii];
    }
  }

  /* The last step again: evaluated as before */
  scc_error_again = evaluate(&calculator, coords, NR_STEPS - 1, &energy_again, gradients_new,
                             charges);
  printf("Last step again: energy change %10.3e\n", energy_again - energy);
  check(fabs(energy_again - energy) < 1.0e-10 && fabs(scc_error_again - scc_error) < 1.0e-10,
        "Repeated step differs from its first evaluation");

  /* The steps forgotten: the next step starts the propagation over (converged) */
  dftbp_clear_md_step(&calculator);
  scc_error_next = evaluate(&calculator, coords, NR_STEPS, &energy_next, gradients_new,
                            charges_next);
  printf("Next step after dftbp_clear_md_step: SCC error %10.3e\n", scc_error_next);
  check(scc_error_next <= PROPAGATED_SCC_ERROR, "Next step after clearing not converged");

  /* Save some data for the internal test system */
  dftbp_write_autotest_tag(NR_OF_ATOMS, 0, 0, energy, gradients, NULL, charges, NULL, NULL, NULL,
                           NULL, NULL);

  dftbp_final(&calculator);
#ifdef WITH_MPI
  MPI_Finalize();
#endif

  return 0;
}
