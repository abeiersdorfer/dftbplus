/*------------------------------------------------------------------------------------------------*/
/*  DFTB+: general package for performing fast atomistic simulations                              */
/*  Copyright (C) 2006 - 2026  DFTB+ developers group                                             */
/*                                                                                                */
/*  See the LICENSE file for terms of usage and distribution.                                     */
/*------------------------------------------------------------------------------------------------*/

/**
 * C API of the settings a driver changes between evaluations (H2O in a cubic cell, atom resolved
 * SCC, input in the runsettingsc/ folder):
 *
 * - dftbp_get_scc_iterations / dftbp_set_scc_iterations: the values of the input, the values set,
 *   the input values restored (converged energy as before);
 * - dftbp_set_input_charges / dftbp_get_input_charges: charges away from self-consistency;
 * - dftbp_set_shadow_forces (shadow potential path): one SCC iteration from fixed input charges,
 *   the gradients are the finite differences of the energy at these input charges with the shadow
 *   expressions, and not with the standard ones;
 * - dftbp_set_stress_evaluation: the stress switched on after a geometry evaluated without it is
 *   the stress of that geometry; with the charges propagated by DFTB+ (dftb_in.xl.hsd), a step
 *   evaluated with the stress switched on for it gives its stress.
 *
 * Usage: test_runsettingsc                   all checks above, writes autotest.tag
 *        test_runsettingsc refuse_stress_xl  the stress of a propagated step evaluated with the
 *                                            stress switched off (expected to stop with an error)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef WITH_MPI
#include <mpi.h>
#endif
#include "dftbplus.h"
#include "testhelpers.h"

#define NR_OF_ATOMS 3

/* MaxSCCIterations of the inputs */
#define MAX_SCC_ITER_INPUT 1000

/* Step of the finite differences (Bohr) */
#define FD_STEP 1.0e-4

/* Largest difference between gradients and finite differences of the energy that counts as equal
   (gradients up to 0.1 Ha/Bohr, the finite differences are accurate to about 1e-9) */
#define FD_TOLERANCE 1.0e-7

/* Stress components that must agree (the same geometry evaluated by two calculators,
   SCCTolerance = 1e-10) */
#define STRESS_TOLERANCE 1.0e-9

/* MD steps of the extended Lagrangian part: K + 1 = 6 converged steps (IntegrationSteps = 5), then
   propagated ones; the stress is asked for at a propagated step */
#define NR_STEPS_XL 10
#define STEP_STRESS_XL 7

/* Coordinates (Bohr, row major) and lattice vectors (Bohr, one vector per row) of the inputs */
static const double coords0[3 * NR_OF_ATOMS] = {
  0.0, -1.32280, 0.0,
  0.0, 0.0, 1.43619,
  0.0, 0.0, -1.49288
};
static const double lat_vecs[9] = {
  16.0, 0.0, 0.0,
  0.0, 16.0, 0.0,
  0.0, 0.0, 16.0
};

/* Change of the converged net charges for the input charges away from self-consistency (keeps the
   total charge) */
static const double dq_input[NR_OF_ATOMS] = {0.02, -0.01, -0.01};


/* Stops the test with a message, if the condition does not hold */
static void check(int condition, const char *message)
{
  if (!condition) {
    printf("Test failed: %s\n", message);
    exit(1);
  }
}


static double max_abs_diff(const double *aa, const double *bb, int nn)
{
  double diff = 0.0;
  int ii;

  for (ii = 0; ii < nn; ++ii) {
    diff = fmax(diff, fabs(aa[ii] - bb[ii]));
  }
  return diff;
}


static void init_calculator(DftbPlus *calculator, const char *input_file)
{
  DftbPlusInput input;

#ifdef WITH_MPI
  dftbp_init_mpi(calculator, NULL, MPI_Comm_c2f(MPI_COMM_WORLD));
#else
  dftbp_init(calculator, NULL);
#endif
  dftbp_get_input_from_file(calculator, input_file, &input);
  dftbp_process_input(calculator, &input);
  dftbp_input_final(&input);
}


/* Energy of one SCC iteration at the given coordinates from the given input charges */
static double energy_from_input(DftbPlus *calculator, const double *coords,
                                const double *input_charges)
{
  double energy;

  dftbp_set_coords_and_lattice_vecs(calculator, coords, lat_vecs);
  dftbp_set_input_charges(calculator, input_charges);
  dftbp_get_energy(calculator, &energy);
  return energy;
}


/* Largest difference between the gradients of one SCC iteration from the input charges and the
   central finite differences of its energy at fixed input charges */
static double fd_gradient_error(DftbPlus *calculator, const double *input_charges,
                                double *energy, double *gradients, double *charges)
{
  double coords[3 * NR_OF_ATOMS], energy_plus, energy_minus, error;
  int ii;

  *energy = energy_from_input(calculator, coords0, input_charges);
  dftbp_get_gradients(calculator, gradients);
  dftbp_get_gross_charges(calculator, charges);
  error = 0.0;
  for (ii = 0; ii < 3 * NR_OF_ATOMS; ++ii) {
    memcpy(coords, coords0, sizeof(coords));
    coords[ii] += FD_STEP;
    energy_plus = energy_from_input(calculator, coords, input_charges);
    coords[ii] -= 2.0 * FD_STEP;
    energy_minus = energy_from_input(calculator, coords, input_charges);
    error = fmax(error, fabs(gradients[ii] - (energy_plus - energy_minus) / (2.0 * FD_STEP)));
  }
  return error;
}


/* SCC iterations, input charges and the shadow potential path; returns energy, gradients and
   charges of the shadow potential at coords0 */
static void check_scc_settings(double *energy_shadow, double *gradients_shadow,
                               double *charges_shadow)
{
  DftbPlus calculator;
  double energy0, energy_again, energy_standard, charges0[NR_OF_ATOMS];
  double input_charges[NR_OF_ATOMS], input_charges_obtained[NR_OF_ATOMS];
  double gradients_standard[3 * NR_OF_ATOMS], charges_standard[NR_OF_ATOMS];
  double error_shadow, error_standard;
  int max_iter, require_conv, ii;

  init_calculator(&calculator, "dftb_in.hsd");

  dftbp_get_scc_iterations(&calculator, &max_iter, &require_conv);
  printf("SCC iterations of the input: %d, convergence required: %d\n", max_iter, require_conv);
  check(max_iter == MAX_SCC_ITER_INPUT && require_conv == 1,
        "dftbp_get_scc_iterations does not return the values of the input");

  /* Converged charges, then input charges away from them */
  dftbp_set_coords_and_lattice_vecs(&calculator, coords0, lat_vecs);
  dftbp_get_energy(&calculator, &energy0);
  dftbp_get_gross_charges(&calculator, charges0);
  for (ii = 0; ii < NR_OF_ATOMS; ++ii) {
    input_charges[ii] = charges0[ii] + dq_input[ii];
  }
  dftbp_set_input_charges(&calculator, input_charges);
  dftbp_get_input_charges(&calculator, input_charges_obtained);
  printf("Input charges set and obtained: %10.3e\n",
         max_abs_diff(input_charges, input_charges_obtained, NR_OF_ATOMS));
  check(max_abs_diff(input_charges, input_charges_obtained, NR_OF_ATOMS) < 1.0e-12,
        "dftbp_get_input_charges does not return the charges set");

  /* One SCC iteration per geometry, unconverged cycles accepted */
  dftbp_set_scc_iterations(&calculator, 1, 0);
  dftbp_get_scc_iterations(&calculator, &max_iter, &require_conv);
  check(max_iter == 1 && require_conv == 0,
        "dftbp_get_scc_iterations does not return the values set");

  dftbp_set_shadow_forces(&calculator, 1);
  error_shadow = fd_gradient_error(&calculator, input_charges, energy_shadow, gradients_shadow,
                                   charges_shadow);
  dftbp_set_shadow_forces(&calculator, 0);
  error_standard = fd_gradient_error(&calculator, input_charges, &energy_standard,
                                     gradients_standard, charges_standard);
  printf("Gradients against finite differences at fixed input charges: shadow %10.3e, standard "
         "%10.3e\n", error_shadow, error_standard);
  printf("Shadow against converged energy: %10.3e\n", *energy_shadow - energy0);
  check(error_shadow < FD_TOLERANCE,
        "Shadow gradients are not the derivatives of the shadow energy at fixed input charges");
  check(error_standard > 100.0 * FD_TOLERANCE,
        "Standard gradients of an unconverged cycle are the derivatives of its energy");

  /* The input values restored: converged again */
  dftbp_set_scc_iterations(&calculator, MAX_SCC_ITER_INPUT, 1);
  dftbp_get_scc_iterations(&calculator, &max_iter, &require_conv);
  check(max_iter == MAX_SCC_ITER_INPUT && require_conv == 1,
        "dftbp_get_scc_iterations does not return the restored values");
  dftbp_set_coords_and_lattice_vecs(&calculator, coords0, lat_vecs);
  dftbp_get_energy(&calculator, &energy_again);
  printf("Converged energy after restoring the SCC iterations: change %10.3e\n",
         energy_again - energy0);
  check(fabs(energy_again - energy0) < 1.0e-10,
        "Energy after restoring the SCC iterations differs from the converged one");

  dftbp_final(&calculator);
}


/* Coordinates of MD step "step" of a trajectory along which the O atom moves along z */
static void step_coords(int step, double *coords)
{
  memcpy(coords, coords0, 3 * NR_OF_ATOMS * sizeof(double));
  coords[2] += 0.01 * step;
}


/* Stress switched off and on; returns the stress of the displaced geometry */
static void check_stress_switch(double *stress_ref)
{
  DftbPlus calculator;
  double coords[3 * NR_OF_ATOMS], energy, stress[9], stress_xl[9];
  int step;

  /* Reference: the displaced geometry evaluated with the stress */
  step_coords(10, coords);
  init_calculator(&calculator, "dftb_in.hsd");
  dftbp_set_coords_and_lattice_vecs(&calculator, coords, lat_vecs);
  dftbp_get_stress_tensor(&calculator, stress_ref);
  dftbp_final(&calculator);

  init_calculator(&calculator, "dftb_in.hsd");
  dftbp_set_coords_and_lattice_vecs(&calculator, coords0, lat_vecs);
  dftbp_get_stress_tensor(&calculator, stress);
  dftbp_set_stress_evaluation(&calculator, 0);
  dftbp_set_coords_and_lattice_vecs(&calculator, coords, lat_vecs);
  dftbp_get_energy(&calculator, &energy);
  dftbp_set_stress_evaluation(&calculator, 1);
  dftbp_get_stress_tensor(&calculator, stress);
  dftbp_final(&calculator);
  printf("Stress switched on after the evaluation against the reference: %10.3e\n",
         max_abs_diff(stress, stress_ref, 9));
  check(max_abs_diff(stress, stress_ref, 9) < STRESS_TOLERANCE,
        "Stress switched on after the evaluation is not the stress of the geometry");

  /* Charges propagated by DFTB+, the stress switched on for one propagated step only */
  init_calculator(&calculator, "dftb_in.xl.hsd");
  dftbp_set_stress_evaluation(&calculator, 0);
  for (step = 0; step <= STEP_STRESS_XL; ++step) {
    if (step == STEP_STRESS_XL) {
      dftbp_set_stress_evaluation(&calculator, 1);
    }
    step_coords(step, coords);
    dftbp_set_coords_and_lattice_vecs(&calculator, coords, lat_vecs);
    dftbp_set_md_step(&calculator, step);
    dftbp_get_energy(&calculator, &energy);
  }
  dftbp_get_stress_tensor(&calculator, stress_xl);
  dftbp_final(&calculator);
  printf("Stress of propagated step %d: zz component %10.3e\n", STEP_STRESS_XL, stress_xl[8]);
  check(fabs(stress_xl[8]) > 1.0e-6, "No stress for the propagated step");
}


/* The stress of a propagated step evaluated with the stress switched off (expected to stop with an
   error) */
static void refuse_stress_xl(void)
{
  DftbPlus calculator;
  double coords[3 * NR_OF_ATOMS], energy, stress[9];
  int step;

  init_calculator(&calculator, "dftb_in.xl.hsd");
  dftbp_set_stress_evaluation(&calculator, 0);
  for (step = 0; step <= STEP_STRESS_XL; ++step) {
    step_coords(step, coords);
    dftbp_set_coords_and_lattice_vecs(&calculator, coords, lat_vecs);
    dftbp_set_md_step(&calculator, step);
    dftbp_get_energy(&calculator, &energy);
  }
  dftbp_get_stress_tensor(&calculator, stress);
  dftbp_final(&calculator);
  printf("Stress of a propagated step evaluated without it not refused\n");
}


int main(int argc, char *argv[])
{
  double energy, gradients[3 * NR_OF_ATOMS], charges[NR_OF_ATOMS], stress[9];

#ifdef WITH_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc > 1 && strcmp(argv[1], "refuse_stress_xl") == 0) {
    refuse_stress_xl();
  } else {
    check(argc == 1, "Unknown mode");
    check_scc_settings(&energy, gradients, charges);
    check_stress_switch(stress);
    /* Save some data for the internal test system */
    dftbp_write_autotest_tag(NR_OF_ATOMS, 0, 0, energy, gradients, stress, charges, NULL, NULL,
                             NULL, NULL, NULL);
  }

#ifdef WITH_MPI
  MPI_Finalize();
#endif

  return 0;
}
