#!/usr/bin/env bash
#------------------------------------------------------------------------------#
#  DFTB+: general package for performing fast atomistic simulations            #
#  Copyright (C) 2006 - 2026  DFTB+ developers group                           #
#                                                                              #
#  See the LICENSE file for terms of usage and distribution.                   #
#------------------------------------------------------------------------------#

RUN_CMD="$@"
TESTER=../../testers/test_dipolecorr

# Runs the tester, expecting it to stop with an error message
expect_error () {
  local log=$1 message=$2
  shift 2
  if $RUN_CMD $TESTER "$@" > $log 2>&1; then
    cat $log
    echo "Expected error not raised: $*"
    exit 1
  fi
  cat $log
  if ! grep -qF "$message" $log; then
    echo "Expected error message missing: $message"
    exit 1
  fi
}

# Writes dftb_in.hsd with one change (sed expression) to the file $1
variant () {
  sed "$2" dftb_in.hsd > $1
  if cmp -s dftb_in.hsd $1; then
    echo "Variant $1 unchanged"
    exit 1
  fi
}

# Inputs which the correction does not cover
# (without the keywords a non-SCC input does not read, which would stop it anyway)
variant dftb_in.noscc.hsd 's/SCC = Yes/SCC = No/; /SCCTolerance/d; /MaxSCCIterations/d; /EwaldParameter/d'
expect_error refuse_noscc.log "Dipole correction needs an SCC calculation" init dftb_in.noscc.hsd
variant dftb_in.charged.hsd 's/SCC = Yes/SCC = Yes\n  Charge = 0.5/'
expect_error refuse_charge.log "Dipole correction only applicable for charge neutral systems"\
    init dftb_in.charged.hsd
variant dftb_in.extcharges.hsd 's/SCC = Yes/SCC = Yes\n  ElectricField = {\n    PointCharges = {\n'\
'      CoordsAndCharges [AA] = { 2.0 3.0 8.0 0.5 }\n    }\n  }/'
expect_error refuse_ext_charges_input.log\
    "Dipole correction not applicable with external point charges" init dftb_in.extcharges.hsd
variant dftb_in.tilted.hsd 's/^0.0 0.0 12.0$/0.3 0.0 12.0/'
expect_error refuse_tilted_input.log\
    "slab normal vector has vanishing components apart of the normal direction"\
    init dftb_in.tilted.hsd

# Changes through the API which the correction does not cover
expect_error refuse_net_charge.log "Dipole correction only applicable for charge neutral systems"\
    refuse_net_charge
expect_error refuse_ext_charges.log "Dipole correction not applicable with external point charges"\
    refuse_ext_charges
expect_error refuse_blurred_ext_charges.log\
    "Dipole correction not applicable with external point charges" refuse_blurred_ext_charges
expect_error refuse_tilted_normal.log\
    "slab normal vector has vanishing components apart of the normal direction"\
    refuse_tilted_normal
expect_error refuse_z_in_plane.log\
    "only one lattice vector (the slab normal vector) has non-zero z-component" refuse_z_in_plane

# Shadow potential (XLBOMD) expressions with the correction
$RUN_CMD $TESTER shadow || exit 1

exec $RUN_CMD $TESTER slab
