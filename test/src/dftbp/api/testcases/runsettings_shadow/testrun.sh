#!/usr/bin/env bash
#------------------------------------------------------------------------------#
#  DFTB+: general package for performing fast atomistic simulations            #
#  Copyright (C) 2006 - 2026  DFTB+ developers group                           #
#                                                                              #
#  See the LICENSE file for terms of usage and distribution.                   #
#------------------------------------------------------------------------------#

RUN_CMD="$@"
TESTER=../../testers/test_runsettings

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
  if ! grep -q "$message" $log; then
    echo "Expected error message missing: $message"
    exit 1
  fi
}

# Inputs the shadow potential expressions do not cover (as Xlbomd/XlbomdFast)
expect_error refuse_shadow_constraint.log\
    "setShadowForces: Electronically constrained calculations do not yet support XLBOMD"\
    refuse_shadow dftb_in.constraint.hsd
expect_error refuse_shadow_h5.log "setShadowForces: XLBOMD does not work with the H5 correction"\
    refuse_shadow dftb_in.h5.hsd
expect_error refuse_shadow_dipole.log\
    "setShadowForces: XLBOMD does not work with the dipole correction yet"\
    refuse_shadow dftb_in.dipole.hsd

exec $RUN_CMD $TESTER shadow
