#!/usr/bin/env bash
#------------------------------------------------------------------------------#
#  DFTB+: general package for performing fast atomistic simulations            #
#  Copyright (C) 2006 - 2026  DFTB+ developers group                           #
#                                                                              #
#  See the LICENSE file for terms of usage and distribution.                   #
#------------------------------------------------------------------------------#

RUN_CMD="$@"
TESTER=../../testers/test_xlbomd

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

# A driver must not set the SCC iterations or the input charges while DFTB+ propagates them
expect_error refuse_scc_iterations.log\
    "setSccIterations: the SCC iterations are set by the extended Lagrangian" refuse_scc_iterations
expect_error refuse_input_charges.log\
    "setInputCharges: the SCC input charges are set by the extended Lagrangian" refuse_input_charges

exec $RUN_CMD $TESTER propagated
