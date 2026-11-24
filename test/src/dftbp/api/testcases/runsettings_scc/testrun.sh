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

# The charge mixer keeps MaxSCCIterations iterations
expect_error refuse_scc_iterations_max.log "setSccIterations: at most MaxSCCIterations"\
    refuse_scc_iterations_max

exec $RUN_CMD $TESTER readcharges
