#!/usr/bin/env bash
#------------------------------------------------------------------------------#
#  DFTB+: general package for performing fast atomistic simulations            #
#  Copyright (C) 2006 - 2026  DFTB+ developers group                           #
#                                                                              #
#  See the LICENSE file for terms of usage and distribution.                   #
#------------------------------------------------------------------------------#

RUN_CMD="$@"
TESTER=../../testers/test_runsettingsc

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

# The stress switched off through the C API reaches DFTB+: a second evaluation of a propagated
# step is not that step
expect_error refuse_stress_xl.log "getStressTensor: the stress of this geometry was not evaluated"\
    refuse_stress_xl

exec $RUN_CMD $TESTER
