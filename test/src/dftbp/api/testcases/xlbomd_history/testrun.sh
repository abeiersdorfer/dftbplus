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

# Restarts from the history file: continued, missing, written with other charges, cut
$RUN_CMD $TESTER history > history.log 2>&1
status=$?
cat history.log
[ $status -eq 0 ] || exit $status
for message in\
    "XLBOMD history read from 'xlbomd_history.bin'"\
    "XLBOMD history file 'xlbomd_history.bin' not found"\
    "XLBOMD history file 'xlbomd_history.bin' was not written with the charges read"\
    "XLBOMD history file 'xlbomd_history.bin' unreadable or inconsistent"; do
  if ! grep -q "$message" history.log; then
    echo "Expected message missing: $message"
    exit 1
  fi
done

# History file of another shell resolution or number of integration steps: refused
for input in dftb_in.restart.atomres.hsd dftb_in.restart.k6.hsd; do
  expect_error init.${input%.hsd}.log\
      "Remove the file to start the propagation with converged steps" init $input
done
