#!/usr/bin/env bash
#------------------------------------------------------------------------------#
#  DFTB+: general package for performing fast atomistic simulations            #
#  Copyright (C) 2006 - 2026  DFTB+ developers group                           #
#                                                                              #
#  See the LICENSE file for terms of usage and distribution.                   #
#------------------------------------------------------------------------------#

# An Xlbomd/XlbomdFast block in the Hamiltonian is for MD driven through the API (API tests
# xlbomd_*): the dftb+ program refuses it with and without a Driver, and runs the MD with the block
# in the VelocityVerlet driver.

DFTBPLUS_CMD=$*

# Runs DFTB+ on the input <file>, expecting it to stop with an error message
expect_error () {
  local file=$1 message=$2
  cp $file dftb_in.hsd
  if $DFTBPLUS_CMD > ${file%.hsd}.log 2>&1; then
    cat ${file%.hsd}.log
    echo "Input $file not refused"
    exit 1
  fi
  if ! grep -q "$message" ${file%.hsd}.log; then
    cat ${file%.hsd}.log
    echo "Expected error message missing: $message"
    exit 1
  fi
}

mv dftb_in.hsd md.hsd
expect_error hamiltonian.hsd "Xlbomd/XlbomdFast in the Hamiltonian needs an MD driven through the API"
expect_error driver.hsd "Xlbomd/XlbomdFast in the Hamiltonian is for MD driven through the API"

cp md.hsd dftb_in.hsd
exec $DFTBPLUS_CMD
