#!/bin/bash

# Clean directory
. ./clean.sh

# Build CFD grid
cd CFD/
blockMesh
decomposePar
cd ../

#- source CFDEM env vars
. ~/.bashrc

#- include functions
source $CFDEM_SRC_DIR/lagrangian/cfdemParticle/etc/functions.sh

#--------------------------------------------------------------------------------#
#- define variables
casePath="$(dirname "$(readlink -f ${BASH_SOURCE[0]})")"
logpath=$casePath
headerText="cfdemSolverPiso_fluidisation"
logfileName="log_$headerText"
solverName="PhasecfdemSolverPiso_turb_20260108"
nrProcs="1"
machineFileName="none"   # yourMachinefileName | none
debugMode="off"          # on | off| strict
testHarnessPath="$CFDEM_TEST_HARNESS_PATH"
runOctave="false"
postproc="false"
#--------------------------------------------------------------------------------#

printf $PWD\n

#cp -r CFD/0.orig CFD/processor0/0

#- call function to run a parallel CFD-DEM case
parCFDDEMrun $logpath $logfileName $casePath $headerText $solverName $nrProcs $machineFileName $debugMode
