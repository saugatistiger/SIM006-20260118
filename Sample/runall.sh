#!/bin/bash

cd CFD_test
cp -r 0/U ../Initialize/CFD/0/U
cp -r 0/epsilon ../Initialize/CFD/0/epsilon
cp -r 0/k ../Initialize/CFD/0/k
postProcess -func singleGraph

cd ../Initialize
rm -rf CFD/1
chmod +x run.sh
chmod +x clean.sh
./clean.sh
./run.sh
cd CFD/
reconstructPar
postProcess -func singleGraph
cd ../..


cp -r Initialize/CFD/system/blockMeshDict CFD/system/blockMeshDict

cp -r Initialize/CFD/1/U CFD/0/U
cp -r Initialize/CFD/1/Us CFD/0/Us
cp -r Initialize/CFD/1/Ksl CFD/0/Ksl
cp -r Initialize/CFD/1/epsilon CFD/0/epsilon
cp -r Initialize/CFD/1/k CFD/0/k
cp -r Initialize/CFD/1/p CFD/0/p
cp -r Initialize/CFD/1/nut CFD/0/nut
cp -r Initialize/CFD/1/rho CFD/0/rho
cp -r Initialize/CFD/1/voidfraction CFD/0/voidfraction

chmod +x run.sh
chmod +x clean.sh
./clean.sh
./run.sh


