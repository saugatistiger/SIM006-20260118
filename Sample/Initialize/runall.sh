#!/bin/bash

rm -rf CFD/1000
rm -rf CFD/0/*Z*
rm -rf CFD/dynamicCode
chmod +x run.sh
chmod +x clean.sh
./clean.sh
./run.sh
cd CFD/
reconstructPar
postProcess -func singleGraph


