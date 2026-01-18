#!/bin/bash

# Clean CFD
cd CFD/
rm -rf ../log_* processor*/ constant/polyMesh/ clockData/ log.liggghts
cd ../

#Clean DEM
cd DEM/
rm -rf log.liggghts *.txt post/
cd ../