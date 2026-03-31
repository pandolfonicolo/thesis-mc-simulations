#!/bin/bash
#BSUB -J compile_mex
#BSUB -q hpc
#BSUB -W 0:30
#BSUB -R "rusage[mem=2GB]"
#BSUB -n 1
#BSUB -o compile_mex_out_%J.txt
#BSUB -e compile_mex_err_%J.txt

module load matlab/R2024b
cd ~/MCmatlab

matlab -batch "compile_mex_script"
