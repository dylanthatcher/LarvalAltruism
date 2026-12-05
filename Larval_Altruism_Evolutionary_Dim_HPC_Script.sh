#!/bin/bash

#SBATCH --job-name=Larval_Altruism_Evolutionary_Dim
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=11
#SBATCH --time=0-60:00:00
#SBATCH --mem=12G
#SBATCH --account=BISC035324
#SBATCH --array=1-77

# ———————————————————————————————————
# Script to run a simulation of larval altruism in a tropical environment under a range of parameters, testing Evolutionary hypotheses.
# The table "Simulation_Parameters" defines parameters to r--un the simulation across 33 different conditions in "Larval_Altruism_Evolutionary.m".
# ———————————————————————————————————

# The variable SimID defines the set of parameters used.
# Set SimID.
SimID=${SLURM_ARRAY_TASK_ID}

# ———————————————————————————————————
# Create a MATLAB script for the simulation run.

# Set the working directory.
cd "/user/work/pu21614/Larval_Altruism/Final"

# Create a new MATLAB script for a specific set of parameters defined by SimID.
cp "Larval_Altruism_Evolutionary_Dim.m" "Larval_Altruism_Evolutionary_Dim_${SimID}.m"


# ———————————————————————————————————
# Insert SimID into the MATLAB script.
sed -i "s/SIMID_FROM_BLUEPEBBLE_ARRAY_JOB/${SimID}/g" "Larval_Altruism_Evolutionary_Dim_${SimID}.m"


# This defines the set of parameters used in the simulation.

# ———————————————————————————————————
# Initialise the simulation run.

# Load MATLAB on BluePebble:
module load apps/matlab/r2023b

# Run this simulation in MATLAB on BluePebble:
matlab -nodisplay -nodesktop -nosplash < "Larval_Altruism_Evolutionary_Dim_${SimID}.m"

# ———————————————————————————————————
# MOVE THE RESULTS TO THE RESULTS FOLDER:

# The MATLAB script produces a MAT file containing the output variables, called 'MATLAB_Larval_Altruism_Evolutionary_Output_${SimID}.mat'. Move this to the results folder:

# Make a folder to store the outputs (if it does not already exist):
mkdir -p "MATLAB_Larval_Altruism_Evolutionary_Output"

# Move the output file into the output folder.
mv "MATLAB_Larval_Altruism_Evolutionary_Dim_Output_${SimID}.mat" "MATLAB_Larval_Altruism_Evolutionary_Output/"

# Now that this specific simulation run has completed, delete its corresponding MATLAB script from BluePebble:
rm "Larval_Altruism_Evolutionary_Dim_${SimID}.m"

# ———————————————————————————————————