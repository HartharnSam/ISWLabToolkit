# ISW Lab Toolkit

This is a toolkit/collection of scripts, functions, bits of files that help to make the lab work go smoothly in the Geophysical Fluid Dynamics lab in Newcastle University.

## Introduction
The lab data primarily comes in 2 forms:
- image-type data from cameras, processed initially in DigiFlow
- density profile data from microconductivity probes (which run on an Arduino system)
There is also metadata stored on paper record forms and in excel based index sheets.

The scripts contain the main functions to run the systems, read this data into MATLAB and analyse, as well as in places scripts that interface into other software (primarily here DigiFlow). A couple of the MATLAB scripts help in the basic day-to-day running of the lab. 

## Installation 
### Full Installation
First off, 
	```git clone --recurse-submodules https://github.com/HartharnSam/ISWLabToolkit```
Then you'll want to add this whole ordeal to your MATLAB path, which can be done:
- temporarily with  ```addpath(genpath('path/to/the/toolkit'));```
- permanently by adding the addpath... code to `startup.m`. startup.m should be found in the file you find by typing userpath into the matlab command window - if it is not, create one.

## Functionality
Quickguide: 
| Task | Start Here |
|---|---|
| Read DigiFlow files | [dfiread](./src/DigiFlow_IO/dfiread.m), [dfdread](./src/DigiFlow_IO/dfdread.m), [dfi\_grid\_read](./src/DigiFlow_IO/dfi_grid_read.m), [dfsread](./src/DigiFlow_IO/dfsread.m), [ptv2mat](./src/DigiFlow_IO/ptv2mat.m) | 
| Plot DigiFlow images | plot\_timeslices, plot\_dfi | 
| Extract wave amplitude/wavelengths/speeds | LabWaveProperties | 
| Compare to theory waves | calc\_DJL, calc\_kdv |
| Calculate dissipation and APE | calc\_dissipation, dfi_ts2APE |
| Feature identification | find\_boundaries | 
| Day-to-day file management | setup.sh, copycamfiles.m | 
| Camera setup | camera\_parallelisation, twocameras.dfc, UniqVision_... |
| Run \& Process probe data | ./src/probes |
## Contents:
### Directories
- [`/Cameras`](./src/Cameras) *This directory should contain files needed for camera operation in DigiFlow. More detailed README within*
- [`/DigiFlow_read`](./src/DigiFlow_IO/) *This directory should contain files needed for reading & processing DigiFlow data in MATLAB. More detailed README within*
- [`/DJLES`](./src/wavemakers/DJLES) *DJL Solver for MATLAB. Submodule only - so links directly to the GitHub repository.* 
- [`/Probes`](./src/probes) *More detailed README within*
	- [`/ProbeDrivers`](./src/probes/ProbeDrivers/) Drivers *This directory should contain files needed for operating the probes using the arduino software.*
	- [`./`](./src/probes) *Main directory contains files needed for processing probe data in MATLAB*
- [`/utilities`](./src/utilities) * Just some helper functions that are called by other functions here*
### Wavemaker codes
- [`calc_DJL.m`](./src/wavemakers/calc_DJL.m) *Calculates a DJL wave to match a given lab setup (e.g. actual densities, layer depths & wave amplitude)*
- [`calc_DJL_fromAPE.m`](./src/wavemakers/calc_DJL_fromAPE.m) *As above, but with input of APE, not amplitude*
- [`calc_kdv.m`](./src/wavemakers/calc_kdv.m) *Same as calc_DJL but for a kdv wave*
### Setup Codes
- [`camera_parallelisation.m`](./src/Cameras/camera_parallelisation.m) *helps in the task of parallelising the cameras to the tank*
- [`copycamfiles.m`](./src/labutilities/copycamfiles.m) *Copies the day's data from local D: drives to a central OneDrive - always needs modifications to new systems*
- [`setup.sh`](./src/labutilities/setup.sh) *Sets up folder structures each day, makes sure copies of relevant scripts are where they'll need to be later on*
### Standalone Post-Processing
- [`LabWaveProperties.m`](./src/LabWaveProperties.m) *New method of picking points on the pycnocline using MATLAB GUI, and saves/outputs amplitudes and wave velocity. Crucially, saves the picked points for replicability. Now also does wavelength measurements*
- [`dfconf_add.m`](./src/DigiFlow_IO/dfconf_add.m) *Adds variables (or initialises) a df.conf file in the current directory to store experiment-specific data in a way that is readable by dfconf_params*
- [`dfconf_params.m`](./src/DigiFlow_IO/dfconf_params.m) *Reads in the variables in a df.conf file to a MATLAB structure*



## Further Reading
Things I found useful in this code writing:
- [MatPIV](https://www.mn.uio.no/math/english/people/aca/jks/matpiv/): A package which does the same PIV and PTV calculations in MATLAB. Helped me understand what's going on.
- [ISW_ParticleTrackModel](https://github.com/HartharnSam/ISW_ParticleTrackModel) : A Package for tracking particles at the surface as part of the ISW in Ice Covered Waters Project (ONE Planet PhD Studentship)

## Versioning 
Versioning Tool for GitHub is provided using the following [guide](https://travishorn.com/semantic-versioning-with-git-tags-1ef2d4aeede6)


![REPOSITORY Checks](https://github.com/HartharnSam/ISWLabToolkit/actions/workflows/matlab.yml/badge.svg)

