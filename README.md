# ISW Lab Toolkit

## What it is
This is a toolkit/collection of scripts, functions, bits of files that help to make the lab work go smoothly in the Geophysical Fluid Dynamics lab in Newcastle University.

The lab data primarily comes in 2 forms:
- image-type data from cameras, processed initially in DigiFlow
- density profile data from microconductivity probes (which run on an Arduino system)
There is also metadata stored on paper record forms and in excel based index sheets. 

The scripts contain the main functions to run the systems, read this data into MATLAB and analyse, as well as in places scripts that interface into other software (primarily here DigiFlow). A couple of the MATLAB scripts help in the basic day-to-day running of the lab. 

## Installation 
First off: 
	```git clone --recurse-submodules https://github.com/HartharnSam/ISWLabToolkit```
Then you'll want to add this whole ordeal to your MATLAB path, which can be done:
- temporarily with  ```addpath(genpath('path/to/the/toolkit'));```
- permanently by adding the addpath... code to `startup.m`. startup.m should be found in the file you find by typing userpath into the matlab command window - if it is not, create one.

## Getting started

| I want to: | Start Here |
|---|---|
| Read DigiFlow files | [dfiread](./src/DigiFlow_IO/dfiread.m), [dfdread](./src/DigiFlow_IO/dfdread.m), [dfi\_grid\_read](./src/DigiFlow_IO/dfi_grid_read.m), [dfsread](./src/DigiFlow_IO/dfsread.m), [ptv2mat](./src/DigiFlow_IO/ptv2mat.m) | 
| Plot DigiFlow images | [plot\_timeslices](./src/DigiFlow_plotting/plot_timeslices.m), [plot\_dfi](./src/DigiFlow_plotting/plot_dfi.m) | 
| Extract wave amplitude/wavelengths/speeds | [LabWaveProperties](./src/LabWaveProperties.m) | 
| Compare to theory waves | [calc\_DJL](./src/wavemakers/calc_DJL.m), [calc\_kdv](./src/wavemakers/calc_kdv.m) |
| Calculate dissipation and APE | [calc\_dissipation](./src/energetics/calc_dissipation.m), [dfi_ts2APE](./src/energetics/dfi_ts2APE.m) |
| Feature identification | [find\_boundaries](./src/energetics/find_boundaries.m) | 
| Day-to-day file management | [setup](./src/labutilities/setup.sh), [copycamfiles](./src/labutilities/copycamfiles.m) | 
| Camera setup | [camera\_parallelisation](./src/Cameras/camera_parallelisation.m), [twocameras.dfc](./src/Cameras/dft2txt.dfc), [UniqVision_ setup files](./src/Cameras/) |
| Run \& Process probe data | [./src/probes](./src/probes) |

## Further Reading
Things I found useful in this code writing:
- [MatPIV](https://www.mn.uio.no/math/english/people/aca/jks/matpiv/): A package which does the same PIV and PTV calculations in MATLAB. Helped me understand what's going on.
- [ISW_ParticleTrackModel](https://github.com/HartharnSam/ISW_ParticleTrackModel) : A Package for tracking particles at the surface as part of the ISW in Ice Covered Waters Project (ONE Planet PhD Studentship)

## Versioning 
Versioning Tool for GitHub is provided using the following [guide](https://travishorn.com/semantic-versioning-with-git-tags-1ef2d4aeede6)


## Citing the Toolkit
If this toolkit contributes to published work, please cite the
repository using the metadata provided in `CITATION.cff`.

![REPOSITORY Checks](https://github.com/HartharnSam/ISWLabToolkit/actions/workflows/matlab.yml/badge.svg)

