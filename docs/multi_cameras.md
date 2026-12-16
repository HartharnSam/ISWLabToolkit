# Multi Camera visualisations
`plot_timeslices.m` provides the functionality to merge camera data into single outputs, through two ancillary functions: `get_combined_grid` and `get_combined_im`. 

Example code to run a multi-camera setup is provided, but the only real change from a single camera consideration is the inclusion of multiple directories into ColumnProperties{ii}. 

## Capture and DigiFlow best practice
- Where cameras are expected to be merged into a single image, using the same camera settings (focus, zoom, aperture) helps to, aperture is the priority to match (minimising the need for brightness adjustments), whilst the other settings should first and foremost be set on the basis of the primary visualisation quality (and have comparatively little impact on the merging of frames).
- Use the same time synced start point for timestep 0 (typically this the first sliver of light used to set original.dfm timecodes). Preserve timecodes in any future cuts (such as first_cut.dfm).
- Currently, filenaming must be consistent between cameras, including the number of digits in the wildcard.

## Inner workings
Fundamentally the code works in three parts, of which only parts 1 and 3 are required for non-image data. 
1) A new regular grid is constructed across the domain set by the between minima and maxima of the combined grids, and grid spacing is the minima of the camera grid spacings (for each dimension). This part is carried out in `get_combined_grid`
2) At the earliest timestep available, the image brightness of the overlap region between each pair of cameras is compared. Image brightness is adjusted for each camera based on a simple multiplication, with the first camera staying at the same initial brightness. This is conditionally carried out in `get_combined_grid` (where there are 3 outputs requested)
3) For each frame, the data is collated into sample points, and is re-sampled (using `griddata`) back onto the new regular grid. This is carried out in `get_combined_im` at each iteration.

## Workflow
1) Capture cameras across multiple PCs. Two cameras can be operated from the same PC if the [`two_cameras.dfc`](../src/Cameras/twocameras.dfc) code is used (see separate readme for this setup). Original files first are stored as original.dfm with the original frame size, but with all cameras cut in time to the first frame at the first sliver of light for synchronisation. 
2) After capture, [TODO: first cut details, and making the PIV]. 
3) Process the data using PIV, output as piv_####.dfi files with u and w as the first two fields, and the raw image output as the third field. This optimises the storage requirements and avoids the need to use transform_to_wcs, which is an alternative option for presenting only image data. Vorticity data can be recalculated from u/w as needed. Ensure the 0 point is consistent between cameras.
4) Transfer (e.g. using [`copy_cam_files.m`](../src/labutilities/copycamfiles.m)) to OneDrive the piv_####.dfi files in a folder YYYYMMDD/CamA, YYYYMMDD/CamB etc. 



