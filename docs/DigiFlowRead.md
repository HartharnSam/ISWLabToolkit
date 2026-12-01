# DigiFlow Read MATLAB Package

## What the project does 
MATLAB based package/workflow for processing output of DigiFlow

## Why the project is useful
Allows the user to carry out more advanced plot production/data analysis/combination with other data streams in a familiar language. Increasingly, more complex analysis codes are included as directories within this package, currently including the [`energetics`](../src/energetics) and [`particletracking`](../src/particletracking) subpackages. 

## How to get started with the project
Primary I/O (data reading in) scripts are labelled `df#read.m` or similar. Main script is the [`dfiread`](../src/DigiFlow_IO/dfiread.m) for reading in UNCOMPACTED, UNCOMPRESSED .dfi (**D**igi**F**low **I**mage) files into a structure `im`, containing the data, grid info and metadata. [`dfi_grid_read.m`](../src/DigiFlow_IO/dfi_grid_read.m) additionally reads this grid in all valuable forms into another structure (x, y vectors, matrices, Nx, Ny, dx, dy, xlim, ylim). 

### To read in .dfi images to MATLAB 
- To read in only the data run `im = dfiread('filename'); [x, y, dx, dy, nx, ny, x0, y0, xi, yi] = dfi_grid_read(im);`
- To Make a simple plot run plot_dfi;

### To make initial plots
To make plots from any kind of dfi output (a timeseries, PIV, or raw image) use the [`plot_dfi.m`](../src/DigiFlow_plotting/plot_dfi.m) function.
A very basic starting code could also be:
```
im = dfiread('filename'); [x, y, dx, dy, nx, ny, x0, y0, xi, yi] = dfi_grid_read(im);
imagesc(x, y, im.cdata(:, :, 1)); singlecycle; set(gca, 'YDir', 'normal');
``` 

For sequential reading in of files: 
```
im = dfiread('output_0000.dfi'); [x, y, dx, dy, nx, ny, x0, y0, xi, yi] = dfi_grid_read(im);
for ii = 1:100
	fnm_in = strrep('output_####.dfi', '####', sprintf('%04d', ii));
	im = dfiread(fnm_in); 
	imagesc(x, y, im.cdata(:, :, 1)); set(gca, 'YDir', 'normal'); drawnow;
end
``` 
is useful. 

## Contents
### I/O (Data reading) functions
-  [`dfiread.m`](../src/DigiFlow_IO/dfiread.m) is for reading .dfi (**D**igi**F**low **I**mage files). It is the only read script widely used and tested. 
-  [`dfi_grid_read.m`](../src/DigiFlow_IO/dfi_grid_read.m) is for turning the output of dfiread into a grid structure. Well used and tested.
-  [`dfdread.m`](.../src/DigiFlow_IO/dfdread.m) is for reading .dfd (**D**igi**F**low **D**rawing files), but it has barely been tested, and was designed for the dfd files output from Particle Tracking Velocimetry. 
- [`dfsread.m`](../src/DigiFlow_IO/dfsread.m) is for the .dfs (**D**igi**F**low **S**tatus files), but is even less tested, and I don't think it works. 
- [`ptv2mat.m`](../src/DigiFlow_IO/ptv2mat.m) is for reading in the output of Particle Tracking Velocimetry, via [`dtf2txt.dfc`](..src/Cameras/dft2txt.dfc) and outputting as .mat

### Combining Scripts
Consider there are three ways to stitch images from different cameras together:
- [`combine_dfi_images.m`](../src/DigiFlow_plotting/combine_dfi_images.m) sequentially reads in .dfi images and plots them over each other, such that the final image has the most recently plotted image on top in case of overlap. Can handle videos \& saving. Computationally less expensive, but graphically intensive due to overlap. 
- [`combine_im.m`](../src/DigiFlow_plotting/combine_im.m) loads all the images and stitches them together using interpolation, and as a result is smoother (it incorporates all data in case of overlap), computationally quite expensive, but graphically not too bad. Output is a data matrix, which can be re-analysed in the same was as the output of dfiread. 
- [`combine_digiflow_avi.m`](../src/DigiFlow_plotting/combine_digiflow_avi.m) the "easiest" fix to combine images, output each as .avi, and then re-stitch together. It kind of works, is quick to run, but it's not a "nice" solution. 
- [`convert_video.m`](../src/DigiFlow_plotting/convert_video.m) - doesn't truly fit in this category, but a useful tool for data format conversion in MATLAB, slower than an online thing, but no risk of dodgy downloads, or limits. It doesn't work for sound (yet). 

### Plotting
- [`plot_dfi`](../src/DigiFlow_plotting/plot_dfi.m) is the baseline plotter, it "should" fairly easily produce some nice looking plots. 
- [`mstreamline`](../src/DigiFlow_plotting/mstreamline.m) produces streamlines from the velocity field, works in a slightly different way to `streamline`, which is sometimes beneficial to users. See plot_dfi.m for example usage. 
- [`vekplot2.m`](../src/DigiFlow_plotting/veckplot2.m) plots quiver arrows, but unlike the matlab quiver function, they are scaled properly!
- [`vekLeg.m`](../src/DigiFlow_plotting/vekLeg.m) produces the legend (scale arrow) for vekplot2.m

### Subpackages
- [`/colormaps`](../src/utilities/colormaps) contains all of DigiFlow's inbuilt colormaps, plus newbluewhitered (perceptually uniform) and bluewhitered (non-perceptually uniform) - which are similar to the [cmocean](https://uk.mathworks.com/matlabcentral/fileexchange/57773-cmocean-perceptually-uniform-colormaps) 'delta' colormap. 
- [`energetics`](../src/energetics/) contains various tools for analysing energetics measures in the experimental output. Primarily the dissipation calculation code from Peter Sutherland, and the APE estimation code. 
- [`particletracking`](../src/particletracking) codes for processing particle tracking, see individual readme for this. 

## Users will also need
- [subaxis.m package](https://www.mathworks.com/matlabcentral/fileexchange/3696-subaxis-subplot) - NOTE: this is in the extras part of the ISWLabToolkit.

