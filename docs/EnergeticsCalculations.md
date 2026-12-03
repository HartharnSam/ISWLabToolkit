# Internal Waves Energetics Calculations
## What it does
These scripts are designed to calculate Turbulent Kinetic Energy (TKE) dissipation from PIV fields and Available Potential Energy calculations. 

## Background:
### Dissipation
Dissipation calculations for PIV is based on [Doron et al. (2001)](https://doi.org/10.1175/1520-0485(2001)0312108:TCADEI%3E2.0.CO;2).

We can calculate dissipation directly, using the Direct estimate version of Doron et al. (2001), assuming isotropic turbulence:

$$    \epsilon_d = 3 \nu \Biggl[ \Biggl< \left(\dfrac{\delta u}{\delta x}\right) ^2 \Biggr>  +  \Bigg \langle \left(\dfrac{\delta w}{\delta z}\right) ^2 \Bigg \rangle  + \Bigg \langle \left(\dfrac{\delta u}{\delta z}\right) ^2 \Bigg \rangle + \Bigg \langle \left(\dfrac{\delta w}{\delta x}\right) ^2 \Bigg \rangle + \\
    2 \Bigg \langle \left(\dfrac{\delta u}{\delta z} \dfrac{\delta w}{\delta x}\right) \Bigg \rangle + 4/3 \Bigg \langle \left(\dfrac{\delta u}{\delta x} \dfrac{\delta w}{\delta z}\right) \Bigg \rangle \Biggr]
$$

Alternatively, we can use power spectra to calculate dissipation. Various forms of these exist in 1D and 2D. Essentially, these calculate the power spectra of the velocity data [`spec2_ps_nopad.m`](../src/energetics/spec2_ps_nopad.m)/ [`spec_ps_nopad.m`](../src/energetics/spec_ps_nopad.m) and calculates the value of $\epsilon$ which closest fits the observed spectrum. 

The Fourier transform of the velocity is calculate. $u_i$ and $k_i$ are velocity wavenumber in the $i$ direction, ( $i=1, 2$ and $3$ are the $x, y,$ and $z$ planes) at coordinate ( $x_n$ , $z_n$ ), and $W(x_n)$ is a windowing function. 

$$ F_i(k_1, z_j) = \sum_n u_i(x_n, z_j)W(x_n, z_j) e^{-ik_1x_n} $$

From which, spectral density is:

$$ E_{ii}(k_1, z_j) = \frac{L}{2\pi N^2}\sum_n F_i(k_1, z_j)F_i^*(k_1, z_j) $$

L is the domain length, N is number of points. $F_i*$ is the complex conjugate of $F_i$. From this we get a spectra.

![Kolmogorov Nasmyth Spectra comparison](./KolmogorovNasmyth.png)

$l$ is a typical length scale of large eddies, $\eta = ( \frac{\nu}{\epsilon}) ^{1/4}$ is the Kolmogorov microscale (the smallest eddy size). According to Kolmogorov's $K^{-5/3}$ law:

$$ S = A\epsilon^{2/3}K^{-5/3} $$

$$ l^{-1} << K << \eta^{-1} $$

$A \simeq 1.5$ as a universal constant, that range is the inertial subrange. And for $K >> \eta^{-1}$, there is a $K^{-3}$ power law. 
BUT, observations in the ocean do not quite match this Kolmogorov law, and there is no analytical law covering the entire range of $K>>l^{-1}$, so there is the empirically derived Nasmyth Spectra ([Nasmyth, 1970](https://dx.doi.org/10.14288/1.0302459)). 

From the original Nasmyth Spectra ( $k_{nas}$, $E_{nas}$ ), we can calculate Nasmyth spectra for a given dissipation rate:

$$ k = k_{nas}(\frac{\nu^3}{\epsilon})^{1/4} $$

$$ E = E_{nas}(\epsilon\nu^5)^{-1/4} $$

![Nasmyth Spectra](./NasmythSpectra.png)



### Available Potential Energy
APE density (J/m) can be calculated from a column timeseries image using the method of [Boegman et al. (2005). JFM, 531, 159-180.](https://doi.org/10.1017/S0022112005003915) (eq. 3.1). The pycnocline is detected, and from there APE calculated as:

$$APE = cg  \Delta\rho  \int_{t_0}^{t_1}(\eta^2) dt$$

where $c$ is the wave speed, $g$ gravitational acceleration, $\Delta\rho = \rho_2-\rho_1$, $\eta$ the pycnocline displacement, and $t_1, t_2$ the start and end times. 

## How to use the package




## Find Boundaries
The script [`find_boundaries`](../src/energetics/find_boundaries.m) finds the location boundaries in a DigiFlow image based on brightness. It is currently set up ready to identify the internal pycnocline, the surface and ice. In the case of ice, it can be used to mask that part of the flow. In both cases, a brightness threshold is used, although this is much more fiddly to find for the ice. 



## Calculate APE
The script [`dfi_ts2APE`](../src/energetics/dfi_ts2APE.m) calculates 
pycnocline location (detected in the find_boundaries pycnocline location tool) then smoothed, and then uses the APE calculation above to output APE  from a column timeseries/Hovmoller of raw image input. 
![Pycnocline detection](./dfi_ts2APE.png)

## Calculating Dissipation
Running [`calc\_dissipation`](../src/energetics/calc_dissipation.m) produces structures with the various calculated dissipation, both spectral and direct, and using 1-D & 2-D fields. 

**Direct dissipation method** 
The bit of code to do this is [`dissipation_gradient_2D`](../src/energetics/dissipation_gradient_2D.m), but can be used directly with inputs of _U, V, dx, dy, and_ $\nu$. 

The "Direct" parts output from calc_dissipation are _e_dir_. The following parts:
- `x` \& `y`: grids corresponding to direct dissipation estimates
- `e_1dx` \& `e_1dy` : dissipation rate for homogeneous isotropic turbulence calculated as $15\nu (\frac{du}{dx})^2$ or $15\nu (\frac{dv}{dy})^2$ respectively.
- `e_diff` : Average dissipation across the image
- `e_image` : Direct estimate as in equation above
- `e_filt` : A window-mean filter applied to _e_dir.e_image_

**Spectral dissipation method** 
The "Spectral" parts of calc_dissipation therefore calculates a best fit $\epsilon$ for observed $E_{ii}$ against either the Nasmyth spectra or Kolmogorov's spectra. 

The "Spectral" parts of calc_dissipation are _e_spec_. The following parts:
- `x` \& `y` : Array for grids corresponding to spectral dissipation estimates
- `x_pix` \& `y_pix` : Arrays of pixel numbers for each x/z position
- `X_pix` \& `Y_pix` : Meshgrid type grid of _x\_pix, y\_pix_
- `e2D` \& `e2D_Nasmyth` : $k^{-5/3}$ or Nasmyth curve fit to vertical/horizontally averaged spectra respectively
- `eps_ux`, `eps_uy`, `eps_vx`, \& `eps_vy` : $k^{-5/3}$ fit to 1D spectra
- `eps_ux_Nasmyth` \& `eps_vy_Nasmyth` : Same, but for Nasmyth
- `e1d` \& `e1d_Nasmyth`: averages of corresponding eps ones

## Plotting dissipation ##
Plotting can be done: 
- simply via the _grd_ structure output by `calc_dissipation`
- through [`plot_dissipation`](../src/energetics/plot_dissipation.m). With inputs of:
    - `parameters` : Structure containing which parameters to plot, from list "direct_windowed" (`e_dir.e_filt`), "direct_unwindowed" (`e_dir.e_image`), "spectral" (`e_spec.e1d_Nasmyth`), "profile" (`e_spec.e_1d`), "piv" and "rawimage"
    - `settings` : structure containing plot settings (y_lim, x_lim, diss_lim, image_dir, image_file)
    - `e_spec` \& `e_dir` : from `calc_dissipation`
    - `II` : output from `find_boundaries`

## Acknowledgements
Written by Peter Sutherland for the Hydralab Internal Waves project [published in GRL](https://doi.org/10.1029/2019GL084710). The primary objective was to study internal solitary wave propagation in ice covered waters. The scripts have now been modified by Sam Hartharn-Evans for extended use in the Novak Laboratory, and for advanced energetics analysis to study internal solitary wave propagation in ice-covered waters. 