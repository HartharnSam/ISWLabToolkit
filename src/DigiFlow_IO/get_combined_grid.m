function [X, Z] = get_combined_grid(dirs, fname_base, wildcrd, sprintf_fmt)

% First read in filenames for each camera, and get the grids
% set up

for kk = 1:length(dirs)
    fname = fullfile(dirs{kk}, fname_base);
    fnm_ii = strrep(fname, wildcrd, sprintf(sprintf_fmt, first_frame(fname, wildcrd)));
    im = dfiread(fnm_ii); % read .dfi file
    [x_ext(kk, :), z_ext(kk, :), dx(kk), dz(kk)]  = dfi_grid_read(im);
end

x = min(x_ext(:)):min(abs(dx)):max(x_ext(:));
z = min(z_ext(:)):min(abs(dz)):max(z_ext(:));
[X, Z] = meshgrid(x, z);
