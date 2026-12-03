function [X, Z] = get_combined_grid(dirs, fname_base, wildcrd)

% First read in filenames for each camera, and get the grids
% set up


for kk = 1:length(dirs)
    fname = fullfile(ColumnProperties.DirectoryName{kk}, fname_base);
    cd(dirs{kk})
    fnm_ii = strrep(fname, wildcrd, sprintf('%03d',first_frame(fname_base, wildcrd)));
    im = dfiread(fnm_ii); % read .dfi file
    [x_ext(kk, :), z_ext(kk, :), dx(kk), dz(kk)]  = dfi_grid_read(im);
end

grid.x = min(x_ext(:)):min(abs(dx)):max(x_ext(:));
grid.z = min(z_ext(:)):min(abs(dz)):max(z_ext(:));
[grid.X, grid.Z] = meshgrid(x, z);
