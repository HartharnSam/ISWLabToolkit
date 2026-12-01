function get_combined_im(dirs, fname_base, wildcrd, X_all, Z_all, time)
% GET_COMBINED_IM - combines the given camera files into a single data frame
% Will only work if dirs is multiple directories
% Works by interpolation of each frame onto the shared grid provided by X_all, Z_all
% SEE ALSO: get_combined_grid


field_all = X_all.*NaN;
for kk = 1:length(dirs)
    %fname{kk} = fullfile(ColumnProperties.DirectoryName{kk}, fname_base);
    cd(dirs{kk})
    fnm_ii = strrep(fname_base, wildcrd, sprintf('%03d',time(kk)));
    im = dfiread(fnm_ii); % read .dfi file

    [x, z, ~, ~, ~, ~, ~, ~, ~, ~, X, Z] = dfi_grid_read(im);

    inds = (X_all >= min(x)) & (X_all < max(x)) & (Z_all >= min(z)) & (Z_all < max(z));

    field_tmp = interp2(X, Z, im.cdata(:, :, 1), X_all, Z_all);
    field_all(inds) = field_tmp(inds);
end

