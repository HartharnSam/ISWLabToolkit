%function get_combined_im(dirs, fname_base, wildcrd, X_all, Z_all, time)

dirs = ["../../cam1/020916/", "../../cam2/020916"];
fname_base = "piv_###.dfi";
wildcrd = "###";
time = [699 670]; % TODO: build in functionality for offset output numbers
x = linspace(2.65, 3.95, 1000); z = linspace(0, 0.4, 500);
[X_all, Z_all]= meshgrid(x, z);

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

