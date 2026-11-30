function get_combined_image(dir, fname_base, wildcrd, X, Z, Times)

dir = ["../../cam1/020916/", "../../cam2/020916"];
fname_base = "piv_###.dfi";
wildcrd = "###";
Times=  [369 446 520]; % TODO: build in functionality for offset output numbers

for kk = 1:length(dirs)
    fname{kk} = fullfile(ColumnProperties.DirectoryName{kk}, fname_base);
    cd(dirs{kk})
    fnm_ii = strrep(fname{kk}, wildcrd, sprintf('%03d',first_frame(fname_base, wildcrd)));
    im = dfiread(fnm_ii); % read .dfi file
    [~, ~, ~, ~, ~, ~, ~, ~, ~, ~, X, Y]
        x_ext(kk, :), z_ext(kk, :), dx(kk), dz(kk)]  = dfi_grid_read(im);

end

interp2()

