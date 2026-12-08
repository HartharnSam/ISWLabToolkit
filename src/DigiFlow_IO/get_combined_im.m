function field_all = get_combined_im(dirs, fname_base, wildcard, X_all, Z_all, time, sprintf_fmt, index)
% GET_COMBINED_IM - combines the given camera files into a single data frame
% Will only work if dirs is multiple directories
% Works by interpolation of each frame onto the shared grid provided by X_all, Z_all
% SEE ALSO: get_combined_grid

xs = []; zs = []; 
for kk = 1:length(dirs)
    fname = fullfile(dirs{kk}, fname_base);
    fnm_ii = strrep(fname, wildcard, sprintf(sprintf_fmt, time));
    im = dfiread(fnm_ii); % read .dfi file
    if kk == 1
        data = cell(1,length(index));
    end
    [~, ~, ~, ~, ~, ~, ~, ~, ~, ~, X, Z] = dfi_grid_read(im);
    xs = [xs; X(:)]; zs = [zs; Z(:)]; 
    for i = 1:length(index)
        tmpdata = im.cdata(:,:, index(i));
        data{i} = [data{i}; tmpdata(:)];
    end
end

field_all = nan(size(X_all, 1), size(X_all, 2), length(index));
for i = 1:length(index)
    %F = scatteredInterpolant(xs, zs, data{i});
    %F.Method = 'natural';
    %F.ExtrapolationMethod = 'none';
    %field_all(:, :, i) = F(X_all, Z_all);
field_all(:, :, i) = griddata(xs, zs, data{i}, X_all, Z_all, "natural");
end



