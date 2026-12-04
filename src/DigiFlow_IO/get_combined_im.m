function field_all = get_combined_im(dirs, fname_base, wildcard, X_all, Z_all, time, sprintf_fmt)
% GET_COMBINED_IM - combines the given camera files into a single data frame
% Will only work if dirs is multiple directories
% Works by interpolation of each frame onto the shared grid provided by X_all, Z_all
% SEE ALSO: get_combined_grid

xs = []; zs = []; 
for kk = 1:length(dirs)
    fname = fullfile(dirs{kk}, fname_base);
    fnm_ii = strrep(fname_base, wildcard, sprintf(sprintf_fmt, time));
    im = dfiread(fnm_ii); % read .dfi file
    if kk == 1
        data = cell(1,size(im.cdata, 3));
    end
    [~, ~, ~, ~, ~, ~, ~, ~, ~, ~, X, Z] = dfi_grid_read(im);
    xs = [xs; X(:)]; zs = [zs; Z(:)]; 
    for i = 1:size(im.cdata, 3)
        tmpdata = im.cdata(:,:, i);
        data{i} = [data{i}; tmpdata(:)];
    end
end

field_all = nan(size(X_all, 1), size(X_all, 2), size(im.cdata, 3));
for i = 1:size(im.cdata, 3)
    F = scatteredInterpolant(xs, zs, data{i});
    F.Method = 'natural';
    field_all = F(X_all, Z_all);
end

%inds = (X_all >= min(x)) & (X_all < max(x)) & (Z_all >= min(z)) & (Z_all < max(z));
%field_tmp = F
%field_tmp = interp2(X, Z, im.cdata(:, :, 1), X_all, Z_all);
%field_all(inds) = field_tmp(inds);


