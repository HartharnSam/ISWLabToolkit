function fieldAll = get_combined_im(dirs, fnameBase, wildCard, repFmt, iiOutput, index, xAll, zAll, intensityRatio)
% GET_COMBINED_IM - combines the given camera files into a single data
% frame. Works by interpolation of each frame onto the shared grid provided
% by xAll, zAll
%
% INPUTS:
%   dirs: Cell array of directories with camera files. Must be longer than
%   one, apply pre-logic to call this function
%   fnameBase: Base filename, e.g. "piv_####.dfi"
%   wildCard: Number replacement wildcard, e.g. "####"
%   repFmt: Replacement format, e.g. "%04d"
%   iiOutput: file number
%   index: index for the field(s) to be read, e.g. 1 or [1 2 3];
%   xAll, zAll: Combined grids for X and Z, from get_combined_grid
%
% SEE ALSO: get_combined_grid

xs = []; zs = [];
for kk = 1:length(dirs)
    fname = fullfile(dirs{kk}, fnameBase);
    fnm_ii = strrep(fname, wildCard, sprintf(repFmt, iiOutput));
    im = dfiread(fnm_ii); % read .dfi file
    if kk == 1
        data = cell(1,length(index));
    end
    [~, ~, ~, ~, ~, ~, ~, ~, ~, ~, x, z] = dfi_grid_read(im);
    xs = [xs; x(:)]; zs = [zs; z(:)]; %#ok<AGROW>
    for ii = 1:length(index)
        tmpData = im.cdata(:,:, index(ii)).*intensityRatio(kk);
        data{ii} = [data{ii}; tmpData(:)];
        
    end
end

fieldAll = nan(size(xAll, 1), size(xAll, 2), length(index));
for ii = 1:length(index)
    fieldAll(:, :, ii) = griddata(xs, zs, data{ii}, xAll, zAll, "natural"); %#ok<GRIDD>
end



