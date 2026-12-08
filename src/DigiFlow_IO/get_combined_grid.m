function [X, Z, intensityRatio] = get_combined_grid(dirs, fnameBase, wildCard, repFmt, idx)

% First read in filenames for each camera, and get the grids
% set up

for kk = 1:length(dirs)
    fname = fullfile(dirs{kk}, fnameBase);
    fnm_ii = strrep(fname, wildCard, sprintf(repFmt, first_frame(fname, wildCard)));
    im = dfiread(fnm_ii); % read .dfi file
    [x_ext(kk, :), z_ext(kk, :), dx(kk), dz(kk)]  = dfi_grid_read(im);
end

x = min(x_ext(:)):min(abs(dx)):max(x_ext(:));
z = min(z_ext(:)):min(abs(dz)):max(z_ext(:));
[X, Z] = meshgrid(x, z);


%% match_intensities 
% what is probably best as a subfunction
if nargout == 3
    intensityRatio = ones(1, length(dirs));
    [~, frame_order] = sort(x_ext(:, 1)); % Use sort to remove assumption of directories being in order

    for ii = 2:length(dirs)
        % Identify overlap regions
        idxA = frame_order(ii-1); idxB = frame_order(ii);
        xA = x_ext(idxA, 1):dx(idxA):x_ext(idxA, 2); xA = xA(1:end-1);
        xB = x_ext(idxB, 1):dx(idxB):x_ext(idxB, 2);xB = xB(1:end-1);

        xOverlapA = find(xA > x_ext(idxB, 1));
        xOverlapB = find(xB <= x_ext(idxA, 2));

        % Read in and calculate an average brightness for each comparison
        % pair
        fname = fullfile(dirs{idxA}, fnameBase);
        fnm_ii = strrep(fname, wildCard, sprintf(repFmt, first_frame(fname, wildCard)));
        im = dfiread(fnm_ii); % read .dfi file
        brightA = mean(im.cdata(:, xOverlapA, idx), "all");

        fname = fullfile(dirs{idxB}, fnameBase);
        fnm_ii = strrep(fname, wildCard, sprintf(repFmt, first_frame(fname, wildCard)));
        im = dfiread(fnm_ii); % read .dfi file
        brightB = mean(im.cdata(:, xOverlapB, idx), "all");

        % Calculate brightness ratio for this pair
        intensityRatio(ii) = brightA/brightB;
    end
end
intensityRatio = cumprod(intensityRatio);