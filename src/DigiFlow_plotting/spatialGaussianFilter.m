function If = spatialGaussianFilter(I, sigmaMap, nLevels)
%SPATIALGAUSSIANFILTER Spatially varying Gaussian smoothing.
%
% Inputs:
%   I        - 2D image
%   sigmaMap - Matrix specifying Gaussian sigma at each pixel
%   nLevels  - Number of Gaussian filter levels (default 10)
%
% Output:
%   If       - Spatially filtered image

    arguments
        I (:,:) double
        sigmaMap (:,:) double
        nLevels (1,1) double = 10
    end

    assert(isequal(size(I), size(sigmaMap)), ...
        'I and sigmaMap must have identical dimensions.');

    assert(all(isfinite(sigmaMap(:)) & sigmaMap(:) >= 0), ...
        'sigmaMap must contain finite, nonnegative values.');

    assert(nLevels >= 2 && nLevels == floor(nLevels), ...
        'nLevels must be an integer >= 2.');

    % Gaussian widths to calculate
    sigmaLevels = linspace(min(sigmaMap(:)), ...
                           max(sigmaMap(:)), nLevels);

    % Handle constant sigma
    if sigmaLevels(1) == sigmaLevels(end)
        If = imgaussfilt(I, sigmaLevels(1));
        return
    end

    % Allocate output
    If = zeros(size(I));

    % Interpolate between neighbouring Gaussian levels
    for k = 1:nLevels-1

        s1 = sigmaLevels(k);
        s2 = sigmaLevels(k+1);

        % Identify pixels between these sigma levels
        mask = sigmaMap >= s1 & sigmaMap <= s2;

        if ~any(mask(:))
            continue
        end

        % Calculate Gaussian filtered images
        if s1 == 0
            I1 = I;
        else
            I1 = imgaussfilt(I, s1);
        end

        I2 = imgaussfilt(I, s2);

        % Linear interpolation weights
        w = (sigmaMap(mask) - s1) / (s2 - s1);

        % Interpolate filtered values
        If(mask) = (1-w).*I1(mask) + w.*I2(mask);

    end
end
