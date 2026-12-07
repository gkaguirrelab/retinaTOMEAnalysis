function fovea_coords = findRingCenter(M, thresholdFactor, upperPrctile)
% FINDRINGCENTER Finds the intensity-weighted center of a bright ring,
% ignoring NaNs and extreme high-value artifacts.
%
% Inputs:
%   M               - 2D numeric data matrix (may contain NaNs)
%   thresholdFactor - (Optional) Fraction of the main distribution's range
%                     to keep (0 to 1). Default is 0.5.
%   upperPrctile    - (Optional) Upper percentile cutoff to exclude high-value
%                     artifacts (0 to 100). Default is 99.9.
%
% Outputs:
%   centerRow       - Row index (Y-coordinate) of the center
%   centerCol       - Column index (X-coordinate) of the center

if nargin < 2 || isempty(thresholdFactor)
    thresholdFactor = 0.5;
end
if nargin < 3 || isempty(upperPrctile)
    upperPrctile = 99.9;
end

% 1. Extract only non-NaN values (also speeds up percentile calculation)
validVals = M(~isnan(M));
if isempty(validVals)
    error('Matrix contains only NaN values.');
end

% 2. Define the main body of the distribution, excluding extreme artifacts
minVal = min(validVals);
upperBound = prctile(validVals, upperPrctile);
lowThresh = minVal + thresholdFactor * (upperBound - minVal);

% 3. Build mask: keep only the bright ring, exclude NaNs and artifacts
%    (In MATLAB, comparisons with NaN automatically evaluate to false)
mask = (M > lowThresh) & (M <= upperBound);
[rows, cols] = find(mask);

if isempty(rows)
    error('No pixels fell within the valid intensity range. Adjust thresholdFactor or upperPrctile.');
end

% 4. Calculate the intensity-weighted centroid
weights = double(M(mask)) - double(lowThresh);
totalWeight = sum(weights);

centerRow = sum(rows .* weights) / totalWeight;
centerCol = sum(cols .* weights) / totalWeight;

fovea_coords = [centerCol,centerRow];

end