function [fovea_coord, boxBounds] = findRingCenter(M, thresholdFactor, upperPrctile, armMultiplier)
% FINDRINGCENTER Automatically isolates the central box (ignoring the arms),
% excludes NaNs and high-value artifacts, and computes the ring's centroid.
%
% Inputs:
%   M               - 2D numeric data matrix (NaN background)
%   thresholdFactor - (Optional) Fraction of the box's main intensity range 
%                     to keep (0 to 1). Default is 0.5.
%   upperPrctile    - (Optional) Upper percentile cutoff to exclude high-value
%                     artifacts (0 to 100). Default is 99.9.
%   armMultiplier   - (Optional) Factor above median arm thickness used to
%                     detect the central box. Default is 1.5.
%
% Outputs:
%   centerRow       - Row index (Y-coordinate) of the center in M
%   centerCol       - Column index (X-coordinate) of the center in M
%   boxBounds       - [rMin, rMax, cMin, cMax] detected boundaries of the box

if nargin < 2 || isempty(thresholdFactor), thresholdFactor = 0.5; end
if nargin < 3 || isempty(upperPrctile),    upperPrctile = 99.9;   end
if nargin < 4 || isempty(armMultiplier),   armMultiplier = 1.5;   end

% 1. Count valid (non-NaN) pixels along each row and column
validMask = ~isnan(M);
rowCounts = sum(validMask, 2);
colCounts = sum(validMask, 1);

% 2. Automatically locate the central box boundaries
[rMin, rMax] = findBoxSpan(rowCounts, armMultiplier);
[cMin, cMax] = findBoxSpan(colCounts, armMultiplier);
boxBounds = [rMin, rMax, cMin, cMax];

% 3. Crop to the central box
boxM = M(rMin:rMax, cMin:cMax);

% 4. Filter out NaNs and extreme high-value artifacts within the box
validVals = boxM(~isnan(boxM));
if isempty(validVals)
    error('Detected central box contains only NaN values.');
end

minVal = min(validVals);
upperBound = prctile(validVals, upperPrctile);
lowThresh = minVal + thresholdFactor * (upperBound - minVal);

% 5. Build mask for the bright ring inside the box
mask = (boxM > lowThresh) & (boxM <= upperBound);
[rows, cols] = find(mask);

if isempty(rows)
    error('No pixels fell within the valid intensity range inside the box.');
end

% 6. Compute intensity-weighted centroid and map back to full matrix coords
weights = double(boxM(mask)) - double(lowThresh);
totalWeight = sum(weights);

centerRow = (sum(rows .* weights) / totalWeight) + (rMin - 1);
centerCol = (sum(cols .* weights) / totalWeight) + (cMin - 1);

fovea_coord = [centerCol,centerRow];

end



%% LOCAL FUNCTION
function [idxMin, idxMax] = findBoxSpan(counts, armMultiplier)
% Helper: Finds the longest contiguous span where valid pixel counts
% exceed armMultiplier * (median non-zero count).
counts = counts(:)';
nonZero = counts(counts > 0);
if isempty(nonZero)
    error('Matrix contains only NaN values.');
end

armThickness = median(nonZero);
isBox = counts > (armMultiplier * armThickness);

if ~any(isBox)
    % Fallback if no distinct arms are present
    idxMin = find(counts > 0, 1, 'first');
    idxMax = find(counts > 0, 1, 'last');
    return;
end

% Find start and end indices of all contiguous true runs
d = diff([false, isBox, false]);
starts = find(d == 1);
ends   = find(d == -1) - 1;

% Keep the longest contiguous run (ignores small jagged bumps on the arms)
[~, longestIdx] = max(ends - starts);
idxMin = starts(longestIdx);
idxMax = ends(longestIdx);


end