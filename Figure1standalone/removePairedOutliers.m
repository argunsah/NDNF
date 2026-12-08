function [data_veh_clean, data_CNO_clean, mask_keep, mask_bad, low, high, X] = removePairedOutliers(data_veh, data_CNO, pLow, pHigh)
%REMOVEPAIREDOUTLIERS Remove paired outliers using percentile thresholds.
%
%   [veh_clean, cno_clean, mask_keep, mask_bad, low, high] = removePairedOutliers(veh, cno)
%   removes pairs where either value falls outside the 1st–99th percentile
%   (computed per column) and returns cleaned, paired vectors.
%
%   Inputs:
%       data_veh   - numeric vector (Veh condition)
%       data_CNO   - numeric vector (CNO condition)
%       pLow       - lower percentile (default: 1)
%       pHigh      - upper percentile (default: 99)
%
%   Outputs:
%       data_veh_clean - cleaned Veh values (paired with CNO)
%       data_CNO_clean - cleaned CNO values (paired with Veh)
%       mask_keep      - logical Nx1, true for kept pairs
%       mask_bad       - logical Nx1, true for removed pairs
%       low            - 1x2 vector of lower percentile thresholds [veh_low cno_low]
%       high           - 1x2 vector of upper percentile thresholds [veh_high cno_high]
%
%   Notes:
%     - Pairs are removed if EITHER side is outside its percentile range.
%     - NaNs are treated as outliers and the whole pair is removed.
%     - Percentiles are computed column-wise on the paired data.
%
%   Example:
%       [veh_c, cno_c] = removePairedOutliers(data_neuron_bilateral_veh, ...
%                                             data_neuron_bilateral_CNO, 1, 99);
%       figure;
%       pairedScatterBox(veh_c, cno_c, 'XLabels', {'Veh','CNO'});
%
%   See also: prctile, isoutlier

    if nargin < 3 || isempty(pLow),  pLow  = 1;   end
    if nargin < 4 || isempty(pHigh), pHigh = 99;  end
    if ~isvector(data_veh) || ~isvector(data_CNO)
        error('Inputs data_veh and data_CNO must be vectors.');
    end
    if numel(data_veh) ~= numel(data_CNO)
        error('Inputs must be the same length to preserve pairing.');
    end
    if ~(isscalar(pLow) && isscalar(pHigh) && pLow < pHigh && pLow >= 0 && pHigh <= 100)
        error('pLow and pHigh must be scalars with 0 <= pLow < pHigh <= 100.');
    end

    % Make Nx2 matrix of pairs
    X = [data_veh(:), data_CNO(:)];

    % Percentile thresholds per column
    low  = prctile(X, pLow,  1);   % 1x2
    high = prctile(X, pHigh, 1);   % 1x2

    % Mark outliers per column (NaNs counted as bad)
    bad1 = X(:,1) < low(1)  | X(:,1) > high(1)  | ~isfinite(X(:,1));
    bad2 = X(:,2) < low(2)  | X(:,2) > high(2)  | ~isfinite(X(:,2));

    % Remove entire pair if either side is bad
    mask_bad  = bad1 | bad2;
    mask_keep = ~mask_bad;

    X_clean = X(mask_keep, :);

    data_veh_clean = X_clean(:,1);
    data_CNO_clean = X_clean(:,2);
end