function [p, chi2] = mcnemarTest(tbl)
%MCNEMARTEST Paired nominal data test (McNemar)
%
%   [p, chi2] = mcnemarTest(tbl)
%
%   tbl must be a 2x2 contingency table:
%        [ a  b
%          c  d ]
%
%   The test uses the continuity-corrected chi-square:
%       chi2 = (|b - c| - 1)^2 / (b + c)
%
%   Returns:
%       p    - p‑value (two‑sided)
%       chi2 - chi‑square statistic
%
%   Same null hypothesis as MATLAB's mcnemar():
%   H0: proportion of discordant pairs (b vs c) is equal.

    if ~isequal(size(tbl), [2 2])
        error('Input must be a 2x2 table');
    end

    b = tbl(1,2);
    c = tbl(2,1);

    % continuity-corrected (Edwards 1948)
    chi2 = (abs(b - c) - 1)^2 / (b + c);

    % 1 degree of freedom
    p = 1 - chi2cdf(chi2, 1);
end