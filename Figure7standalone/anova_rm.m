function [p, table] = anova_rm(X, displayopt)
%   [p, table] = anova_rm(X, displayopt)
%   Single factor, repeated measures ANOVA (1-group or multi-group split-plot).
%   Compatible with Arash Salarian (2008) anova_rm signature:
%     X          : matrix (n x t) for 1 group, or cell array {X1, X2, ...}
%                  where X{k} is (n_k x t) for group k across t timepoints.
%     displayopt : 'on' (default) or 'off'
%     p          : [p_time] for single matrix, or
%                  [p_time, p_group, p_sample, p_interaction] for cell array.

if nargin < 2
    displayopt = 'on';
end

if ~iscell(X)
    X = {X};
end

g = numel(X);
t = size(X{1}, 2);
n_k = zeros(g, 1);
allX = [];
for k = 1:g
    Xk = X{k};
    % Drop rows with all NaNs if any, replace isolated NaNs with row mean
    if any(isnan(Xk(:)))
        for r = 1:size(Xk, 1)
            nanMask = isnan(Xk(r, :));
            if any(nanMask) && ~all(nanMask)
                Xk(r, nanMask) = mean(Xk(r, ~nanMask));
            end
        end
    end
    X{k} = Xk;
    n_k(k) = size(Xk, 1);
    allX = [allX; Xk]; %#ok<AGROW>
end

N = sum(n_k);
grandMean = mean(allX(:));

% Total SS
SST = sum((allX(:) - grandMean).^2);

% Time (within-subjects) main effect SS
timeMeans = mean(allX, 1);
SSC = N * sum((timeMeans - grandMean).^2);
dfC = t - 1;

if g == 1
    subjMeans = mean(allX, 2);
    SSS = t * sum((subjMeans - grandMean).^2);
    dfS = N - 1;

    SSE = SST - SSC - SSS;
    dfE = dfC * dfS;

    MSC = SSC / max(dfC, eps);
    MSE = SSE / max(dfE, eps);
    FC  = MSC / max(MSE, eps);
    p_time = fcdf(FC, dfC, dfE, 'upper');
    p = p_time;
    table = { ...
        'Source', 'SS', 'df', 'MS', 'F', 'Prob>F'; ...
        'Time',   SSC,  dfC,  MSC,  FC,  p_time; ...
        'Subj',   SSS,  dfS,  SSS/max(dfS,eps), [], []; ...
        'Error',  SSE,  dfE,  MSE,  [],  []; ...
        'Total',  SST,  N*t-1, [],  [],  []};
else
    % Between-groups SS (Group) and Subjects-within-groups SS (Sample)
    SSG = 0;
    SSS = 0;
    SS_group_time = 0;
    for k = 1:g
        Xk = X{k};
        nk = n_k(k);
        grpMean = mean(Xk(:));
        grpTimeMeans = mean(Xk, 1);
        subjMeans = mean(Xk, 2);

        SSG = SSG + nk * t * (grpMean - grandMean)^2;
        SSS = SSS + t * sum((subjMeans - grpMean).^2);
        SS_group_time = SS_group_time + nk * sum((grpTimeMeans - grpMean).^2);
    end
    % Interaction SS (Group x Time)
    SSI = SS_group_time - SSC + 0;
    % Exact cell-means formula for interaction:
    % sum_k n_k sum_j (bar{y}_{k.j} - bar{y}_{k..} - bar{y}_{..j} + bar{y}_{...})^2
    SSI = 0;
    for k = 1:g
        Xk = X{k};
        nk = n_k(k);
        grpMean = mean(Xk(:));
        grpTimeMeans = mean(Xk, 1);
        SSI = SSI + nk * sum((grpTimeMeans - grpMean - timeMeans + grandMean).^2);
    end

    SSE = max(0, SST - SSC - SSG - SSS - SSI);

    dfG = g - 1;
    dfS = N - g;
    dfI = (g - 1) * (t - 1);
    dfE = (N - g) * (t - 1);

    MSG = SSG / max(dfG, eps);
    MSS = SSS / max(dfS, eps);
    MSC = SSC / max(dfC, eps);
    MSI = SSI / max(dfI, eps);
    MSE = SSE / max(dfE, eps);

    FG = MSG / max(MSS, eps);
    FS = MSS / max(MSE, eps);
    FC = MSC / max(MSE, eps);
    FI = MSI / max(MSE, eps);

    p_time        = fcdf(FC, dfC, dfE, 'upper');
    p_group       = fcdf(FG, dfG, dfS, 'upper');
    p_sample      = fcdf(FS, dfS, dfE, 'upper');
    p_interaction = fcdf(FI, dfI, dfE, 'upper');

    p = [p_time, p_group, p_sample, p_interaction];
    table = { ...
        'Source',      'SS', 'df', 'MS', 'F', 'Prob>F'; ...
        'Time',        SSC,  dfC,  MSC,  FC,  p_time; ...
        'Group',       SSG,  dfG,  MSG,  FG,  p_group; ...
        'Subj(Group)', SSS,  dfS,  MSS,  FS,  p_sample; ...
        'Time*Group',  SSI,  dfI,  MSI,  FI,  p_interaction; ...
        'Error',       SSE,  dfE,  MSE,  [],  []; ...
        'Total',       SST,  N*t-1, [],  [],  []};
end

if strcmpi(displayopt, 'on')
    disp(table);
end
end
