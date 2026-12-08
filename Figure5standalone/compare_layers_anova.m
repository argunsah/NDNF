function out = compare_layers_anova(A, B, varargin)
%COMPARE_LAYERS_ANOVA Mixed ANOVA comparing two layers with 3 stimuli.
%   OUT = COMPARE_LAYERS_ANOVA(A, B, 'Correction', method, 'Alpha', alpha)
%   A: N x 3 matrix (neurons x stimuli) for Layer A (averaged across trials)
%   B: M x 3 matrix (neurons x stimuli) for Layer B (averaged across trials)
%
%   Performs a mixed ANOVA:
%     - Within-subject factor: Stimulus (3 levels)
%     - Between-subject factor: Layer (A vs B)
%     - Subjects: neurons (nested within Layer; different neurons across layers)
%
%   Post hocs:
%     - Within each Layer: pairwise Stimulus differences (3 comparisons)
%     - Between Layers: A vs B for each Stimulus (3 comparisons)
%
%   Multiple-comparison correction options:
%     'bonferroni' (default), 'holm', 'fdr'
%
%   Returns struct OUT with:
%     .ranova            : table from ranova (main effects & interaction)
%     .within_posthoc    : table of within-layer stimulus pairwise tests
%     .between_posthoc   : table of between-layer tests per stimulus
%     .means             : means per layer x stimulus
%     .sems              : standard errors per layer x stimulus
%     .args              : parsed args
%
%   Example:
%     out = compare_layers_anova(A, B, 'Correction','holm', 'Alpha',0.05);

% -------------------- Parse inputs --------------------
p = inputParser;
addParameter(p, 'Correction', 'bonferroni', @(s)ischar(s) || isstring(s));
addParameter(p, 'Alpha', 0.05, @(x)isnumeric(x) && isscalar(x) && x>0 && x<1);
parse(p, varargin{:});
corrMethod = lower(string(p.Results.Correction));
alpha = p.Results.Alpha;

validCorr = ["bonferroni","holm","fdr"];
if ~any(corrMethod == validCorr)
    error('Correction must be one of: %s', strjoin(validCorr, ', '));
end

% -------------------- Basic checks --------------------
if size(A,2)~=3 || size(B,2)~=3
    error('A and B must be N×3 and M×3 (3 stimuli as columns).');
end

% -------------------- Build table for fitrm --------------------
N = size(A,1);
M = size(B,1);
Y = [A; B]; % (N+M) × 3
Layer = [repmat("A", N, 1); repmat("B", M, 1)];
SubjID = (1:(N+M))';  % unique subject per row

T = table(SubjID, Layer, Y(:,1), Y(:,2), Y(:,3), ...
    'VariableNames', {'SubjID','Layer','Stim1','Stim2','Stim3'});

% Within-design for repeated factor (Stimulus)
Within = table(categorical((1:3)'),'VariableNames',{'Stimulus'});

% -------------------- Fit repeated-measures model --------------------
% Model includes Layer as between-subject factor; repeated factor is Stimulus
rm = fitrm(T, 'Stim1-Stim3 ~ Layer', 'WithinDesign', Within);

% Repeated-measures ANOVA; use a flexible covariance pattern by default
ranovaTbl = ranova(rm, 'WithinModel','Stimulus');

% -------------------- Means & SEMs --------------------
means = [mean(A,1); mean(B,1)];
sems  = [std(A,[],1)/sqrt(N); std(B,[],1)/sqrt(M)];

% -------------------- Post hocs --------------------
% 1) Within-layer: pairwise stimulus (A and B separately)
[withinA_tbl] = pairwise_stim_within(A, 'Layer','A', 'Correction',corrMethod, 'Alpha',alpha);
[withinB_tbl] = pairwise_stim_within(B, 'Layer','B', 'Correction',corrMethod, 'Alpha',alpha);
within_posthoc = [withinA_tbl; withinB_tbl];

% 2) Between-layers: per stimulus, A vs B
between_posthoc = between_layer_per_stim(A, B, 'Correction',corrMethod, 'Alpha',alpha);

% -------------------- Plot (optional quick look) --------------------
try
    figure('Color','w'); 
    hold on;
    x = 1:3;
    errorbar(x-0.03, means(1,:), sems(1,:), '-o', 'LineWidth',1.5, 'DisplayName','Layer A');
    errorbar(x+0.03, means(2,:), sems(2,:), '-o', 'LineWidth',1.5, 'DisplayName','Layer B');
    xlim([0.5 3.5]); xticks(1:3); xticklabels({'Stim1','Stim2','Stim3'});
    ylabel('Response'); title('Means ± SEM by Layer and Stimulus');
    legend('Location','best'); box off;
catch
    % plotting is best-effort (skip if headless)
end

% -------------------- Output --------------------
out = struct();
out.ranova = ranovaTbl;
out.within_posthoc = within_posthoc;
out.between_posthoc = between_posthoc;
out.means = means;
out.sems = sems;
out.args = struct('Correction',corrMethod, 'Alpha',alpha);
out.model = rm;

end % main function

% ============================================================
function tbl = pairwise_stim_within(X, varargin)
% Pairwise t-tests among the 3 stimuli within a single layer (dependent)
% Corrections: bonferroni | holm | fdr
p = inputParser;
addParameter(p,'Layer','',@(s)ischar(s) || isstring(s));
addParameter(p,'Correction','bonferroni',@(s)ischar(s) || isstring(s));
addParameter(p,'Alpha',0.05,@(x)isnumeric(x)&&isscalar(x));
parse(p, varargin{:});
layerName = string(p.Results.Layer);
corrMethod = lower(string(p.Results.Correction));
alpha = p.Results.Alpha;

S = 3;
pairs = [1 2; 1 3; 2 3];
rawP = nan(size(pairs,1),1);
tvals = nan(size(pairs,1),1);
df = size(X,1)-1;
for k = 1:size(pairs,1)
    i = pairs(k,1); j = pairs(k,2);
    % paired t-test (same neurons across stimuli)
    [~,pval,~,stats] = ttest(X(:,i), X(:,j));
    rawP(k) = pval;
    tvals(k) = stats.tstat;
end

adjP = adjust_p(rawP, corrMethod);
sig = adjP < alpha;

tbl = table( ...
    repmat(layerName,3,1), ...
    pairs(:,1), pairs(:,2), tvals, df*ones(3,1), rawP, adjP, sig, ...
    'VariableNames', {'Layer','Stim_i','Stim_j','t','df','p_raw','p_adj','significant'});
end

% ============================================================
function tbl = between_layer_per_stim(A, B, varargin)
% For each stimulus, compare Layer A vs Layer B with independent t-test
p = inputParser;
addParameter(p,'Correction','bonferroni',@(s)ischar(s) || isstring(s));
addParameter(p,'Alpha',0.05,@(x)isnumeric(x)&&isscalar(x));
parse(p, varargin{:});
corrMethod = lower(string(p.Results.Correction));
alpha = p.Results.Alpha;

S = 3;
rawP = nan(S,1);
tvals = nan(S,1);
dfs   = nan(S,1);
for s = 1:S
    % unequal variances t-test (Welch) by default is safer
    [~,pval,~,stats] = ttest2(A(:,s), B(:,s), 'Vartype','unequal');
    rawP(s) = pval;
    tvals(s) = stats.tstat;
    dfs(s) = stats.df;
end

adjP = adjust_p(rawP, corrMethod);
sig = adjP < alpha;

tbl = table((1:S)', tvals, dfs, rawP, adjP, sig, ...
    'VariableNames', {'Stimulus','t','df','p_raw','p_adj','significant'});
end

% ============================================================
function p_adj = adjust_p(p_raw, method)
% Multiple comparison correction: bonferroni | holm | fdr
method = lower(string(method));
p_raw = p_raw(:);
m = numel(p_raw);
switch method
    case "bonferroni"
        p_adj = min(1, m * p_raw);
    case "holm"
        % Holm-Bonferroni step-down
        [ps, idx] = sort(p_raw, 'ascend');
        padj = zeros(size(ps));
        for i = 1:m
            padj(i) = (m - i + 1) * ps(i);
        end
        padj = cummax(padj); % ensure monotonicity
        p_adj = zeros(size(p_raw));
        p_adj(idx) = min(1, padj);
    case "fdr"
        % Benjamini-Hochberg
        [ps, idx] = sort(p_raw, 'ascend');
        ranks = (1:m)';
        q = ps .* m ./ ranks;
        q = cummin(flipud(q));
        q = flipud(q);
        p_adj = zeros(size(p_raw));
        p_adj(idx) = min(1, q);
    otherwise
        error('Unknown correction method: %s', method);
end
end