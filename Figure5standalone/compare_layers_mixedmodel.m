function out = compare_layers_mixedmodel(WT, KO, varargin)
%COMPARE_LAYERS_MIXEDMODEL Mixed-effects trial-level analysis (no predict needed).
%   WT and KO: cell arrays {Neuron, Stimulus}, each cell is a vector of trial latencies.
%   Optional: 'Correction' ('holm' [default] | 'bonferroni' | 'fdr'), 'Alpha' (default 0.05).
%
%   Example:
%     out = compare_layers_mixedmodel(WT, KO, 'Correction','holm', 'Alpha',0.05);

% ------------------ Optional args ------------------
p = inputParser;
addParameter(p,'Correction','holm',@(x)ischar(x)||isstring(x));
addParameter(p,'Alpha',0.05,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<1);
parse(p,varargin{:});
corrMethod = lower(string(p.Results.Correction));
alpha = p.Results.Alpha;

% ------------------ Build long table ------------------
Layer = [];
Neuron = [];
Stimulus = [];
Latency = [];

counter = 1;
[nWT, S] = size(WT);
for n = 1:nWT
    for s = 1:S
        vals = WT{n,s};
        if isempty(vals), continue; end
        Layer    = [Layer;    repmat("WT", numel(vals),1)];
        Neuron   = [Neuron;   repmat(counter, numel(vals),1)];
        Stimulus = [Stimulus; repmat(s, numel(vals),1)];
        Latency  = [Latency;  vals(:)];
    end
    counter = counter + 1;
end

[nKO, S2] = size(KO);
if S2~=S
    error('WT and KO must have the same number of stimulus columns.');
end
for n = 1:nKO
    for s = 1:S
        vals = KO{n,s};
        if isempty(vals), continue; end
        Layer    = [Layer;    repmat("KO", numel(vals),1)];
        Neuron   = [Neuron;   repmat(counter, numel(vals),1)];
        Stimulus = [Stimulus; repmat(s, numel(vals),1)];
        Latency  = [Latency;  vals(:)];
    end
    counter = counter + 1;
end

T = table(Latency, categorical(Layer), categorical(Neuron), categorical(Stimulus), ...
    'VariableNames', {'Latency','Layer','Neuron','Stimulus'});

% Set reference levels explicitly for stable coefficient names:
T.Layer = reordercats(T.Layer, {'WT','KO'});      % WT = reference
% Stimulus 1 = reference; ensure order '1','2','3'
T.Stimulus = reordercats(T.Stimulus, {'1','2','3'});

if height(T) < 10
    error('Not enough observations after building the long table.');
end

% ------------------ Mixed model ------------------
formula = 'Latency ~ Layer*Stimulus + (1 + Stimulus | Neuron)';
try
    lme = fitlme(T, formula);
catch ME
    warning('Full random-slope model failed (%s). Falling back to random intercept only.', ME.message);
    lme = fitlme(T, 'Latency ~ Layer*Stimulus + (1 | Neuron)');
end

anovaTbl = anova(lme,'DFMethod','Satterthwaite');

% ------------------ Estimated marginal means from fixed effects --------
b = fixedEffects(lme);                    % column vector of fixed effects
bn = string(lme.CoefficientNames);        % names like "(Intercept)","Layer_KO","Stimulus_2","Stimulus_3",...
P = numel(b);

% Indices (robust to name order)
idx = @(name) find(bn==name, 1);
idxInt = idx("(Intercept)");
idxL_KO   = idx("Layer_KO");

idxS2 = idx("Stimulus_2");
idxS3 = idx("Stimulus_3");

% Interaction names can be "Layer_KO:Stimulus_2" OR "Stimulus_2:Layer_KO"
idxInt12 = idx_inter(bn, "Layer_KO", "Stimulus_2");
idxInt13 = idx_inter(bn, "Layer_KO", "Stimulus_3");

% Helper to build EMM weights for a given (Layer, Stimulus)
function w = emm_weights(L, s)
    w = zeros(P,1);
    w(idxInt) = 1;
    if s==2 && ~isempty(idxS2), w(idxS2) = w(idxS2) + 1; end
    if s==3 && ~isempty(idxS3), w(idxS3) = w(idxS3) + 1; end
    if L=="KO"
        if ~isempty(idxL_KO), w(idxL_KO) = w(idxL_KO) + 1; end
        if s==2 && ~isempty(idxInt12), w(idxInt12) = w(idxInt12) + 1; end
        if s==3 && ~isempty(idxInt13), w(idxInt13) = w(idxInt13) + 1; end
    end
end

% Compute EMMs for each cell
layers = ["WT","KO"];
stims  = [1 2 3];
EMM_rows = [];
for L = layers
    for s = stims
        w = emm_weights(L,s);
        mu = sum(w.*b);
        EMM_rows = [EMM_rows; {char(L), s, mu}]; %#ok<AGROW>
    end
end
emmTable = cell2table(EMM_rows, 'VariableNames', {'Layer','Stimulus','Mean'});
emmTable.Layer = string(emmTable.Layer);
emmTable.Stimulus = double(emmTable.Stimulus);

% ------------------ Pairwise contrasts via coefTest ------------------
contrasts = {};
pairs = nchoosek(stims,2);

% Within-layer: (Stim_i - Stim_j) for each layer
for L = layers
    for k = 1:size(pairs,1)
        si = pairs(k,1); sj = pairs(k,2);
        w1 = emm_weights(L, si);
        w2 = emm_weights(L, sj);
        c = (w1 - w2)';       % row vector for coefTest
        [pval, F, ~, df] = coefTest(lme, c);
        contrasts(end+1,:) = {char(L), si, sj, F, df, pval}; %#ok<AGROW>
    end
end

% Between-layer per stimulus: (WT - KO) at each stimulus
for s = stims
    wWT = emm_weights("WT", s);
    wKO = emm_weights("KO", s);
    c = (wWT - wKO)';       % WT - KO
    [pval, F, ~, df] = coefTest(lme, c);
    contrasts(end+1,:) = {"WT_vs_KO", s, s, F, df, pval}; %#ok<AGROW>
end

contrastTbl = cell2table(contrasts, ...
    'VariableNames', {'Comparison','Stim1','Stim2','F','df','p_raw'});

% Multiple-comparisons correction
contrastTbl.p_adj = adjust_p(contrastTbl.p_raw, corrMethod);
contrastTbl.significant = contrastTbl.p_adj < alpha;

% ------------------ Output ------------------
out = struct();
out.lme     = lme;
out.anova   = anovaTbl;
out.emm     = emmTable;
out.posthoc = contrastTbl;
out.data    = T;
out.args    = struct('Correction',corrMethod,'Alpha',alpha);

end

% ---------- helpers ----------
function p_adj = adjust_p(p_raw, method)
p_raw = p_raw(:);
m = numel(p_raw);
switch lower(string(method))
    case "bonferroni"
        p_adj = min(1, m * p_raw);
    case "holm"
        [ps, idxs] = sort(p_raw, 'ascend');
        adj = (m - (0:m-1)') .* ps;
        adj = cummax(adj);
        p_adj = zeros(size(p_raw));
        p_adj(idxs) = min(1, adj);
    case "fdr"
        [ps, idxs] = sort(p_raw, 'ascend');
        q = ps .* m ./ (1:m)';
        q = flipud(cummin(flipud(q)));
        p_adj = zeros(size(p_raw));
        p_adj(idxs) = q;
    otherwise
        error('Unknown correction method: %s', method);
end
end

function id = idx_inter(names, a, b)
% Find index for 'a:b' or 'b:a'
id = find(names==(a + ":" + b), 1);
if isempty(id)
    id = find(names==(b + ":" + a), 1);
end
end