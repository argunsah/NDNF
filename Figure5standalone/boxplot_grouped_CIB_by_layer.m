function h = boxplot_grouped_CIB_by_layer(X, varargin)
% Robust grouped boxplot: 3 stimuli (C,I,B) per layer, with spacing and jittered points.
%
% X must be L × 3 cell: rows=layers, cols=[C I B]
%

%% --- Validate input ---
if ~iscell(X)
    error('X must be L×3 cell array.');
end
[L,S] = size(X);
if S ~= 3
    error('X must have 3 columns (C, I, B).');
end

%% --- Options ---
p = inputParser;
addParameter(p,'LayerNames',{},@(c) iscellstr(c) || isstring(c));
addParameter(p,'StimulusNames',{'C','I','B'});
addParameter(p,'Colors',[1 0 0; 0 0 1; 0 0 0]);
addParameter(p,'Jitter',0.10);
addParameter(p,'ClusterGap',1.3);
addParameter(p,'GroupSpacing',0.8);
addParameter(p,'MarkerSize',6);
addParameter(p,'YLabel','Value');
addParameter(p,'ShowLegend',true);
parse(p,varargin{:});
opt = p.Results;

if isempty(opt.LayerNames)
    if L == 7
        opt.LayerNames = {'1','2','3','4','5a','5bU','5bL'};
    else
        opt.LayerNames = arrayfun(@(k) sprintf('L%d',k),1:L,'UniformOutput',false);
    end
end

%% --- Build positions ---
pos = zeros(1, L*3);
center = zeros(1, L);

k = 1;
base = 0;
for ell = 1:L
    pC = base + opt.GroupSpacing*(0) + 1;
    pI = base + opt.GroupSpacing*(1) + 1;
    pB = base + opt.GroupSpacing*(2) + 1;
    pos(k:k+2) = [pC pI pB];
    center(ell) = mean([pC pI pB]);
    base = pB + opt.ClusterGap;
    k = k + 3;
end

%% --- Flatten data ---
data = [];
grp  = [];
for ell = 1:L
    for s = 1:3
        idx = (ell-1)*3 + s;
        v = X{ell,s};
        if ~isempty(v)
            data = [data; v(:)];
            grp  = [grp; idx*ones(numel(v),1)];
        end
    end
end

%% --- Draw boxplot ---
ax = gca;
hold(ax,'on');

hBox = boxplot(ax, data, grp, ...
    'Positions', pos, ...
    'Labels', repmat({''},1,numel(pos)), ...
    'Symbol','', ...
    'Widths',0.65);

% Extract handles safely
boxes   = findobj(ax,'Tag','Box');
medians = findobj(ax,'Tag','Median');
whisk   = findobj(ax,'Tag','Whisker');
caps    = findobj(ax,'Tag','Cap');

% boxplot returns objects in reverse order → reorder
boxes   = flipud(boxes);
medians = flipud(medians);

%% --- Recolor each group safely ---
nGroups = L*3;
for g = 1:nGroups
    sIdx = mod(g-1,3)+1;  % 1=C,2=I,3=B
    c = opt.Colors(sIdx,:);

    if g <= numel(boxes)
        set(boxes(g),'Color',c,'LineWidth',1.5);
    end
    if g <= numel(medians)
        set(medians(g),'Color',c,'LineWidth',1.8);
    end

    % Whiskers come in pairs but some groups may be missing whiskers
    wIdx1 = 2*g-1;
    wIdx2 = 2*g;
    if wIdx1 <= numel(whisk)
        set(whisk(wIdx1),'Color',c,'LineWidth',1);
    end
    if wIdx2 <= numel(whisk)
        set(whisk(wIdx2),'Color',c,'LineWidth',1);
    end

    if wIdx1 <= numel(caps)
        set(caps(wIdx1),'Color',c,'LineWidth',1);
    end
    if wIdx2 <= numel(caps)
        set(caps(wIdx2),'Color',c,'LineWidth',1);
    end
end

%% --- Add jittered points ---
hPts = gobjects(nGroups,1);
ug = unique(grp);
for i = 1:numel(ug)
    g = ug(i);
    sIdx = mod(g-1,3)+1;
    c = opt.Colors(sIdx,:);
    v = data(grp == g);
    xj = pos(g) + (rand(size(v))-0.5)*2*opt.Jitter;
    hPts(i) = plot(ax,xj,v,'.','Color',c,'MarkerSize',opt.MarkerSize);
end

%% --- Final formatting ---
xticks(center);
xticklabels(opt.LayerNames);
ylabel(opt.YLabel);
box off;
set(ax,'TickDir','out');

% Legend
if opt.ShowLegend
    dummy = gobjects(3,1);
    for s = 1:3
        dummy(s) = plot(ax,NaN,NaN,'-','Color',opt.Colors(s,:),'LineWidth',1);
    end
    %legend(dummy, opt.StimulusNames,'Box','off');
end

if nargout>0
    h.ax = ax;
    h.box = hBox;
    h.points = hPts;
    h.pos = pos;
    h.center = center;
end
end