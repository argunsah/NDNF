function h = pairedScatterBox(v1, v2, varargin)
%PAIREDSCATTERBOX Paired scatter with connecting lines and boxplots.
%
%   h = pairedScatterBox(v1, v2) plots:
%       - v1 as filled black circles at x = 1
%       - v2 as filled red circles at x = 2
%       - lines connecting matched points (i-th of v1 to i-th of v2)
%       - boxplots over the points at x = 1 and x = 2
%
%   v1, v2: numeric vectors (need not be equal length). NaNs are tolerated.
%           Lines are drawn only for indices where both v1(i) and v2(i) are finite.
%
%   Name-Value pairs:
%       'Axes'         : target axes handle (default: gca)
%       'Jitter'       : logical, add small horizontal jitter (default: true)
%       'JitterAmount' : scalar jitter half-range, e.g., 0.06 (default: 0.06)
%       'JitterSeed'   : numeric seed for reproducible jitter (default: [])
%       'MarkerSize'   : scatter size in points^2 (default: 36)
%       'DotAlpha'     : scatter face/edge alpha in [0,1] (default: 0.9)
%       'Color1'       : RGB for v1 points/box (default: [0 0 0])
%       'Color2'       : RGB for v2 points/box (default: [0.85 0.1 0.1])
%       'ConnectColor' : RGB for connecting lines (default: [0.6 0.6 0.6])
%       'ConnectWidth' : line width for connections (default: 0.8)
%       'LineWidth'    : alias for 'ConnectWidth' (deprecated)
%       'XLabels'      : cellstr for x tick labels (default: {'1','2'})
%       'ShowBox'      : show boxplots (default: true)
%       'BoxWidth'     : boxplot width (default: 0.5)
%       'BoxLineWidth' : line width for boxplot (default: 1.2)
%       'YLabel'       : y-axis label (default: '')
%       'Title'        : axes title (default: '')
%
%   Returns struct h with handles:
%       h.ax, h.scat1, h.scat2, h.lines (array), h.box1, h.box2
%
%   Example:
%       v1 = randn(20,1) + 1;
%       v2 = v1 + 0.2 + 0.3*randn(20,1);
%       pairedScatterBox(v1, v2, 'XLabels', {'Pre','Post'}, 'Jitter', true);
%
%   Notes:
%       - Boxplots are drawn last (on top) so their lines are clearly visible.
%       - If you prefer the dots on top, call this function with 'ShowBox',false,
%         then call boxplot before this function or adjust draw order afterwards.

    % ---- Parse inputs
    v1 = v1(:);
    v2 = v2(:);
    n1 = numel(v1);
    n2 = numel(v2);

    ip = inputParser;
    ip.addParameter('Axes', [], @(x) isempty(x) || isgraphics(x, 'axes'));
    ip.addParameter('Jitter', true, @(x) islogical(x) && isscalar(x));
    ip.addParameter('JitterAmount', 0.06, @(x) isnumeric(x) && isscalar(x) && x>=0);
    ip.addParameter('JitterSeed', [], @(x) isempty(x) || (isscalar(x) && isnumeric(x)));
    ip.addParameter('MarkerSize', 36, @(x) isnumeric(x) && isscalar(x) && x>0);
    ip.addParameter('DotAlpha', 0.9, @(x) isnumeric(x) && isscalar(x) && x>=0 && x<=1);
    ip.addParameter('Color1', [0 0 0], @(x) isnumeric(x) && numel(x)==3);
    ip.addParameter('Color2', [0.85 0.1 0.1], @(x) isnumeric(x) && numel(x)==3);
    ip.addParameter('ConnectColor', [0.6 0.6 0.6], @(x) isnumeric(x) && numel(x)==3);
    ip.addParameter('ConnectWidth', 0.8, @(x) isnumeric(x) && isscalar(x) && x>0);
    ip.addParameter('LineWidth', [], @(x) isempty(x) || (isnumeric(x) && isscalar(x) && x>0)); % alias
    ip.addParameter('XLabels', {'1','2'}, @(x) iscellstr(x) && numel(x)==2);
    ip.addParameter('ShowBox', true, @(x) islogical(x) && isscalar(x));
    ip.addParameter('BoxWidth', 0.5, @(x) isnumeric(x) && isscalar(x) && x>0);
    ip.addParameter('BoxLineWidth', 1.2, @(x) isnumeric(x) && isscalar(x) && x>0);
    ip.addParameter('YLabel', '', @(x) isstring(x) || ischar(x));
    ip.addParameter('Title',  '', @(x) isstring(x) || ischar(x));
    ip.parse(varargin{:});
    S = ip.Results;

    if ~isempty(S.LineWidth)
        S.ConnectWidth = S.LineWidth; % backward compatibility
    end

    % ---- Setup axes
    if isempty(S.Axes)
        ax = gca;
    else
        ax = S.Axes;
        axes(ax);
    end
    wasHold = ishold(ax);
    hold(ax, 'on');

    % ---- Jitter
    j1 = zeros(n1,1);
    j2 = zeros(n2,1);
    if S.Jitter
        if ~isempty(S.JitterSeed); rng(S.JitterSeed); end
        A = S.JitterAmount;
        j1 = (rand(n1,1) - 0.5) * 2 * A;
        j2 = (rand(n2,1) - 0.5) * 2 * A;
    end
    x1 = 1 + j1;
    x2 = 2 + j2;

    % ---- Scatter points
    h.scat1 = scatter(ax, x1, v1, S.MarkerSize, 'o', 'filled', ...
        'MarkerFaceColor', S.Color1, 'MarkerEdgeColor', S.Color1, ...
        'MarkerFaceAlpha', S.DotAlpha, 'MarkerEdgeAlpha', S.DotAlpha);

    h.scat2 = scatter(ax, x2, v2, S.MarkerSize, 'o', 'filled', ...
        'MarkerFaceColor', S.Color2, 'MarkerEdgeColor', S.Color2, ...
        'MarkerFaceAlpha', S.DotAlpha, 'MarkerEdgeAlpha', S.DotAlpha);

    % ---- Connecting lines for matched pairs
    m = min(n1, n2);
    valid = isfinite(v1(1:m)) & isfinite(v2(1:m));
    idx = find(valid);
    h.lines = gobjects(numel(idx),1);
    for k = 1:numel(idx)
        i = idx(k);
        h.lines(k) = plot(ax, [1 + j1(i), 2 + j2(i)], [v1(i), v2(i)], '-', ...
            'Color', S.ConnectColor, 'LineWidth', S.ConnectWidth);
    end

    % ---- Boxplots (drawn last so they are on top)
    h.box1 = gobjects(0);
    h.box2 = gobjects(0);
    if S.ShowBox
        % boxplot ignores NaNs by default
        % Draw separately at positions 1 and 2 so we can color them independently.
        h.box1 = boxplot(ax, v1, ones(n1,1), 'Positions', 1, ...
            'Colors', S.Color1, 'Symbol', '', 'Widths', S.BoxWidth, ...
            'Whisker', 1.5);
        set(findobj(ax,'Tag','Box'), 'LineWidth', S.BoxLineWidth);
        set(findobj(ax,'Tag','Median'), 'LineWidth', S.BoxLineWidth);
        set(findobj(ax,'Tag','Whisker'), 'LineWidth', S.BoxLineWidth);
        set(findobj(ax,'Tag','Outliers'), 'Visible', 'off');

        h.box2 = boxplot(ax, v2, 2*ones(n2,1), 'Positions', 2, ...
            'Colors', S.Color2, 'Symbol', '', 'Widths', S.BoxWidth, ...
            'Whisker', 1.5);
        set(findobj(ax,'Tag','Box'), 'LineWidth', S.BoxLineWidth);
        set(findobj(ax,'Tag','Median'), 'LineWidth', S.BoxLineWidth);
        set(findobj(ax,'Tag','Whisker'), 'LineWidth', S.BoxLineWidth);
        set(findobj(ax,'Tag','Outliers'), 'Visible', 'off');
    end

    % ---- Axes cosmetics
    xlim(ax, [1 - 0.5, 2 + 0.5]);
    set(ax, 'XTick', [1 2], 'XTickLabel', S.XLabels);
    box(ax, 'on');
    grid(ax, 'on');

    if ~isempty(S.YLabel)
        ylabel(ax, S.YLabel,'FontSize',16);
    end
    if ~isempty(S.Title)
        title(ax, S.Title,'FontSize',16);
    end

    h.ax = ax;

    if ~wasHold
        hold(ax, 'off');
    end

    set(findall(gcf, '-property', 'FontSize'), 'FontSize', 16);
end
