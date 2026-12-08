function [hFill, hMean] = plotShaded(X, color, varargin)
% plotShaded  Plot mean ± SEM as a translucent band with a mean line.
%
% Usage:
%   [hFill, hMean] = plotShaded(X, color)
%   [hFill, hMean] = plotShaded(X, color, 'Alpha',0.25, 'LineWidth',2, ...)
%
% Inputs:
%   X      : [nSamples x nCols] (rows = observations/trials, cols = time/bins)
%   color  : RGB triplet (1x3) or color char, e.g., [0.2 0.6 1] or 'r'
%
% Name-Value options:
%   'Alpha'           : Face alpha for the shaded band (default 0.25)
%   'EdgeAlpha'       : Edge alpha for the band (default 0)  % 0 = none
%   'LineWidth'       : Width of the mean line (default 2)
%   'LineColor'       : Color of the mean line (default = 0.5*face color)
%   'DisplayName'     : Legend name (default '')
%   'AddToLegend'     : true/false. If true, legend uses the mean line (default true)
%   'X'               : Custom x-vector of length size(X,2). If omitted, x = 1:nCols.
%
% Outputs:
%   hFill : handle to the fill() patch (shaded area)
%   hMean : handle to the mean line

% -------------------- Parse inputs --------------------
p = inputParser;
p.addParameter('Alpha', 0.25, @(v)isscalar(v) && v>=0 && v<=1);
p.addParameter('EdgeAlpha', 0, @(v)isscalar(v) && v>=0 && v<=1);
p.addParameter('LineWidth', 2, @(v)isscalar(v) && v>=0);
p.addParameter('LineColor', [], @(v)(ischar(v) || (isnumeric(v) && numel(v)==3)));
p.addParameter('DisplayName', '', @(v)isstring(v) || ischar(v));
p.addParameter('AddToLegend', true, @(v)islogical(v) || v==0 || v==1);
p.addParameter('X', [], @(v)isnumeric(v) && (isvector(v) || isempty(v)));
p.parse(varargin{:});
opts = p.Results;

% Ensure a current axes and OpenGL renderer once (don't overwrite others' settings)
ax = gca;
fig = ancestor(ax, 'figure');
try
    if ~strcmpi(fig.Renderer, 'opengl')
        fig.Renderer = 'opengl';
    end
catch
end

% Build x
nCols = size(X,2);
if isempty(opts.X)
    x = (1:nCols)';
else
    x = opts.X(:);
    if numel(x) ~= nCols
        error('Length of X (%d) must match number of columns in data (%d).', numel(x), nCols);
    end
end

% Compute mean and SEM across rows
m   = nanmean(X, 1)';                       % [nCols x 1]
n   = sum(~isnan(X), 1)';                   % non-NaN count per column
sem = nanstd(X, 0, 1)';                     % sample std (N-1)
sem = sem ./ sqrt(max(n,1));

% Prepare vectors
x   = x(:);
m   = m(:);
sem = sem(:);
lo  = m - sem;
hi  = m + sem;

% Valid mask (finite)
valid = isfinite(x) & isfinite(lo) & isfinite(hi);
xv    = x(valid);
lov   = lo(valid);
hiv   = hi(valid);
mv    = m(valid);

if numel(xv) < 2
    warning('Not enough valid points to draw shaded area.');
    hFill = gobjects(0);
    hMean = gobjects(0);
    return;
end

% Sort by x (monotonic increase)
[xv, order] = sort(xv);
lov = lov(order);
hiv = hiv(order);
mv  = mv(order);

% Resolve colors
if ischar(color) || (isstring(color) && isscalar(color))
    faceColor = color;
else
    faceColor = color(:).';  % ensure row vector
end
if isempty(opts.LineColor)
    if isnumeric(faceColor)
        lineColor = 0.5 * faceColor;  % darker
    else
        lineColor = faceColor;        % char color; can't scale
    end
else
    lineColor = opts.LineColor;
end

% Hold state management
holdState = ishold(ax);
hold(ax, 'on');

% --- Draw the filled band first ---
hFill = fill(ax, [xv; flipud(xv)], [hiv; flipud(lov)], faceColor, ...
    'FaceAlpha', opts.Alpha, ...
    'EdgeColor', 'none', ...
    'HandleVisibility', 'off');  % keep legend clean

% Optional translucent edge for the patch (border of the band)
if opts.EdgeAlpha > 0
    set(hFill, 'EdgeColor', faceColor, 'EdgeAlpha', opts.EdgeAlpha);
end

% --- Draw the mean line on top (so it's visible) ---
hMean = plot(ax, xv, mv, '-', 'Color', lineColor, 'LineWidth', opts.LineWidth);

% Legend behavior: use the line, not the big patch
if ~opts.AddToLegend
    set(hMean, 'HandleVisibility', 'off');
end
if ~isempty(opts.DisplayName)
    set(hMean, 'DisplayName', opts.DisplayName);
end

% Restore hold state
if ~holdState
    hold(ax, 'off');
end
end