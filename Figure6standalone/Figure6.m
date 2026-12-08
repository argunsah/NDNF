%% Auto-load standalone workspace variables for Figure 6 & Extended Data Fig. 6-1
standalone_dir_ = fileparts(mfilename('fullpath'));
if isempty(standalone_dir_), standalone_dir_ = pwd; end
cd(standalone_dir_);
addpath(standalone_dir_);

if ~exist('dataRasmusGABAB', 'var')
    if exist(fullfile(standalone_dir_, 'Figure6_workspace.mat'), 'file')
        S6_ = load(fullfile(standalone_dir_, 'Figure6_workspace.mat'));
    else
        matCandidates_ = dir(fullfile(standalone_dir_, '*GABAB*.mat'));
        if isempty(matCandidates_)
            error(['Missing Figure6_workspace.mat (7-threshold GABAB table with thrValue = 3.5:0.5:6.5 and condGABAB) ' ...
                   'in Figure6standalone. Please run package_Figure6_and_Figure7.m in MATLAB to locate and package it.']);
        end
        S6_ = load(fullfile(standalone_dir_, matCandidates_(1).name));
    end
    fn6_ = fieldnames(S6_);
    for k_ = 1:numel(fn6_)
        if istable(S6_.(fn6_{k_}))
            dataRasmusGABAB = S6_.(fn6_{k_});
            break;
        end
    end
    clear S6_ fn6_ k_ matCandidates_;
end
clear standalone_dir_;

% Normalize condition column name so getOptimalThresholdsPerMouseGABAB works seamlessly
if ~ismember('condGABAB', dataRasmusGABAB.Properties.VariableNames) && ...
    ismember('condDREADD', dataRasmusGABAB.Properties.VariableNames)
    dataRasmusGABAB.condGABAB = dataRasmusGABAB.condDREADD;
end

allThrs_ = unique(dataRasmusGABAB.thrValue);
if numel(allThrs_) < 7
    warning('Loaded GABAB table only has thresholds [%s]; Extended Data Fig. 6-1A requires 3.5:0.5:6.5.', num2str(allThrs_'));
end

%% BEGIN Extended Data Figure 6-1A (Layer 4 - Contralateral Baseline FR vs Spike Detection Threshold)
thr_per_mouse = getOptimalThresholdsPerMouseGABAB(dataRasmusGABAB, 4, 1:200);
xlim([min(allThrs_), max(allThrs_)]);
ylim([0, 0.01]);
target_baseline_plot = nanmean(arrayfun(@(s) nanmean(s.baseline_curve), thr_per_mouse)) / 10;
hold on;
plot([min(allThrs_), max(allThrs_)], [target_baseline_plot, target_baseline_plot], ...
    'LineStyle', '--', 'LineWidth', 2, 'Color', 'k');
title('Layer 4 - Contralateral');
set(findall(gcf, '-property', 'FontSize'), 'FontSize', 16);
ax = gca;
ax.YAxis.Exponent = 0;
box off;
exportgraphics(gcf, fullfile(pwd, 'ExtendedDataFig6_1A_OptimalThresholds.pdf'), 'ContentType', 'vector');
close(gcf);

% Map per-mouse optimal thresholds (Mice 1..4 = WT, Mice 5..9 = NDNF-NR1-KO)
mt = nan(1, max(dataRasmusGABAB.Mouse));
for i = 1:numel(thr_per_mouse)
    mt(thr_per_mouse(i).mouse) = thr_per_mouse(i).optimal_threshold;
end
fprintf('Selected optimal thresholds per mouse (Mice 1-%d): %s\n', length(mt), mat2str(mt));
%% END Extended Data Figure 6-1A

%% BEGIN Figure 6B (Bilateral Evoked SUA Firing Rate: Veh vs CGP 35348 across Layers 2/3, 4, 5 in WT & NDNF-NR1-KO)
layersToPlot = [2, 4, 5];
layerLabels  = {'Layer 2/3', 'Layer 4', 'Layer 5'};
genoLabels   = {'WT', 'NDNF-NR1-KO'};

condStrings  = strtrim(string(dataRasmusGABAB.condGABAB));
stimStrings  = strtrim(string(dataRasmusGABAB.stimTypes));
sormStrings  = strtrim(string(dataRasmusGABAB.SorM));
drugMaskAll  = (condStrings ~= "Veh");

binSize = 5; % 5-ms bins (1:2200 ms -> 440 bins; stim onset at sample 200 -> bin 40/41)
% Time vector in ms for 5-ms bin centers/edges (-200 to +2000 ms -> 440 bins)
tBinsMs = (-197.5 : binSize : 1997.5);
idxPlot = (tBinsMs >= -100 & tBinsMs <= 600);
win1Idx = find(tBinsMs > 0   & tBinsMs <= 100);  % 0-100 ms
win2Idx = find(tBinsMs > 100 & tBinsMs <= 300);  % 100-300 ms
win3Idx = find(tBinsMs > 300 & tBinsMs <= 600);  % 300-600 ms
baseIdx = find(tBinsMs < 0);                     % -200 to 0 ms baseline

fig6B = figure('Position', [100, 60, 860, 880], 'Color', 'w');
tl6B  = tiledlayout(fig6B, 3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

for lIdx = 1:3
    chosenLayer = layersToPlot(lIdx);
    for gIdx = 1:2
        if gIdx == 1
            miceGroup = 1:4; % WT
            colVeh    = [0.55, 0.55, 0.55];
            colDrug   = [0.00, 0.00, 0.00];
        else
            miceGroup = 5:9; % NDNF-NR1-KO
            colVeh    = [0.55, 0.00, 0.00];
            colDrug   = [0.90, 0.00, 0.00];
        end

        X_veh  = [];
        X_drug = [];

        for m = miceGroup
            if m > length(mt) || isnan(mt(m)), continue; end
            baseSel = (dataRasmusGABAB.Mouse == m) & ...
                      (dataRasmusGABAB.Layer == chosenLayer) & ...
                      (sormStrings == "SW") & ...
                      (dataRasmusGABAB.isSpike == 1) & ...
                      (dataRasmusGABAB.isSua == 1) & ...
                      (dataRasmusGABAB.thrValue == mt(m)) & ...
                      (stimStrings == "Bil");

            epVeh  = dataRasmusGABAB.spikeEpoch(baseSel & (condStrings == "Veh"), :);
            epDrug = dataRasmusGABAB.spikeEpoch(baseSel & drugMaskAll, :);

            if isempty(epVeh) || isempty(epDrug), continue; end

            % Average every 20 trials into single-unit PSTHs if binary 0/1 trial-level rows are stored
            hzScale = 1000;
            if mod(size(epVeh, 1), 20) == 0 && any(epVeh(:) == 1)
                uVeh  = squeeze(nanmean(reshape(epVeh,  20, [], size(epVeh, 2)),  1));
                uDrug = squeeze(nanmean(reshape(epDrug, 20, [], size(epDrug, 2)), 1));
                if size(uVeh, 1) == size(epVeh, 2) && size(epVeh, 1) == 20
                    uVeh  = uVeh';
                    uDrug = uDrug';
                end
            else
                uVeh  = epVeh;
                uDrug = epDrug;
                % In rasmusDataGABAB_20032026.mat, pre-averaged epochs were divided by nTrials=20 twice
                if nanmax(uVeh(:)) <= 0.055 && nanmax(uDrug(:)) <= 0.055
                    hzScale = 20 * 1000;
                end
            end

            % Bin into 5-ms bins and convert to baseline-subtracted Spikes/s
            nUV = size(uVeh, 1);
            nUD = size(uDrug, 1);
            bVeh  = hzScale * squeeze(nanmean(reshape(uVeh(:, 1:2200)',  binSize, 2200/binSize, nUV), 1))';
            bDrug = hzScale * squeeze(nanmean(reshape(uDrug(:, 1:2200)', binSize, 2200/binSize, nUD), 1))';
            if nUV == 1, bVeh  = bVeh(:)';  end
            if nUD == 1, bDrug = bDrug(:)'; end

            bVeh  = bVeh  - nanmean(bVeh(:, baseIdx),  2);
            bDrug = bDrug - nanmean(bDrug(:, baseIdx), 2);

            X_veh  = [X_veh;  bVeh];  %#ok<AGROW>
            X_drug = [X_drug; bDrug]; %#ok<AGROW>
        end

        [~, p1] = rm_anova_two_conditions(X_veh(:, win1Idx), X_drug(:, win1Idx));
        [~, p2] = rm_anova_two_conditions(X_veh(:, win2Idx), X_drug(:, win2Idx));
        [~, p3] = rm_anova_two_conditions(X_veh(:, win3Idx), X_drug(:, win3Idx));
        pWins   = [p1, p2, p3];

        fprintf('Figure 6B | %s | %s (n=%d units): p_bonf [0-100, 100-300, 300-600 ms] = [%.4f, %.4f, %.4f]\n', ...
            genoLabels{gIdx}, layerLabels{lIdx}, size(X_veh, 1), p1, p2, p3);

        ax = nexttile(tl6B, (lIdx - 1) * 2 + gIdx);
        hold(ax, 'on');
        mVehPlot  = nanmean(X_veh(:, idxPlot),  1);
        mDrugPlot = nanmean(X_drug(:, idxPlot), 1);
        tPlot     = tBinsMs(idxPlot);

        plot(ax, tPlot, mVehPlot,  'Color', colVeh,  'LineWidth', 1.5);
        plot(ax, tPlot, mDrugPlot, 'Color', colDrug, 'LineWidth', 1.5);

        yMax = max([mVehPlot, mDrugPlot, 10]) * 1.18;
        yMin = min([-3, min([mVehPlot, mDrugPlot]) * 1.1]);
        ylim(ax, [yMin, yMax]);
        xlim(ax, [-100, 600]);
        xticks(ax, [-100, 0, 100, 300, 600]);
        xlabel(ax, 'Time (ms)', 'FontSize', 12);
        if gIdx == 1
            ylabel(ax, sprintf('%s\nSpikes/s', layerLabels{lIdx}), 'FontSize', 12);
        else
            ylabel(ax, 'Spikes/s', 'FontSize', 12);
        end
        if lIdx == 1
            title(ax, genoLabels{gIdx}, 'FontSize', 14);
        end
        plot(ax, [0, 0], [yMin, yMax], '--', 'Color', [0.2, 0.75, 0.2], 'LineWidth', 1.2);

        % Window significance bars at top (0-100, 100-300, 300-600 ms)
        winBounds = [2, 98; 102, 298; 302, 598];
        yBarTop = yMax * 0.93;
        for w = 1:3
            plot(ax, winBounds(w, :), [yBarTop, yBarTop], 'k-', 'LineWidth', 1.2);
            if pWins(w) < 0.001
                sLbl = '***';
            elseif pWins(w) < 0.01
                sLbl = '**';
            elseif pWins(w) < 0.05
                sLbl = '*';
            else
                sLbl = 'n.s.';
            end
            text(ax, mean(winBounds(w, :)), yBarTop + 0.02 * yMax, sLbl, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 11);
        end
        text(ax, 580, yMax * 0.80, 'Veh',  'Color', colVeh,  'FontWeight', 'bold', 'HorizontalAlignment', 'right', 'FontSize', 11);
        text(ax, 580, yMax * 0.68, 'Drug', 'Color', colDrug, 'FontWeight', 'bold', 'HorizontalAlignment', 'right', 'FontSize', 11);
        set(ax, 'TickDir', 'out', 'Box', 'off', 'FontSize', 11);
    end
end

exportgraphics(fig6B, fullfile(pwd, 'Figure6B_Combined.pdf'), 'ContentType', 'vector');
close(fig6B);
%% END Figure 6B

fprintf('\nFigure 6 standalone execution complete. All PDFs saved to:\n  %s\n', pwd);
