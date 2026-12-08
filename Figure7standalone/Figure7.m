%% Auto-load standalone workspace variables for Figure 7 (P8-P12 WT vs NDNF-NR1-KO)
standalone_dir_ = fileparts(mfilename('fullpath'));
if isempty(standalone_dir_), standalone_dir_ = pwd; end
cd(standalone_dir_);
addpath(standalone_dir_);

if ~exist('dataTable', 'var')
    if exist(fullfile(standalone_dir_, 'Figure7_workspace.mat'), 'file')
        S7_ = load(fullfile(standalone_dir_, 'Figure7_workspace.mat'));
    elseif exist(fullfile(standalone_dir_, 'dataTableAnna_07032024.mat'), 'file')
        S7_ = load(fullfile(standalone_dir_, 'dataTableAnna_07032024.mat'));
    elseif exist(fullfile(standalone_dir_, '..', 'dataTableAnna_07032024.mat'), 'file')
        S7_ = load(fullfile(standalone_dir_, '..', 'dataTableAnna_07032024.mat'));
    else
        error(['Missing Figure7_workspace.mat (or dataTableAnna_07032024.mat) in Figure7standalone. ' ...
               'Please run package_Figure6_and_Figure7.m in MATLAB to locate and package it.']);
    end
    if isfield(S7_, 'dataTable')
        dataTable = S7_.dataTable;
    elseif isfield(S7_, 'annaData') && isfield(S7_.annaData, 'dataTable')
        dataTable = S7_.annaData.dataTable;
    else
        fn_ = fieldnames(S7_);
        dataTable = S7_.(fn_{1});
    end
    clear S7_ fn_;
end
clear standalone_dir_;

%% Curated bad-unit exclusion list (from spikeSorting_SP_WT_KO_Anna.m lines 171-177)
maxSpkID = max(dataTable.spikeID);
if maxSpkID <= 317
    % Matches dataTableAnna_26022024_11_2_5.mat (317 units, lines 171-173)
    anna_badSpikes = [4 10 14 17 25 28 29 38 52 55 81 87 98 106 ...
        112 173 174 175 176 180 184 185 186 187 188 189 190 198 199 ...
        200 203 210 211 213 214 219 230 233 244 250 265 272 275 285 292 298 308];
else
    % Matches dataTableAnna_07032024.mat (334 units, lines 175-177)
    anna_badSpikes = [4 10 15 18 21 27 30 31 32 33 35 38 45 63 65 88 96 116 119 122 ...
        161 186 187 188 189 195 199 200 201 202 203 204 205 214 215 216 217 227 228 230 ...
        231 236 249 261 264 267 280 284 287 291 302 308 314];
end
badSpikes = anna_badSpikes;

%% Pre-bin all units in 5-ms bins to rank units by evoked response (lines 209-256)
contra_Multi_All = [];
ipsi_Multi_All   = [];
binSize = 5;

for spkNum = 1:maxSpkID
    if ~ismember(spkNum, anna_badSpikes)
        tempData = dataTable.binSpk(dataTable.spikeID == spkNum, :);
        if isempty(tempData), continue; end
        tempData(:, 503) = nan;

        % Vectorized 5-ms bin average across 2500 samples -> 500 bins
        nTrials = size(tempData, 1);
        tempDataBinned = squeeze(nanmean(reshape(tempData', binSize, 2500 / binSize, nTrials), 1))';

        contra_Multi = tempDataBinned(1:20, :);
        ipsi_Multi   = tempDataBinned(21:end, :);

        contra_Multi_All(:, spkNum) = mean(contra_Multi - repmat(nanmean(contra_Multi(:, 1:100), 2), [1, 500]), 1);
        ipsi_Multi_All(:, spkNum)   = mean(ipsi_Multi   - repmat(nanmean(ipsi_Multi(:, 1:100), 2),   [1, 500]), 1);
    end
end

warning('off', 'MATLAB:print:ContentTypeImageSuggested');

%% BEGIN Figure 7E (Layer 2/3), Figure 7F (Layer 4), Figure 7G (Layer 5) & Figure 7H
layersToPlot = [2, 4, 5];
layerTitles  = {'Layer 2/3', 'Layer 4', 'Layer 5'};
panelLetters = {'E', 'F', 'G'};
stimNames    = {'Contra', 'Ipsi'};
stimTitles   = {'Contralateral', 'Ipsilateral'};
pValThresh   = 0.05;

% Store response probabilities for Figure 7H: (layerIdx x stimIdx x [WT, KO])
respProbMat = zeros(3, 2, 2);
fullPValMat = nan(3, 2);

% Combined overview figure (6 rows x 2 cols: PSTH+stat above Trial Raster for L2/3, L4, L5)
figComb = figure('Position', [80, 50, 1050, 1250], 'Color', 'w');
tlComb  = tiledlayout(figComb, 6, 2, 'TileSpacing', 'tight', 'Padding', 'compact');

for stimIdx = 1:2
    if stimIdx == 1
        % Contralateral colors: bright red (WT), dark red (KO)
        color1 = [255, 0, 0] / 255;
        color2 = [130, 0, 0] / 255;
        currentDataAll = contra_Multi_All;
    else
        % Ipsilateral colors: bright blue (WT), dark blue (KO)
        color1 = [0, 0, 255] / 255;
        color2 = [0, 0, 130] / 255;
        currentDataAll = ipsi_Multi_All;
    end

    allTraces_WT = cell(1, 5);
    allTraces_KO = cell(1, 5);

    for lIdx = 1:numel(layersToPlot)
        selectedLayer = layersToPlot(lIdx);

        [~, indc] = sort(sum(currentDataAll(101:200, :)) - sum(currentDataAll(1:100, :)), 'descend', 'MissingPlacement', 'last');
        nanchk    = ~isnan(sum(currentDataAll(101:200, :)));

        % Individual Raster Figure (matches spikeSorting_SP_WT_KO_Anna.m line 282)
        fRast = figure('Position', [200, 200, 420, 300], 'Color', 'w');
        axRastInd = axes(fRast);
        hold(axRastInd, 'on');

        ic = 1;
        cCounterWT = 1;
        wtCellCounter = 0;
        wtCellCounterResponsive = 0;
        tempFRresp_WT = zeros(1, 2500);
        rastMatWT = [];

        % --- WT units (MouseNum < 6) ---
        for spkNum = indc
            rowsSpk = dataTable.spikeID == spkNum;
            if ~any(rowsSpk), continue; end
            aniNum   = median(dataTable.MouseNum(rowsSpk));
            layerNum = median(dataTable.LayerNum(rowsSpk));
            if ~ismember(spkNum, badSpikes) && aniNum < 6 && layerNum == selectedLayer && nanchk(spkNum) == 1
                tempData = dataTable.binSpk(rowsSpk, :);
                tempData(:, 503) = nan;
                if stimIdx == 1
                    selectData = tempData(1:20, :);
                else
                    selectData = tempData(21:end, :);
                end
                sz = size(selectData, 1);
                pUnit = signrank(nanmean(selectData(:, 1:500), 2), nanmean(selectData(:, 501:1000), 2), "tail", "left");

                wtCellCounter = wtCellCounter + 1;
                if pUnit <= pValThresh
                    for i = 1:sz
                        tempFRresp_WT = tempFRresp_WT + smoothdata(selectData(i, :) / sz);
                    end
                    rastMatWT = [rastMatWT; selectData]; %#ok<AGROW>
                    ic = ic + sz;
                    cCounterWT = cCounterWT + 1;
                    allTraces_WT{selectedLayer}(cCounterWT, :) = smoothdata(nanmean(selectData) - mean(nanmean(selectData(:, 1:500))));
                    wtCellCounterResponsive = wtCellCounterResponsive + 1;
                end
            end
        end
        [rWT, tWT] = find(rastMatWT == 1);
        if ~isempty(tWT)
            plot(axRastInd, tWT, rWT, 'Color', color1, 'Marker', '.', 'LineStyle', 'none', 'MarkerSize', 5);
        end
        nRowsWT = size(rastMatWT, 1);
        mean1 = tempFRresp_WT - mean(nanmean(tempFRresp_WT(:, 1:500)));
        clear tempFRresp_WT rastMatWT;

        % --- NDNF-NR1-KO units (MouseNum > 5) ---
        cCounterKO = 1;
        koCellCounter = 0;
        koCellCounterResponsive = 0;
        tempFRresp_KO = zeros(1, 2500);
        rastMatKO = [];

        for spkNum = indc
            rowsSpk = dataTable.spikeID == spkNum;
            if ~any(rowsSpk), continue; end
            aniNum   = median(dataTable.MouseNum(rowsSpk));
            layerNum = median(dataTable.LayerNum(rowsSpk));
            if ~ismember(spkNum, badSpikes) && aniNum > 5 && layerNum == selectedLayer && nanchk(spkNum) == 1
                tempData = dataTable.binSpk(rowsSpk, :);
                tempData(:, 503) = nan;
                if stimIdx == 1
                    selectData = tempData(1:20, :);
                else
                    selectData = tempData(21:end, :);
                end
                sz = size(selectData, 1);
                pUnit = signrank(nanmean(selectData(:, 1:500), 2), nanmean(selectData(:, 501:1000), 2), "tail", "left");

                koCellCounter = koCellCounter + 1;
                if pUnit <= pValThresh
                    for i = 1:sz
                        tempFRresp_KO = tempFRresp_KO + smoothdata(selectData(i, :) / sz);
                    end
                    rastMatKO = [rastMatKO; selectData]; %#ok<AGROW>
                    ic = ic + sz;
                    cCounterKO = cCounterKO + 1;
                    allTraces_KO{selectedLayer}(cCounterKO, :) = smoothdata(nanmean(selectData) - mean(nanmean(selectData(:, 1:500))));
                    koCellCounterResponsive = koCellCounterResponsive + 1;
                end
            end
        end
        [rKO, tKO] = find(rastMatKO == 1);
        if ~isempty(tKO)
            plot(axRastInd, tKO, nRowsWT + rKO, 'Color', color2, 'Marker', '.', 'LineStyle', 'none', 'MarkerSize', 5);
        end
        mean2 = tempFRresp_KO - mean(nanmean(tempFRresp_KO(:, 1:500)));
        clear tempFRresp_KO rastMatKO;

        % Record response probabilities (using p < 0.05 for Figure 7H bar chart check as well)
        respProbMat(lIdx, stimIdx, 1) = wtCellCounterResponsive / max(wtCellCounter, 1);
        respProbMat(lIdx, stimIdx, 2) = koCellCounterResponsive / max(koCellCounter, 1);

        % Format individual raster plot
        ylim(axRastInd, [1 max(ic, 2)]);
        xlim(axRastInd, [300 1250]);
        xticks(axRastInd, [500 750 1000 1250]);
        xticklabels(axRastInd, {'0', '250', '500', '750'});
        xlabel(axRastInd, 'Time (ms)', 'FontSize', 16);
        ylabel(axRastInd, 'Trials', 'FontSize', 16);
        set(axRastInd, 'TickDir', 'out', 'YTick', [], 'FontSize', 14);
        plot(axRastInd, [500 500], [0 max(ic, 2)], '--', 'LineWidth', 2, 'Color', [50 200 50] / 255);
        exportgraphics(fRast, fullfile(pwd, sprintf('Figure7%s_%s_Layer%d_Raster.pdf', panelLetters{lIdx}, stimNames{stimIdx}, selectedLayer)), 'ContentType', 'vector');

        % Copy raster into combined figure (even rows: 2, 4, 6)
        axCombRast = nexttile(tlComb, ((lIdx - 1) * 2 + 1) * 2 + stimIdx);
        copyobj(allchild(axRastInd), axCombRast);
        ylim(axCombRast, [1 max(ic, 2)]);
        xlim(axCombRast, [300 1250]);
        xticks(axCombRast, [500 750 1000 1250]);
        xticklabels(axCombRast, {'0', '250', '500', '750'});
        xlabel(axCombRast, 'Time (ms)', 'FontSize', 11);
        ylabel(axCombRast, 'Trials', 'FontSize', 11);
        set(axCombRast, 'TickDir', 'out', 'YTick', [], 'FontSize', 10);
        box(axCombRast, 'off');
        close(fRast);

        % --- Top PSTH + Sliding 200-ms rmANOVA p-value trace (lines 404-446) ---
        tempFRs1 = smoothdata(mean1, 'gaussian', 11);
        tempFRs2 = smoothdata(mean2, 'gaussian', 11);

        rangeLen   = 200;
        pAnovaAllC = nan(1, length(501:1250));
        pCounter   = 1;
        for rangeIdx = 501:1250
            panovaC = anova_rm({allTraces_WT{selectedLayer}(:, rangeIdx:rangeIdx+rangeLen), ...
                                allTraces_KO{selectedLayer}(:, rangeIdx:rangeIdx+rangeLen)}, 'off');
            pAnovaAllC(pCounter) = panovaC(2);
            pCounter = pCounter + 1;
        end
        panovaC_Full = anova_rm({allTraces_WT{selectedLayer}(:, 651:1250), ...
                                 allTraces_KO{selectedLayer}(:, 651:1250)}, 'off');
        fullPValMat(lIdx, stimIdx) = panovaC_Full(2);

        fprintf('Figure 7%s (%s, %s): WT=%d/%d, KO=%d/%d | Full rmANOVA p = %.4f\n', ...
            panelLetters{lIdx}, layerTitles{lIdx}, stimTitles{stimIdx}, ...
            wtCellCounterResponsive, wtCellCounter, koCellCounterResponsive, koCellCounter, panovaC_Full(2));

        pAnovaPlot = pAnovaAllC;
        pAnovaPlot(pAnovaPlot > 0.05) = 0.05;

        % Individual PSTH + Stat Figure
        fStat = figure('Position', [200, 200, 420, 170], 'Color', 'w');
        axStatInd = axes(fStat);
        hold(axStatInd, 'on');
        yyaxis(axStatInd, 'left');
        plot(axStatInd, 1:2500, sqrt(2) * tempFRs1, 'Color', color1, 'LineWidth', 1.8, 'LineStyle', '-');
        plot(axStatInd, 1:2500, sqrt(2) * tempFRs2, 'Color', color2, 'LineWidth', 1.8, 'LineStyle', '-');
        yMinL = min([min(sqrt(2) * tempFRs1), min(sqrt(2) * tempFRs2)]);
        maxVal = max([sqrt(2) * tempFRs1, sqrt(2) * tempFRs2]);
        ylim(axStatInd, [yMinL, 1.05 * maxVal]);
        xlim(axStatInd, [300 1250]);
        xticks(axStatInd, 0:250:2500);
        xticklabels(axStatInd, []);
        yticks(axStatInd, [0 maxVal]);
        yticklabels(axStatInd, {'0', num2str(ceil(100 * maxVal))});
        ylabel(axStatInd, 'Spikes/s', 'FontSize', 14);
        set(axStatInd, 'TickDir', 'out');
        plot(axStatInd, [500 500], [yMinL, 1.05 * maxVal], '--', 'LineWidth', 2, 'Color', [50 200 50] / 255);

        yyaxis(axStatInd, 'right');
        plot(axStatInd, 501:1250, pAnovaPlot, 'm-', 'LineWidth', 1.8);
        ylim(axStatInd, [0 0.051]);
        yticks(axStatInd, [0 0.01 0.05]);
        yticklabels(axStatInd, {'0', '0.01', '>0.05'});
        axStatInd.YAxis(1).Color = 'k';
        axStatInd.YAxis(2).Color = 'k';
        exportgraphics(fStat, fullfile(pwd, sprintf('Figure7%s_%s_Layer%d_PSTH_Stat.pdf', panelLetters{lIdx}, stimNames{stimIdx}, selectedLayer)), 'ContentType', 'vector');
        close(fStat);

        % Plot into combined figure (odd rows: 1, 3, 5)
        figure(figComb);
        axCombStat = nexttile(tlComb, ((lIdx - 1) * 2) * 2 + stimIdx);
        hold(axCombStat, 'on');
        yyaxis(axCombStat, 'left');
        plot(axCombStat, 1:2500, sqrt(2) * tempFRs1, 'Color', color1, 'LineWidth', 1.5, 'LineStyle', '-');
        plot(axCombStat, 1:2500, sqrt(2) * tempFRs2, 'Color', color2, 'LineWidth', 1.5, 'LineStyle', '-');
        ylim(axCombStat, [yMinL, 1.05 * maxVal]);
        xlim(axCombStat, [300 1250]);
        xticks(axCombStat, [500 750 1000 1250]);
        xticklabels(axCombStat, []);
        yticks(axCombStat, [0 maxVal]);
        yticklabels(axCombStat, {'0', num2str(ceil(100 * maxVal))});
        if stimIdx == 1
            ylabel(axCombStat, sprintf('%s\nSpikes/s', layerTitles{lIdx}), 'FontSize', 11);
        else
            ylabel(axCombStat, 'Spikes/s', 'FontSize', 10);
        end
        if lIdx == 1
            title(axCombStat, stimTitles{stimIdx}, 'FontSize', 13);
        end
        set(axCombStat, 'TickDir', 'out', 'FontSize', 9.5);
        plot(axCombStat, [500 500], [yMinL, 1.05 * maxVal], '--', 'LineWidth', 1.6, 'Color', [50 200 50] / 255);
        text(axCombStat, 330, 0.88 * maxVal, 'WT', 'Color', color1, 'FontWeight', 'bold', 'FontSize', 9);
        text(axCombStat, 330, 0.72 * maxVal, 'KO', 'Color', color2, 'FontWeight', 'bold', 'FontSize', 9);
        pFmt = sprintf('%.3f', panovaC_Full(2));
        if panovaC_Full(2) < 0.001
            pFmt = sprintf('%.4f', panovaC_Full(2));
        end
        text(axCombStat, 330, 0.48 * maxVal, pFmt, 'Color', 'k', 'FontSize', 9);

        yyaxis(axCombStat, 'right');
        plot(axCombStat, 501:1250, pAnovaPlot, 'm-', 'LineWidth', 1.5);
        ylim(axCombStat, [0 0.051]);
        yticks(axCombStat, [0 0.01 0.05]);
        yticklabels(axCombStat, {'0', '0.01', '>0.05'});
        axCombStat.YAxis(1).Color = 'k';
        axCombStat.YAxis(2).Color = 'k';
    end
end

exportgraphics(figComb, fullfile(pwd, 'Figure7EFG_Combined.pdf'), 'ContentType', 'vector');
close(figComb);
%% END Figure 7E, F, G

%% BEGIN Figure 7H (Response Probability across Layer 2/3, Layer 4, Layer 5)
fig7H = figure('Position', [100, 100, 950, 320], 'Color', 'w');
tl7H  = tiledlayout(fig7H, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
xPosH = [1, 1.85, 3.1, 3.95];
colsH = [0.35 0.35 0.35; 0.85 0.10 0.10; 0.35 0.35 0.35; 0.85 0.10 0.10];

for lIdx = 1:3
    ax = nexttile(tl7H, lIdx);
    hold(ax, 'on');
    vals = [respProbMat(lIdx, 1, 1), respProbMat(lIdx, 1, 2), ...
            respProbMat(lIdx, 2, 1), respProbMat(lIdx, 2, 2)] * 100;
    for b = 1:4
        bar(ax, xPosH(b), vals(b), 0.72, 'FaceColor', colsH(b, :), 'EdgeColor', 'none');
        text(ax, xPosH(b), vals(b) + 3.5, sprintf('%d%%', round(vals(b))), ...
            'HorizontalAlignment', 'center', 'FontSize', 10);
    end
    ylim(ax, [0 105]);
    xlim(ax, [0.3 4.65]);
    yticks(ax, [0 100]);
    yticklabels(ax, {'0%', '100%'});
    xticks(ax, xPosH);
    xticklabels(ax, {'WT', 'KO', 'WT', 'KO'});
    ylabel(ax, sprintf('%s\nResponse Probability', layerTitles{lIdx}), 'FontSize', 11);
    text(ax, mean(xPosH(1:2)), -18, 'Contra', 'HorizontalAlignment', 'center', 'FontSize', 11, 'Clipping', 'off');
    text(ax, mean(xPosH(3:4)), -18, 'Ipsi',   'HorizontalAlignment', 'center', 'FontSize', 11, 'Clipping', 'off');
    box(ax, 'off');
end
exportgraphics(fig7H, fullfile(pwd, 'Figure7H_ResponseProbability.pdf'), 'ContentType', 'vector');
close(fig7H);
%% END Figure 7H

fprintf('\nFigure 7 standalone execution complete. All PDFs saved to:\n  %s\n', pwd);
