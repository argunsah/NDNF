%% Auto-load standalone workspace variables
standalone_dir_ = fileparts(mfilename('fullpath'));
if isempty(standalone_dir_), standalone_dir_ = pwd; end
cd(standalone_dir_);
addpath(standalone_dir_);
if ~exist('dataRasmusDREADD', 'var')
    load(fullfile(standalone_dir_, 'Figure1_workspace.mat'));
end
clear standalone_dir_;
warning('off', 'stats:boxplot:TiledChartLayout');
warning('off', 'MATLAB:print:ContentTypeImageSuggested');

%% BEGIN Extended Data Figure 1-1A (Optimal Spike Detection Thresholds per Mouse)
thr_per_mouse = getOptimalThresholdsPerMouseDreadd(dataRasmusDREADD, 4, 1:200);
xlim([3.5 6.5]);
hold on;
plot([3.5 6.5], [0.00258 0.00258], 'LineStyle', '--', 'LineWidth', 2, 'Color', 'k');
title('Layer 4 - Contralateral');
set(findall(gcf, '-property', 'FontSize'), 'FontSize', 20);
ax = gca;
ax.YAxis.Exponent = 0;
box off;
exportgraphics(gcf, fullfile(pwd, 'ExtendedDataFig1_1A_OptimalThresholds.pdf'), 'ContentType', 'vector');
saveas(gcf, fullfile(pwd, 'optimal_veh_vs_cno_dreadd.png'));
close(gcf);
%% END Extended Data Figure 1-1A

%% BEGIN Pooled SUA Extraction (All Layers Combined, Mice 1-4) for Figure 1D, 1E, Table 1 & Extended Data Fig. 1-1B
mt = [6, 5, 5.5, 3.5];
lastTimeCheck = 700;

data_neuron_contra_veh    = [];
data_neuron_ipsi_veh      = [];
data_neuron_bilateral_veh = [];
data_neuron_contra_CNO    = [];
data_neuron_ipsi_CNO      = [];
data_neuron_bilateral_CNO = [];

cpAll_veh = [];
ipAll_veh = [];
bpAll_veh = [];
cpAll_cno = [];
ipAll_cno = [];
bpAll_cno = [];

mouseNums_data_neuron = [];
layerNums_data_neuron = [];
mouseNums_pVals       = [];

zCount = 1;

for chosenMouseNum = 1:4
    baseMask = dataRasmusDREADD.Mouse == chosenMouseNum & ...
               strcmp(dataRasmusDREADD.SorM, "SW") & ...
               dataRasmusDREADD.isSpike == 1 & ...
               dataRasmusDREADD.isSua == 1 & ...
               dataRasmusDREADD.thrValue == mt(chosenMouseNum);

    data_Contra_Veh{chosenMouseNum}    = dataRasmusDREADD.spikeEpoch(baseMask & strcmp(dataRasmusDREADD.condDREADD, "Veh") & strcmp(dataRasmusDREADD.stimTypes, "Con"), :);
    layers_Contra_Veh                  = dataRasmusDREADD.Layer(baseMask & strcmp(dataRasmusDREADD.condDREADD, "Veh") & strcmp(dataRasmusDREADD.stimTypes, "Con"));
    data_Ipsi_Veh{chosenMouseNum}      = dataRasmusDREADD.spikeEpoch(baseMask & strcmp(dataRasmusDREADD.condDREADD, "Veh") & strcmp(dataRasmusDREADD.stimTypes, "Ips"), :);
    data_Bilateral_Veh{chosenMouseNum} = dataRasmusDREADD.spikeEpoch(baseMask & strcmp(dataRasmusDREADD.condDREADD, "Veh") & strcmp(dataRasmusDREADD.stimTypes, "Bil"), :);

    data_Contra_CNO{chosenMouseNum}    = dataRasmusDREADD.spikeEpoch(baseMask & strcmp(dataRasmusDREADD.condDREADD, "CNO") & strcmp(dataRasmusDREADD.stimTypes, "Con"), :);
    data_Ipsi_CNO{chosenMouseNum}      = dataRasmusDREADD.spikeEpoch(baseMask & strcmp(dataRasmusDREADD.condDREADD, "CNO") & strcmp(dataRasmusDREADD.stimTypes, "Ips"), :);
    data_Bilateral_CNO{chosenMouseNum} = dataRasmusDREADD.spikeEpoch(baseMask & strcmp(dataRasmusDREADD.condDREADD, "CNO") & strcmp(dataRasmusDREADD.stimTypes, "Bil"), :);

    for z = 1:20:size(data_Contra_Veh{chosenMouseNum}, 1)-19
        try
            cpAll_veh(zCount) = signrank(nanmean(data_Contra_Veh{chosenMouseNum}(z:z+19, 201:lastTimeCheck), 2), nanmean(data_Contra_Veh{chosenMouseNum}(z:z+19, 1:200), 2), "tail", "right");
        catch
            cpAll_veh(zCount) = nan;
        end
        try
            ipAll_veh(zCount) = signrank(nanmean(data_Ipsi_Veh{chosenMouseNum}(z:z+19, 201:lastTimeCheck), 2), nanmean(data_Ipsi_Veh{chosenMouseNum}(z:z+19, 1:200), 2), "tail", "right");
        catch
            ipAll_veh(zCount) = nan;
        end
        try
            bpAll_veh(zCount) = signrank(nanmean(data_Bilateral_Veh{chosenMouseNum}(z:z+19, 201:lastTimeCheck), 2), nanmean(data_Bilateral_Veh{chosenMouseNum}(z:z+19, 1:200), 2), "tail", "right");
        catch
            bpAll_veh(zCount) = nan;
        end
        try
            cpAll_cno(zCount) = signrank(nanmean(data_Contra_CNO{chosenMouseNum}(z:z+19, 201:lastTimeCheck), 2), nanmean(data_Contra_CNO{chosenMouseNum}(z:z+19, 1:200), 2), "tail", "right");
        catch
            cpAll_cno(zCount) = nan;
        end
        try
            ipAll_cno(zCount) = signrank(nanmean(data_Ipsi_CNO{chosenMouseNum}(z:z+19, 201:lastTimeCheck), 2), nanmean(data_Ipsi_CNO{chosenMouseNum}(z:z+19, 1:200), 2), "tail", "right");
        catch
            ipAll_cno(zCount) = nan;
        end
        try
            bpAll_cno(zCount) = signrank(nanmean(data_Bilateral_CNO{chosenMouseNum}(z:z+19, 201:lastTimeCheck), 2), nanmean(data_Bilateral_CNO{chosenMouseNum}(z:z+19, 1:200), 2), "tail", "right");
        catch
            bpAll_cno(zCount) = nan;
        end

        mouseNums_pVals(zCount)       = chosenMouseNum;
        layerNums_data_neuron(zCount, 1) = layers_Contra_Veh(z);
        zCount = zCount + 1;
    end

    data_neuron_contra_veh_temp    = squeeze(mean(reshape(data_Contra_Veh{chosenMouseNum}, 20, [], 2200), 1));
    data_neuron_ipsi_veh_temp      = squeeze(mean(reshape(data_Ipsi_Veh{chosenMouseNum}, 20, [], 2200), 1));
    data_neuron_bilateral_veh_temp = squeeze(mean(reshape(data_Bilateral_Veh{chosenMouseNum}, 20, [], 2200), 1));
    data_neuron_contra_CNO_temp    = squeeze(mean(reshape(data_Contra_CNO{chosenMouseNum}, 20, [], 2200), 1));
    data_neuron_ipsi_CNO_temp      = squeeze(mean(reshape(data_Ipsi_CNO{chosenMouseNum}, 20, [], 2200), 1));
    data_neuron_bilateral_CNO_temp = squeeze(mean(reshape(data_Bilateral_CNO{chosenMouseNum}, 20, [], 2200), 1));

    if size(data_neuron_contra_veh_temp, 1) == 2200
        data_neuron_contra_veh_temp    = data_neuron_contra_veh_temp';
        data_neuron_ipsi_veh_temp      = data_neuron_ipsi_veh_temp';
        data_neuron_bilateral_veh_temp = data_neuron_bilateral_veh_temp';
        data_neuron_contra_CNO_temp    = data_neuron_contra_CNO_temp';
        data_neuron_ipsi_CNO_temp      = data_neuron_ipsi_CNO_temp';
        data_neuron_bilateral_CNO_temp = data_neuron_bilateral_CNO_temp';
    end

    data_neuron_contra_veh    = [data_neuron_contra_veh;    nanmean(data_neuron_contra_veh_temp(:, 201:lastTimeCheck), 2) - nanmean(data_neuron_contra_veh_temp(:, 1:200), 2)];
    data_neuron_ipsi_veh      = [data_neuron_ipsi_veh;      nanmean(data_neuron_ipsi_veh_temp(:, 201:lastTimeCheck), 2)   - nanmean(data_neuron_ipsi_veh_temp(:, 1:200), 2)];
    data_neuron_bilateral_veh = [data_neuron_bilateral_veh; nanmean(data_neuron_bilateral_veh_temp(:, 201:1200), 2)       - nanmean(data_neuron_bilateral_veh_temp(:, 1:200), 2)];

    data_neuron_contra_CNO    = [data_neuron_contra_CNO;    nanmean(data_neuron_contra_CNO_temp(:, 201:lastTimeCheck), 2)    - nanmean(data_neuron_contra_CNO_temp(:, 1:200), 2)];
    data_neuron_ipsi_CNO      = [data_neuron_ipsi_CNO;      nanmean(data_neuron_ipsi_CNO_temp(:, 201:lastTimeCheck), 2)      - nanmean(data_neuron_ipsi_CNO_temp(:, 1:200), 2)];
    data_neuron_bilateral_CNO = [data_neuron_bilateral_CNO; nanmean(data_neuron_bilateral_CNO_temp(:, 201:lastTimeCheck), 2) - nanmean(data_neuron_bilateral_CNO_temp(:, 1:200), 2)];

    mouseNums_data_neuron = [mouseNums_data_neuron; chosenMouseNum * ones(size(data_neuron_contra_veh_temp, 1), 1)];
end
zCount = zCount - 1;

% Paired outlier removal (1st to 99th percentile)
[veh_c, cno_c, mask_keep_c, mask_bad_c, low_c, high_c, X_c] = removePairedOutliers(data_neuron_contra_veh, data_neuron_contra_CNO, 1, 99);
[veh_i, cno_i, mask_keep_i, mask_bad_i, low_i, high_i, X_i] = removePairedOutliers(data_neuron_ipsi_veh, data_neuron_ipsi_CNO, 1, 99);
[veh_b, cno_b, mask_keep_b, mask_bad_b, low_b, high_b, X_b] = removePairedOutliers(data_neuron_bilateral_veh, data_neuron_bilateral_CNO, 1, 99);

p_fig1D_contra = signrank(veh_c, cno_c, "tail", "left");
p_fig1D_ipsi   = signrank(veh_i, cno_i, "tail", "left");
p_fig1D_bilat  = signrank(veh_b, cno_b, "tail", "left");
fprintf('\nFigure 1D Wilcoxon signed-rank p-values (one-sided, Veh < CNO):\n');
fprintf('  Contralateral: %.4f | Ipsilateral: %.4f | Bilateral: %.4f\n', p_fig1D_contra, p_fig1D_ipsi, p_fig1D_bilat);

%% Table 1 McNemar Responder Transition Statistics & Figure 1E Response Probabilities
alpha = 0.05;
isRespVeh_C = cpAll_veh < alpha;  isRespCNO_C = cpAll_cno < alpha;
isRespVeh_I = ipAll_veh < alpha;  isRespCNO_I = ipAll_cno < alpha;
isRespVeh_B = bpAll_veh < alpha;  isRespCNO_B = bpAll_cno < alpha;

tblC = [sum(~isRespVeh_C & ~isRespCNO_C), sum(~isRespVeh_C & isRespCNO_C); ...
        sum( isRespVeh_C & ~isRespCNO_C), sum( isRespVeh_C & isRespCNO_C)];
tblI = [sum(~isRespVeh_I & ~isRespCNO_I), sum(~isRespVeh_I & isRespCNO_I); ...
        sum( isRespVeh_I & ~isRespCNO_I), sum( isRespVeh_I & isRespCNO_I)];
tblB = [sum(~isRespVeh_B & ~isRespCNO_B), sum(~isRespVeh_B & isRespCNO_B); ...
        sum( isRespVeh_B & ~isRespCNO_B), sum( isRespVeh_B & isRespCNO_B)];

S_mcnemar = mcnemarTestCIB(tblC, tblI, tblB);
fprintf('\nTable 1 - McNemar Paired Responder Analysis (All Layers, N = %d):\n', length(cpAll_veh));
disp(struct2table(S_mcnemar.Contra));
disp(struct2table(S_mcnemar.Ipsi));
disp(struct2table(S_mcnemar.Bilat));

%% BEGIN Figure 1D (Baseline Corrected Firing Rate: Contralateral, Ipsilateral, Bilateral)
chosenMouseNum = 0;
maxValTemp = ([10 * X_c(mask_keep_c == 1 & mouseNums_data_neuron > chosenMouseNum, :); ...
               10 * X_i(mask_keep_i == 1 & mouseNums_data_neuron > chosenMouseNum, :); ...
               10 * X_b(mask_keep_b == 1 & mouseNums_data_neuron > chosenMouseNum, :)]) * 1.1;
maxVal = nanmax(maxValTemp(:));

% Combined 1x3 Figure 1D matching manuscript layout
fig1D = figure('Position', [100, 100, 950, 520], 'Color', 'w');
tl1D  = tiledlayout(fig1D, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

condTitles = {'Contralateral', 'Ipsilateral', 'Bilateral'};
condData   = {10 * X_c(mask_keep_c == 1, :), 10 * X_i(mask_keep_i == 1, :), 10 * X_b(mask_keep_b == 1, :)};
condPVals  = [p_fig1D_contra, p_fig1D_ipsi, p_fig1D_bilat];
indivNames = {sprintf('dreadd_C_mouse_All_LastTime%d.pdf', lastTimeCheck), ...
              sprintf('dreadd_I_mouse_All_LastTime%d.pdf', lastTimeCheck), ...
              sprintf('dreadd_B_mouse_All_LastTime%d.pdf', lastTimeCheck)};

ax1D = gobjects(1, 3);
for cIdx = 1:3
    ax = nexttile(tl1D, cIdx);
    ax1D(cIdx) = ax;
    ylbl = '';
    if cIdx == 1
        ylbl = 'Baseline Corrected Firing Rate (Hz)';
    end
    pairedScatterBox(condData{cIdx}(:, 1), condData{cIdx}(:, 2), ...
        'Axes', ax, ...
        'XLabels', {'Veh', 'CNO'}, ...
        'YLabel', ylbl, ...
        'Title', condTitles{cIdx}, ...
        'Jitter', true, 'JitterAmount', 0.05, 'JitterSeed', 42, ...
        'ConnectColor', [0.3 0.3 0.3], 'ConnectWidth', 1.2);
    ylim(ax, [-0.02 maxVal]);
    ax.YAxis.Exponent = 0;
    if cIdx > 1
        ax.YTickLabel = {};
    end
end
for cIdx = 1:3
    ax = ax1D(cIdx);
    hold(ax, 'on');
    yBar = max(condData{cIdx}(:)) + 0.006;
    if yBar > maxVal - 0.008
        yBar = maxVal - 0.008;
    end
    plot(ax, [1.05 1.95], [yBar yBar], 'k-', 'LineWidth', 1.2);
    text(ax, 1.5, yBar + 0.004, sprintf('%.4f', condPVals(cIdx)), ...
        'HorizontalAlignment', 'center', 'FontSize', 13);
end
exportgraphics(fig1D, fullfile(pwd, 'Figure1D_Combined.pdf'), 'ContentType', 'vector');
close(fig1D);

% Also export individual panel PDFs matching original script names
for cIdx = 1:3
    fInd = figure('Color', 'w');
    pairedScatterBox(condData{cIdx}(:, 1), condData{cIdx}(:, 2), ...
        'XLabels', {'Veh', 'CNO'}, ...
        'YLabel', 'Baseline Corrected Firing Rate (Hz)', ...
        'Title', condTitles{cIdx}, ...
        'Jitter', true, 'JitterAmount', 0.05, 'JitterSeed', 42, ...
        'ConnectColor', [0.3 0.3 0.3], 'ConnectWidth', 1.2);
    ylim([-0.02 maxVal]);
    set(findall(fInd, '-property', 'FontSize'), 'FontSize', 22);
    ax = gca; ax.YAxis.Exponent = 0;
    exportgraphics(fInd, fullfile(pwd, indivNames{cIdx}), 'ContentType', 'vector');
    close(fInd);
end
%% END Figure 1D

%% BEGIN Figure 1E (Response Probability Across All Layers, Layer 2/3, Layer 4, Layer 5)
fig1E = figure('Position', [100, 100, 1200, 340], 'Color', 'w');
tl1E  = tiledlayout(fig1E, 1, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

layerGroups = {true(size(layerNums_data_neuron)), ...
               layerNums_data_neuron == 2, ...
               layerNums_data_neuron == 4, ...
               layerNums_data_neuron == 5};
layerGroupTitles = {'All Layers', 'Layer 2/3', 'Layer 4', 'Layer 5'};
xPosBars = [1, 1.85, 3.1, 3.95, 5.2, 6.05];
barColors = [0.35 0.35 0.35; 0.82 0.10 0.10; ...
             0.35 0.35 0.35; 0.82 0.10 0.10; ...
             0.35 0.35 0.35; 0.82 0.10 0.10];

for gIdx = 1:4
    ax = nexttile(tl1E, gIdx);
    hold(ax, 'on');
    mL = layerGroups{gIdx}';
    probs = [mean(cpAll_veh(mL) < alpha), mean(cpAll_cno(mL) < alpha), ...
             mean(ipAll_veh(mL) < alpha), mean(ipAll_cno(mL) < alpha), ...
             mean(bpAll_veh(mL) < alpha), mean(bpAll_cno(mL) < alpha)];
    for bIdx = 1:6
        bar(ax, xPosBars(bIdx), probs(bIdx), 0.72, ...
            'FaceColor', barColors(bIdx, :), 'EdgeColor', 'none');
        lblStr = sprintf('%.2f', round(probs(bIdx), 2));
        lblStr = regexprep(lblStr, '(\.\d)0$', '$1');
        if probs(bIdx) == 0.50 && gIdx == 4
            lblStr = '0.5';
        else
            lblStr = sprintf('%.2f', round(probs(bIdx), 2));
            if strcmp(lblStr, '0.50') && gIdx == 4
                lblStr = '0.5';
            end
        end
        text(ax, xPosBars(bIdx), round(probs(bIdx), 2) + 0.04, lblStr, ...
            'HorizontalAlignment', 'center', 'FontSize', 10);
    end
    ylim(ax, [0 1]);
    xlim(ax, [0.3 6.75]);
    yticks(ax, [0 1]);
    xticks(ax, xPosBars);
    xticklabels(ax, {'Veh', 'CNO', 'Veh', 'CNO', 'Veh', 'CNO'});
    title(ax, layerGroupTitles{gIdx}, 'FontWeight', 'normal', 'FontSize', 14);
    if gIdx == 1
        ylabel(ax, 'Response Probability', 'FontSize', 13);
    else
        ax.YTickLabel = {};
    end
    box(ax, 'off');
    text(ax, mean(xPosBars(1:2)), -0.18, 'Contra',    'HorizontalAlignment', 'center', 'FontSize', 11, 'Clipping', 'off');
    text(ax, mean(xPosBars(3:4)), -0.18, 'Ipsi',      'HorizontalAlignment', 'center', 'FontSize', 11, 'Clipping', 'off');
    text(ax, mean(xPosBars(5:6)), -0.18, 'Bilateral', 'HorizontalAlignment', 'center', 'FontSize', 11, 'Clipping', 'off');
end
exportgraphics(fig1E, fullfile(pwd, 'Figure1E_ResponseProbability.pdf'), 'ContentType', 'vector');
close(fig1E);
%% END Figure 1E

%% BEGIN Extended Data Figure 1-1B (Per-Mouse Paired Firing Rate Comparisons, Mice 1-4)
figExtB = figure('Position', [80, 80, 1350, 920], 'Color', 'w');
tlExtB  = tiledlayout(figExtB, 2, 6, 'TileSpacing', 'compact', 'Padding', 'compact');
axExtB  = gobjects(4, 3);
pMatExtB = zeros(4, 3);
maxValExtB = zeros(4, 1);
dataMaxExtB = zeros(4, 3);

for chosenMouseNum = 1:4
    maxValTemp = ([10 * X_c(mask_keep_c == 1 & mouseNums_data_neuron == chosenMouseNum, :); ...
                   10 * X_i(mask_keep_i == 1 & mouseNums_data_neuron == chosenMouseNum, :); ...
                   10 * X_b(mask_keep_b == 1 & mouseNums_data_neuron == chosenMouseNum, :)]) * 1.18;
    maxValM = nanmax(maxValTemp(:));
    maxValExtB(chosenMouseNum) = maxValM;

    pM_c = signrank(data_neuron_contra_veh(mouseNums_data_neuron == chosenMouseNum), ...
                    data_neuron_contra_CNO(mouseNums_data_neuron == chosenMouseNum), "tail", "left");
    pM_i = signrank(data_neuron_ipsi_veh(mouseNums_data_neuron == chosenMouseNum), ...
                    data_neuron_ipsi_CNO(mouseNums_data_neuron == chosenMouseNum), "tail", "left");
    pM_b = signrank(data_neuron_bilateral_veh(mouseNums_data_neuron == chosenMouseNum), ...
                    data_neuron_bilateral_CNO(mouseNums_data_neuron == chosenMouseNum), "tail", "left");
    pMatExtB(chosenMouseNum, :) = [pM_c, pM_i, pM_b];
    fprintf('Extended Data Fig. 1-1B Mouse %d p-values (Contra, Ipsi, Bilateral): %.4f, %.4f, %.4f\n', ...
        chosenMouseNum, pM_c, pM_i, pM_b);

    mData = {10 * X_c(mask_keep_c == 1 & mouseNums_data_neuron == chosenMouseNum, :), ...
             10 * X_i(mask_keep_i == 1 & mouseNums_data_neuron == chosenMouseNum, :), ...
             10 * X_b(mask_keep_b == 1 & mouseNums_data_neuron == chosenMouseNum, :)};
    mSuffix = {'C', 'I', 'B'};

    baseTile = (chosenMouseNum - 1) * 3;
    for cIdx = 1:3
        dataMaxExtB(chosenMouseNum, cIdx) = max(mData{cIdx}(:));
        figure(figExtB);
        ax = nexttile(tlExtB, baseTile + cIdx);
        axExtB(chosenMouseNum, cIdx) = ax;
        ylbl = '';
        if cIdx == 1
            ylbl = 'Baseline Corrected Firing Rate (Hz)';
        end
        ttl = condTitles{cIdx};
        if cIdx == 2
            ttl = sprintf('Mouse %d\n%s', chosenMouseNum, condTitles{cIdx});
        end
        pairedScatterBox(mData{cIdx}(:, 1), mData{cIdx}(:, 2), ...
            'Axes', ax, ...
            'XLabels', {'Veh', 'CNO'}, ...
            'YLabel', ylbl, ...
            'Title', ttl, ...
            'Jitter', true, 'JitterAmount', 0.05, 'JitterSeed', 42 + chosenMouseNum, ...
            'MarkerSize', 16, ...
            'ConnectColor', [0.3 0.3 0.3], 'ConnectWidth', 0.9);
        ylim(ax, [-0.02 maxValM]);
        ax.YAxis.Exponent = 0;
        if cIdx > 1
            ax.YTickLabel = {};
        end

        % Also export individual per-mouse PDF matching original script
        fIndM = figure('Color', 'w');
        pairedScatterBox(mData{cIdx}(:, 1), mData{cIdx}(:, 2), ...
            'XLabels', {'Veh', 'CNO'}, ...
            'YLabel', 'Baseline Corrected Firing Rate (Hz)', ...
            'Title', condTitles{cIdx}, ...
            'Jitter', true, 'JitterAmount', 0.05, 'JitterSeed', 42 + chosenMouseNum, ...
            'ConnectColor', [0.3 0.3 0.3], 'ConnectWidth', 1.2);
        ylim([-0.02 maxValM]);
        set(findall(fIndM, '-property', 'FontSize'), 'FontSize', 22);
        axInd = gca; axInd.YAxis.Exponent = 0;
        exportgraphics(fIndM, fullfile(pwd, sprintf('dreadd_%s_mouse_%d.pdf', mSuffix{cIdx}, chosenMouseNum)), 'ContentType', 'vector');
        close(fIndM);
    end
end
set(findall(figExtB, '-property', 'FontSize'), 'FontSize', 10);
for chosenMouseNum = 1:4
    maxValM = maxValExtB(chosenMouseNum);
    for cIdx = 1:3
        ax = axExtB(chosenMouseNum, cIdx);
        hold(ax, 'on');
        yBarM = dataMaxExtB(chosenMouseNum, cIdx) + 0.04 * maxValM;
        if yBarM > maxValM - 0.07 * maxValM
            yBarM = maxValM - 0.07 * maxValM;
        end
        plot(ax, [1.08 1.92], [yBarM yBarM], 'k-', 'LineWidth', 1.0);
        text(ax, 1.5, yBarM + 0.035 * maxValM, sprintf('%.4f', pMatExtB(chosenMouseNum, cIdx)), ...
            'HorizontalAlignment', 'center', 'FontSize', 9.5);
    end
end
exportgraphics(figExtB, fullfile(pwd, 'ExtendedDataFig1_1B_PerMouse.pdf'), 'ContentType', 'vector');
close(figExtB);
%% END Extended Data Figure 1-1B

%% BEGIN Extended Data Figure 1-1C (Trial Rasters by Layer [2/3, 4, 5] and Condition [Contra, Ipsi, Bilateral])
rasterLayers = [2, 4, 5];
rasterLayerNames = {'Layer 2/3', 'Layer 4', 'Layer 5'};
stimCodes = ["Con", "Ips", "Bil"];
stimFilePrefixes = {'contra', 'ipsi', 'bilateral'};

figExtC = figure('Position', [100, 100, 1100, 720], 'Color', 'w');
tlExtC  = tiledlayout(figExtC, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for sIdx = 1:3
    for lIdx = 1:3
        chosenLayerNum = rasterLayers(lIdx);
        figure(figExtC);
        ax = nexttile(tlExtC, (sIdx - 1) * 3 + lIdx);
        hold(ax, 'on');

        vehMatAll = [];
        for chosenMouseNum = 1:4
            maskVeh = dataRasmusDREADD.Layer == chosenLayerNum & ...
                      dataRasmusDREADD.Mouse == chosenMouseNum & ...
                      strcmp(dataRasmusDREADD.condDREADD, "Veh") & ...
                      strcmp(dataRasmusDREADD.SorM, "SW") & ...
                      dataRasmusDREADD.isSpike == 1 & ...
                      dataRasmusDREADD.isSua == 1 & ...
                      dataRasmusDREADD.thrValue == mt(chosenMouseNum) & ...
                      strcmp(dataRasmusDREADD.stimTypes, stimCodes(sIdx));
            vehMatAll = [vehMatAll; dataRasmusDREADD.spikeEpoch(maskVeh, :)]; %#ok<AGROW>
        end
        cnoMatAll = [];
        for chosenMouseNum = 1:4
            maskCNO = dataRasmusDREADD.Layer == chosenLayerNum & ...
                      dataRasmusDREADD.Mouse == chosenMouseNum & ...
                      strcmp(dataRasmusDREADD.condDREADD, "CNO") & ...
                      strcmp(dataRasmusDREADD.SorM, "SW") & ...
                      dataRasmusDREADD.isSpike == 1 & ...
                      dataRasmusDREADD.isSua == 1 & ...
                      dataRasmusDREADD.thrValue == mt(chosenMouseNum) & ...
                      strcmp(dataRasmusDREADD.stimTypes, stimCodes(sIdx));
            cnoMatAll = [cnoMatAll; dataRasmusDREADD.spikeEpoch(maskCNO, :)]; %#ok<AGROW>
        end

        [rVeh, tVeh] = find(vehMatAll == 1);
        if ~isempty(tVeh)
            plot(ax, tVeh, rVeh, 'k.', 'MarkerSize', 6);
        end
        nVehRows = size(vehMatAll, 1);
        [rCNO, tCNO] = find(cnoMatAll == 1);
        if ~isempty(tCNO)
            plot(ax, tCNO, nVehRows + rCNO, 'r.', 'MarkerSize', 6);
        end
        spkCounter = nVehRows + size(cnoMatAll, 1) + 1;

        plot(ax, [200 200], [1 spkCounter], '--c', 'LineWidth', 2);
        xlim(ax, [100 lastTimeCheck]);
        ylim(ax, [1 spkCounter]);
        if sIdx == 1
            title(ax, sprintf('%s\n%s', rasterLayerNames{lIdx}, condTitles{sIdx}), 'FontWeight', 'normal', 'FontSize', 13);
        else
            title(ax, condTitles{sIdx}, 'FontWeight', 'normal', 'FontSize', 13);
        end
        ax.XAxis.Visible = 'off';
        ax.YAxis.Visible = 'off';
        box(ax, 'off');

        % Also export individual PNG matching original script naming
        fIndR = figure('Position', [100 100 250 100], 'Color', 'w');
        axR = axes(fIndR);
        copyobj(allchild(ax), axR);
        xlim(axR, [100 lastTimeCheck]);
        ylim(axR, [1 spkCounter]);
        axis(axR, 'off');
        set(axR, 'Visible', 'off');
        exportgraphics(fIndR, fullfile(pwd, sprintf('%s_raster_Layer%d.png', stimFilePrefixes{sIdx}, chosenLayerNum)), 'ContentType', 'image');
        close(fIndR);
    end
end
exportgraphics(figExtC, fullfile(pwd, 'ExtendedDataFig1_1C_Rasters.pdf'), 'ContentType', 'vector');
close(figExtC);
%% END Extended Data Figure 1-1C

fprintf('\nFigure 1 standalone execution complete. All PDFs and PNGs saved to:\n  %s\n', pwd);
