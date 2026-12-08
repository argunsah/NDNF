function thr_per_mouse = getOptimalThresholdsPerMouseGABAB(dataRasmusDREADD,chosenLayer,baseline_window)

    % --- SETTINGS ---
    % baseline_window = 1:200;      % baseline period for FR
    % chosenLayer = 4;              % use Layer 4 baseline
    cond        = "Veh";            % use Veh only
    Som         = "SW";             % SW trials only
    stimCond    = "Con";

    % --- FILTER DATA FOR BASELINE ---
    idx = dataRasmusDREADD.Layer == chosenLayer & ...
          strcmp(dataRasmusDREADD.condGABAB, cond) & ...
          strcmp(dataRasmusDREADD.SorM, Som) & ...
          dataRasmusDREADD.isSpike == 1 & ...
          dataRasmusDREADD.isSua == 0 & ...
          strcmp(dataRasmusDREADD.stimTypes,stimCond);

    T = dataRasmusDREADD(idx,:);

    % --- BASELINE FIRING RATE ---
    N = height(T);
    baselineFR = nan(N,1);

    for i = 1:N
        baselineFR(i) = nanmean(T.spikeEpoch(i, baseline_window));
    end

    T.baselineFR = baselineFR;

    % --- BUILD MOUSE × THRESHOLD MATRIX ---
    mice = unique(T.Mouse);
    thresholds = unique(T.thrValue);

    baseline_matrix = nan(length(mice), length(thresholds));

    for i = 1:length(mice)
        for j = 1:length(thresholds)
            ok = T.Mouse == mice(i) & T.thrValue == thresholds(j);
            if any(ok)
                baseline_matrix(i,j) = nanmean(T.baselineFR(ok));
            end
        end
    end

    % --- TARGET BASELINE ---
    target_baseline = nanmean(baseline_matrix(:));

    % --- FIND OPTIMAL THRESHOLD PER MOUSE ---
    thr_per_mouse = struct;

    for i = 1:length(mice)
        [~, best_idx] = min(abs(baseline_matrix(i,:) - target_baseline));
        thr_per_mouse(i).mouse = mice(i);
        thr_per_mouse(i).optimal_threshold = thresholds(best_idx);
        thr_per_mouse(i).baseline_curve = baseline_matrix(i,:);
    end

    % --- PLOT ---
    figure; hold on;
    colors = lines(length(mice));

    for i = 1:length(mice)
        plot(thresholds, baseline_matrix(i,:)/10, '-o', ...
            'LineWidth', 2, 'Color', colors(i,:),'LineStyle','-');
    end
    
    xlabel('Spike Detection Threshold','FontSize',16);
    ylabel('Baseline FR','FontSize',16);
    % title(sprintf('Layer %d Baseline FR vs Threshold (Veh)',chosenLayer));
    legend("Mouse " + mice,'AutoUpdate','off');

end