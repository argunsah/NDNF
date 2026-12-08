%% Auto-load standalone workspace variables
standalone_dir_ = fileparts(mfilename('fullpath'));
if isempty(standalone_dir_), standalone_dir_ = pwd; end
cd(standalone_dir_);
load(fullfile(standalone_dir_, 'Figure5_workspace.mat'));
clear standalone_dir_;

%% BEGIN Figure 5D

contra_WT_cube      = zeros(14,12);
ipsi_WT_cube        = zeros(14,12);
bilateral_WT_cube   = zeros(14,12);

contra_KO_cube      = zeros(14,12);
ipsi_KO_cube        = zeros(14,12);
bilateral_KO_cube   = zeros(14,12);

timeStart  = 51;
timeWindow = 50;

for rs = 1:12
    for cs = 1:14
        % Example data (rows = trials, cols = time)
        X1_Contra = allContras(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==1 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05,:);
        X2_Contra = allContras(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==2 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05,:);
        
        X1_Ipsi = allIpsis(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==1 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05,:);
        X2_Ipsi = allIpsis(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==2 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05,:);
        
        X1 = allBilaterals(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==1 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05,:);
        X2 = allBilaterals(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==2 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05,:);

        contra_WT_cube(cs,rs)    = nanmean(nansum(X1_Contra(:,timeStart:timeStart+60),2));
        ipsi_WT_cube(cs,rs)      = nanmean(nansum(X1_Ipsi(:,timeStart:timeStart+60),2));
        bilateral_WT_cube(cs,rs) = nanmean(nansum(X1(:,timeStart:timeStart+60),2));

        contra_KO_cube(cs,rs)    = nanmean(nansum(X2_Contra(:,timeStart:timeStart+60),2));
        ipsi_KO_cube(cs,rs)      = nanmean(nansum(X2_Ipsi(:,timeStart:timeStart+60),2));
        bilateral_KO_cube(cs,rs) = nanmean(nansum(X2(:,timeStart:timeStart+60),2));
    end
end

maxLim = max(max(contra_WT_cube(5:13,5:11)));

figure; hAx = axes; imshow(contra_WT_cube(5:13,5:11)',[0 maxLim]); colormap hot; colorbar;
text(hAx, 5, 4, 'X', 'FontSize', 24, 'Color', 'k','HorizontalAlignment', 'center','VerticalAlignment', 'middle','Units', 'data','Clipping', 'on');
exportgraphics(gcf, sprintf('contra_WT_cube_%d_%d_AllRespondNeurons',timeStart,timeWindow)+ ".pdf", "ContentType","vector");

figure; hAx = axes; imshow(ipsi_WT_cube(5:13,5:11)',[0 maxLim]); colormap hot;
text(hAx, 5, 4, 'X', 'FontSize', 24, 'Color', 'k','HorizontalAlignment', 'center','VerticalAlignment', 'middle','Units', 'data','Clipping', 'on');
exportgraphics(gcf, sprintf('ipsi_WT_cube_%d_%d_AllRespondNeurons',timeStart,timeWindow)+ ".pdf", "ContentType","vector");

figure; hAx = axes; imshow(bilateral_WT_cube(5:13,5:11)',[0 maxLim]); colormap hot;
text(hAx, 5, 4, 'X', 'FontSize', 24, 'Color', 'k','HorizontalAlignment', 'center','VerticalAlignment', 'middle','Units', 'data','Clipping', 'on');
exportgraphics(gcf, sprintf('bilateral_WT_cube_%d_%d_AllRespondNeurons',timeStart,timeWindow)+ ".pdf", "ContentType","vector");

figure; hAx = axes; imshow(contra_KO_cube(5:13,5:11)',[0 maxLim]); colormap hot;
text(hAx, 5, 4, 'X', 'FontSize', 24, 'Color', 'k','HorizontalAlignment', 'center','VerticalAlignment', 'middle','Units', 'data','Clipping', 'on');
exportgraphics(gcf, sprintf('contra_KO_cube_%d_%d_AllRespondNeurons',timeStart,timeWindow)+ ".pdf", "ContentType","vector");

figure; hAx = axes; imshow(ipsi_KO_cube(5:13,5:11)',[0 maxLim]); colormap hot;
text(hAx, 5, 4, 'X', 'FontSize', 24, 'Color', 'k','HorizontalAlignment', 'center','VerticalAlignment', 'middle','Units', 'data','Clipping', 'on');
exportgraphics(gcf, sprintf('ipsi_KO_cube_%d_%d_AllRespondNeurons',timeStart,timeWindow)+ ".pdf", "ContentType","vector");

figure; hAx = axes; imshow(bilateral_KO_cube(5:13,5:11)',[0 maxLim]); colormap hot;
text(hAx, 5, 4, 'X', 'FontSize', 24, 'Color', 'k','HorizontalAlignment', 'center','VerticalAlignment', 'middle','Units', 'data','Clipping', 'on');
exportgraphics(gcf, sprintf('bilateral_KO_cube_%d_%d_AllRespondNeurons',timeStart,timeWindow)+ ".pdf", "ContentType","vector");
 
%% END Figure 5D

%% BEGIN Figure 5E

figure; hold on;
colNo = 9;
for rowN = 5:11
    if rowN==5
        plot(1:100,10^10-rowN*10.5^9+mean(Tgood.lfpSegment(Tgood.gridRow==rowN & Tgood.gridCol==colNo & Tgood.stimType=='Contra' & Tgood.genotype=='WT',1:100)),'r','LineWidth',1);
        plot(101:200,10^10-rowN*10.5^9+mean(Tgood.lfpSegment(Tgood.gridRow==rowN & Tgood.gridCol==colNo & Tgood.stimType=='Ipsi' & Tgood.genotype=='WT',1:100)),'b','LineWidth',1);
        plot(201:300,10^10-rowN*10.5^9+mean(Tgood.lfpSegment(Tgood.gridRow==rowN & Tgood.gridCol==colNo & Tgood.stimType=='Bilateral' & Tgood.genotype=='WT',1:100)),'k','LineWidth',1);
    
        plot(351:450,10^10-rowN*10.5^9+mean(Tgood.lfpSegment(Tgood.gridRow==rowN & Tgood.gridCol==colNo & Tgood.stimType=='Contra' & Tgood.genotype=='KO',1:100)),'r','LineWidth',1);
        plot(451:550,10^10-rowN*10.5^9+mean(Tgood.lfpSegment(Tgood.gridRow==rowN & Tgood.gridCol==colNo & Tgood.stimType=='Ipsi' & Tgood.genotype=='KO',1:100)),'b','LineWidth',1);
        plot(551:650,10^10-rowN*10.5^9+mean(Tgood.lfpSegment(Tgood.gridRow==rowN & Tgood.gridCol==colNo & Tgood.stimType=='Bilateral' & Tgood.genotype=='KO',1:100)),'k','LineWidth',1);
    
        drawnow;
    else
        plot(1:100,10^10-rowN*10.4^9+mean(Tgood.lfpSegment(Tgood.gridRow==rowN & Tgood.gridCol==colNo & Tgood.stimType=='Contra' & Tgood.genotype=='WT',1:100)),'r','LineWidth',1);
        plot(101:200,10^10-rowN*10.4^9+mean(Tgood.lfpSegment(Tgood.gridRow==rowN & Tgood.gridCol==colNo & Tgood.stimType=='Ipsi' & Tgood.genotype=='WT',1:100)),'b','LineWidth',1);
        plot(201:300,10^10-rowN*10.4^9+mean(Tgood.lfpSegment(Tgood.gridRow==rowN & Tgood.gridCol==colNo & Tgood.stimType=='Bilateral' & Tgood.genotype=='WT',1:100)),'k','LineWidth',1);
    
        plot(351:450,10^10-rowN*10.4^9+mean(Tgood.lfpSegment(Tgood.gridRow==rowN & Tgood.gridCol==colNo & Tgood.stimType=='Contra' & Tgood.genotype=='KO',1:100)),'r','LineWidth',1);
        plot(451:550,10^10-rowN*10.4^9+mean(Tgood.lfpSegment(Tgood.gridRow==rowN & Tgood.gridCol==colNo & Tgood.stimType=='Ipsi' & Tgood.genotype=='KO',1:100)),'b','LineWidth',1);
        plot(551:650,10^10-rowN*10.4^9+mean(Tgood.lfpSegment(Tgood.gridRow==rowN & Tgood.gridCol==colNo & Tgood.stimType=='Bilateral' & Tgood.genotype=='KO',1:100)),'k','LineWidth',1);
    
        drawnow;
    end
end
axis tight;
grid off; box off; axis off;                           % hide axes, ticks, labels, box
set(gca, 'Visible', 'off')         % hides axis lines too
set(gcf, 'Color', 'w')             % white background (or 'none' for transparent)

exportgraphics(gcf, sprintf('allLFP.pdf'), 'ContentType','vector');

%% END Figure 5E

%% BEGIN Figure 5G

% cs 9 rs 8 is Layer4 in the Barrel
% Layer 2/3

win_edges = [51 60; 61 80; 81 111];

allContra_Latencies_WT      = [];
allIpsi_Latencies_WT        = [];
allBilateral_Latencies_WT   = [];

allContra_Latencies_KO      = [];
allIpsi_Latencies_KO        = [];
allBilateral_Latencies_KO   = [];

allContra_Latencies_allTrials_WT    = [];
allIpsi_Latencies_allTrials_WT      = [];
allBilateral_Latencies_allTrials_WT = [];

allContra_Latencies_allTrials_KO    = [];
allIpsi_Latencies_allTrials_KO      = [];
allBilateral_Latencies_allTrials_KO = [];

allCIB_Latencies_WT         = [];
allCIB_Latencies_KO         = [];

contra_WT_cube      = zeros(14,12);
ipsi_WT_cube        = zeros(14,12);
bilateral_WT_cube   = zeros(14,12);

contra_KO_cube      = zeros(14,12);
ipsi_KO_cube        = zeros(14,12);
bilateral_KO_cube   = zeros(14,12);

keepNeuronCount_WT  = [];
keepNeuronCount_KO  = [];

for cs = 7:11
    for rs = 5:11
        try
            figure; 
            ax = gca;
            ax.Color = 'w';
            hold on;
            
            % Example data (rows = trials, cols = time)
            X1_Contra = allContras(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==1 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05,:);
            X2_Contra = allContras(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==2 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05,:);
            
            X1_Ipsi = allIpsis(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==1 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05,:);
            X2_Ipsi = allIpsis(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==2 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05,:);
            
            X1 = allIpsis(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==1 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05,:);
            X2 = allIpsis(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==2 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05,:);

            timeWindow = 51;

            contra_WT_cube(cs,rs)    = nanmean(nansum(X1_Contra(:,timeWindow:timeWindow+20),2));
            ipsi_WT_cube(cs,rs)      = nanmean(nansum(X1_Ipsi(:,timeWindow:timeWindow+20),2));
            bilateral_WT_cube(cs,rs) = nanmean(nansum(X1(:,timeWindow:timeWindow+20),2));
    
            contra_KO_cube(cs,rs)    = nanmean(nansum(X2_Contra(:,timeWindow:timeWindow+20),2));
            ipsi_KO_cube(cs,rs)      = nanmean(nansum(X2_Ipsi(:,timeWindow:timeWindow+20),2));
            bilateral_KO_cube(cs,rs) = nanmean(nansum(X2(:,timeWindow:timeWindow+20),2));
    
            
            [~,rm_anova_win_1] = rm_anova_two_conditions(X1(:,51:61),X2(:,51:61));
            [~,rm_anova_win_2] = rm_anova_two_conditions(X1(:,61:81),X2(:,61:81));
            [~,rm_anova_win_3] = rm_anova_two_conditions(X1(:,81:111),X2(:,81:111));

            pvals = [rm_anova_win_1, rm_anova_win_2, rm_anova_win_3]
    
            neurons_WT = allNeuronNums(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==1 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05);
            barrels_WT = allBarrelNums(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==1 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05);
            animals_WT = allAnimalNums(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==1 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05);
    
            neurons_KO = allNeuronNums(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==2 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05);
            barrels_KO = allBarrelNums(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==2 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05);
            animals_KO = allAnimalNums(allClns'==cs & allRows'==rs & allisgd'==1 & allGntp'==2 & isContraRes'<0.05 & isIpsiRes'<0.05 & isBilateralRes'<0.05);
            
            [hFill1, hMean1] = plotShaded(X1, [0 0 0], 'Alpha', 0.20, 'DisplayName', 'WT');
            [hFill2, hMean2] = plotShaded(X2, [1 0 0], 'Alpha', 0.20, 'DisplayName', 'KO');
            
            % ===== Draw thin bars + stars at the top =====
            ax = gca; hold on;
            yl = ylim(ax);
            yr = range(yl);
            
            % Leave some space on top for text
            % ylim([yl(1), yl(2) + 0.08*yr]);
            % yl = ylim(ax); yr = range(yl);

            ylim([yl(1) - 0.08*yr, yl(2)]);
            yl = ylim(ax); yr = range(yl);

            % % Where to place the bar and text (near the top)
            % barBase  = yl(2) - 0.06*yr;   % bottom of the thin rectangle
            % barH     = 0.02*yr;           % height of the rectangle
            % lineY    = barBase + barH;    % y-position of the top line of the bar
            % textOff  = 0.01*yr;           % text offset above the bar


            % Where to place the bar and text (near the bottom)
            barBase  = yl(1) + 0.02*yr;   % bottom position of the thin rectangle
            barH     = 0.02*yr;           % height of the rectangle
            lineY    = barBase + barH;    % y-position of the top line of the bar
            textOff  = 0.01*yr;           % text offset ABOVE the bar

            for i = 1:size(win_edges,1)
                x1 = win_edges(i,1)+.2; 
                x2 = win_edges(i,2)-.2;
                p  = pvals(i);
            
                % Thin translucent bar covering the window (optional)
                % patch([x1 x2 x2 x1], [barBase barBase lineY lineY], [0 0 0], ...
                %     'FaceAlpha', 0.08, 'EdgeColor', 'none', 'Clipping', 'off');

                % A line on top of that bar
                % plot([x1 x2], [lineY lineY], 'k-', 'LineWidth', 1.5, 'Clipping', 'off');
                plot([x1 x2], [-5 -5], 'k-', 'LineWidth', 1.5, 'Clipping', 'off');
            
                % Convert p-value to stars
                if p < 0.001
                    stars = '***';
                    fontssize = 24;
                    foff  = -5;
                elseif p < 0.01
                    stars = '**';
                    fontssize = 24;
                    foff  = -5;
                elseif p < 0.05
                    stars = '*';
                    fontssize = 24;
                    foff  = -5;
                else
                    stars = 'n.s.';
                    foff  = 0;
                    fontssize = 16;
                end
            
                % Put stars (or n.s.) centered above the window
                
                % text(mean([x1 x2]), lineY + textOff + foff, stars, ...
                %     'HorizontalAlignment', 'center', ...
                %     'VerticalAlignment', 'bottom', ...
                %     'Color', 'k', 'FontWeight', 'bold', ...
                %     'FontSize', fontssize, ...       % <<< increase this number
                %     'Clipping', 'off');

                text(mean([x1 x2]), -15+foff, stars, ...
                    'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'bottom', ...
                    'Color', 'k', 'FontWeight', 'bold', ...
                    'FontSize', fontssize, ...       % <<< increase this number
                    'Clipping', 'off');
            end
    
            % legend([hMean1, hMean2], 'Location','best');  % legend from the lines
            grid off; box off;
            xlabel('Time'); ylabel('Signal');
            % title('Overlayed mean \pm SEM');
            
            % (Optional) choose your own tick positions on the sample axis:
            xticks(1:25:250);
            
            % Apply as labels (choose your preferred formatting):
            xticklabels(string([-500:250:2000]));        % rounded integer ms
            % or: xticklabels(compose('%.0f', tvals));   % formatted text
            xlabel('Time (ms)');
            xlim([40 112]); ylim([-10 120]);
            
            axis off                           % hide axes, ticks, labels, box
            set(gca, 'Visible', 'off')         % hides axis lines too
            set(gcf, 'Color', 'w')             % white background (or 'none' for transparent)
            
            exportgraphics(gcf, sprintf('responders_with_stat_bilateral_Row_%d_Col_%d.pdf',rs,cs), 'ContentType','vector');
        
            close all;

            accumFSs_Contra_WT     = [];
            accumFSs_Ipsi_WT       = [];
            accumFSs_Bilateral_WT  = [];

            accumFSs_Contra_KO     = [];
            accumFSs_Ipsi_KO       = [];
            accumFSs_Bilateral_KO  = [];

            nCounter = 1;
            for ns = neurons_WT
                accumFSs_Contra_WT     = [accumFSs_Contra_WT; nanmean(allFST_Contra{ns})];
                accumFSs_Ipsi_WT       = [accumFSs_Ipsi_WT; nanmean(allFST_Ipsi{ns})];
                accumFSs_Bilateral_WT  = [accumFSs_Bilateral_WT; nanmean(allFST_Bilateral{ns})];

                allContra_Latencies_allTrials_WT{cs,rs,nCounter} = allFST_Contra{ns};
                allIpsi_Latencies_allTrials_WT{cs,rs,nCounter} = allFST_Ipsi{ns};
                allBilateral_Latencies_allTrials_WT{cs,rs,nCounter} = allFST_Bilateral{ns};

                nCounter = nCounter + 1;
            end
            keepNeuronCount_WT(cs,rs) = nCounter-1;

            nCounter = 1;
            for ns = neurons_KO
                accumFSs_Contra_KO     = [accumFSs_Contra_KO; nanmean(allFST_Contra{ns})];
                accumFSs_Ipsi_KO       = [accumFSs_Ipsi_KO; nanmean(allFST_Ipsi{ns})];
                accumFSs_Bilateral_KO  = [accumFSs_Bilateral_KO; nanmean(allFST_Bilateral{ns})];

                allContra_Latencies_allTrials_KO{cs,rs,nCounter} = allFST_Contra{ns};
                allIpsi_Latencies_allTrials_KO{cs,rs,nCounter} = allFST_Ipsi{ns};
                allBilateral_Latencies_allTrials_KO{cs,rs,nCounter} = allFST_Bilateral{ns};

                nCounter = nCounter + 1;
            end
            keepNeuronCount_KO(cs,rs) = nCounter-1;

            allContra_Latencies_WT{cs,rs}    = accumFSs_Contra_WT;
            allIpsi_Latencies_WT{cs,rs}      = accumFSs_Ipsi_WT;
            allBilateral_Latencies_WT{cs,rs} = accumFSs_Bilateral_WT;
            
            allContra_Latencies_KO{cs,rs}    = accumFSs_Contra_KO;
            allIpsi_Latencies_KO{cs,rs}      = accumFSs_Ipsi_KO;
            allBilateral_Latencies_KO{cs,rs} = accumFSs_Bilateral_KO;


            allCIB_Latencies_WT{cs,rs} = (accumFSs_Contra_WT + accumFSs_Ipsi_WT + accumFSs_Bilateral_WT)/3;
            allCIB_Latencies_KO{cs,rs} = (accumFSs_Contra_KO + accumFSs_Ipsi_KO + accumFSs_Bilateral_KO)/3;
            % figure; boxplot_with_points(accumFSs_Contra_WT, accumFSs_Ipsi_WT, accumFSs_Bilateral_WT,...
            %     accumFSs_Contra_KO, accumFSs_Ipsi_KO,accumFSs_Bilateral_KO, {'C','I','B','C','I','B'}); ylim([0 30]);
            % ylabel('First Spike (ms)');
            % exportgraphics(gcf, sprintf('responders_latencies_Row_%d_Col_%d.pdf',rs,cs), 'ContentType','vector');
        catch
        end
    end
end

%% BEGIN Figure 5F and Latency Stats

% Suppose X is 7x3 cell: rows=layers, cols=[C I B]
% e.g., X{1,1} = data for Layer 1, C; X{1,2} = Layer 1, I; X{1,3} = Layer 1, B; etc.

X = cell(7,3); Y = cell(7,3);
cs = 9;
for rs = 5:11
    X{rs-4,1} = allContra_Latencies_WT{cs,rs};
    X{rs-4,2} = allIpsi_Latencies_WT{cs,rs};
    X{rs-4,3} = allBilateral_Latencies_WT{cs,rs};

    Y{rs-4,1} = allContra_Latencies_KO{cs,rs};
    Y{rs-4,2} = allIpsi_Latencies_KO{cs,rs};
    Y{rs-4,3} = allBilateral_Latencies_KO{cs,rs};
end

% Colors (optional): C=blue, I=orange, B=green
cols = [1 0 0; 0 0 1; 0 0 0];

figure;
boxplot_grouped_CIB_by_layer(X, ...
    'LayerNames', {'1','2','3','4','5a','5bU','5bL'}, ...
    'StimulusNames', {'C','I','B'}, ...
    'YLabel','First Spike Latency (ms)'); ylim([0 35]);
exportgraphics(gcf, sprintf('WT_responders_latencies_Col_%d_CIB2.pdf',cs), 'ContentType','vector');


figure;
boxplot_grouped_CIB_by_layer(Y, ...
    'LayerNames', {'1','2','3','4','5a','5bU','5bL'}, ...
    'StimulusNames', {'C','I','B'}, ...
    'YLabel','First Spike Latency (ms)'); ylim([0 35]);
exportgraphics(gcf, sprintf('KO_responders_latencies_Col_%d_CIB2.pdf',cs), 'ContentType','vector');

% Statistical Comparison

cs = 9;
rs = 5;

A = [allContra_Latencies_WT{cs,rs}, allIpsi_Latencies_WT{cs,rs}, allBilateral_Latencies_WT{cs,rs}];
B = [allContra_Latencies_KO{cs,rs}, allIpsi_Latencies_KO{cs,rs}, allBilateral_Latencies_KO{cs,rs}];

out = compare_layers_anova(A, B, 'Correction','holm', 'Alpha',0.05);

% Results:
out.ranova           % ANOVA table: Stimulus, Layer, Stimulus*Layer
out.within_posthoc   % Pairwise stimulus comparisons within each layer
out.between_posthoc  % A v

%% Stat comparison using mixed effect model
% allContra_Latencies_allTrials_WT{cs,rs,nNeuron}
% allIpsi_Latencies_allTrials_WT{cs,rs,nNeuron}
% allBilateral_Latencies_allTrials_WT{cs,rs,nNeuron}

cs = 9;
rs = 7;

nNeuronsWT = keepNeuronCount_WT(cs,rs);
WT = cell(nNeuronsWT, 3);
for n = 1:nNeuronsWT
    WT{n,1} = allContra_Latencies_allTrials_WT{cs,rs,n};
    WT{n,2} = allIpsi_Latencies_allTrials_WT{cs,rs,n};
    WT{n,3} = allBilateral_Latencies_allTrials_WT{cs,rs,n};
end

nNeuronsKO = keepNeuronCount_KO(cs,rs);
KO = cell(nNeuronsKO, 3);
for n = 1:nNeuronsKO
    KO{n,1} = allContra_Latencies_allTrials_KO{cs,rs,n};
    KO{n,2} = allIpsi_Latencies_allTrials_KO{cs,rs,n};
    KO{n,3} = allBilateral_Latencies_allTrials_KO{cs,rs,n};
end

out = compare_layers_mixedmodel(WT, KO, 'Correction','holm', 'Alpha',0.05);

out.anova     % Layer, Stimulus, Layer*Stimulus (trial-level mixed model)
out.emm       % Estimated marginal means per Layer x Stimulus
out.posthoc   % Pairwise contrasts with Holm/Bonferroni/FDR correction
out.lme       % Model object (useful to inspect random effects, etc.)

% Bottom line to report
% Primary inference (global):
% "A mixed‑effects model (trials nested within neurons) revealed a significant main effect of Layer (WT vs KO),...
%  F(1,34.2)=5.26F(1, 34.2)=5.26F(1,34.2)=5.26, p=0.028p=0.028p=0.028, indicating higher latencies in KO overall....
%  There was also a main effect of Stimulus, F(2,200.3)=5.14F(2, 200.3)=5.14F(2,200.3)=5.14, p=0.0066p=0.0066p=0.0066....
%  The Layer × Stimulus interaction was not significant, F(2,242.6)=1.02F(2, 242.6)=1.02F(2,242.6)=1.02, p=0.362p=0.362p=0.362."


cs = 9;
rs = 6;

nNeuronsWT = keepNeuronCount_WT(cs,rs);
WT = cell(nNeuronsWT, 3);
for n = 1:nNeuronsWT
    WT{n,1} = allContra_Latencies_allTrials_WT{cs,rs,n};
    WT{n,2} = allIpsi_Latencies_allTrials_WT{cs,rs,n};
    WT{n,3} = allBilateral_Latencies_allTrials_WT{cs,rs,n};
end

nNeuronsKO = keepNeuronCount_KO(cs,rs);
KO = cell(nNeuronsKO, 3);
for n = 1:nNeuronsKO
    KO{n,1} = allContra_Latencies_allTrials_KO{cs,rs,n};
    KO{n,2} = allIpsi_Latencies_allTrials_KO{cs,rs,n};
    KO{n,3} = allBilateral_Latencies_allTrials_KO{cs,rs,n};
end

out = compare_layers_mixedmodel(WT, KO, 'Correction','holm', 'Alpha',0.05);

out.anova     % Layer, Stimulus, Layer*Stimulus (trial-level mixed model)
out.emm       % Estimated marginal means per Layer x Stimulus
out.posthoc   % Pairwise contrasts with Holm/Bonferroni/FDR correction
out.lme       % Model object (useful to inspect random effects, etc.)

%%
cs = 9;

nNeuronsL1 = keepNeuronCount_WT(cs,5);
L1 = cell(nNeuronsL1, 3);
for n = 1:nNeuronsL1
    L1{n,1} = allContra_Latencies_allTrials_WT{cs,5,n};
    L1{n,2} = allIpsi_Latencies_allTrials_WT{cs,5,n};
    L1{n,3} = allBilateral_Latencies_allTrials_WT{cs,5,n};
end

nNeuronsL2 = keepNeuronCount_WT(cs,6);
L2 = cell(nNeuronsL2, 3);
for n = 1:nNeuronsL2
    L2{n,1} = allContra_Latencies_allTrials_WT{cs,6,n};
    L2{n,2} = allIpsi_Latencies_allTrials_WT{cs,6,n};
    L2{n,3} = allBilateral_Latencies_allTrials_WT{cs,6,n};
end

out = compare_layers_mixedmodel(L1, L2, 'Correction','holm', 'Alpha',0.05);

out.anova     % Layer, Stimulus, Layer*Stimulus (trial-level mixed model)
out.emm       % Estimated marginal means per Layer x Stimulus
out.posthoc   % Pairwise contrasts with Holm/Bonferroni/FDR correction
out.lme       % Model object (useful to inspect random effects, etc.)

%% END Figure 5F and Latency Stats