%% Larval Altruism Processing Dim

% Run on a local device to process Behavioural Outputs.
% Move outputs from HPC to local device:
% scp pu21614@bp1-login01b.acrc.bris.ac.uk:/user/work/pu21614/Larval_Altruism/Final/MATLAB_Larval_Altruism_Behavioural_Output/MATLAB_Larval_Altruism_Behavioural_Dim_Output_\*.mat /Users/pu21614/Desktop/Models/Larval_Altruist_Caste/Realistic_Model/For_HPC/Final_Sims/Dim/Dim_Results
clear;
clc;
close all;

cd('/Users/pu21614/Desktop/Models/Larval_Altruist_Caste/Realistic_Model/For_HPC/Final_Sims/Dim/Dim_Results')
%% Annoying data stuff
%%% Check Stability - All Files

% Determine all available files
all_files = dir('MATLAB_Larval_Altruism_Behavioural_Dim_Output_*.mat');
file_numbers = [];
for i = 1:length(all_files)
    tokens = regexp(all_files(i).name, 'Output_(\d+)\.mat', 'tokens');
    if ~isempty(tokens)
        file_numbers(end+1) = str2double(tokens{1}{1});
    end
end
file_numbers = sort(file_numbers);

for i = 1:length(file_numbers)
    n = file_numbers(i);
    filename = sprintf('MATLAB_Larval_Altruism_Behavioural_Dim_Output_%d.mat', n);
    
    data = load(filename);
    figure('Visible', 'off');
    plot(data.MeanAlleleRecord);
    
    title(sprintf('Mean Allele Record Dim %d', n));
    ylim([-2, 2]);
    xlabel('Time Step');
    ylabel('Mean Allele Value');
    
    fig_name = sprintf('Mean_Allele_Record_Dim_%d', n);
    %savefig(fig_name);
end

%%% Convert Adult and Larval Data to a Useable Form

% Adult and Larval Players Dim
for Condition = 1:9
    StartFile = (Condition - 1) * 11 + 1;
    EndFile = Condition * 11;
    
    for Replicate = 1:11
        Fileidx = StartFile + Replicate - 1;
        filename = ['MATLAB_Larval_Altruism_Behavioural_Dim_Output_', num2str(Fileidx), '.mat'];
        
        if exist(filename, 'file') == 2
            try
                data = load(filename, 'LarvalPlayers', 'AdultPlayers');
                larval_var_name = ['LarvalPlayers_Dim_', num2str(Fileidx)];
                adult_var_name = ['AdultPlayers_Dim_', num2str(Fileidx)];
                
                assignin('base', larval_var_name, data.LarvalPlayers);
                assignin('base', adult_var_name, data.AdultPlayers);
                
            catch ME
                fprintf('Warning: Could not load data from %s. Error: %s\n', filename, ME.message);
            end
        else
            fprintf('Warning: File %s does not exist. Skipping...\n', filename);
        end
    end
end

% Larval Players Dim - Combine all replicates
for Condition = 1:9
    LarvalPlayers_Dim_Condition{Condition} = [];
    LarvalPlayers2D_Dim_Condition{Condition} = [];
    StartFile = (Condition - 1) * 11 + 1;
    EndFile = Condition * 11;
    
    available_vars = {};
    
    for rep = StartFile:EndFile
        var_name = sprintf('LarvalPlayers_Dim_%d', rep);
        
        if exist(var_name, 'var')
            available_vars{end+1} = evalin('base', var_name);
        else
            fprintf('Warning: Variable %s does not exist. Skipping...\n', var_name);
        end
    end
    
    if ~isempty(available_vars)
        LarvalPlayers_Dim_Condition{Condition} = cat(3, available_vars{:});
        
        for Layer = 1:size(LarvalPlayers_Dim_Condition{Condition}, 3)
            if Layer == 1
                LarvalPlayers2D_Dim_Condition{Condition} = LarvalPlayers_Dim_Condition{Condition}(:, :, Layer);
            else
                LarvalPlayers2D_Dim_Condition{Condition} = cat(1, LarvalPlayers2D_Dim_Condition{Condition}, LarvalPlayers_Dim_Condition{Condition}(:, :, Layer));
            end
        end
    else
        fprintf('Warning: No variables found for Condition %d. Arrays will remain empty.\n', Condition);
    end
end

%%% Check Stochasticity - Average Last 5000 Generations (with replicate values)

DimAllConditions = cell(9, 1);

for Condition = 1:9
    DimConditionMeanGenic = NaN(11, 4); % Rows = replicates, columns = allele means
    StartFile = (Condition - 1) * 11 + 1;
    EndFile = Condition * 11;
    
    for Replicate = 1:11
        Fileidx = StartFile + Replicate - 1;
        filename = sprintf('MATLAB_Larval_Altruism_Behavioural_Dim_Output_%d.mat', Fileidx);
        
        if exist(filename, 'file') == 2
            try
                data = load(filename, 'MeanAlleleRecord');
                
                % Mean over last 5000 generations (or all if fewer)
                nGenerations = size(data.MeanAlleleRecord, 1);
                if nGenerations >= 5000
                    last5000 = data.MeanAlleleRecord(end-4999:end, :);
                else
                    last5000 = data.MeanAlleleRecord;
                    fprintf('Warning: File %d has only %d generations, using all.\n', Fileidx, nGenerations);
                end
                
                DimConditionMeanGenic(Replicate, :) = mean(last5000, 1, 'omitnan');
                
            catch ME
                fprintf('Warning: Could not load data from %s. Error: %s\n', filename, ME.message);
            end
        else
            fprintf('Warning: File %s does not exist. Skipping...\n', filename);
        end
    end
    
    DimAllConditions{Condition} = DimConditionMeanGenic;
end

% Summary Statistics - Average across 11 replicates

SummaryDim = NaN(9, 8);  % 1–4 mean; 5–8 variance

for i = 1:9
    SummaryDim(i, 1:4) = mean(DimAllConditions{i}, 1, 'omitnan');
    SummaryDim(i, 5:8) = var(DimAllConditions{i}, 1, 'omitnan');
end

% Add BetaL values (condition parameter)
BetaL = [0.2; 0.3; 0.4; 0.5; 0.6; 0.7; 0.8; 0.5; 0.5];
SummaryDim = horzcat(SummaryDim, BetaL);

% Combine replicate data and mean for plotting
% Each row = one replicate result, plus a mean row per condition

SummaryDimFull = [];

for i = 1:9
    condMatrix = DimAllConditions{i}; % 11×4 (replicates)
    meanRow = mean(condMatrix, 1, 'omitnan'); % 1×4 (mean)
    condID = repmat(i, size(condMatrix, 1), 1);
    meanID = i; 
    
    % Add BetaL value for each replicate and mean
    beta = BetaL(i) * ones(size(condMatrix, 1), 1);
    betaMean = BetaL(i);
    
    % Stack replicate rows
    SummaryDimFull = [SummaryDimFull; [condID, beta, condMatrix]];
    
    % Add one "mean" row with a special marker (e.g., Condition ID + 0.5)
    SummaryDimFull = [SummaryDimFull; [meanID + 0.5, betaMean, meanRow]];
end

% Explanation of SummaryDimFull:
% Columns:
% 1 = Condition ID (mean rows are Condition+0.5)
% 2 = BetaL
% 3–6 = MeanAlleleRecord values (4 columns per replicate or mean)



%%% Make Nutritional Data Available - Nests Over 50.
% Limit the nutritional data to nests over 50 to avoid any distortion in
% nutrition which is not due to the distribution (e.g. small nests have few
% larvae and few workers).

% Process each condition (9 conditions total)
for cond = 1:9
    LP_combined = [];
    AP_combined = [];
    GP_combined = [];
    FG_combined = [];
    
    % Load and combine all 11 replicates for this condition
    for rep = (cond-1)*11 + (1:11)
        filename = sprintf('MATLAB_Larval_Altruism_Behavioural_Dim_Output_%d.mat', rep);
        
        if exist(filename, 'file') == 2
            try
                data = load(filename);
                
                % Stack layers properly for 3D matrices
                for layer = 1:size(data.LarvalPlayers, 3)
                    LP_combined = [LP_combined; data.LarvalPlayers(:,:,layer)];
                end
                
                for layer = 1:size(data.AdultPlayers, 3)
                    tempAdults = data.AdultPlayers(:,:,layer);
                    
                    % Only include this layer if the first row's nest age > 50
                    % and exclude row 1 when adding to combined data
                    if tempAdults(1,19) > 50
                        AP_combined = [AP_combined; tempAdults(2:end, :)];
                    end
                end
                
                GP_combined = [GP_combined; data.GynePool];
                FG_combined = [FG_combined; data.FoundingGynes];
                
            catch ME
                fprintf('Warning: Could not process file %s. Error: %s\n', filename, ME.message);
            end
        else
            fprintf('Warning: File %s does not exist. Skipping...\n', filename);
        end
    end
    
    % Store results
    LarvalPlayers2D_Dim_Condition{cond} = LP_combined;
    AdultPlayers2D_Dim_Condition{cond} = AP_combined;
    GynePool_Dim_Condition{cond} = GP_combined;
    FoundingGynes_Dim_Condition{cond} = FG_combined;
end

% Adult matrix should contain all the necessary information for larvae
% (pre-donation nutrition, post-donation nutrition, proportion and absolute
% value of food donated).

%%% Adult Nutritional Data - Dividing Gynes and Workers.

for cond = 1:9
    % Get the adult players for this condition
    adults = AdultPlayers2D_Dim_Condition{cond};
    
    % Split based on column 15 (0 = gyne, 1 = worker)
    gynes = adults(adults(:, 15) == 0, :);
    workers = adults(adults(:, 15) == 1, :);
    
    % Store results
    Gynes_Dim_Condition{cond} = gynes;
    Workers_Dim_Condition{cond} = workers;
end

%% FIG 2.10 Larval and Adult Altruism Plots 

x = linspace(0, 1);
Condition = 4;
color = [0 0.447 0.741];

figure;
t = tiledlayout(2, 2, 'TileSpacing', 'tight', 'Padding', 'none');

% --- Tile 1: Larval Reaction Norm ---
nexttile(1);
hold on;

repLines = zeros(11, length(x));
for r = 1:11
    intercept = DimAllConditions{Condition}(r, 3);
    slope = DimAllConditions{Condition}(r, 4);
    repLines(r, :) = intercept + slope * (x - 0.5);
end

upperBound = min(max(repLines, [], 1), 1);
lowerBound = max(min(repLines, [], 1), 0);
fill([x, fliplr(x)], [upperBound, fliplr(lowerBound)], ...
    color, 'FaceAlpha', 0.15, 'EdgeColor', 'none');

meanIntercept = mean(DimAllConditions{Condition}(:, 3), 'omitnan');
meanSlope = mean(DimAllConditions{Condition}(:, 4), 'omitnan');
LarvalAltruism_mean = max(min(meanIntercept + meanSlope * (x - 0.5), 1), 0);
plot(x, LarvalAltruism_mean, '-', 'Color', color, 'LineWidth', 2.5);

text(0.02, 0.95, 'a)', 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');
xlim([0, 1]); ylim([0, 1]);
xlabel('Nutrition (Pre-Donation)', 'FontWeight', 'bold');
ylabel('Larval Altruism', 'FontWeight', 'bold');
grid off; hold off;

% --- Tile 2: Adult Reaction Norm ---
nexttile(2);
hold on;

repLines = zeros(11, length(x));
for r = 1:11
    intercept = DimAllConditions{Condition}(r, 1);
    slope = DimAllConditions{Condition}(r, 2);
    repLines(r, :) = intercept + slope * (x - 0.5);
end

upperBound = min(max(repLines, [], 1), 1);
lowerBound = max(min(repLines, [], 1), 0);
fill([x, fliplr(x)], [upperBound, fliplr(lowerBound)], ...
    color, 'FaceAlpha', 0.15, 'EdgeColor', 'none');

meanIntercept = mean(DimAllConditions{Condition}(:, 1), 'omitnan');
meanSlope = mean(DimAllConditions{Condition}(:, 2), 'omitnan');
AdultAltruism_mean = max(min(meanIntercept + meanSlope * (x - 0.5), 1), 0);
plot(x, AdultAltruism_mean, '-', 'Color', color, 'LineWidth', 2.5);

text(0.02, 0.95, 'b)', 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');
xlim([0, 1]); ylim([0, 1]);
xlabel('Nutrition (Post-Donation)', 'FontWeight', 'bold');
ylabel('Adult Altruism', 'FontWeight', 'bold');
grid off; hold off;

% --- Tile 3: Larval Pre-Donation Distribution ---
nexttile(3);
GynesConditionPreDonation = Gynes_Dim_Condition{Condition}(:, 23);
WorkersConditionPreDonation = Workers_Dim_Condition{Condition}(:, 23);

allData = [GynesConditionPreDonation; WorkersConditionPreDonation];
binEdges = linspace(min(allData), max(allData), 50);
binCenters = (binEdges(1:end-1) + binEdges(2:end)) / 2;

smoothGynes = smoothdata(histcounts(GynesConditionPreDonation, binEdges), 'gaussian', 7);
smoothWorkers = smoothdata(histcounts(WorkersConditionPreDonation, binEdges), 'gaussian', 7);

area(binCenters, smoothGynes, 'FaceColor', 'Red', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
area(binCenters, smoothWorkers, 'FaceColor', 'Blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
text(0.02, 0.95, 'c)', 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');
legend('Gyne', 'Worker', 'Location', 'best');
xlabel('Nutrition (Pre-Donation)', 'FontWeight', 'bold');
ylabel('Count', 'FontWeight', 'bold');
grid off; hold off;

% --- Tile 4: Adult Post-Donation Distribution ---
nexttile(4);
GynesConditionPostDonation = Gynes_Dim_Condition{Condition}(:, 14);
WorkersConditionPostDonation = Workers_Dim_Condition{Condition}(:, 14);

allData = [GynesConditionPostDonation; WorkersConditionPostDonation];
binEdges = linspace(min(allData), max(allData), 50);
binCenters = (binEdges(1:end-1) + binEdges(2:end)) / 2;

smoothGynes = smoothdata(histcounts(GynesConditionPostDonation, binEdges), 'gaussian', 7);
smoothWorkers = smoothdata(histcounts(WorkersConditionPostDonation, binEdges), 'gaussian', 7);

area(binCenters, smoothGynes, 'FaceColor', 'Red', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
area(binCenters, smoothWorkers, 'FaceColor', 'Blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
text(0.02, 0.95, 'd)', 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');
legend('Gyne', 'Worker', 'Location', 'best');
xlabel('Nutrition (Post-Donation)', 'FontWeight', 'bold');
ylabel('Count', 'FontWeight', 'bold');
grid off; hold off;

set(gcf, 'Position', [100, 100, 1000, 700]);

%% FIG 2.11 Larval and Adult Altruism Across Life-Stage Weightings

x = linspace(0, 1);
beta_values = [0.2, 0.5, 0.8];
Conditions = [1, 4, 7];
colors = lines(3);

figure;
t = tiledlayout(1, 2, 'TileSpacing', 'tight', 'Padding', 'none');

% --- Tile 1: Larval Reaction Norms ---
nexttile(1);
hold on;

for idx = 1:3
    i = Conditions(idx);

    repLines = zeros(11, length(x));
    for r = 1:11
        intercept = DimAllConditions{i}(r, 3);
        slope     = DimAllConditions{i}(r, 4);
        repLines(r, :) = intercept + slope * (x - 0.5);
    end

    upperBound = min(max(repLines, [], 1), 1);
    lowerBound = max(min(repLines, [], 1), 0);
    fill([x, fliplr(x)], [upperBound, fliplr(lowerBound)], ...
        colors(idx,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');

    meanIntercept = mean(DimAllConditions{i}(:, 3), 'omitnan');
    meanSlope     = mean(DimAllConditions{i}(:, 4), 'omitnan');
    LarvalMean = max(min(meanIntercept + meanSlope * (x - 0.5), 1), 0);
    plot(x, LarvalMean, '-', 'Color', colors(idx,:), 'LineWidth', 2.5, ...
        'DisplayName', sprintf('β_l = %.1f', beta_values(idx)));
end

text(0.02, 0.95, 'a)', 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');
xlim([0, 1]); ylim([0, 1]);
xlabel('Nutrition (Pre-Donation)', 'FontWeight', 'bold');
ylabel('Larval Altruism', 'FontWeight', 'bold');
legend('Location', 'northeast', 'FontSize', 10);
grid off; hold off;

% --- Tile 2: Adult Reaction Norms ---
nexttile(2);
hold on;

for idx = 1:3
    i = Conditions(idx);

    repLines = zeros(11, length(x));
    for r = 1:11
        intercept = DimAllConditions{i}(r, 1);
        slope     = DimAllConditions{i}(r, 2);
        repLines(r, :) = intercept + slope * (x - 0.5);
    end

    upperBound = min(max(repLines, [], 1), 1);
    lowerBound = max(min(repLines, [], 1), 0);
    fill([x, fliplr(x)], [upperBound, fliplr(lowerBound)], ...
        colors(idx,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');

    meanIntercept = mean(DimAllConditions{i}(:, 1), 'omitnan');
    meanSlope     = mean(DimAllConditions{i}(:, 2), 'omitnan');
    AdultMean = max(min(meanIntercept + meanSlope * (x - 0.5), 1), 0);
    plot(x, AdultMean, '-', 'Color', colors(idx,:), 'LineWidth', 2.5, ...
        'DisplayName', sprintf('β_l = %.1f', beta_values(idx)));
end

text(0.02, 0.95, 'b)', 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');
xlim([0, 1]); ylim([0, 1]);
xlabel('Nutrition (Post-Donation)', 'FontWeight', 'bold');
ylabel('Adult Altruism', 'FontWeight', 'bold');
legend('Location', 'northeast', 'FontSize', 10);
grid off; hold off;

set(gcf, 'Position', [100, 100, 900, 450]);

%% FIG 2.12 Strategy Evolves to Maximise Gyne Larval and Adult Nutrition

beta_values   = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8];
numConditions = length(beta_values);
n_repeats     = 11;

meanWorkersPerCondition = zeros(numConditions, 1);
stdWorkersPerCondition  = zeros(numConditions, 1);
semWorkersPerCondition  = zeros(numConditions, 1);
workersPerCondition     = cell(numConditions, 1);

for condIdx = 1:numConditions
    workersPerNestAllReplicates = [];
    for repIdx = 1:n_repeats
        simID    = (condIdx - 1) * n_repeats + repIdx;
        filename = sprintf('MATLAB_Larval_Altruism_Behavioural_Dim_Output_%d.mat', simID);
        if exist(filename, 'file')
            load(filename, 'AdultPlayers');
            for nestIdx = 1:size(AdultPlayers, 3)
                if ~isnan(AdultPlayers(1, 1, nestIdx)) && AdultPlayers(1, 19, nestIdx) > 50
                    numWorkersThisNest = sum(AdultPlayers(:, 15, nestIdx) == 1, 'omitnan');
                    workersPerNestAllReplicates = [workersPerNestAllReplicates; numWorkersThisNest];
                end
            end
        end
    end
    meanWorkersPerCondition(condIdx) = mean(workersPerNestAllReplicates, 'omitnan');
    stdWorkersPerCondition(condIdx)  = std(workersPerNestAllReplicates,  'omitnan');
    semWorkersPerCondition(condIdx)  = stdWorkersPerCondition(condIdx) / sqrt(sum(~isnan(workersPerNestAllReplicates)));
    workersPerCondition{condIdx}     = workersPerNestAllReplicates;
end

% Foraging function parameters
h            = 0.1;
a            = 10;
MaxLarvaeAge = 5;
WorkerNumber = 0:0.5:20;

allWorkers  = vertcat(workersPerCondition{:});
meanWorkers = mean(allWorkers);
stdWorkers  = std(allWorkers);

CurrentNestFood = a * (1 - exp(-h * WorkerNumber)) / MaxLarvaeAge;

ribbonHeight = 0.1 * max(CurrentNestFood);
highlightIdx = WorkerNumber >= (meanWorkers - stdWorkers) & WorkerNumber <= (meanWorkers + stdWorkers);
xFill = [WorkerNumber(highlightIdx), fliplr(WorkerNumber(highlightIdx))];
yFill = [CurrentNestFood(highlightIdx) - ribbonHeight, fliplr(CurrentNestFood(highlightIdx) + ribbonHeight)];

% Gyne pool data - all conditions
dataLarval = [];
dataAdult  = [];
for cond = 1:7
    dataLarval = [dataLarval; GynePool_Dim_Condition{cond}(:, 14)];
    dataAdult  = [dataAdult;  GynePool_Dim_Condition{cond}(:, 13)];
end
pctAbove99 = sum(dataAdult > 0.99) / length(dataAdult) * 100;

blue         = [0 0.447 0.741];
violin_width = 0.35;

% ── 2×2 Figure ───────────────────────────────────────────────────────────────
figure('Color', 'w', 'Position', [100, 100, 1000, 800]);
t = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% ── (a) Workers per nest – violins per beta condition ─────────────────────────
nexttile(1);
hold on;

for condIdx = 1:numConditions
    data_v   = workersPerCondition{condIdx};
    data_v   = data_v(~isnan(data_v));
    y_eval   = linspace(min(data_v), max(data_v), 200);
    [f_v, ~] = ksdensity(data_v, y_eval);
    f_v      = f_v / max(f_v) * violin_width;

    fill([condIdx - f_v, fliplr(condIdx + f_v)], ...
         [y_eval,        fliplr(y_eval)], ...
         blue, 'FaceAlpha', 0.4, 'EdgeColor', blue, 'LineWidth', 1, ...
         'HandleVisibility', 'off');
    plot([condIdx - violin_width, condIdx + violin_width], ...
         [median(data_v), median(data_v)], ...
         '-', 'Color', blue, 'LineWidth', 2.5, ...
         'HandleVisibility', 'off');
end

set(gca, 'XTick', 1:numConditions, ...
    'XTickLabel', arrayfun(@(b) sprintf('%.1f', b), beta_values, 'UniformOutput', false), ...
    'FontSize', 11);
xlabel('\beta_l value',                       'FontSize', 12, 'FontWeight', 'bold');
ylabel('Number of workers per nest',        'FontSize', 12, 'FontWeight', 'bold');
text(0.02, 0.95, 'a)', 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
xlim([0.5, numConditions + 0.5]);
grid off; hold off;

% ── (b) Foraging curve ────────────────────────────────────────────────────────
nexttile(2);
hold on;

fill(xFill, yFill, [0.6 0.8 1], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
plot(WorkerNumber, CurrentNestFood, 'LineWidth', 2, 'Color', [0 0 0]);
xline(meanWorkers, '--', 'LineWidth', 2, 'Color', [0 0.5 0], ...
    'Label', 'Mean Workers', 'LabelVerticalAlignment', 'bottom');

xlabel('Worker Number',               'FontSize', 12, 'FontWeight', 'bold');
ylabel('Current Nest Food',           'FontSize', 12, 'FontWeight', 'bold');
text(0.02, 0.95, 'b)', 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
grid off; hold off;

% ── (c) Gyne pool – larval nutrition smoothed area ───────────────────────────
nexttile(3);
hold on;

binEdges     = linspace(0, 1, 50);
binCenters   = (binEdges(1:end-1) + binEdges(2:end)) / 2;
smoothLarval = smoothdata(histcounts(dataLarval, binEdges), 'gaussian', 7);

area(binCenters, smoothLarval, 'FaceColor', blue, 'FaceAlpha', 0.4, 'EdgeColor', 'none');

xlim([0, 1]);
xlabel('Larval Nutrition',            'FontSize', 12, 'FontWeight', 'bold');
ylabel('Count',                       'FontSize', 12, 'FontWeight', 'bold');
text(0.02, 0.95, 'c)', 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
grid off; hold off;

% ── (d) Gyne pool – adult nutrition violins per beta condition ────────────────
nexttile(4);
hold on;

for condIdx = 1:numConditions
    data_v   = GynePool_Dim_Condition{condIdx}(:, 13);
    data_v   = data_v(~isnan(data_v));
    y_eval   = linspace(min(data_v), max(data_v), 300);
    [f_v, ~] = ksdensity(data_v, y_eval);
    f_v      = f_v / max(f_v) * violin_width;

    fill([condIdx - f_v, fliplr(condIdx + f_v)], ...
         [y_eval,        fliplr(y_eval)], ...
         blue, 'FaceAlpha', 0.4, 'EdgeColor', blue, 'LineWidth', 1, ...
         'HandleVisibility', 'off');
    plot([condIdx - violin_width, condIdx + violin_width], ...
         [median(data_v), median(data_v)], ...
         '-', 'Color', blue, 'LineWidth', 2.5, ...
         'HandleVisibility', 'off');
end 

set(gca, 'XTick', 1:numConditions, ...
    'XTickLabel', arrayfun(@(b) sprintf('%.1f', b), beta_values, 'UniformOutput', false), ...
    'FontSize', 11);
xlabel('\beta_l value',                       'FontSize', 12, 'FontWeight', 'bold');
ylabel('Adult Nutrition',                   'FontSize', 12, 'FontWeight', 'bold');
text(0.02, 0.95, 'd)', 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
xlim([0.5, numConditions + 0.5]);
ylim([0, 1]);
grid off; hold off;

set(gcf, 'Position', [100, 100, 1000, 800]);

%% FIG 2.13 Characteristics of gynes and workers as larvae

figure('Color', 'w', 'Position', [100, 100, 1200, 800]);

% a) Nutrition at 5th instar for workers and gynes
subplot(3, 1, 1)
data1 = Workers_Dim_Condition{4}(:, 23);
data0 = Gynes_Dim_Condition{4}(:, 23);
allData = [data1; data0];
binEdges = linspace(min(allData), max(allData), 50);
binCenters = (binEdges(1:end-1) + binEdges(2:end)) / 2;
countsWorkers = histcounts(data1, binEdges);
countsGynes = histcounts(data0, binEdges);
windowSize = 7;
smoothWorkers = smoothdata(countsWorkers, 'gaussian', windowSize);
smoothGynes = smoothdata(countsGynes, 'gaussian', windowSize);
area(binCenters, smoothWorkers, 'FaceColor', 'Blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
area(binCenters, smoothGynes, 'FaceColor', 'Red', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold off
xlabel('Pre-Donation Nutrition', 'FontWeight', 'bold')
ylabel('Count', 'FontWeight', 'bold')
legend('Worker', 'Gyne', 'Location', 'Best')
text(0.02, 0.95, 'a)', 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
grid off

% b) Proportion donated by gynes and workers
subplot(3, 1, 2)
data1 = Workers_Dim_Condition{4}(:, 22);
data0 = Gynes_Dim_Condition{4}(:, 22);
allData = [data1; data0];
binEdges = linspace(min(allData), max(allData), 50);
binCenters = (binEdges(1:end-1) + binEdges(2:end)) / 2;
countsWorkers = histcounts(data1, binEdges);
countsGynes = histcounts(data0, binEdges);
windowSize = 7;
smoothWorkers = smoothdata(countsWorkers, 'gaussian', windowSize);
smoothGynes = smoothdata(countsGynes, 'gaussian', windowSize);
area(binCenters, smoothWorkers, 'FaceColor', 'Blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
area(binCenters, smoothGynes, 'FaceColor', 'Red', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold off
xlabel('Proportion of Nutrition Donated', 'FontWeight', 'bold')
ylabel('Count', 'FontWeight', 'bold')
legend('Worker', 'Gyne', 'Location', 'Best')
text(0.02, 0.95, 'b)', 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
grid off

% c) Absolute value donated by gynes and workers
subplot(3, 1, 3)
data1 = Workers_Dim_Condition{4}(:, 21);
data0 = Gynes_Dim_Condition{4}(:, 21);
allData = [data1; data0];
binEdges = linspace(min(allData), max(allData), 50);
binCenters = (binEdges(1:end-1) + binEdges(2:end)) / 2;
countsWorkers = histcounts(data1, binEdges);
countsGynes = histcounts(data0, binEdges);
windowSize = 7;
smoothWorkers = smoothdata(countsWorkers, 'gaussian', windowSize);
smoothGynes = smoothdata(countsGynes, 'gaussian', windowSize);
area(binCenters, smoothWorkers, 'FaceColor', 'Blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
area(binCenters, smoothGynes, 'FaceColor', 'Red', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold off
xlabel('Absolute Value of Nutrition Donated', 'FontWeight', 'bold')
ylabel('Count', 'FontWeight', 'bold')
legend('Worker', 'Gyne', 'Location', 'Best')
text(0.02, 0.95, 'c)', 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
grid off

%% FIG 2.14 Larval Reaction to Nutritional Distribution

x = linspace(0, 1);
Conditions = [8, 4, 9];
condition_labels = {'Tight Normal', 'Wide Normal', 'Bimodal'};
colors = lines(length(Conditions));
letters_top = {'a)', 'b)', 'c)'};
letters_bot = {'d)', 'e)', 'f)'};

figure;
t = tiledlayout(2, 3, 'TileSpacing', 'tight', 'Padding', 'none');

for idx = 1:length(Conditions)
    i = Conditions(idx);
    label = condition_labels{idx};
    currentColor = colors(idx,:);

    % --- Reaction Norm ---
    nexttile(idx);
    hold on;

    repLines = zeros(11, length(x));
    for r = 1:11
        intercept = DimAllConditions{i}(r, 3);
        slope     = DimAllConditions{i}(r, 4);
        repLines(r, :) = intercept + slope * (x - 0.5);
    end

    upperBound = min(max(repLines, [], 1), 1);
    lowerBound = max(min(repLines, [], 1), 0);
    fill([x, fliplr(x)], [upperBound, fliplr(lowerBound)], ...
        currentColor, 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');

    meanIntercept = mean(DimAllConditions{i}(:, 3), 'omitnan');
    meanSlope     = mean(DimAllConditions{i}(:, 4), 'omitnan');
    LarvalAltruism_mean = max(min(meanIntercept + meanSlope * (x - 0.5), 1), 0);
    plot(x, LarvalAltruism_mean, '-', 'Color', currentColor, 'LineWidth', 2.5);

    text(0.02, 0.95, letters_top{idx}, 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');
    xlim([0, 1]); ylim([0, 1]);
    xlabel('Nutrition (Pre-Donation)', 'FontWeight', 'bold');
    ylabel('Larval Altruism', 'FontWeight', 'bold');
    grid off; hold off;

    % --- Distribution ---
    nexttile(idx + 3);
    GynesConditionPreDonation   = Gynes_Dim_Condition{i}(:, 23);
    WorkersConditionPreDonation = Workers_Dim_Condition{i}(:, 23);

    allData    = [GynesConditionPreDonation; WorkersConditionPreDonation];
    binEdges   = linspace(min(allData), max(allData), 50);
    binCenters = (binEdges(1:end-1) + binEdges(2:end)) / 2;

    smoothGynes   = smoothdata(histcounts(GynesConditionPreDonation,   binEdges), 'gaussian', 7);
    smoothWorkers = smoothdata(histcounts(WorkersConditionPreDonation, binEdges), 'gaussian', 7);

    area(binCenters, smoothGynes,   'FaceColor', 'Red',  'FaceAlpha', 0.3, 'EdgeColor', 'none');
    hold on;
    area(binCenters, smoothWorkers, 'FaceColor', 'Blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    text(0.02, 0.95, letters_bot{idx}, 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');
    legend('Gyne', 'Worker', 'Location', 'northeast');
   

    xlim([0, 1]);
    xlabel('Nutrition (Pre-Donation)', 'FontWeight', 'bold');
    ylabel('Count', 'FontWeight', 'bold');
    grid off; hold off;
end

set(gcf, 'Position', [100, 100, 1200, 700]);

%% FIG 2.15 Larval Specialization by Caste 

Conditions = [4, 8, 9];
condition_labels = {'Wide Normal', 'Tight Normal', 'Bimodal'};
numConditions = length(Conditions);

color_worker = [0.8, 0.3, 0.2];
color_gyne   = [0.2, 0.4, 0.8];
x_base       = 1:numConditions;
x_offset     = 0.22;
violin_width = 0.18;

figure('Position', [100, 100, 1200, 900], 'Color', 'w');
t = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Tile 1: Proportion Donated - Violins
nexttile(1);
hold on;

for condIdx = 1:numConditions
    i = Conditions(condIdx);
    workerProp = Workers_Dim_Condition{i}(:, 22);
    workerProp = workerProp(~isnan(workerProp));
    gyneProp   = Gynes_Dim_Condition{i}(:, 22);
    gyneProp   = gyneProp(~isnan(gyneProp));

    y_eval_w = linspace(min(workerProp), max(workerProp), 200);
    y_eval_g = linspace(min(gyneProp),   max(gyneProp),   200);

    [f_w, ~] = ksdensity(workerProp, y_eval_w);
    f_w = f_w / max(f_w) * violin_width;
    fill([condIdx - x_offset - f_w, fliplr(condIdx - x_offset + f_w)], ...
         [y_eval_w, fliplr(y_eval_w)], color_worker, ...
         'FaceAlpha', 0.4, 'EdgeColor', color_worker, 'LineWidth', 1, ...
         'HandleVisibility', 'off');
    plot([condIdx - x_offset - violin_width, condIdx - x_offset + violin_width], ...
         [median(workerProp), median(workerProp)], ...
         '-', 'Color', color_worker, 'LineWidth', 2.5, 'HandleVisibility', 'off');

    [f_g, ~] = ksdensity(gyneProp, y_eval_g);
    f_g = f_g / max(f_g) * violin_width;
    fill([condIdx + x_offset - f_g, fliplr(condIdx + x_offset + f_g)], ...
         [y_eval_g, fliplr(y_eval_g)], color_gyne, ...
         'FaceAlpha', 0.4, 'EdgeColor', color_gyne, 'LineWidth', 1, ...
         'HandleVisibility', 'off');
    plot([condIdx + x_offset - violin_width, condIdx + x_offset + violin_width], ...
         [median(gyneProp), median(gyneProp)], ...
         '-', 'Color', color_gyne, 'LineWidth', 2.5, 'HandleVisibility', 'off');
end

h(1) = fill(NaN, NaN, color_worker, 'FaceAlpha', 0.4, 'EdgeColor', color_worker);
h(2) = fill(NaN, NaN, color_gyne,   'FaceAlpha', 0.4, 'EdgeColor', color_gyne);
legend(h, {'Worker-destined', 'Gyne-destined'}, 'Location', 'northwest', 'FontSize', 11);

set(gca, 'XTick', x_base, 'XTickLabel', condition_labels, 'FontSize', 11);
xlabel('Distribution Type', 'FontWeight', 'bold');
ylabel('Proportion of Nutrition Donated', 'FontWeight', 'bold');
text(0.02, 0.95, 'a)', 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');
xlim([0.5, numConditions + 0.5]); ylim([0, 1]);
grid off; hold off;

% Tile 2: Proportion Donated - Difference
nexttile(2);
hold on;

meanDiff_prop = zeros(numConditions, 1);

for condIdx = 1:numConditions
    i = Conditions(condIdx);
    meanDiff_prop(condIdx) = median(Workers_Dim_Condition{i}(:, 22), 'omitnan') - ...
                             median(Gynes_Dim_Condition{i}(:, 22),   'omitnan');
end

for condIdx = 1:numConditions
    bar(condIdx, meanDiff_prop(condIdx), 0.5, 'FaceColor', [0.6, 0.4, 0.7], ...
        'EdgeColor', 'none', 'FaceAlpha', 0.85);
end

set(gca, 'XTick', 1:numConditions, 'XTickLabel', condition_labels, 'FontSize', 11);
xlabel('Distribution Type', 'FontWeight', 'bold');
ylabel('Worker − Gyne Median Difference', 'FontWeight', 'bold');
text(0.02, 0.95, 'b)', 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');
ylim([0, 1]);
grid off; hold off;

% Tile 3: Absolute Amount Donated - Violins
nexttile(3);
hold on;

for condIdx = 1:numConditions
    i = Conditions(condIdx);
    workerAbs = Workers_Dim_Condition{i}(:, 21);
    workerAbs = workerAbs(~isnan(workerAbs));
    gyneAbs   = Gynes_Dim_Condition{i}(:, 21);
    gyneAbs   = gyneAbs(~isnan(gyneAbs));

    y_eval_w = linspace(min(workerAbs), max(workerAbs), 200);
    y_eval_g = linspace(min(gyneAbs),   max(gyneAbs),   200);

    [f_w, ~] = ksdensity(workerAbs, y_eval_w);
    f_w = f_w / max(f_w) * violin_width;
    fill([condIdx - x_offset - f_w, fliplr(condIdx - x_offset + f_w)], ...
         [y_eval_w, fliplr(y_eval_w)], color_worker, ...
         'FaceAlpha', 0.4, 'EdgeColor', color_worker, 'LineWidth', 1, ...
         'HandleVisibility', 'off');
    plot([condIdx - x_offset - violin_width, condIdx - x_offset + violin_width], ...
         [median(workerAbs), median(workerAbs)], ...
         '-', 'Color', color_worker, 'LineWidth', 2.5, 'HandleVisibility', 'off');

    [f_g, ~] = ksdensity(gyneAbs, y_eval_g);
    f_g = f_g / max(f_g) * violin_width;
    fill([condIdx + x_offset - f_g, fliplr(condIdx + x_offset + f_g)], ...
         [y_eval_g, fliplr(y_eval_g)], color_gyne, ...
         'FaceAlpha', 0.4, 'EdgeColor', color_gyne, 'LineWidth', 1, ...
         'HandleVisibility', 'off');
    plot([condIdx + x_offset - violin_width, condIdx + x_offset + violin_width], ...
         [median(gyneAbs), median(gyneAbs)], ...
         '-', 'Color', color_gyne, 'LineWidth', 2.5, 'HandleVisibility', 'off');
end

h(1) = fill(NaN, NaN, color_worker, 'FaceAlpha', 0.4, 'EdgeColor', color_worker);
h(2) = fill(NaN, NaN, color_gyne,   'FaceAlpha', 0.4, 'EdgeColor', color_gyne);
legend(h, {'Worker-destined', 'Gyne-destined'}, 'Location', 'northwest', 'FontSize', 11);

set(gca, 'XTick', x_base, 'XTickLabel', condition_labels, 'FontSize', 11);
xlabel('Distribution Type', 'FontWeight', 'bold');
ylabel('Absolute Amount of Nutrition Donated', 'FontWeight', 'bold');
text(0.02, 0.95, 'c)', 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');
xlim([0.5, numConditions + 0.5]); ylim([0, 0.5]);
grid off; hold off;

% Tile 4: Absolute Amount Donated - Difference
nexttile(4);
hold on;

meanDiff_abs = zeros(numConditions, 1);

for condIdx = 1:numConditions
    i = Conditions(condIdx);
    meanDiff_abs(condIdx) = median(Workers_Dim_Condition{i}(:, 21), 'omitnan') - ...
                            median(Gynes_Dim_Condition{i}(:, 21),   'omitnan');
end

for condIdx = 1:numConditions
    bar(condIdx, meanDiff_abs(condIdx), 0.5, 'FaceColor', [0.6, 0.4, 0.7], ...
        'EdgeColor', 'none', 'FaceAlpha', 0.85);
end

set(gca, 'XTick', 1:numConditions, 'XTickLabel', condition_labels, 'FontSize', 11);
xlabel('Distribution Type', 'FontWeight', 'bold');
ylabel('Worker − Gyne Median Difference', 'FontWeight', 'bold');
text(0.02, 0.95, 'd)', 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');
grid off; hold off;

%% Evolutionary Analysis:
% How does allowing conditional response affect the evolution of a larval
% worker caste?

% Move Outputs from HPC to local device:
% scp pu21614@bp1-login01b.acrc.bris.ac.uk:/user/work/pu21614/Larval_Altruism/Final/MATLAB_Larval_Altruism_Evolutionary_Output/MATLAB_Larval_Altruism_Evolutionary_Dim_Output_\*.mat /Users/pu21614/Desktop/Models/Larval_Altruist_Caste/Realistic_Model/For_HPC/Final_Sims/Dim/Dim_Results

%% Annoying Data Stuff
%%% Check Stability - All Files

% Determine all available files
all_files = dir('MATLAB_Larval_Altruism_Evolutionary_Dim_Output_*.mat');
file_numbers = [];
for i = 1:length(all_files)
    tokens = regexp(all_files(i).name, 'Output_(\d+)\.mat', 'tokens');
    if ~isempty(tokens)
        file_numbers(end+1) = str2double(tokens{1}{1});
    end
end
file_numbers = sort(file_numbers);

for i = 1:length(file_numbers)
    n = file_numbers(i);
    filename = sprintf('MATLAB_Larval_Altruism_Evolutionary_Dim_Output_%d.mat', n);
    
    data = load(filename);
    figure('Visible', 'off');
    plot(data.MeanAlleleRecord);
    
    title(sprintf('Mean Allele Record Evolutionary Dim %d', n));
    ylim([-2, 2]);
    xlabel('Time Step');
    ylabel('Mean Allele Value');
    
    fig_name = sprintf('Mean_Allele_Record_Evolutionary_Dim_%d', n);
    %savefig(fig_name);
end

% Convert Adult and Larval Data to a Useable Form

% Adult and Larval Players Evolutionary Dim
for Condition = 1:7
    StartFile = (Condition - 1) * 11 + 1;
    EndFile = Condition * 11;
    
    for Replicate = 1:11
        Fileidx = StartFile + Replicate - 1;
        filename = ['MATLAB_Larval_Altruism_Evolutionary_Dim_Output_', num2str(Fileidx), '.mat'];
        
        if exist(filename, 'file') == 2
            try
                data = load(filename, 'LarvalPlayers', 'AdultPlayers');
                larval_var_name = ['LarvalPlayers_Evolutionary_Dim_', num2str(Fileidx)];
                adult_var_name = ['AdultPlayers_Evolutionary_Dim_', num2str(Fileidx)];
                
                assignin('base', larval_var_name, data.LarvalPlayers);
                assignin('base', adult_var_name, data.AdultPlayers);
                
            catch ME
                fprintf('Warning: Could not load data from %s. Error: %s\n', filename, ME.message);
            end
        else
            fprintf('Warning: File %s does not exist. Skipping...\n', filename);
        end
    end
end

% Larval Players Evolutionary Dim - Combine all replicates
for Condition = 1:7
    LarvalPlayers_Evolutionary_Dim_Condition{Condition} = [];
    LarvalPlayers2D_Evolutionary_Dim_Condition{Condition} = [];
    StartFile = (Condition - 1) * 11 + 1;
    EndFile = Condition * 11;
    
    available_vars = {};
    
    for rep = StartFile:EndFile
        var_name = sprintf('LarvalPlayers_Evolutionary_Dim_%d', rep);
        
        if exist(var_name, 'var')
            available_vars{end+1} = evalin('base', var_name);
        else
            fprintf('Warning: Variable %s does not exist. Skipping...\n', var_name);
        end
    end
    
    if ~isempty(available_vars)
        LarvalPlayers_Evolutionary_Dim_Condition{Condition} = cat(3, available_vars{:});
        
        for Layer = 1:size(LarvalPlayers_Evolutionary_Dim_Condition{Condition}, 3)
            if Layer == 1
                LarvalPlayers2D_Evolutionary_Dim_Condition{Condition} = LarvalPlayers_Evolutionary_Dim_Condition{Condition}(:, :, Layer);
            else
                LarvalPlayers2D_Evolutionary_Dim_Condition{Condition} = cat(1, LarvalPlayers2D_Evolutionary_Dim_Condition{Condition}, LarvalPlayers_Evolutionary_Dim_Condition{Condition}(:, :, Layer));
            end
        end
    else
        fprintf('Warning: No variables found for Condition %d. Arrays will remain empty.\n', Condition);
    end
end

%%% Check Stochasticity - Average Last 5000 Generations (with replicate values)

DimAllConditions_Evolutionary = cell(7, 1);

for Condition = 1:7
    DimConditionMeanGenic_Evolutionary = NaN(11, 4); % Rows = replicates, columns = allele means
    StartFile = (Condition - 1) * 11 + 1;
    EndFile = Condition * 11;
    
    for Replicate = 1:11
        Fileidx = StartFile + Replicate - 1;
        filename = sprintf('MATLAB_Larval_Altruism_Evolutionary_Dim_Output_%d.mat', Fileidx);
        
        if exist(filename, 'file') == 2
            try
                data = load(filename, 'MeanAlleleRecord');
                
                % Mean over last 5000 generations (or all if fewer)
                nGenerations = size(data.MeanAlleleRecord, 1);
                if nGenerations >= 5000
                    last5000 = data.MeanAlleleRecord(end-4999:end, :);
                else
                    last5000 = data.MeanAlleleRecord;
                    fprintf('Warning: File %d has only %d generations, using all.\n', Fileidx, nGenerations);
                end
                
                DimConditionMeanGenic_Evolutionary(Replicate, :) = mean(last5000, 1, 'omitnan');
                
            catch ME
                fprintf('Warning: Could not load data from %s. Error: %s\n', filename, ME.message);
            end
        else
            fprintf('Warning: File %s does not exist. Skipping...\n', filename);
        end
    end
    
    DimAllConditions_Evolutionary{Condition} = DimConditionMeanGenic_Evolutionary;
end

% Summary Statistics - Average across 11 replicates

SummaryDim_Evolutionary = NaN(7, 8);  % 1–4 mean; 5–8 variance

for i = 1:7
    SummaryDim_Evolutionary(i, 1:4) = mean(DimAllConditions_Evolutionary{i}, 1, 'omitnan');
    SummaryDim_Evolutionary(i, 5:8) = var(DimAllConditions_Evolutionary{i}, 1, 'omitnan');
end

% Add BetaL values (condition parameter)
BetaL = [0.2; 0.3; 0.4; 0.5; 0.6; 0.7; 0.8];
SummaryDim_Evolutionary = horzcat(SummaryDim_Evolutionary, BetaL);

% Combine replicate data and mean for plotting
% Each row = one replicate result, plus a mean row per condition

SummaryDimFull_Evolutionary = [];

for i = 1:7
    condMatrix = DimAllConditions_Evolutionary{i}; % 11×4 (replicates)
    meanRow = mean(condMatrix, 1, 'omitnan'); % 1×4 (mean)
    condID = repmat(i, size(condMatrix, 1), 1);
    meanID = i; 
    
    % Add BetaL value for each replicate and mean
    beta = BetaL(i) * ones(size(condMatrix, 1), 1);
    betaMean = BetaL(i);
    
    % Stack replicate rows
    SummaryDimFull_Evolutionary = [SummaryDimFull_Evolutionary; [condID, beta, condMatrix]];
    
    % Add one "mean" row with a special marker (e.g., Condition ID + 0.5)
    SummaryDimFull_Evolutionary = [SummaryDimFull_Evolutionary; [meanID + 0.5, betaMean, meanRow]];
end

% Explanation of SummaryDimFull_Evolutionary:
% Columns:
% 1 = Condition ID (mean rows are Condition+0.5)
% 2 = BetaL
% 3–6 = MeanAlleleRecord values (4 columns per replicate or mean)



%%% Make Nutritional Data Available - Nests Over 50.
% Limit the nutritional data to nests over 50 to avoid any distortion in
% nutrition which is not due to the distribution (e.g. small nests have few
% larvae and few workers).

% Process each condition (7 conditions total)
for cond = 1:7
    LP_combined = [];
    AP_combined = [];
    GP_combined = [];
    FG_combined = [];
    
    % Load and combine all 11 replicates for this condition
    for rep = (cond-1)*11 + (1:11)
        filename = sprintf('MATLAB_Larval_Altruism_Evolutionary_Dim_Output_%d.mat', rep);
        
        if exist(filename, 'file') == 2
            try
                data = load(filename);
                
                % Stack layers properly for 3D matrices
                for layer = 1:size(data.LarvalPlayers, 3)
                    LP_combined = [LP_combined; data.LarvalPlayers(:,:,layer)];
                end
                
                for layer = 1:size(data.AdultPlayers, 3)
                    tempAdults = data.AdultPlayers(:,:,layer);
                    
                    % Only include this layer if the first row's nest age > 50
                    % and exclude row 1 when adding to combined data
                    if tempAdults(1,19) > 50
                        AP_combined = [AP_combined; tempAdults(2:end, :)];
                    end
                end
                
                GP_combined = [GP_combined; data.GynePool];
                FG_combined = [FG_combined; data.FoundingGynes];
                
            catch ME
                fprintf('Warning: Could not process file %s. Error: %s\n', filename, ME.message);
            end
        else
            fprintf('Warning: File %s does not exist. Skipping...\n', filename);
        end
    end
    
    % Store results
    LarvalPlayers2D_Evolutionary_Dim_Condition{cond} = LP_combined;
    AdultPlayers2D_Evolutionary_Dim_Condition{cond} = AP_combined;
    GynePool_Evolutionary_Dim_Condition{cond} = GP_combined;
    FoundingGynes_Evolutionary_Dim_Condition{cond} = FG_combined;
end

% Adult matrix should contain all the necessary information for larvae
% (pre-donation nutrition, post-donation nutrition, proportion and absolute
% value of food donated).

%%% Adult Nutritional Data - Dividing Gynes and Workers.

for cond = 1:7
    % Get the adult players for this condition
    adults = AdultPlayers2D_Evolutionary_Dim_Condition{cond};
    
    % Split based on column 15 (0 = gyne, 1 = worker)
    gynes = adults(adults(:, 15) == 0, :);
    workers = adults(adults(:, 15) == 1, :);
    
    % Store results
    Gynes_Evolutionary_Dim_Condition{cond} = gynes;
    Workers_Evolutionary_Dim_Condition{cond} = workers;
end

%% FIG 2.16 Conditional Larval Altruism Does Not Increase the Production of Workers

beta_values   = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8];
numConditions = 7;
n_repeats     = 11;

x       = linspace(0, 1);
condIdx = 4;
color_beh = [0.2, 0.7, 0.3];
color_evo = [0.6, 0.2, 0.8];
letters   = {'a)', 'b)', 'c)', 'd)', 'e)', 'f)', 'g)', 'h)', 'i)'};

% --- Load worker data for all conditions ---
workersPerNest_Beh_All = cell(numConditions, 1);
workersPerNest_Evo_All = cell(numConditions, 1);

for cIdx = 1:numConditions
    beh_data = [];
    evo_data = [];
    for repIdx = 1:n_repeats
        simID = (cIdx - 1) * n_repeats + repIdx;

        filename = sprintf('MATLAB_Larval_Altruism_Behavioural_Dim_Output_%d.mat', simID);
        if exist(filename, 'file')
            load(filename, 'AdultPlayers');
            for nestIdx = 1:size(AdultPlayers, 3)
                if ~isnan(AdultPlayers(1, 1, nestIdx)) && AdultPlayers(1, 19, nestIdx) > 50
                    beh_data = [beh_data; sum(AdultPlayers(:, 15, nestIdx) == 1, 'omitnan')];
                end
            end
        end

        filename = sprintf('MATLAB_Larval_Altruism_Evolutionary_Dim_Output_%d.mat', simID);
        if exist(filename, 'file')
            load(filename, 'AdultPlayers');
            for nestIdx = 1:size(AdultPlayers, 3)
                if ~isnan(AdultPlayers(1, 1, nestIdx)) && AdultPlayers(1, 19, nestIdx) > 50
                    evo_data = [evo_data; sum(AdultPlayers(:, 15, nestIdx) == 1, 'omitnan')];
                end
            end
        end
    end
    workersPerNest_Beh_All{cIdx} = beh_data;
    workersPerNest_Evo_All{cIdx} = evo_data;
end

% --- Figure: 5 rows x 2 cols, bottom row spans full width ---
figure('Color', 'w', 'Position', [100, 100, 1000, 1400]);
t = tiledlayout(5, 2, 'TileSpacing', 'tight', 'Padding', 'compact');

% --- Tile 1: Behavioural Larval Reaction Norm ---
nexttile(1);
hold on;
repLines = zeros(11, length(x));
for r = 1:11
    intercept = DimAllConditions{condIdx}(r, 3);
    slope     = DimAllConditions{condIdx}(r, 4);
    repLines(r, :) = intercept + slope * (x - 0.5);
end
upperBound = min(max(repLines, [], 1), 1);
lowerBound = max(min(repLines, [], 1), 0);
fill([x, fliplr(x)], [upperBound, fliplr(lowerBound)], ...
    color_beh, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
meanIntercept = mean(DimAllConditions{condIdx}(:, 3), 'omitnan');
meanSlope     = mean(DimAllConditions{condIdx}(:, 4), 'omitnan');
LarvalMean = max(min(meanIntercept + meanSlope * (x - 0.5), 1), 0);
plot(x, LarvalMean, '-', 'Color', color_beh, 'LineWidth', 2.5);
xlim([0, 1]); ylim([0, 1]);
xlabel('Nutrition (Pre-Donation)', 'FontWeight', 'bold');
ylabel('Larval Altruism', 'FontWeight', 'bold');
text(0.02, 0.95, letters{1}, 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
grid off; hold off;

% --- Tile 2: Evolutionary Larval Reaction Norm ---
nexttile(2);
hold on;
repLines = zeros(11, length(x));
for r = 1:11
    intercept = DimAllConditions_Evolutionary{condIdx}(r, 3);
    slope     = DimAllConditions_Evolutionary{condIdx}(r, 4);
    repLines(r, :) = intercept + slope * (x - 0.5);
end
upperBound = min(max(repLines, [], 1), 1);
lowerBound = max(min(repLines, [], 1), 0);
fill([x, fliplr(x)], [upperBound, fliplr(lowerBound)], ...
    color_evo, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
meanIntercept = mean(DimAllConditions_Evolutionary{condIdx}(:, 3), 'omitnan');
meanSlope     = mean(DimAllConditions_Evolutionary{condIdx}(:, 4), 'omitnan');
LarvalMean = max(min(meanIntercept + meanSlope * (x - 0.5), 1), 0);
plot(x, LarvalMean, '-', 'Color', color_evo, 'LineWidth', 2.5);
xlim([0, 1]); ylim([0, 1]);
xlabel('Nutrition (Pre-Donation)', 'FontWeight', 'bold');
ylabel('Larval Altruism', 'FontWeight', 'bold');
text(0.02, 0.95, letters{2}, 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
grid off; hold off;

% --- Tile 3: Behavioural Pre-Donation Distribution ---
nexttile(3);
GynesConditionPreDonation   = Gynes_Dim_Condition{condIdx}(:, 23);
WorkersConditionPreDonation = Workers_Dim_Condition{condIdx}(:, 23);
allData    = [GynesConditionPreDonation; WorkersConditionPreDonation];
binEdges   = linspace(min(allData), max(allData), 50);
binCenters = (binEdges(1:end-1) + binEdges(2:end)) / 2;
smoothGynes   = smoothdata(histcounts(GynesConditionPreDonation,   binEdges), 'gaussian', 7);
smoothWorkers = smoothdata(histcounts(WorkersConditionPreDonation, binEdges), 'gaussian', 7);
area(binCenters, smoothGynes,   'FaceColor', 'Red',  'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
area(binCenters, smoothWorkers, 'FaceColor', 'Blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
legend('Gyne', 'Worker', 'Location', 'best');
xlabel('Nutrition (Pre-Donation)', 'FontWeight', 'bold');
ylabel('Count', 'FontWeight', 'bold');
text(0.02, 0.95, letters{3}, 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
grid off; hold off;

% --- Tile 4: Evolutionary Pre-Donation Distribution ---
nexttile(4);
GynesConditionPreDonation   = Gynes_Evolutionary_Dim_Condition{condIdx}(:, 23);
WorkersConditionPreDonation = Workers_Evolutionary_Dim_Condition{condIdx}(:, 23);
allData    = [GynesConditionPreDonation; WorkersConditionPreDonation];
binEdges   = linspace(min(allData), max(allData), 50);
binCenters = (binEdges(1:end-1) + binEdges(2:end)) / 2;
smoothGynes   = smoothdata(histcounts(GynesConditionPreDonation,   binEdges), 'gaussian', 7);
smoothWorkers = smoothdata(histcounts(WorkersConditionPreDonation, binEdges), 'gaussian', 7);
area(binCenters, smoothGynes,   'FaceColor', 'Red',  'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
area(binCenters, smoothWorkers, 'FaceColor', 'Blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
xlabel('Nutrition (Pre-Donation)', 'FontWeight', 'bold');
ylabel('Count', 'FontWeight', 'bold');
text(0.02, 0.95, letters{4}, 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
grid off; hold off;

% --- Tile 5: Behavioural Adult Reaction Norm ---
nexttile(5);
hold on;
repLines = zeros(11, length(x));
for r = 1:11
    intercept = DimAllConditions{condIdx}(r, 1);
    slope     = DimAllConditions{condIdx}(r, 2);
    repLines(r, :) = intercept + slope * (x - 0.5);
end
upperBound = min(max(repLines, [], 1), 1);
lowerBound = max(min(repLines, [], 1), 0);
fill([x, fliplr(x)], [upperBound, fliplr(lowerBound)], ...
    color_beh, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
meanIntercept = mean(DimAllConditions{condIdx}(:, 1), 'omitnan');
meanSlope     = mean(DimAllConditions{condIdx}(:, 2), 'omitnan');
AdultMean = max(min(meanIntercept + meanSlope * (x - 0.5), 1), 0);
plot(x, AdultMean, '-', 'Color', color_beh, 'LineWidth', 2.5);
xlim([0, 1]); ylim([0, 1]);
xlabel('Nutrition (Post-Donation)', 'FontWeight', 'bold');
ylabel('Adult Altruism', 'FontWeight', 'bold');
text(0.02, 0.95, letters{5}, 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
grid off; hold off;

% --- Tile 6: Evolutionary Adult Reaction Norm ---
nexttile(6);
hold on;
repLines = zeros(11, length(x));
for r = 1:11
    intercept = DimAllConditions_Evolutionary{condIdx}(r, 1);
    slope     = DimAllConditions_Evolutionary{condIdx}(r, 2);
    repLines(r, :) = intercept + slope * (x - 0.5);
end
upperBound = min(max(repLines, [], 1), 1);
lowerBound = max(min(repLines, [], 1), 0);
fill([x, fliplr(x)], [upperBound, fliplr(lowerBound)], ...
    color_evo, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
meanIntercept = mean(DimAllConditions_Evolutionary{condIdx}(:, 1), 'omitnan');
meanSlope     = mean(DimAllConditions_Evolutionary{condIdx}(:, 2), 'omitnan');
AdultMean = max(min(meanIntercept + meanSlope * (x - 0.5), 1), 0);
plot(x, AdultMean, '-', 'Color', color_evo, 'LineWidth', 2.5);
xlim([0, 1]); ylim([0, 1]);
xlabel('Nutrition (Post-Donation)', 'FontWeight', 'bold');
ylabel('Adult Altruism', 'FontWeight', 'bold');
text(0.02, 0.95, letters{6}, 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
grid off; hold off;

% --- Tile 7: Behavioural Emergence Distribution ---
nexttile(7);
GynesConditionEmergence   = Gynes_Dim_Condition{condIdx}(:, 14);
WorkersConditionEmergence = Workers_Dim_Condition{condIdx}(:, 14);
allData    = [GynesConditionEmergence; WorkersConditionEmergence];
binEdges   = linspace(min(allData), max(allData), 50);
binCenters = (binEdges(1:end-1) + binEdges(2:end)) / 2;
smoothGynes   = smoothdata(histcounts(GynesConditionEmergence,   binEdges), 'gaussian', 7);
smoothWorkers = smoothdata(histcounts(WorkersConditionEmergence, binEdges), 'gaussian', 7);
area(binCenters, smoothGynes,   'FaceColor', 'Red',  'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
area(binCenters, smoothWorkers, 'FaceColor', 'Blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
xlabel('Nutrition (Post-Donation)', 'FontWeight', 'bold');
ylabel('Count', 'FontWeight', 'bold');
text(0.02, 0.95, letters{7}, 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
grid off; hold off;

% --- Tile 8: Evolutionary Emergence Distribution ---
nexttile(8);
GynesConditionEmergence   = Gynes_Evolutionary_Dim_Condition{condIdx}(:, 14);
WorkersConditionEmergence = Workers_Evolutionary_Dim_Condition{condIdx}(:, 14);
allData    = [GynesConditionEmergence; WorkersConditionEmergence];
binEdges   = linspace(min(allData), max(allData), 50);
binCenters = (binEdges(1:end-1) + binEdges(2:end)) / 2;
smoothGynes   = smoothdata(histcounts(GynesConditionEmergence,   binEdges), 'gaussian', 7);
smoothWorkers = smoothdata(histcounts(WorkersConditionEmergence, binEdges), 'gaussian', 7);
area(binCenters, smoothGynes,   'FaceColor', 'Red',  'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
area(binCenters, smoothWorkers, 'FaceColor', 'Blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
xlabel('Nutrition (Post-Donation)', 'FontWeight', 'bold');
ylabel('Count', 'FontWeight', 'bold');
text(0.02, 0.95, letters{8}, 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
grid off; hold off;

% --- Tile 9: Worker Production Violin - spans full bottom row ---
nexttile(9, [1 2]);
hold on;

x_spacing    = 3;
violin_width = 0.25;

for cIdx = 1:numConditions
    beh_data = workersPerNest_Beh_All{cIdx};
    evo_data = workersPerNest_Evo_All{cIdx};
    x_centre = (cIdx - 1) * x_spacing;

    y_min  = min([beh_data; evo_data]);
    y_max  = max([beh_data; evo_data]);
    y_eval = linspace(y_min, y_max, 200);

    [f_beh, ~] = ksdensity(beh_data, y_eval);
    f_beh = f_beh / max(f_beh) * violin_width;
    fill([x_centre - 0.5 - f_beh, fliplr(x_centre - 0.5 + f_beh)], ...
         [y_eval, fliplr(y_eval)], ...
         color_beh, 'FaceAlpha', 0.4, 'EdgeColor', color_beh, 'LineWidth', 1, ...
         'HandleVisibility', 'off');
    plot([x_centre - 0.5 - violin_width, x_centre - 0.5 + violin_width], ...
         [median(beh_data), median(beh_data)], ...
         '-', 'Color', color_beh, 'LineWidth', 2.5, 'HandleVisibility', 'off');

    [f_evo, ~] = ksdensity(evo_data, y_eval);
    f_evo = f_evo / max(f_evo) * violin_width;
    fill([x_centre + 0.5 - f_evo, fliplr(x_centre + 0.5 + f_evo)], ...
         [y_eval, fliplr(y_eval)], ...
         color_evo, 'FaceAlpha', 0.4, 'EdgeColor', color_evo, 'LineWidth', 1, ...
         'HandleVisibility', 'off');
    plot([x_centre + 0.5 - violin_width, x_centre + 0.5 + violin_width], ...
         [median(evo_data), median(evo_data)], ...
         '-', 'Color', color_evo, 'LineWidth', 2.5, 'HandleVisibility', 'off');
end

h(1) = fill(NaN, NaN, color_beh, 'FaceAlpha', 0.4, 'EdgeColor', color_beh);
h(2) = fill(NaN, NaN, color_evo, 'FaceAlpha', 0.4, 'EdgeColor', color_evo);
legend(h, {'Conditional', 'Non-Conditional'}, 'Location', 'northwest', 'FontSize', 11);

set(gca, 'XTick', (0:numConditions-1) * x_spacing, ...
    'XTickLabel', arrayfun(@(b) sprintf('%.1f', b), beta_values, 'UniformOutput', false), ...
    'FontSize', 11);
xlabel('\beta_l value',                'FontSize', 12, 'FontWeight', 'bold');
ylabel('Number of Workers per Nest', 'FontSize', 12, 'FontWeight', 'bold');
text(0.02, 0.95, letters{9}, 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
xlim([-1, (numConditions - 1) * x_spacing + 1]);
ylim([0, 30]);
grid off; hold off;

set(gcf, 'Position', [100, 100, 1000, 1400]);

%% FIG 2.17 Unconditional Larval Altruism is Substantially Affected by Life Stage Weighting


x = linspace(0, 1);
beta_values = [0.2, 0.3, 0.4];
Conditions  = [1, 2, 3];
colors      = lines(length(Conditions));

figure;

% --- Tile 1: Larval Reaction Norms ---
nexttile(1);
hold on;

for idx = 1:length(Conditions)
    i = Conditions(idx);

    repLines = zeros(11, length(x));
    for r = 1:11
        intercept = DimAllConditions_Evolutionary{i}(r, 3);
        slope     = DimAllConditions_Evolutionary{i}(r, 4);
        repLines(r, :) = intercept + slope * (x - 0.5);
    end

    upperBound = min(max(repLines, [], 1), 1);
    lowerBound = max(min(repLines, [], 1), 0);
    fill([x, fliplr(x)], [upperBound, fliplr(lowerBound)], ...
        colors(idx,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');

    meanIntercept = mean(DimAllConditions_Evolutionary{i}(:, 3), 'omitnan');
    meanSlope     = mean(DimAllConditions_Evolutionary{i}(:, 4), 'omitnan');
    LarvalMean = max(min(meanIntercept + meanSlope * (x - 0.5), 1), 0);
    plot(x, LarvalMean, '-', 'Color', colors(idx,:), 'LineWidth', 2.5, ...
        'DisplayName', sprintf('β_l = %.1f', beta_values(idx)));
end

xlim([0, 1]); ylim([0, 1]);
xlabel('Nutrition (Pre-Donation)', 'FontWeight', 'bold');
ylabel('Larval Altruism', 'FontWeight', 'bold');
legend('Location', 'northeast', 'FontSize', 10);
grid off; hold off;

set(gcf, 'Position', [100, 100, 900, 450]);

%% FIG 2.18 Total Saliva Donated

condIdx   = 4;
n_repeats = 11;

% --- Compute total saliva donated per nest: Behavioural ---
totalSumPerNest_Beh = [];
for repIdx = 1:n_repeats
    simID    = (condIdx - 1) * n_repeats + repIdx;
    filename = sprintf('MATLAB_Larval_Altruism_Behavioural_Dim_Output_%d.mat', simID);
    if exist(filename, 'file')
        load(filename, 'AdultPlayers');
        for nestIdx = 1:size(AdultPlayers, 3)
            if ~isnan(AdultPlayers(1, 1, nestIdx)) && AdultPlayers(1, 19, nestIdx) > 50
                totalThisNest = AdultPlayers(:, 21, nestIdx);
                totalThisNest = totalThisNest(~isnan(totalThisNest));
                totalSumPerNest_Beh = [totalSumPerNest_Beh; sum(totalThisNest, 'omitnan')];
            end
        end
    end
end

% --- Compute total saliva donated per nest: Evolutionary ---
totalSumPerNest_Evo = [];
for repIdx = 1:n_repeats
    simID    = (condIdx - 1) * n_repeats + repIdx;
    filename = sprintf('MATLAB_Larval_Altruism_Evolutionary_Dim_Output_%d.mat', simID);
    if exist(filename, 'file')
        load(filename, 'AdultPlayers');
        for nestIdx = 1:size(AdultPlayers, 3)
            if ~isnan(AdultPlayers(1, 1, nestIdx)) && AdultPlayers(1, 19, nestIdx) > 50
                totalThisNest = AdultPlayers(:, 21, nestIdx);
                totalThisNest = totalThisNest(~isnan(totalThisNest));
                totalSumPerNest_Evo = [totalSumPerNest_Evo; sum(totalThisNest, 'omitnan')];
            end
        end
    end
end

% --- Violin Plot ---
color_beh = [0.2, 0.7, 0.3];
color_evo = [0.6, 0.2, 0.8];
violin_width = 0.25;

y_min_beh  = min(totalSumPerNest_Beh);
y_max_beh  = max(totalSumPerNest_Beh);
y_eval_beh = linspace(y_min_beh, y_max_beh, 200);

y_min_evo  = min(totalSumPerNest_Evo);
y_max_evo  = max(totalSumPerNest_Evo);
y_eval_evo = linspace(y_min_evo, y_max_evo, 200);

figure('Position', [100, 100, 600, 500], 'Color', 'w');
hold on;

% Behavioural violin
[f_beh, ~] = ksdensity(totalSumPerNest_Beh, y_eval_beh);
f_beh = f_beh / max(f_beh) * violin_width;
fill([1 - f_beh, fliplr(1 + f_beh)], [y_eval_beh, fliplr(y_eval_beh)], ...
    color_beh, 'FaceAlpha', 0.4, 'EdgeColor', color_beh, 'LineWidth', 1, ...
    'HandleVisibility', 'off');
plot([1 - violin_width, 1 + violin_width], ...
    [median(totalSumPerNest_Beh), median(totalSumPerNest_Beh)], ...
    '-', 'Color', color_beh, 'LineWidth', 2.5, 'HandleVisibility', 'off');

% Evolutionary violin
[f_evo, ~] = ksdensity(totalSumPerNest_Evo, y_eval_evo);
f_evo = f_evo / max(f_evo) * violin_width;
fill([2 - f_evo, fliplr(2 + f_evo)], [y_eval_evo, fliplr(y_eval_evo)], ...
    color_evo, 'FaceAlpha', 0.4, 'EdgeColor', color_evo, 'LineWidth', 1, ...
    'HandleVisibility', 'off');
plot([2 - violin_width, 2 + violin_width], ...
    [median(totalSumPerNest_Evo), median(totalSumPerNest_Evo)], ...
    '-', 'Color', color_evo, 'LineWidth', 2.5, 'HandleVisibility', 'off');

set(gca, 'XTick', [1, 2], 'XTickLabel', {'Conditional', 'Non-Conditional'});
ylabel('Total Larval Donation per Nest','FontWeight', 'bold');
xlabel('Larval Altruism Conditionality','FontWeight', 'bold');
xlim([0.5, 2.5]);
ylim([min(y_min_beh, y_min_evo) - 0.1, max(y_max_beh, y_max_evo) + 0.1]);
grid off;
hold off;

%% Plot of foraging function

h            = 0.1;
a            = 10;
MaxLarvaeAge = 5;
WorkerNumber = 0:0.5:20;

CurrentNestFood = a * (1 - exp(-h * WorkerNumber)) / MaxLarvaeAge;

figure;
plot(WorkerNumber, CurrentNestFood, 'LineWidth', 2, 'Color', [0 0 0]);

xlabel('Worker Number',               'FontSize', 12, 'FontWeight', 'bold');
ylabel('Current Nest Food',           'FontSize', 12, 'FontWeight', 'bold');
grid off; hold off;
