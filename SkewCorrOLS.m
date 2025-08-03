%% Readme
% We correlate doubling time and genome size of 206 bacteria, with data
% provided by Rocha et al. 2010
% We also correlate doubling time with the structure of genome that
% is the maximum RY-disparity. whcih is extracted from the sequence data by
% analyzing the cumulative skew plot of the sequence and finding the
% segment of full genome that have maximal R-richness over Y or vice versa.
% the richness is then termed maximum Disparity
% contact: partha.d4e3@gmail.com



inputTableFile = 'DoubleTimeDisparityMax.xlsx';
tbl = readtable(inputTableFile);

% Extract variables
ReportedDoubleTime = tbl.doubletime_h;
SequenceLength = tbl.Sequence_length;
DisparityMax = tbl.DisparityMax;

% Remove rows with NaN or empty values
validIdx = ~isnan(ReportedDoubleTime) & ~isnan(SequenceLength) & ~isnan(DisparityMax);
ReportedDoubleTime = ReportedDoubleTime(validIdx);
SequenceLength = SequenceLength(validIdx);
DisparityMax = DisparityMax(validIdx);

% Sample size
n = numel(ReportedDoubleTime);

% Take log10
logReportedDoubleTime = log10(ReportedDoubleTime);
logGenomeSize = log10(SequenceLength);
logGenomeSizeNorm = log10(SequenceLength ./ DisparityMax);

% Function for scientific notation with 1 significant digit
formatSci = @(val) sprintf('%.0e', val);

% Color from MyColor function
bubbleColor = MyColor(1);

%% --- Plot 1: Reported vs Genome size ---
figure('Color', 'w'); hold on;

scatter(logGenomeSize, logReportedDoubleTime, ...
    45, bubbleColor(:)', 'filled', 'MarkerEdgeColor', 'none');

% Linear fit
p1 = polyfit(logGenomeSize, logReportedDoubleTime, 1);
xFit1 = linspace(min(logGenomeSize), max(logGenomeSize), 100);
yFit1 = polyval(p1, xFit1);
plot(xFit1, yFit1, 'Color', [0.5 0.5 0.5], 'LineWidth', 2);

% Pearson correlation and R²
[r_pearson1, p_pearson1] = corr(logGenomeSize, logReportedDoubleTime, 'Type', 'Pearson');
R2_1 = r_pearson1^2;

txt1 = sprintf('n = %d\nR^2 = %.3f\np = %s', ...
               n, R2_1, formatSci(p_pearson1));
annotation('textbox', [0.65, 0.75, 0.2, 0.1], ...
           'String', txt1, 'FitBoxToText', 'on', ...
           'FontName', 'Courier', ...
           'FontSize', 12, ...
           'EdgeColor', 'none', ...
           'BackgroundColor', 'none', ...
           'Color', [0 0 0]);

xlabel('log_{10}(Genome Size)', 'FontName', 'Times New Roman', 'FontSize', 16);
ylabel('log_{10}(Reported Doubling Time (h))', 'FontName', 'Times New Roman', 'FontSize', 16);

grid on; box on;
set(gca, 'FontName', 'Times New Roman', 'FontSize', 12, 'LineWidth', 0.8);
hold off;

%% --- Plot 2: Reported vs Genome size / Max disparity ---
figure('Color', 'w'); hold on;

scatter(logGenomeSizeNorm, logReportedDoubleTime, ...
    45, bubbleColor(:)', 'filled', 'MarkerEdgeColor', 'none');

% Linear fit
p2 = polyfit(logGenomeSizeNorm, logReportedDoubleTime, 1);
xFit2 = linspace(min(logGenomeSizeNorm), max(logGenomeSizeNorm), 100);
yFit2 = polyval(p2, xFit2);
plot(xFit2, yFit2, 'Color', [0.5 0.5 0.5], 'LineWidth', 2);

% Pearson correlation and R²
[r_pearson2, p_pearson2] = corr(logGenomeSizeNorm, logReportedDoubleTime, 'Type', 'Pearson');
R2_2 = r_pearson2^2;

txt2 = sprintf('n = %d\nR^2 = %.3f\np = %s', ...
               n, R2_2, formatSci(p_pearson2));
annotation('textbox', [0.65, 0.75, 0.2, 0.1], ...
           'String', txt2, 'FitBoxToText', 'on', ...
           'FontName', 'Courier', ...
           'FontSize', 12, ...
           'EdgeColor', 'none', ...
           'BackgroundColor', 'none', ...
           'Color', [0 0 0]);

xlabel('log_{10}(Genome Size / Max Disparity)', 'FontName', 'Times New Roman', 'FontSize', 16);
ylabel('log_{10}(Reported Doubling Time (h))', 'FontName', 'Times New Roman', 'FontSize', 16);

grid on; box on;
set(gca, 'FontName', 'Times New Roman', 'FontSize', 12, 'LineWidth', 0.8);
hold off;


% contact: partha.d4e3@gmail.com