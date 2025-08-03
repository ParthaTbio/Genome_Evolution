%% Readme
% This code runs the PGLS regression on the data of Genome size and S-phase
% time

% Status: Result obtained

% Result: positive correlation
% parallelizaiton across thousands of replichores




%% Inputs
analysisType = 'SphaseTime_h'; % analysisType: 'SphaseTime_h' or 'CellCycleTime'

% File paths
DatafilePath = 'CellCycleTime2.xlsx';
treePath = 'TreeCellCycle.nwk';

% Extract Data
[UniqueTaxonomy, AvgDnaContent_Gbp, AvgTimeData] = ExtractGenomeData(analysisType, DatafilePath);

% Run PGLS
[X, Y, treeIndices, tree, filteredTaxonomy, slope, intercept, R2] = runPGLS_CellCycle(UniqueTaxonomy, AvgDnaContent_Gbp, AvgTimeData, treePath);

[slopeO, interceptO, R2O] = runOLS_CellCycle(UniqueTaxonomy, AvgDnaContent_Gbp, AvgTimeData);

% Plot results
plotPGLSResult(UniqueTaxonomy, AvgDnaContent_Gbp, AvgTimeData, filteredTaxonomy, X, Y, slope, intercept, R2, slopeO, interceptO, R2O)


%% Extract Data
function [UniqueTaxonomy, AvgDnaContent_Gbp, AvgTimeData] = ExtractGenomeData(analysisType, DatafilePath)
    % analysisType: 'SphaseTime_h' or 'CellCycleTime'

    % Read the Excel file
    tbl = readtable(DatafilePath);

    % Check valid analysis type
    if ~ismember(analysisType, {'SphaseTime_h', 'CellCycleTime'})
        error('Invalid analysisType. Choose either "SphaseTime_h" or "CellCycleTime".');
    end

    % Extract and convert columns
    Taxonomy = string(tbl.Taxonomy); % ensure string array for names
    DnaContent_Mbp = str2double(string(tbl.DnaContent_Gbp))*1e3; % convert to numeric
    SphaseTime_h = str2double(string(tbl.SphaseTime_h)); % convert to numeric
    CellCycleTime = str2double(string(tbl.CellCycleTime)); % convert to numeric

    % Select appropriate column
    if strcmp(analysisType, 'SphaseTime_h')
        TimeData = SphaseTime_h;
    else
        TimeData = CellCycleTime;
    end

    % Find valid rows where both DnaContent_Gbp and selected TimeData are numeric and not NaN
    validRows = ~isnan(DnaContent_Mbp) & ~isnan(TimeData);

    % Filter data
    Taxonomy = Taxonomy(validRows);
    DnaContent_Mbp = DnaContent_Mbp(validRows);
    TimeData = TimeData(validRows);

    % Group by unique taxonomy and average values
    [UniqueTaxonomy, ~, idxGroup] = unique(Taxonomy);
    AvgDnaContent_Gbp = accumarray(idxGroup, DnaContent_Mbp, [], @mean);
    AvgTimeData = accumarray(idxGroup, TimeData, [], @mean);
end


%%
function [X, Y, treeIndices, tree, filteredTaxonomy, slope, intercept, R2] = runPGLS_CellCycle(Taxonomy, DnaContent_Mbp, TimeData, treePath)
    % Inputs:
    %   Taxonomy   - string array of species names
    %   DnaContent_Gbp - numeric array of DNA content
    %   TimeData   - numeric array of S-phase or Cell-cycle time
    
    % Load tree
    tree = phytreeread(treePath);
    treeSpecies = get(tree, 'LeafNames');  % cell array of species names
    
    % Convert Taxonomy to underscore format to match tree names
    speciesData = strrep(Taxonomy, ' ', '_');
    
    % Find species that exist in the tree
    [inTree, locInTree] = ismember(speciesData, treeSpecies);
    
    % Filter matched species
    matchedDnaContent_Gbp = DnaContent_Mbp(inTree);
    matchedTimeData = TimeData(inTree);
    matchedTaxonomy = speciesData(inTree);
    matchedTreeIndices = locInTree(inTree);
    
    % Sort data according to tree species order
    [sortedTreeIndices, sortOrder] = sort(matchedTreeIndices);
    
    % Log-transform both variables
    X = log10(matchedDnaContent_Gbp(sortOrder));
    Y = log10(matchedTimeData(sortOrder));
    
    filteredTaxonomy = matchedTaxonomy(sortOrder);
    treeIndices = sortedTreeIndices;
    
    % Construct covariance matrix
    V = ConstructCovarianceMat(tree, treeIndices);
    
    % GLS regression
    n = length(X);
    Xmat = [ones(n,1), X];
    Vinv = inv(V);
    beta = (Xmat' * Vinv * Xmat) \ (Xmat' * Vinv * Y);
    
    intercept = beta(1);
    slope = beta(2);
    
    % R² calculation
    Y_fit = Xmat * beta;
    residuals = Y - Y_fit;
    SS_res = residuals' * Vinv * residuals;
    SS_tot = (Y - mean(Y))' * Vinv * (Y - mean(Y));
    R2 = 1 - SS_res / SS_tot;
end


%%
function [slopeO, interceptO, R2O] = runOLS_CellCycle(~, DnaContent_Mbp, TimeData)
    % Inputs:
    %   Taxonomy   - string array of species names
    %   DnaContent_Gbp - numeric array of DNA content
    %   TimeData   - numeric array of S-phase or Cell-cycle time
    
    % Log-transform both variables
    X = log10(DnaContent_Mbp);
    Y = log10(TimeData);
    
   

    % OLS regression
    n = length(X);
    Xmat = [ones(n,1), X];
    beta = (Xmat' * Xmat) \ (Xmat' * Y);
    
    interceptO = beta(1);
    slopeO = beta(2);
    
    % R² calculation
    Y_fit = Xmat * beta;
    residualsO = Y - Y_fit;
    SS_resO = residualsO' * residualsO;
    SS_totO = (Y - mean(Y))' *(Y - mean(Y));
    R2O = 1 - SS_resO / SS_totO;
end



%% PGLS Plot
function plotPGLSResult(Taxonomy, DnaContent_Mbp, TimeData, filteredTaxonomy, X, Y, slope, intercept, R2, slopeO, interceptO, R2O)

    figure('Color', 'w'); hold on;

    % Custom color
    bubbleColor = MyColor(1);
    olsColor = [0.5 0.5 0.5];

    % Data processing
    speciesData = strrep(Taxonomy, ' ', '_');
    included = ismember(speciesData, filteredTaxonomy);
    logDnaContent = log10(DnaContent_Mbp);
    logTime = log10(TimeData);

    % Scatter plot
    scatter(logDnaContent(~included), logTime(~included), ...
        35, 'k', 'filled', 'MarkerFaceAlpha', 0.7);
    scatter(logDnaContent(included), logTime(included), ...
        45, bubbleColor(:)', 'filled', 'MarkerEdgeColor', 'none');

    % Fit line PGLS
    xFit = linspace(min(X), max(X), 100);
    yFit = intercept + slope * xFit;
    plot(xFit, yFit, 'Color', bubbleColor, 'LineWidth', 2);
    
    % Fit line OLS
    xFitO = linspace(min(X), max(X), 100);
    yFitO = interceptO + slopeO * xFitO;
    plot(xFitO, yFitO, 'Color', olsColor, 'LineWidth', 2);
    
    % Annotation box aligned to top left corner with same box for all
    total_n = numel(Taxonomy);
    pgls_n = sum(included);
    ols_n = total_n;  % assuming OLS uses all data

    % Combined text lines with headers and values
    txt = sprintf('       n      R^2\nPGLS   %3d    %.3f\nOLS     %3d    %.3f', ...
                  pgls_n, R2, ols_n, R2O);

    % Single annotation box
    annotation('textbox', [0.05, 0.85, 0.22, 0.12], ...
        'String', txt, 'FitBoxToText', 'on', ...
        'FontName', 'Courier', ...
        'FontSize', 12, ...
        'EdgeColor', 'k', ...
        'LineWidth', 0.5, ...
        'BackgroundColor', 'none', ...
        'Color', [0 0 0]);

    % Color patches 
    % PGLS patch
    annotation('line', [0.055 0.07], [0.90 0.90], 'Color', bubbleColor, 'LineWidth', 6);
    % OLS patch
    annotation('line', [0.055 0.07], [0.865 0.865], 'Color', olsColor, 'LineWidth', 6);

    % Axis labels
    xlabel('log_{10}DNA Content (Mbp)', 'FontName', 'Times New Roman', 'FontSize', 16);
    ylabel('log_{10}S-phase Time (h)', 'FontName', 'Times New Roman', 'FontSize', 16);

    % Aesthetics
    grid on; box on;
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 12, 'LineWidth', 0.8);

    hold off;
end



%% Create Covariance matrix given the tree and the order of the leafs
function V = ConstructCovarianceMat (tree, idxInTree)

V = zeros(size(idxInTree,1));

for i =1: size(V,1)
    for j = 1: size(V,1)
        idx1 = idxInTree(i); idx2 = idxInTree(j); % index of the two leafs to find covariance
        V(i,j) = getTimescale(tree, idx1, idx2);
    end
end
end

%% 
function [distToRoot, mrcaIdx] = getTimescale(tree, idx1, idx2)
% Returns MRCA index and its distance from root for two species in a phytree
%
% Inputs:

%   tree    - MATLAB phytree object
%   idx1    - index of first species (leaf)
%   idx2    - index of second species (leaf)
%
% Outputs:
%   mrcaIdx     - node index of their most recent common ancestor
%   distToRoot  - total branch length from root to the MRCA

    % Tree structure
    numLeaves = get(tree, 'NumLeaves');
    numBranches = get(tree, 'NumBranches');
    rootIndex = numLeaves + 1;  % Root is always the first internal node
    pointers = get(tree, 'Pointers');        % [leftChild rightChild] per internal node
    allDists = get(tree, 'Distances');       % Distance per branch (same order as pointers)

    % Build child -> parent map
    parentMap = containers.Map('KeyType', 'int32', 'ValueType', 'int32');
    for i = 1:size(pointers,1)
        parentNode = numLeaves + i; % internal nodes start after leaves
        for child = pointers(i,:)
            parentMap(child) = parentNode;
        end
    end

    % Trace ancestors
    path1 = tracePathToRoot(idx1, parentMap);
    path2 = tracePathToRoot(idx2, parentMap);

    % Find MRCA
    mrcaIdx = findMRCA(path1, path2);

    % Trace MRCA upward to root to compute cumulative distance
    % Get subpath from MRCA to root (excluding the leaf)
    idxFrom = find(path1 == mrcaIdx);
    pathToRoot = path1(idxFrom:end);  % includes MRCA to root
    distToRoot = sum(allDists(pathToRoot));  
end

%% Helper: trace path from node to root
function path = tracePathToRoot(node, parentMap)
    path = node;
    current = node;
    while parentMap.isKey(current)
        current = parentMap(current);
        path = [path, current];
    end
end

%% Helper: find most recent common ancestor
function mrca = findMRCA(path1, path2)
    common = intersect(path1, path2, 'stable');  % maintain order from rootward
    mrca = common(1);
end
