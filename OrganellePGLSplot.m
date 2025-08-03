%% Correlation between organelle count and genome size 
% The data is sotored in 'E:\Partha\data\Genome Evolution\Data_Genome_length_evolution_ploidy.xlsx';
% 

% Note: Polyploidy is multiplied in the genome size data
% Note: Organelle counts are averaged over different tissue of a same organism 
% Contact: partha.d4e3@gmail.com


%% Inputs
filePath = 'Data_Genome_length_evolution_ploidy.xlsx';
treePath = 'Tree.nwk';
organelleType = 'C';   % organelleType: 'M' for Mitochondria or 'C' for Chloroplast

%% Execute
[filteredData, OrganelleName] = filterData(organelleType, filePath);
[X, Y, treeIndices, tree, filteredData, slope, intercept, R2] = runPGLSAnalysis(filteredData, treePath);
[Xo, Yo, slopeo, intercepto, R2o] = runOLSAnalysis(filteredData);

%% Output Plots
plotPGLSResults(filteredData, OrganelleName, X, Y, slope, intercept, Xo, Yo, slopeo, intercepto, R2o, R2)

%% Subfunction to filter data
function [filteredData, OrganelleName] = filterData(organelleType, filePath)
% Returns filtered and enriched table for PGLS analysis

    % Load table and standardize missing entries
    T = readtable(filePath);
    T = standardizeMissing(T, {'', 'NA', 'na'});

    % Select relevant columns
    species     = string(T.Species);
    names       = string(T.Name_Phylogenetic_Tree);
    cellularity = string(T.Cellularity);
    genomeSize  = T.NuclearDNA_Mbp;

    % Select organelle column
    switch organelleType
        case 'M',   orgCount = T.log_10_Mito_Count; OrganelleName = 'Mitochondria';
        case 'C', orgCount = T.log_10_Chloro_Count; OrganelleName = 'Chloroplast';
        otherwise,     error('organelleType must be "M" or "C"');
    end

    % Filter: rows with valid genome size and organelle count
    valid = ~isnan(genomeSize) & ~isnan(orgCount);
    T = table(species(valid), names(valid), cellularity(valid), ...
              genomeSize(valid), orgCount(valid), ...
              'VariableNames', {'Species', 'Name', 'Cellularity', ...
                                'NuclearDNA_Mbp', 'Organelle_Count'});

    % Add log10 genome size
    T.log10_NuclearDNA_Mbp = log10(T.NuclearDNA_Mbp);

    % Compute geometric mean organelle count per species
    [uniqueSpecies, ~, idx] = unique(T.Species);
    ameans = accumarray(idx, T.Organelle_Count, [], @(x) mean(x, 'omitnan'));
    T.Mean_Organelle_Count = ameans(idx);


    filteredData = T;
end

%% Run PGLS regression
function [X, Y, treeIndices, tree, filteredData, slope, intercept, R2] = runPGLSAnalysis(filteredData, treePath)
% Prepares data for PGLS by aligning with the phylogenetic tree
% Returns: 
%   X, Y           - matched data vectors
%   treeIndices    - indices of matched species in tree
%   tree           - pruned tree with matched tips
%   filteredData   - input data with UseForPGLS flag
%   slope, intercept - PGLS regression coefficients
%   R2             - coefficient of determination

    % Load tree and its species names
    tree = phytreeread(treePath);
    treeSpecies = get(tree, 'LeafNames');  % cell array

    % Create reduced table with one row per species
    S = unique(filteredData(:, {'Name', 'Mean_Organelle_Count', 'log10_NuclearDNA_Mbp'}), 'rows');

    % Convert species names to underscore format for matching
    speciesInData = strrep(S.Name, ' ', '_');

    % Identify species that exist in the tree
    [inTree, locInTree] = ismember(speciesInData, treeSpecies);

    % Extract matched data
    X = S.Mean_Organelle_Count(inTree);
    Y = S.log10_NuclearDNA_Mbp(inTree);
    treeIndices = locInTree(inTree);

    % Add UseForPGLS column to original data
    NameAll = strrep(filteredData.Name, ' ', '_');
    filteredData.UseForPGLS = ismember(NameAll, treeSpecies);

    % Construct covariance matrix V
    V = ConstructCovarianceMat(tree, treeIndices);

    n = length(X);
    Xmat = [ones(n,1), X];        % Design matrix with intercept

    % GLS estimator: beta = inv(X'*inv(V)*X) * X'*inv(V)*Y
    Vinv = inv(V);
    beta = (Xmat' * Vinv * Xmat) \ (Xmat' * Vinv * Y);

    intercept = beta(1);
    slope = beta(2);

    % Fitted values and residuals
    Y_fit = Xmat * beta;
    residuals = Y - Y_fit;

    % R-squared calculation
    SS_res = residuals' * Vinv * residuals;
    SS_tot = (Y - mean(Y))' * Vinv * (Y - mean(Y));
    R2 = 1 - SS_res / SS_tot;

end

%% 
function [X, Y, slope, intercept, R2] = runOLSAnalysis(filteredData)
% Performs Ordinary Least Squares (OLS) regression on all available data
% Returns:
%   X, Y         - full data vectors
%   slope        - regression slope
%   intercept    - regression intercept
%   R2           - coefficient of determination

    % Extract variables
    % Create reduced table with one row per species
    S = unique(filteredData(:, {'Species', 'Name', 'Mean_Organelle_Count', 'log10_NuclearDNA_Mbp'}), 'rows');

    % Extract matched data
    X = S.Mean_Organelle_Count;
    Y = S.log10_NuclearDNA_Mbp;

    % Prepare design matrix
    n = length(X);
    Xmat = [ones(n,1), X];

    % OLS estimation: beta = (X'X)^(-1) X'Y
    beta = (Xmat' * Xmat) \ (Xmat' * Y);
    intercept = beta(1);
    slope = beta(2);

    % Fitted values and residuals
    Y_fit = Xmat * beta;
    residuals = Y - Y_fit;

    % R-squared calculation
    SS_res = sum(residuals.^2);
    SS_tot = sum((Y - mean(Y)).^2);
    R2 = 1 - SS_res / SS_tot;
end

%%
function plotPGLSResults(filteredData, OrganelleName, X, Y, slope, intercept, Xo, Yo, slopeo, intercepto, R2o, R2)
% Plots the full dataset and highlights points used in PGLS and OLS
% Shapes based on Cellularity; colors for PGLS vs non-PGLS

    figure; hold on; box on;
    cUsed = MyColor(1);  % ensure it's 3x1 RGB % Custom color for PGLS points
    cOLS = [.5 .5 .5]; % Custom color for OLS line

    % Get logical indices
    useIdx = filteredData.UseForPGLS;
    isUnicellular = strcmpi(filteredData.Cellularity, 'Unicellular');
    isMulticellular = strcmpi(filteredData.Cellularity, 'Multicellular');
    
    % Plot non-PGLS points in black
    scatter(filteredData.Mean_Organelle_Count(~useIdx & isUnicellular), ...
            filteredData.log10_NuclearDNA_Mbp(~useIdx & isUnicellular), ...
            40, 'k', 'o', 'filled');

    scatter(filteredData.Mean_Organelle_Count(~useIdx & isMulticellular), ...
            filteredData.log10_NuclearDNA_Mbp(~useIdx & isMulticellular), ...
            40, 'k', 's', 'filled');

    % Plot PGLS points with color MyColor(1)
    scatter(filteredData.Mean_Organelle_Count(useIdx & isUnicellular), ...
            filteredData.log10_NuclearDNA_Mbp(useIdx & isUnicellular), ...
            40, cUsed, 'o', 'filled');

    scatter(filteredData.Mean_Organelle_Count(useIdx & isMulticellular), ...
            filteredData.log10_NuclearDNA_Mbp(useIdx & isMulticellular), ...
            40, cUsed, 's', 'filled');

    % Plot PGLS regression line
    xFit = linspace(min(X), max(X), 100);
    yFit = slope * xFit + intercept;
    plot(xFit, yFit, 'Color', cUsed, 'LineWidth', 2);

    % Plot OLS regression line
    xFitO = linspace(min(Xo), max(Xo), 100);
    yFitO = slopeo * xFitO + intercepto;
    plot(xFitO, yFitO, 'Color', cOLS, 'LineWidth', 2);
%     xlim([0, 6]);
    % Labels and styling
    xlabel(['log_{10} ',OrganelleName, ' Count'], 'FontName', 'Times New Roman', 'FontSize', 16);
    ylabel('log_{10} Genome Size (Mb)', 'FontName', 'Times New Roman', 'FontSize', 16);
%     hLeg = legend({'Other (Unicellular)', 'Other (Multicellular)', ...
%             'PGLS (Unicellular)', 'PGLS (Multicellular)', ...
%             'PGLS Fit', 'OLS Fit'}, 'Location', 'best', 'Box', 'on');
%     set(hLeg, 'Color', 'none');

    % Comparison table annotation
    nPGLS = length(X);
    nOLS = length(Xo);

% Formatted table string
tblStr = sprintf('        R^2     n\nOLS   %.3f   %d\nPGLS  %.3f   %d', R2o, nOLS, R2, nPGLS);

% Create the annotation textbox with slightly saturated background and auto-placement
h = annotation('textbox', [0.62, 0.25, 0.2, 0.1], ...
    'String', tblStr, ...
    'FitBoxToText', 'on', ...
    'BackgroundColor', 'none', ...   % light saturated blue
    'EdgeColor', 'k', ...           % darker edge for contrast
    'FontName', 'Courier', ...
    'FontSize', 10, 'Color', [0.1 0.1 0.1]);

    grid on;
end



%%
function V = ConstructCovarianceMat (tree, idxInTree)

V = zeros(size(idxInTree,1));

for i =1: size(V,1)
    for j = 1: size(V,1)
        idx1 = idxInTree(i); idx2 = idxInTree(j);
        V(i,j) = getTimescale(tree, idx1, idx2);
    end
end
end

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

% Helper: trace path from node to root
function path = tracePathToRoot(node, parentMap)
    path = node;
    current = node;
    while parentMap.isKey(current)
        current = parentMap(current);
        path = [path, current];
    end
end

% Helper: find most recent common ancestor
function mrca = findMRCA(path1, path2)
    common = intersect(path1, path2, 'stable');  % maintain order from rootward
    mrca = common(1);
end
