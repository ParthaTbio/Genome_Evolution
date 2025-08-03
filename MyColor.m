function out = MyColor(idx, paletteType)
% MyColor - A multifunction color palette generator.
%
%   This function stores several color palettes for use in scientific figures.
%
%   Palettes created:
%     1. Diverging: A row of 10 eye-soothing colors starting with two primary
%        colors: a sea-water blue and a soothing red.
%     2. Gradient: For the first 4 diverging colors, a gradient is created by
%        reducing saturation gradually.
%     3. Conjugate: 4 sets of 3 colors each. For each of the first 4 diverging
%        colors, the set contains the original color, its complementary color,
%        and an intermediate hue shift.
%     4. Gray: A gray-scale palette of 10 colors, from black to white.
%
%   Usage:
%     MyColor(1) returns the first color (an RGB triple) from the diverging palette.
%     MyColor([set, col], 'gradient') returns the "col"-th color (RGB triple) from
%         the gradient palette for the specified set (1-4).
%     MyColor([set, col], 'conjugate') returns the corresponding conjugate color.
%     MyColor(n, 'gray') returns the n-th gray from the gray palette.
%     MyColor('show') displays all palettes in a figure.
%
%   Examples:
%     col1 = MyColor(1);
%     gradCol = MyColor([1,3],'gradient');
%     MyColor('show');

% Use persistent storage for palettes so they are only defined once.
persistent palettes
if isempty(palettes)
    % ----- 1. Diverging Palette (10 eye-soothing colors) -----
    % Define two primary colors (blue and red) then 8 additional colors.
    palettes.diverging = [...
        0.2, 0.6, 0.8;   % Primary: Sea-water blue
        0.8, 0.4, 0.4;   % Primary: Soothing red
        0.3, 0.7, 0.7;   % Teal
        0.6, 0.4, 0.8;   % Purple
        0.4, 0.8, 0.4;   % Green
        0.9, 0.6, 0.3;   % Orange
        0.8, 0.3, 0.7;   % Magenta
        0.6, 0.4, 0.2;   % Brown
        0.5, 0.6, 0.2;   % Olive
        0.3, 0.8, 0.9];  % Cyan
    
    % ----- 2. Gradient Palette (4 sets) -----
    % For each of the first 4 diverging colors, generate a gradient by reducing
    % the saturation from full (1) to 0.3 (a more grayish version).
    nSteps = 5; % Number of steps in each gradient
    palettes.gradient = cell(4,1);
    for i = 1:4
        baseColor = palettes.diverging(i, :);
        hsvBase = rgb2hsv(baseColor);
        sFactors = linspace(1, 0.3, nSteps); % linearly reduce saturation
        gradColors = zeros(nSteps, 3);
        for j = 1:nSteps
            hsvNew = hsvBase;
            hsvNew(2) = hsvBase(2) * sFactors(j);
            gradColors(j, :) = hsv2rgb(hsvNew);
        end
        palettes.gradient{i} = gradColors;
    end
    
    % ----- 3. Conjugate Palette (4 sets of 3 conjugate colors) -----
    % For each of the first 4 diverging colors, create a set:
    %   - The original color.
    %   - Its complementary color (hue shifted by 0.5).
    %   - An intermediate color (hue shifted by 0.25).
    palettes.conjugate = cell(4,1);
    for i = 1:4
        baseColor = palettes.diverging(i, :);
        hsvBase = rgb2hsv(baseColor);
        conjugateColors = zeros(3,3);
        % Original color
        conjugateColors(1,:) = baseColor;
        % Complementary color
        hsvComp = hsvBase;
        hsvComp(1) = mod(hsvBase(1) + 0.5, 1);
        conjugateColors(2,:) = hsv2rgb(hsvComp);
        % Intermediate color
        hsvInter = hsvBase;
        hsvInter(1) = mod(hsvBase(1) + 0.25, 1);
        conjugateColors(3,:) = hsv2rgb(hsvInter);
        palettes.conjugate{i} = conjugateColors;
    end
    
    % ----- 4. Gray Palette (black-to-white gradient) -----
    % Create 10 equally spaced gray shades.
    g = linspace(0,1,10)';  % Column vector from 0 (black) to 1 (white)
    palettes.gray = repmat(g, 1, 3);  % Each row is [g g g]
end

% ----- Output/Command Handling -----
if nargin == 0
    % No input: return the whole palettes structure.
    out = palettes;
    return;
end

if nargin == 1
    if ischar(idx) || isstring(idx)
        % If the input is 'show', display the palettes.
        if strcmpi(idx, 'show')
            showPalettes(palettes);
            out = [];
            return;
        else
            error('Unknown string command.');
        end
    elseif isnumeric(idx)
        if isvector(idx) && numel(idx) == 2
            % Default to 'gradient' when given a 2-element index
            setIdx = idx(1);
            colIdx = idx(2);
            out = palettes.gradient{setIdx}(colIdx, :);
            return;
        else
            % Default to diverging palette for single numeric index
            out = palettes.diverging(idx, :);
            return;
        end
    else
        error('Invalid input.');
    end
elseif nargin == 2
    paletteType = lower(paletteType);
    switch paletteType
        case 'gradient'
            % Expect idx to be a 2-element vector: [setIndex, colorIndex]
            if numel(idx) == 2
                setIdx = idx(1);
                colIdx = idx(2);
                out = palettes.gradient{setIdx}(colIdx, :);
            else
                error('For gradient palette, provide index as [set, colorIndex].');
            end
        case 'conjugate'
            % Expect idx as [setIndex, colorIndex] for conjugate palette.
            if numel(idx) == 2
                setIdx = idx(1);
                colIdx = idx(2);
                out = palettes.conjugate{setIdx}(colIdx, :);
            else
                error('For conjugate palette, provide index as [set, colorIndex].');
            end
        case 'gray'
            % Expect a single numeric index for gray palette.
            if isnumeric(idx) && numel(idx)==1
                out = palettes.gray(idx, :);
            else
                error('For gray palette, provide a single numeric index.');
            end
        otherwise
            error('Unknown palette type. Use ''gradient'', ''conjugate'', or ''gray''.');
    end
else
    error('Invalid number of input arguments.');
end
end

%% Helper function to display palettes
function showPalettes(palettes)
% Create a new figure
figure('Name','Color Palettes','NumberTitle','off');

% ----- Display Diverging Palette -----
subplot(4,1,1);
n = size(palettes.diverging,1);
for i = 1:n
    patch([i-1 i-1 i i], [0 1 1 0], palettes.diverging(i,:), 'EdgeColor','none');
    hold on;
end
xlim([0 n]);
ylim([0 1]);
title('Diverging Palette');
set(gca, 'XTick', []);
set(gca, 'YTick', []);

% ----- Display Gradient Palette -----
subplot(4,1,2);
% For each of the 4 gradient sets, display a row of swatches.
nSets = numel(palettes.gradient);
nSteps = size(palettes.gradient{1},1);
for r = 1:nSets
    for c = 1:nSteps
        x = (c-1) + (r-1)*(nSteps+0.5);
        patch([x x x+1 x+1], [0 1 1 0], palettes.gradient{r}(c,:), 'EdgeColor','none');
        hold on;
    end
end
xlim([0 nSets*(nSteps+0.5)]);
ylim([0 1]);
title('Gradient Palette');
set(gca, 'XTick', []);
set(gca, 'YTick', []);

% ----- Display Conjugate Palette -----
subplot(4,1,3);
nSets = numel(palettes.conjugate);
for r = 1:nSets
    nCols = size(palettes.conjugate{r},1);
    for c = 1:nCols
        x = (c-1) + (r-1)*(nCols+0.5);
        patch([x x x+1 x+1], [0 1 1 0], palettes.conjugate{r}(c,:), 'EdgeColor','none');
        hold on;
    end
end
xlim([0 nSets*(nCols+0.5)]);
ylim([0 1]);
title('Conjugate Palette');
set(gca, 'XTick', []);
set(gca, 'YTick', []);

% ----- Display Gray Palette -----
subplot(4,1,4);
n = size(palettes.gray,1);
for i = 1:n
    patch([i-1 i-1 i i], [0 1 1 0], palettes.gray(i,:), 'EdgeColor','none');
    hold on;
end
xlim([0 n]);
ylim([0 1]);
title('Gray Palette');
set(gca, 'XTick', []);
set(gca, 'YTick', []);

% Adjust figure layout
set(gcf,'Color','w');
end