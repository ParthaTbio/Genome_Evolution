%%
% contact: partha.d4e3@gmail.com

%% Find maximum local RY-disparity in becterial genomes
% This finds the segments of the sequence that have maximum excess purine
% over pyrimidine (or vise-versa). The excess content is termed as maximum
% local RY-disparity



%% Important Check. 
% Make sure that the comple genome sequence is stored as a matlab file with
% name same as its accession number in a folder path 'seqFolder'
% And, check other infult files and their path

%% Inputs
% Check file path before running
seqFolder = 'D:\ThinkLab\Data\Genome length Evolution\SeqData'; % Stores the cmplete squence data
inputTableFile = 'D:\ThinkLab\Data\Genome length Evolution\DoubleTime.xlsx'; % Stores the accession number and doubling time
outputTableFile = 'D:\ThinkLab\Data\Genome length Evolution\DoubleTimeDisparityMax.xlsx';  % Don't Overwrite same file


%% Analyze
% Load table
T = readtable(inputTableFile);

% Initialize output columns

% Location of origin, terminus and their skew values on original seq coordinate
OriLoc = nan(height(T), 1);
TerLoc  = nan(height(T), 1);
SkewMin = nan(height(T), 1);
SkewMax = nan(height(T), 1);
SkewEnd = nan(height(T), 1);

% Locaiton of orign, terminaus and their skew values on rotated seq coordinate
OriX = nan(height(T), 1);
TerX = nan(height(T), 1);
OriY = nan(height(T), 1);
TerY = nan(height(T), 1);

% Loop over each sequence
for i = 1:height(T)
    acc = strtrim(T.Accession{i});

    if isempty(acc) % skip missing accesion number
        continue;
    end

    matFile = fullfile(seqFolder, [acc '.mat']);
    if exist(matFile, 'file') ~= 2
        continue;
    end

    try
        % Load and convert sequence
        load(matFile, 'seqData');
        OrigNumSeq = seq2num(seqData, 'RY'); % Keep origin sequence unchanged
        numSeq = OrigNumSeq; % Sequence to rotate circularly and check max dispaity in RY content

        % Initialize shift tracker
        optimalShift = 0;
        netShift = 0; % Total shift till current itteration

        % Begin optimizing skew difference by shifting min to start and max to end
        cumSkew = cumsum(numSeq);
        minSkew = min(cumSkew);
        maxSkew = max(cumSkew);
        maxDiff = maxSkew - minSkew;
        
        % Rotate the sequence and look for maximum RY-disparity until converges to maximum
        improved = true;  % Check convergence
        while improved
            improved = false;

            % Step 1: Shift min to index 1
            [~, minIdx] = min(cumSkew);
            shift1 = 2 - minIdx;
            numSeq = circshift(numSeq, shift1);
            netShift = mod(netShift + shift1, length(numSeq));

            cumSkew = cumsum(numSeq);

            % Step 2: Shift max to end
            [~, maxIdx] = max(cumSkew);
            shift2 = length(numSeq) - maxIdx;
            numSeq = circshift(numSeq, shift2);
            netShift = mod(netShift + shift2, length(numSeq));

            cumSkew = cumsum(numSeq);
            newMin = min(cumSkew);
            newMax = max(cumSkew);
            newDiff = newMax - newMin;

            if newDiff > maxDiff % Update new diffence if improves
                maxDiff = newDiff;
                optimalShift = netShift;
                improved = true;
            end
        end
        [Ori_value, CalOriPos] = min(cumSkew);
        [~, CalTerPos] = max(cumSkew);
        
        shiftedSeq = circshift(OrigNumSeq, optimalShift);
        optimalCumSkew = cumsum(shiftedSeq); % cumulative skew plot after optimal rorations
        [skewMinVal, oriLocShifted] = min(optimalCumSkew);
        [skewMaxVal, terLocShifted] = max(optimalCumSkew);

        % Convert shifted origin/terminus to original indices
        oriLocOrig = mod(oriLocShifted - optimalShift - 1, length(OrigNumSeq)) + 1;
        terLocOrig = mod(terLocShifted - optimalShift - 1, length(OrigNumSeq)) + 1;

        SkewMin(i) = skewMinVal;
        SkewMax(i) = skewMaxVal;
        OriLoc(i) = oriLocOrig;
        TerLoc(i) = terLocOrig;
        SkewEnd(i) = optimalCumSkew(end);
        
        % After convergence the locations and their correponding values
        OriX(i) = CalOriPos; % Location of the tip of the V shape
        OriY(i) = cumSkew(CalOriPos); % Value at the tip
        TerX(i) = length(cumSkew); % Right end terminus location
        TerY(i) = cumSkew(end); % Ritht end Terminus value
        
        % Update shift index
        T.Shifted_index(i) = netShift;

        % Plot original cumulative skew with ori and ter markers (adjusted)
        origCumSkew = cumsum(OrigNumSeq);
        
        % Visualize the output sequence after convergence
% %         figure; % Warning: This generates multiple figure, so use debug befor uncommenting
% %         plot(cumSkew, 'b-', 'LineWidth', 1.5);
% %         hold on;
% %         xline(CalOriPos, 'r--', 'LineWidth', 1.5, 'Label', 'Origin');
% %         xline(CalTerPos, 'g--', 'LineWidth', 1.5, 'Label', 'Terminus');
% %         title(sprintf('Original Cumulative Skew - %s', acc), 'Interpreter', 'none');
% %         xlabel('Position'); ylabel('Cumulative Skew');
% %         legend off;
% %         hold off;

    catch ME
        warning('Error processing %s: %s', acc, ME.message);
        continue;
    end
end

% Append The coordinates of the original sequence
T.Origin = OriLoc; % Location of origin from skew min
T.Terminus  = TerLoc; % Locaiton of terminus from skew max
T.SkewMaxima = SkewMax; % Value of skew max
T.SkewMinima = SkewMin;% Value of skew min
T.SkewEnd = SkewEnd; % Value of end location of the cumulative skew

% Append the coordinates of the rotated sequence
T.OriX = OriX; 
T.OriY = OriY; 
T.TerX = TerX; 
T.TerY = TerY;

tbl = T;

% Preallocate
MaximumDisparity = nan(height(tbl), 1);


for i = 1:height(tbl)
    ox = OriX(i);
    oy = OriY(i);
    tx = TerX(i);
    ty = TerY(i);

    if any(isnan([ox, oy, tx, ty])) % Skip empty entries
        continue;
    end

    % Compute arm lengths
    L = ox;
    R = tx - ox;

    % Compute slopes
    Ldisparity  = -oy;
    Rdisparity = (ty - oy);
    MaximumDisparity(i)  = max(Ldisparity, Rdisparity);
end

% Append to table and write to new file
% 

%% Output
tbl.DisparityMax = MaximumDisparity; %output




%% Sub function to convert an alphabatic seuqence to numeric sequence
function numericSeq = seq2num(seq, grouping)
%SEQ2NUM Convert nucleotide sequence to numeric values based on grouping.
%   numericSeq = SEQ2NUM(seq, grouping) converts the input character vector
%   or string SEQ to a numeric array using the specified GROUPING:
%     - 'RY': R = [A,G] ? +1; Y = [C,T] ? -1
%     - 'CG': C ? +1; G ? -1; others ? 0

    % Ensure input is a character row vector
    if isstring(seq)
        seq = char(seq);
    end

    switch upper(grouping)
        case 'RY'
            numericSeq = zeros(1, numel(seq));
            numericSeq(ismember(seq, ['A', 'G'])) = 1;
            numericSeq(ismember(seq, ['C', 'T'])) = -1;

        case 'CG'
            numericSeq = zeros(1, numel(seq));
            numericSeq(seq == 'C') = 1;
            numericSeq(seq == 'G') = -1;

        otherwise
            error('Unsupported grouping. Use ''RY'' or ''CG''.');
    end
end


% contact: partha.d4e3@gmail.com