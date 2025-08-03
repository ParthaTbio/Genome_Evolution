%% Evolution of sequence length- Generate, store and plot data
% Status: Result obtained
% 
% Comment: Don't use wavelet(0) for faster run time


%% Input parameters
generations = 100; 
N = 6; % Number of sequences in the pool
Runs = 1;
SeqLen = 13*10^2; % initial pool sequence length
Max_No_of_Ori = 1; % Maximum number of permissible origins in each sequence
WTlimit = 2; % Wavelet level
NumberOfMutations = 1; % Number of mutations per generation, to increase speed of convergence
Reduce_Gamma = 1; % [0 to 1] when this is set to 0 or 1 there is no modulation of selection pressure on replication speed

%% Output Data
GammaStored = zeros(Runs, generations, N);
LengthStored = zeros(Runs, generations, N);

%% Execute multiple experiments
for i = 1: Runs
    [~, Lengths, Gammas, ~] = EvolvLength8 (generations, SeqLen, N, Max_No_of_Ori, WTlimit, NumberOfMutations, Reduce_Gamma);
    GammaStored(i,:,:) = Gammas;
    LengthStored(i,:,:) = Lengths;
end


%% Save Data
% folderPath = 'E:\Partha\data\Matlab_Generated_Data\GenomeEvo'; 
% fileName = sprintf('Genome_Length_Evolution_%d_origins_%d_WL_%d_Rgamma.mat', Max_No_of_Ori, WTlimit, Reduce_Gamma); 
% fullFilePath = fullfile(folderPath, fileName);


ReadMe.description = sprintf(['An experiment is repeated %d times, where a pool of %d sequences are evolved for %d generations ' ...
               'and their average genome length is stored for each generation. In this process, the maximum number ' ...
               'of allowed origins are %d and the wavelet level used is %d.'], ...
                Runs, N, generations, Max_No_of_Ori, WTlimit);
ReadMe.generatedBy = 'Evolve_and_Store'; 
ReadMe.dateSaved = datestr(now, 'yyyy-mm-dd HH:MM:SS');

%save(fullFilePath, 'GammaStored', 'LengthStored', 'generations', 'Runs', 'ReadMe');
% disp(['Data saved to ', fullFilePath]);



%% Plot the Data
PlotData (GammaStored, LengthStored, generations, Runs)






%% 
function [avgLengths, LengthStored, GammaStored, SeqPool] = EvolvLength8 (generations, SeqLen, N, Max_No_of_Ori, WTlimit, NumberOfMutations, Reduce_Gamma)

%% Input parameters
MaxTransLength = .1; MinTransLength = .05; % minimum and maximum transpostion length 

%% Store Output
SeqPool = repmat({ones(1, SeqLen)}, N, 1); % Initial sequence pool
LengthStored = zeros(generations, N); % Store length of each sequence for each generation
GammaStored = zeros(generations, N); % Store gamma
avgLengths = zeros(generations,1); % Store average length of the sequence in pool
WarningCounts = 0; 


%% Execute
for i = 1: generations
%     ViewSeq(SeqPool);
    Lengthss = zeros(size(SeqPool,1),1);
    for j = 1: size(SeqPool,1)
        Lengthss(j) = length(SeqPool{j});
    end
%     histogram(Lengthss); 
    avgLengths(i) = mean(Lengthss); % Mean 
    [SeqPool, Lengths, Gammas] = NextGen(SeqPool, MaxTransLength , MinTransLength, Max_No_of_Ori, WTlimit, NumberOfMutations, Reduce_Gamma);
    LengthStored(i,:) = Lengths'; GammaStored(i,:) = Gammas';
    
%%%     ViewSeq (SeqPool) % !!! Warning!!! Generates Multiple plots, debug  before commenting out
    
%     if mod(i,100)==0
%         disp(i) % Check progress on command window
%     end
    if .05*(avgLengths(i)) < 2^WTlimit % mutated segement is not detectable by wavelet
            WarningCounts = WarningCounts +1;
    end
end

if WarningCounts>0
    warning('%d sequences may not be distinguished by wavelet. decrease WL', WarningCounts)
end

end

%%
function [SeqPoolNew, Lengths, Gammas] = NextGen (SeqPool, MaxTransLength , MinTransLength, Max_No_of_Ori, Dn, NumberOfMutations, Reduce_Gamma)
SeqPoolNew = [SeqPool; SeqPool];
for i = 1: size(SeqPool,1)
    Seq = SeqPool{i};
    SeqPoolNew {size(SeqPool,1)+i} = Mutatee (Seq, MaxTransLength , MinTransLength, NumberOfMutations);
end

Gammas = zeros(size(SeqPoolNew,1),1); NoArmS = zeros(size(SeqPoolNew,1),1);

for i = 1: size(SeqPoolNew,1)  % Use Parfor for speed
    Seq = SeqPoolNew{i};
    [Gammas(i), NoArmS(i)] = Analyzer(Seq, Dn, Reduce_Gamma);
end


SeqPoolNew = SeqPoolNew(NoArmS<2*Max_No_of_Ori+1,:);
GammasUpdated = Gammas(NoArmS<2*Max_No_of_Ori+1,:);

[GammaSorted,idx] = sort(GammasUpdated,'ascend');
SeqPoolNew = SeqPoolNew(idx,:);
SeqPoolNew = SeqPoolNew(1:size(SeqPool,1),:); Gammas = GammaSorted (1:size(SeqPool,1));
Lengths = cellfun(@length, SeqPoolNew);
end

%%
function [Gamma, NumberOfArms] = Analyzer(Seq, Dn, Reduce_Gamma)

% Number Of Ori Finder and max arm length Finder
X = cumsum(Seq);
if Dn~=0
    if Dn ~= 0
        [C, L] = wavedec(X,Dn, 'haar');
        Wseq = C(1:L(1));
        X = Wseq/(2^Dn);
        % Dseq = C(L(1)+1:2*L(2));    % Detailed Coefficients
    else
        error('Sequnce is too small')
    end
end
ArmLens = ArmLensFinder (X, Dn);
Gamma = max(ArmLens)/length(Seq); NumberOfArms = length(ArmLens); 

if Reduce_Gamma~= 1 && Reduce_Gamma ~=0
    Gamma =  ((max(ArmLens))^Reduce_Gamma)/length(Seq);
end
end

%%
function [ArmLens] = ArmLensFinder(Wseq, Dn)

isPeak = [false, diff(Wseq(1:end-1)) > 0 & diff(Wseq(2:end)) <= 0, false];
isValley = [false, diff(Wseq(1:end-1)) < 0 & diff(Wseq(2:end)) >= 0, false];

% Combine peaks and valleys
Peaks_and_Vallies = find(isPeak | isValley);
Peaks_and_Vallies = [0, Peaks_and_Vallies, length(Wseq)];

compressed_ArmLengths = diff(Peaks_and_Vallies); 
ArmLens = compressed_ArmLengths*2^Dn;
if 0 ~= sum(compressed_ArmLengths) - length(Wseq)
    error('Sum of replichore lengths is not equals to total genome length')
end
end

%%
function [Seq] = Mutatee (Seq, MaxTransLength , MinTransLength, NumberOfMutations)

MutCount = randi([1, NumberOfMutations]);

for i = 1: MutCount
PercLengthToTrimOrElongate = MinTransLength + (MaxTransLength-MinTransLength).*rand(1,1);
TransLen = round(length(Seq)*PercLengthToTrimOrElongate); %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

TransLoc = randi([1,length(Seq)-TransLen+1],1,1);
TransSegment = Seq(TransLoc:TransLoc+TransLen-1);
if rand <.5
    TransSegment = flip(-TransSegment); %% Mutate from the complementary strand
end
if rand <.5 % copy and paste
    InsersionLoc = randi([1,length(Seq)],1,1);    %%%%%%%%%%% don't append at the start or end    
    Seq = [Seq(1:InsersionLoc),TransSegment,Seq(InsersionLoc+1:end)];
else        % cut
    Seq(TransLoc:TransLoc+TransLen-1) =[];
end

end
% subplot(2,1,2)
% plot(cumsum(Seq))
end







%%
function [Seq] = SkewedSeqGenerator(Len, N_Ori)
OriTerLocations = floor(linspace(1,Len, 2*N_Ori+1));

% Initialize the output vector with zeros
Seq = ones(1, Len);

% Fill the output vector with alternating blocks of -1's and 1's
for i = 1:length(OriTerLocations)-1
    if mod(i, 2) == 1
        Seq(OriTerLocations(i):OriTerLocations(i+1)) = -1;
    end
end

end

%%
function [] = ViewSeq (SeqPool)
for i = 1: 20
subplot(5, 4, i)
plot(cumsum(SeqPool{i,:}));
title(num2str(length(SeqPool{i,:})));
end
end

function [] = PlotData(~, LengthStored, generations, Runs)
%load(fullfile(fullFilePath));

mean_lengths = mean(mean(LengthStored,3));
std_lengths = std(mean(LengthStored,3));

t = tinv(0.975, Runs-1); % 95% confidence level
CI_upper = mean_lengths + t * std_lengths / sqrt(Runs);
CI_lower = mean_lengths - t * std_lengths / sqrt(Runs);

% Plot results
figure;
hold on;
plot(1:generations, mean_lengths, 'b-', 'LineWidth', 2);
fill([1:generations, fliplr(1:generations)], ...
     [CI_upper, fliplr(CI_lower)], 'b', 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
xlabel('Generation');
ylabel('Average Genome Length');
% title('Evolution of Genome Length with Confidence Intervals');
% legend('Mean Length', '95% Confidence Interval');
hold off;

end
