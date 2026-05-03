%% 

% A model of larval altruism in a tropical wasp.


clear;
clc;
close all;
%% Parameters

NestSites = 1000 ; % Maximum number of nests.

MaxNestSize = 20 ; % Max Nest Size can be changed as a proxy for level of
% sociality, e.g. small nest size for earlier stages of social evolution.

MaxNestAge = 100 ; % Maximum age a nest can be before it is definitely 
% failed at CompetingTime

LarvalBirths = 3 ; % Maximum number of larvae born in 1 time step.

Mutation = 0.1; % Gives the maximum deviation from a parents genes an 
% individuals genic value will differ by.

NestBuild = 2 ; % The number of nest cells built every time step nest
% building occurs.

MaxLarvaeAge = 5 ; % Age at which a larvae matures to an adult.

LarvaeDonationAge = 4 ; % Age at which larvae begin donating.

PreWorkerForaging = 0.01 ; % Proportion of the theoretical maximum of food 
% foraged by a queen before workers are present.

wR = 1 ; % Adjusts relative fitness by shifting the fitness diminishing 
% returns curve

GyneNatalNest = 5 ; % Number of time steps a gyne spends on the nest 
% before dispersal.

CompetingTime = 30 ; % Every CompetingTime time steps, the competeting gyne pool are 
% released into the environment to compete for nests.

NestFailureRate = 0.2 ; % Probability that a nest fails every 
% CompetingTime time steps

WorkerDeathRate = 0.2 ; % Probability of any worker dying after 1 timestep.

GynePoolOverStayedWelcome = 100 ; % The time a gyne may stay in GynePool  
% before being removed.

MetCost = 0 ; % Deducted from nutrition following emergence.

SelectionDifferential = 1 ; % Strength of selection implemented by a linear 
% selection differential.

h = 0.1 ; % Modulates the efficacy of worker foraging.

a = 10 ; % Positions the foraging asymptote.

lambda = 0.02 ; % Adjusts the Poisson distribution. 
% Smaller lambda = smaller mutations.

nTime = 100000 ; % Number of time steps the simulation runs for.

SimID = SIMID_FROM_BLUEPEBBLE_ARRAY_JOB  ; % Simulation ID defines parameters for each run.

rng('shuffle') ;

%% Matrices

AdultPlayers = NaN(1, 27, NestSites) ;

LarvalPlayers = NaN(MaxNestSize, 18, NestSites) ;

LarvalFoodOverTime = [] ;

MaxLarvalFoodOverTime = [] ;

MeanAlleleRecord = NaN(nTime, 4) ;

GynePool = [] ;

AvailableNestRecord = NaN(nTime, 2) ;

%% Simulation Parameter Table

% Importance of larval and adult life.
% βL and βA define the baseline importance of larval and adult nutrition
% respectively, such that a lower baseline importance places a higher value
% on nutrition in that life stage.
% Increasing row numbers places lower and lower importance on the larval
% life stage and higher importance on adult life. βΑ = 1 - βL.
BetaL = [0.2; 0.3; 0.4; 0.5; 0.6; 0.7; 0.8; 0.5; 0.5] ;
BetaA = [0.8; 0.7; 0.6; 0.5; 0.4; 0.3; 0.2; 0.5; 0.5] ;

% Define the β distribution.
Alpha_Param = [1.5; 1.5; 1.5; 1.5; 1.5; 1.5; 1.5; 7; 0.5] ;
Beta_Param = [1.5; 1.5; 1.5; 1.5; 1.5; 1.5; 1.5; 7; 0.5] ;

% Matrices Sizes.
n_repeats = 11 ;
n_original_rows = length(BetaL) ;

BetaL = repelem(BetaL, n_repeats);
BetaA = repelem(BetaA, n_repeats);
Alpha_Param = repelem(Alpha_Param, n_repeats);
Beta_Param = repelem(Beta_Param, n_repeats);

% Create initial Y intercepts (0 to 1 in steps of 0.1)
InitialYIntercepts = linspace(0, 1, n_repeats)' ;
InitialYIntercepts = repmat(InitialYIntercepts, n_original_rows, 1) ;

n_rows = length(BetaL);
Parameter_Table = cell(n_rows, 4);


Simulation_Parameters = table(BetaL, BetaA, Alpha_Param, Beta_Param, InitialYIntercepts) ;
% col 1 = BetaL
% col 2 = BetaA
% col 3 = Alpha_Param
% col 4 = Beta_Param
% col 5 = InitialYIntercepts


for Time = 1:nTime

    if Time == 1
        %% Gyne Allocation. 

% Individual in row 1 is always the queen.

% Queens's Attributes

% Col 1 = Ym intercept (-10 to 10)
% Col 2 = Yp intercept (-10 to 10)
% Col 3 = Ym slope (-10 to 10)
% Col 4 = Yp slope (-10 to 10)
% Col 5 = Y intercept phenotype
% Col 6 = Y slope phenotype

InitialYIntercept = Simulation_Parameters{SimID, 5} ;

AdultPlayers(1, 1:2, 1:NestSites) = InitialYIntercept ;
AdultPlayers(1, 3:4, 1:NestSites) = 2 * rand(1, 2, NestSites) - 1 ;

AdultPlayers(1, 5, 1:NestSites) = mean(AdultPlayers(1, 1:2, 1:NestSites), 2);
AdultPlayers(1, 6, 1:NestSites) = mean(AdultPlayers(1, 3:4, 1:NestSites), 2);

% Col 7 = Xm intercept (-10 to 10)
% Col 8 = Xp intercept (-10 to 10)
% Col 9 = Xm slope (-10 to 10)
% Col 10 = Xp slope (-10 to 10)
% Col 11 = X intercept phenotype
% Col 12 = X slope phenotype

% Set X intercepts to the predetermined value as well
AdultPlayers(1, 7:8, 1:NestSites) = InitialYIntercept ;
AdultPlayers(1, 9:10, 1:NestSites) = 2 * rand(1, 2, NestSites) - 1 ;

AdultPlayers(1, 11, 1:NestSites) = mean(AdultPlayers(1, 7:8, 1:NestSites), 2);
AdultPlayers(1, 12, 1:NestSites) = mean(AdultPlayers(1, 9:10, 1:NestSites), 2);


% Col 13 - Adult Nutrition (updated every time step).

AdultPlayers(1, 13, 1:NestSites) = 0 ; % Queens start with a nutrition of 0.

% Col 14 - Carry Over Nutrition

AdultPlayers(1, 14, 1:NestSites) = 0 ; % Queens start with a carry over 
% nutrition of 0.

% Col 15 - Phenotype (worker = 1, gyne = 0). 

AdultPlayers(1, 15, :) = 0 ; % Queens are gynes.

% Col 16 - Fitness.

% Cols 17 and 18 - Life stage nutrition effects.
% Col 17 - Larval Nutrition Effect (ψL)
% Col 18 - Adult Nutrition Effect (ψA)

% Col 19 - Nest Age.

AdultPlayers(1, 19, :) = 0 ; % Nest age begins at 0.

% Col 20 - Age of adult.

% Col 21 - Larval Donation Quantity of an individual

% Col 22 - Larval Donation Proportion

% Col 23 - Larval Nutrition at 5th Instar

% Columns 24 to 27 give the genic values of the queens mate.

% Col 24 - Y intercept. 
% Col 25 - Y slope.
% Col 26 - X intercept.
% Col 27 - X slope.

AdultPlayers(1, 24, 1:NestSites) = 0.3 + 0.5 * rand(1, 1, NestSites) ;
AdultPlayers(1, 25, 1:NestSites) = 2 * rand(1, 1, NestSites) - 1 ;
AdultPlayers(1, 26, 1:NestSites) = 0.3 + 0.5 * rand(1, 1, NestSites) ;
AdultPlayers(1, 27, 1:NestSites) = 2 * rand(1, 1, NestSites) - 1 ;
% These 'mating genic values' will be used for offspring production.

% STATE - Section succesfully adds InitialGyneBirths queens to nests each
% time step from 1 to GyneAllocationTime.
% Gynes are given random genic values.
% Nests age properly.


        elseif Time > 1
        Time
        %% Nest Ageing

for CurrentNest = 1:NestSites
    if ~isnan(AdultPlayers(1, 19, CurrentNest))
    AdultPlayers(1, 19, CurrentNest) = AdultPlayers(1, 19, CurrentNest) + 1 ;
    end
end

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Nest Ageing'])
    error('NaN found, stopping')
end 

% Ages Nest by 1 every time step.
%% Nest Building.

% Nest building is recorded in the LarvalPlayers Matrix, as larval births
% are reliant on nest cells, while adult existance is not.

% NestCell existance is recorded in column 1 of LarvalPlayers.-

% At every 5th time step, we build 3 new nest cells.

QueenPresent = find(~isnan(AdultPlayers(1, 1, :))); % Determine which nests 
% are active.
% No issue with skipping nests because all active nests are in the first
% layers

if mod(Time, 1) == 0 % Nest Building only happens every 5th time step.
for CurrentNest = 1:length(QueenPresent) % Loop over nests with a queen present

    NestCellsPresent = sum(~isnan(LarvalPlayers(:, 1, CurrentNest)), 1) ; % Number of 
% cells present

    RemainingCellSpace = MaxNestSize - NestCellsPresent ; % Number of cells 
% remaining to be added

    NewCells = min(NestBuild, RemainingCellSpace) ; % Determines how many nest cells 
% to add so that the nest size cannot exceed MaxNestSize.

    for j = 1:NewCells
        LarvalPlayers(NestCellsPresent+j, 1, CurrentNest) = 1; % Add new 
        % nest cells
    end
end
end 

% STATE - Section succesfully adds NestBuild new nest cellnew nest cells to existing nests at
% every 5th time step. 
% If mod(Time, 5) ~= 0, a new nest cells are not added.
% No issues when the nest has reached maximum nest size.

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Nest Building'])
    error('NaN found, stopping')
end 

%% Larval Ageing 

QueenPresent = 0 ;

QueenPresent = find(~isnan(AdultPlayers(1, 1, :)));

% Larval Aging.
for CurrentNest = 1:length(QueenPresent) % Identify nest.

    % Age larvae.
    CurrentLarvae = find(~isnan(LarvalPlayers(:, 2, CurrentNest))) ; % Identify 
    % existing larvae
    LarvalPlayers(CurrentLarvae, 2, CurrentNest) = LarvalPlayers(CurrentLarvae, 2, CurrentNest) + 1;
end 


% STATE - Section succesfully ages larvae by 1 every time step.

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Larval Ageing'])
    error('NaN found, stopping')
end 

%% Larval Birth.
% Same approach as nest building.

% Larvae are born every 3 time steps, larvae require a nest cell to be born
% in.

if mod(Time, 1) == 0  
    QueenPresent = find(~isnan(AdultPlayers(1, 1, :))); % Identify active 
    % nests
    
    for CurrentNest = 1:length(QueenPresent) % Loop over nests with a queen 
        % present
        AvailableCellsIdx = find(~isnan(LarvalPlayers(:, 1, CurrentNest)) & isnan(LarvalPlayers(:, 2, CurrentNest)));
        numAvailableCells = length(AvailableCellsIdx) ; 
        LarvaeToAdd = min(LarvalBirths, numAvailableCells) ;

    for NewLarvae = 1:LarvaeToAdd
        LarvalPlayers(AvailableCellsIdx(NewLarvae), 2, CurrentNest) = 1;

    end      
    end 
end


% STATUS - Section succesfully adds new larvae to existing nest cells.
% No issue if all nest cells are taken.

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Larval Birth'])
    error('NaN found, stopping')
end 


%% Larval Inheritence:

% Larval Trait Columns:

% Col 3 = Ym intercept (-10 to 10)
% Col 4 = Yp intercept (-10 to 10)
% Col 5 = Ym slope (-10 to 10)
% Col 6 = Yp slope (-10 to 10)
% Col 7 = Y intercept phenotype
% Col 8 = Y slope phenotype

% Col 9 = Xm intercept (-10 to 10)
% Col 10 = Xp intercept (-10 to 10)
% Col 11 = Xm slope (-10 to 10)
% Col 12 = Xp slope (-10 to 10)
% Col 13 = X intercept phenotype
% Col 14 = X slope phenotype

for CurrentNest = 1:length(QueenPresent)
    NewLarvae = find(LarvalPlayers(:, 2, CurrentNest) == 1) ;
    numLarvae = length(NewLarvae) ; 

    if numLarvae > 0
        % Paternal Inheritance
        % All paternal alleles are definitely inherited.
        YpIntercept = AdultPlayers(1, 24, CurrentNest) ;
        YpSlope = AdultPlayers(1, 25, CurrentNest) ;
        XpIntercept = AdultPlayers(1, 26, CurrentNest) ;
        XpSlope = AdultPlayers(1, 27, CurrentNest) ;
        
        for i = 1:numLarvae
            LarvalPlayers(NewLarvae(i), 4, CurrentNest) = YpIntercept ;
            LarvalPlayers(NewLarvae(i), 6, CurrentNest) = YpSlope ;
            LarvalPlayers(NewLarvae(i), 10, CurrentNest) = XpIntercept ;
            LarvalPlayers(NewLarvae(i), 12, CurrentNest) = XpSlope ;
        end

        % Maternal Inheritance
        for i = 1:numLarvae
            % Each maternal allele has a 0.5 probability of inheritance.
            YmIntercept = randi([1, 2]) ;
            YmSlope = randi([3, 4]) ;
            XmIntercept = randi([7, 8]) ;
            XmSlope = randi([9, 10]) ;

            LarvalPlayers(NewLarvae(i), 3, CurrentNest) = AdultPlayers(1, YmIntercept, CurrentNest) ;
            LarvalPlayers(NewLarvae(i), 5, CurrentNest) = AdultPlayers(1, YmSlope, CurrentNest) ;
            LarvalPlayers(NewLarvae(i), 9, CurrentNest) = AdultPlayers(1, XmIntercept, CurrentNest) ;
            LarvalPlayers(NewLarvae(i), 11, CurrentNest) = AdultPlayers(1, XmSlope, CurrentNest) ;
        end 

        % Poisson-based Mutation
        % Generate mutation magnitudes from Poisson distribution
        % Lambda parameter controls the distribution shape
        % Smaller lambda = more individuals with very small mutations
        
        % Generate Poisson random numbers for mutation magnitudes
        poissonMutations = poissrnd(lambda, numLarvae, 4);
        
        % Scale the Poisson values to get actual mutation sizes
        % Convert to actual mutation values with random direction
        mutationScale = Mutation ; % Scale factor to control maximum mutation size
        
        % Create mutation matrix with random directions (+/-)
        mutations = zeros(numLarvae, 4);
        for i = 1:numLarvae
            for j = 1:4
                % Use Poisson value to determine mutation magnitude
                mutationMagnitude = poissonMutations(i, j) * mutationScale;
                % Random direction (+ or -)
                mutationDirection = 2 * (rand() > 0.5) - 1;
                mutations(i, j) = mutationMagnitude * mutationDirection;
            end
        end
    
        % Apply mutations to all genic values
        for i = 1:numLarvae
            LarvalPlayers(NewLarvae(i), 3:6, CurrentNest) = LarvalPlayers(NewLarvae(i), 3:6, CurrentNest) + mutations(i,:) ;
            LarvalPlayers(NewLarvae(i), 9:12, CurrentNest) = LarvalPlayers(NewLarvae(i), 9:12, CurrentNest) + mutations(i,:);
            % Assign new larvae a nutrition of 0.
            LarvalPlayers(NewLarvae(i), 15, CurrentNest) = 0 ;
        end
    end 
end

% Phenotype calculation
LarvalPlayers(:, 7, :) = mean(LarvalPlayers(:, 3:4, :), 2) ;
LarvalPlayers(:, 8, :) = mean(LarvalPlayers(:, 5:6, :), 2) ;
LarvalPlayers(:, 13, :) = mean(LarvalPlayers(:, 9:10, :), 2) ; 
LarvalPlayers(:, 14, :) = mean(LarvalPlayers(:, 11:12, :), 2) ;

% STATUS - Should work.

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Larval Inheritance'])
    error('NaN found, stopping')
end 

%% Foraging.

% If no workers are present, the queen 'forages' with no risk to herself.
% Practically, this means larvae on the nest receive a small amount,
% PreWorkerForaging, of food before workers are present.

QueenPresent = find(~isnan(AdultPlayers(1, 1, :)));

CurrentNestFood = zeros(1, length(QueenPresent)) ; % CurrentNestFood will 
% store each nests total food (brought in by foraging).

for CurrentNest = 1:length(QueenPresent)
    Workeridx = find(AdultPlayers(:, 15, CurrentNest) == 1) ; % Identify workers
    if isempty(Workeridx)
        CurrentNestFood(CurrentNest) = PreWorkerForaging ;
        % If no workers are present, the queen forages.
    else
    WorkerNumber = length(Workeridx) ;
    CurrentNestFood(CurrentNest) = a*(1-exp(-h*WorkerNumber))/MaxLarvaeAge ; 
    % WorkerNumber defines how muchfood a nest receives.
    end
end


% STATUS - Section succesfully calculates the food foraged per nest at
% each time point (I think, definitely needs more checking).

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Foraging'])
    error('NaN found, stopping')
end


%% Worker Death.
% After each foraging trip, each worker has a WorkerDeathRate chance of
% dying.

QueenPresent = find(~isnan(AdultPlayers(1, 1, :)));

for CurrentNest = 1:length(QueenPresent)
    Workeridx = find(AdultPlayers(:, 15, CurrentNest) == 1) ; 
    WorkerDeath = rand(length(Workeridx), 1) ; % Generate random number between 0 and 1 for each worker.
    DeadWorkers = Workeridx(WorkerDeath < WorkerDeathRate) ; % Worker dies if their random number < WorkerDeathRate.
    % Remove dead workers:
    if ~isempty(DeadWorkers)
        AdultPlayers(DeadWorkers, :, CurrentNest) = NaN;
    end
end

% Implements worker death across all nests - should limit nest size
% organically.

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Worker Death'])
    error('NaN found, stopping')
end 


%% Dividing Food Between Larvae.

% Food is divided amoungst existing larvae in a normal distribution.
% Food is stored in LarvalPlayers col 15

QueenPresent = find(~isnan(AdultPlayers(1, 1, :)));

% Set fixed positions from the disribution for each nest cell.
maxLarvae = size(LarvalPlayers, 1) ;
FixedQuantiles = linspace(0.01, 0.99, maxLarvae) ; 

for CurrentNest = 1:length(QueenPresent)
    LarvaePresent = find(~isnan(LarvalPlayers(:, 2, CurrentNest))) ;
    numLarvae = length(LarvaePresent) ; % Count larvae on each nest.

    % Generate food distribution using beta distribution
    % Nest cells have fixed positions on the distribution.
    DistributedFood = betainv(FixedQuantiles(LarvaePresent), Simulation_Parameters{SimID, 3}, Simulation_Parameters{SimID, 4}) ; 
    
    % Normalize so the total sums to 1 (proportional distribution)
    DistributedFood = DistributedFood/sum(DistributedFood) ; 
    
    % Scale by the actual food available to this nest
    DistributedFood = DistributedFood * CurrentNestFood(CurrentNest) ;

    for i = 1:numLarvae
        CurrentLarvae = LarvaePresent(i) ;
        NewFood = LarvalPlayers(CurrentLarvae, 15, CurrentNest) + DistributedFood(i) ;
        LarvalPlayers(CurrentLarvae, 15, CurrentNest) = min(1, max(0, NewFood)) ;
    end
end

% STATUS - Section succesfully assignes individual larvae with a proportion
% of food from CurrentNestFood in a normal distribution.
% Allocates food to larvae succesfully if there are gaps between larvae.

if isnan(AdultPlayers (1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Dividing Food Between Larvae'])
    error('NaN found, stopping')
end 

%% Record Larval Food Values.

% Record all larval food values.
%AllCurrentFoodValues = [];

%for CurrentNest = 1:size(LarvalPlayers, 3)
%    LarvaePresent = find(~isnan(LarvalPlayers(:, 2, CurrentNest)));
%    if ~isempty(LarvaePresent)
%        CurrentFoodValues = LarvalPlayers(LarvaePresent, 15, CurrentNest);
%        AllCurrentFoodValues = [AllCurrentFoodValues; CurrentFoodValues];
%    end
%end
%LarvalFoodOverTime = [LarvalFoodOverTime; AllCurrentFoodValues];


% Record maximum age larval food values.
%MaxAgeFoodValues = [];

%MaxAgeFoodValues = [];
%for CurrentNest = 1:size(LarvalPlayers, 3)
%    LarvaePresent = find(~isnan(LarvalPlayers(:, 2, CurrentNest)));
%    if ~isempty(LarvaePresent)
%        % Find larvae that have reached MaxLarvaeAge
%        MaxAgeLarvae = find(LarvalPlayers(LarvaePresent, 2, CurrentNest) == MaxLarvaeAge); 
%        if ~isempty(MaxAgeLarvae)
%            MaxAgeFoodValues = [MaxAgeFoodValues; LarvalPlayers(LarvaePresent(MaxAgeLarvae), 15, CurrentNest)];
%        end
%    end
%end
%MaxLarvalFoodOverTime = [MaxLarvalFoodOverTime; MaxAgeFoodValues];
%% Larval Donation

QueenPresent = find(~isnan(AdultPlayers(1, 1, :))) ;

% Calculate Larval Donation.
for CurrentNest = 1:length(QueenPresent) 
    Gyneidx = find(AdultPlayers(:, 15, CurrentNest) == 0) ; % Identify 
    % gynes (and queen)
    numGynes = length(Gyneidx) ;

    Larvaeidx = find(~isnan(LarvalPlayers(:, 2, CurrentNest)) & LarvalPlayers(:, 2, CurrentNest) > LarvaeDonationAge) ; % Identify 
    % larvae old enough to donate.
    numLarvae = length(Larvaeidx) ; 
    for CurrentLarvaeIndex = 1:numLarvae
        CurrentLarvae = Larvaeidx(CurrentLarvaeIndex) ;
        % Calculate proportion a larva donates 
        % proportion = x slope * (nutrition - 0.5) + x intercept
        CurrentLarvaeDonationProportion = min(1, max(0, ...
            LarvalPlayers(CurrentLarvae, 14, CurrentNest) .* (LarvalPlayers(CurrentLarvae, 15, CurrentNest) - 0.5) + LarvalPlayers(CurrentLarvae, 13, CurrentNest))) ;
        % Calculate absolute value of donation.
        CurrentLarvaeDonation = CurrentLarvaeDonationProportion * LarvalPlayers(CurrentLarvae, 15, CurrentNest) ;
        LarvalPlayers(CurrentLarvae, 16, CurrentNest) = CurrentLarvaeDonation ;
        % Record Donation Proportion
        LarvalPlayers(CurrentLarvae, 17, CurrentNest) = CurrentLarvaeDonationProportion ;
        % Record Nutrition Before Donation
        LarvalPlayers(CurrentLarvae, 18, CurrentNest) = LarvalPlayers(CurrentLarvae, 15, CurrentNest) ;
        % Give donation to gynes evenly.
        DonationPerGyne = CurrentLarvaeDonation/numGynes ;
        AdultPlayers(Gyneidx, 13, CurrentNest) = min(1, max(0, AdultPlayers(Gyneidx, 13, CurrentNest) + DonationPerGyne));
        % Remove donation from larvae
        LarvalPlayers(CurrentLarvae, 15, CurrentNest) = LarvalPlayers(CurrentLarvae, 15, CurrentNest) - CurrentLarvaeDonation ; 
    end 
end 

%% Adult Ageing.

QueenPresent = find(~isnan(AdultPlayers(1, 1, :)));

% Adult Aging.
for CurrentNest = 1:length(QueenPresent) % Identify nest.

    % Age adults.
    CurrentAdult = find(~isnan(AdultPlayers(:, 20, CurrentNest))) ; % Identify 
    % existing adults
    AdultPlayers(CurrentAdult, 20, CurrentNest) = AdultPlayers(CurrentAdult, 20, CurrentNest) + 1;

end 

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Adult Ageing'])
    error('NaN found, stopping')
end 

%% Larval to Adult Maturation.

% Calculate maximum number of new adults  across the nests.
NewAdultsPerNest = zeros(1, length(QueenPresent));
for CurrentNest = 1:length(QueenPresent) % Identify nest.
    NewAdultsPerNest(CurrentNest) = sum(LarvalPlayers(:, 2, CurrentNest) == MaxLarvaeAge) ; 
    % Number of new adults on each nest.
end 

% Most new adults to accomodate.
MaxNewAdults = max(NewAdultsPerNest) ; 

% Add new rows to nest to accomodate New Adults.
NewAdultsMatrix = NaN(MaxNewAdults, size(AdultPlayers, 2), size(AdultPlayers, 3)) ; 
AdultPlayers = cat(1, AdultPlayers,NewAdultsMatrix) ; 

% Move New Adults from Larval to Adult Matrix and determine identity
for CurrentNest = 1:length(QueenPresent) % Identify nest.
    for CurrentLarvae = 1:size(LarvalPlayers, 1)
        if LarvalPlayers(CurrentLarvae, 2, CurrentNest) == MaxLarvaeAge
           EmptyAdultSpace = find(isnan(AdultPlayers(:, 1,CurrentNest)), 1, 'first') ;
           AdultPlayers(EmptyAdultSpace, 1:12, CurrentNest) = LarvalPlayers(CurrentLarvae, 3:14, CurrentNest) ;
           AdultPlayers(EmptyAdultSpace, 14, CurrentNest) = max(0, LarvalPlayers(CurrentLarvae, 15, CurrentNest) - MetCost) ;
           LarvalPlayers(CurrentLarvae, 2:15, CurrentNest) = NaN ; 
           % Amount donated by larvae is stored in col 21 of AdultPlayers
           AdultPlayers(EmptyAdultSpace, 22, CurrentNest) = LarvalPlayers(CurrentLarvae, 17, CurrentNest) ;
           % Proportion donated by larvae is stored in col 22 of AdultPlayers.
           AdultPlayers(EmptyAdultSpace, 23, CurrentNest) = LarvalPlayers(CurrentLarvae, 18, CurrentNest) ;
           % Larval 5th instar nutrition is stored in column 23 of AdultPlayers.
           AdultPlayers(EmptyAdultSpace, 21, CurrentNest) = LarvalPlayers(CurrentLarvae, 16, CurrentNest) ;
           % Phenotype = y slope * (nutrition - 0.5) + y intercept
           AdultPlayers(EmptyAdultSpace, 15, CurrentNest) = rand(1) < min(1, max(0, ( ...
               (AdultPlayers(EmptyAdultSpace, 6, CurrentNest) .* (AdultPlayers(EmptyAdultSpace, 14, CurrentNest) - 0.5) + AdultPlayers(EmptyAdultSpace, 5, CurrentNest))))) ; 
           % Response to food.  Gives the phenotype - only calculated for new adults.
           % if f(food) > rand number, individual is a worker.
           AdultPlayers(EmptyAdultSpace, 20, CurrentNest) = 1 ; % Adult age = 1
           AdultPlayers(EmptyAdultSpace, 13, CurrentNest) = 0 ; % Set new adult's 
           % adult nutrition to 0.
        end
    end 
end 

% STATE - Section succesfully ages larvae.
% Larvae with an age greater than MaxLarvaeAge are moved to AdultPlayers.
% Gynes are based on a phenotypic response to food, such that a linear
% function dependent on nutrition (immediately following emergence)
% gives the probability of becoming a gyne. 
% Col 14 = 1 indicates a worker.
% Col 14 = 0 indicates a gyne.

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Larval to Adult Maturation'])
    error('NaN found, stopping')
end 

%% Fitness Calculations.

% Fitness is based entirely off of nutrition.
% Fitness value is dependent on the selecton differential.

% Effects of each life stage on fitness are given by:
% [ BetaL + (1 - BetaL)NL ] * [ BetaA + (1 - BetaA)NA ]
% or, if BetaA = 1 - BetaL ,
% [ BetaL + (1 - BetaL)NL ] * [ (1 - BetaL) + (1 - (1-BetaL))NA ]

AdultPlayers(:, 17, :) = Simulation_Parameters{SimID, 1} + (1 - Simulation_Parameters{SimID, 1}).*AdultPlayers(:, 14, :) ;

AdultPlayers(:, 18, :) = Simulation_Parameters{SimID, 2} + (1 - Simulation_Parameters{SimID, 2}).*AdultPlayers(:, 13, :) ;


% Calculate Fitness

AdultPlayers(:, 16, :) = (1-exp(-2*AdultPlayers(:, 17, :))).*(1-exp(-2*AdultPlayers(:, 18, :))) ;

% Food only goes to gynes, so only gynes will get a fitness. Not that this actually
% matters just confused me for a second.

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Fitness Calculations'])
    error('NaN found, stopping')
end 

%% Age Gynes in Gyne Pool (Before Gyne Pool Creation to Not Age New Gynes)

for CurrentGyne = 1:size(GynePool,1)

    % Age gynes.
    GynePool(CurrentGyne, 20) = GynePool(CurrentGyne, 20) + 1;
end 

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Age Gynes in Gyne Pool'])
    error('NaN found, stopping')
end 



%% Gyne Pool
% To further limit the number of individuals on a nest organically, we say
% that after GyneNatalNest time steps of becoming an adult, a gyne
% disperses and joins the GynePool. After GynePoolMax time steps
% individuals are removed from the GynePool. 
 

AdultPopulation2D = [] ;


QueenNum = sum(~isnan(AdultPlayers(1, 1, :))) ; 

% Only include information about gynes, not empty rows under 'mating genic
% value' - so only include columns 1 to 20.
for j = 1:QueenNum
        AdultPopulation2D = vertcat(AdultPopulation2D, AdultPlayers(:, 1:23, j)) ; 
end
% We only consider columns 1 to 20 to exclude 'mated genic values'.
% These will be added again during mating.

DispersingGynes = AdultPopulation2D(AdultPopulation2D(:, 15) == 0 & AdultPopulation2D(:, 20) >= GyneNatalNest + 1 & isnan(AdultPopulation2D(:, 19)), :);
% Conditions to be a dispersing gyne:
% col 15 = 0 (individual is a gyne).
% col 20 >= GyneNatalNest (individual has spent sufficient time on their
% natal nest.
% col 19 = NaN (individual is not a queen; col 19 gives nest age only for queens).

% Dispersing gynes must be a) a gyne, b) spent the necessary time on 
% their natal nest
DispersingGynes(:, 20) = 0 ; % Give dispersing gynes a time spent in the 
% GynePool of 0.

GynePool = vertcat(GynePool, DispersingGynes) ; % Add dispersing gynes 
% GynePool. 

% Remove gynes which have dispersed from AdultPlayers.

for CurrentNest = 1:QueenNum
    CurrentNestLength = size(AdultPlayers(2:end, :, CurrentNest), 1) ; 
    % disregard first row to not remove queen.
    for CurrentAdult = 2:CurrentNestLength
        if AdultPlayers(CurrentAdult, 15, CurrentNest) == 0 && AdultPlayers(CurrentAdult, 20, CurrentNest) >= GyneNatalNest+1 && isnan(AdultPlayers(CurrentAdult, 19, CurrentNest)) 
            AdultPlayers(CurrentAdult, :, CurrentNest) = NaN ;
        end
    end 
end 
% Successfully removes gynes which are dispersing.

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Gyne Pool'])
    error('NaN found, stopping')
end 


%% Removing Gynes from GynePool.

for CurrentGyne = 1:size(GynePool, 1)
    % Age gynes.
    if GynePool(CurrentGyne, 20) > GynePoolOverStayedWelcome
    GynePool(CurrentGyne, :) = NaN ;
    end 
end 

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Removing Gynes from GynePool'])
    error('NaN found, stopping')
end 

%% Removing Gynes Based on Fitness 

%maxFitness = (1 - exp(-2))^2;
%mortalityStrength = 3; % Adjust this: higher = stronger selection

%for CurrentGyne = 1:size(GynePool, 1)
%    normalizedFitness = GynePool(CurrentGyne, 16) ;
%    deathProbability = (1 - normalizedFitness)^mortalityStrength;
    
%    if rand(1) < deathProbability
%        GynePool(CurrentGyne, :) = NaN;
%    end
%end
%% Compressing the AdultPlayers and GynePool
% To limit the matrix size and speed up computation, we remove any NAN
% layers from the matrix such that the matrix rows are the length of the
% maximum number of actve rows across the nests.

% Compress AdultPlayers.
RowsActivePerNest = sum(~isnan(AdultPlayers(:, 1, :)), 1) ;

MaxRows = max(RowsActivePerNest) ;

CompressedAdultPlayers = nan(MaxRows, 27, NestSites) ;

for CurrentNest = 1:NestSites
    ActiveRows = ~all(isnan(AdultPlayers(:, :, CurrentNest)), 2) ;
    numActiveRows = sum(ActiveRows) ;
    CompressedAdultPlayers(1:numActiveRows, :, CurrentNest) = AdultPlayers(ActiveRows, :, CurrentNest) ;
end

AdultPlayers = CompressedAdultPlayers ;

% Compress GynePool.

RowsActiveGynePool = ~isnan(GynePool(:, 1)); % Active rows are those where column 1 is not NaN
numRowsActiveGynePool = sum(RowsActiveGynePool); % Count the active rows

CompressedGynePool = nan(numRowsActiveGynePool, 23); 
CompressedGynePool(1:numRowsActiveGynePool, :) = GynePool(RowsActiveGynePool, :);

GynePool = CompressedGynePool;   

if isnan(AdultPlayers(1, 1, 1:5))
    disp(['NaN at time', num2str(Time), 'in Compressing the AdultPlayers and GynePool'])
    error('NaN found, stopping')
end 

% Plot Gyne Population Fitnesses:

                if mod(Time, CompetingTime) == 0

                    %% Male Production. 

% We mate all the gynes in the pool with males from nests which are active
% the same time step a gyne disperses from her natal nest.

Males = nan(1, 4, QueenNum) ;

% Male columns:
% Col 1 - Y intercept
% Col 2 - Y slope
% Col 3 - X intercept
% Col 4 - X slope


for CurrentNest = 1:QueenNum
% Y intercept
Males(1, 1, CurrentNest) = AdultPlayers(1, randi([1,2]), CurrentNest) ;

% Y slope
Males(1, 2, CurrentNest) = AdultPlayers(1, randi([3,4]), CurrentNest) ;

% X intercept
Males(1, 3, CurrentNest) = AdultPlayers(1, randi([7,8]), CurrentNest) ;

% X slope
Males(1, 4, CurrentNest) = AdultPlayers(1, randi([9,10]), CurrentNest) ;
end

Males = reshape(Males, [4, QueenNum])' ;
%% TEST
for CurrentMale = 1:size(Males, 1)
    if any(isnan(Males(CurrentMale, :)))
        Males(CurrentMale, :) = 0;
    end
end % NaN values not sneaking in through male production somehow.

%% Mate Gynes.

% Randomly mix males and gynes so mating is random
MalesMixed = randperm(size(Males, 1)) ;
GynePoolMixed = randperm(size(GynePool, 1)) ;

numPairs = size(GynePool, 1);
MatedGynes = zeros(numPairs, size(GynePool, 2) + size(Males, 2));

for i = 1:numPairs
    % Select the male index
    maleIdx = MalesMixed(mod(i-1, size(Males, 1)) + 1);
    
    % Select the gyne index
    gyneIdx = GynePoolMixed(i);
    
    % Combine the data
    MatedGynes(i, 1:size(GynePool, 2)) = GynePool(gyneIdx, :);
    MatedGynes(i, size(GynePool, 2)+1:end) = Males(maleIdx, :);
end

% Each Gyne is now mated with a male.

%% Nest Failure.
% Nests are failed stochastically, such that every CompetingTime time steps
%, NestFailureRate of nests are failed.

% Mix nests randomly.

NestMixOrder = randperm(size(LarvalPlayers, 3)) ;
   
LarvalPlayersMixed = LarvalPlayers(:, :, NestMixOrder);
AdultPlayersMixed = AdultPlayers(:, :, NestMixOrder);



LarvalPlayersMixed(:, :, 1:round(NestFailureRate * size(LarvalPlayersMixed, 3))) = NaN;
AdultPlayersMixed(:, :, 1:round(NestFailureRate * size(AdultPlayersMixed, 3))) = NaN;

% Fail nests beyond maximum nest age. 

TooOldidx = find(AdultPlayersMixed(1, 19, :) > MaxNestAge) ;
AdultPlayersMixed(:, :, TooOldidx) = NaN ;
LarvalPlayersMixed(:, :, TooOldidx) = NaN ;


% These first two loops are separates to ensure nests are not failed then
% mixed then failed then mixed etc...

% Count the number of available nests.
AvailableNestsidx = find(isnan(AdultPlayersMixed(1, 1, :))) ;
AvailableNests = length(AvailableNestsidx) ;

% First some number of AdultPlayersMixed nests are now failed.

% Good to note that nest failure is applied to all nest sites, such that
% nest sites which are not active are still 'failed'.

% That being said, AvailableNests just counts the number of nest sites not
% active. x nests may be failed but, if not all nests are active x + y
% nests are available (y being the number of already available nests).



%% Selecting Founding Gynes.
% Gynes are selected based on fitness.

% Remove first row of MatedGynes as it is all NAN values. 

% Remove Gynes with fitness = 0, this ruins data sampling.
 
ValidMatedGynes = find(MatedGynes(:, 16) > 0) ; % There are no gynes being 
% produced with negative values anyway, remove this line to check.
% This might not be true now if using a multiplicative fitness function. 

MatedGynes = MatedGynes(ValidMatedGynes, :) ;

NumGynes = min(AvailableNests, size(MatedGynes, 1)) ;

% For some reason datasample does not work with 1 weight, so we check if
% there is only 1 column.
if size(MatedGynes, 1) == 1
    % Only one row, just use it directly
    FoundingGynes = MatedGynes;
else
    % Multiple rows, proceed with datasample
    % Use a threshold to avoid sampling low-quality gynes simply due to their
    % abundance.
    FitnessThreshold = quantile(MatedGynes(:, 16), 0.8); % top 50%
    %FitnessThreshold = 0 ;
    ViableGynes = MatedGynes(MatedGynes(:, 16) >= FitnessThreshold, :);
    FoundingGynes = datasample(ViableGynes, NumGynes, 'Replace', false, 'Weights', ViableGynes(:, 16));
end

FoundingGynes(:, 19) = 0 ; % Give new nests an age of 0.


%% Founding New Nests.

% Reshape FoundingGynes so that each gyne exists on a separate layer.
FoundingGynesNests = reshape(FoundingGynes', [1, 27, NumGynes]) ;

for i = 1:NumGynes
    AdultPlayersMixed(1, :, AvailableNestsidx(i)) = FoundingGynesNests(1, :, i) ;
end 

% There may be a gap. It is possible that NumGynes<AvailableNests.
% We now restructure the matrix so all active nests are at the beginning.



%% Restructure Matrices.
% so that active nests are at the beginning.

ActiveNestsidx = find(~isnan(AdultPlayersMixed(1, 1, :))) ;

% We can now recreate AdultPlayers & LarvalPlayers; all the necessary
% information is in the mixed matrices.§

AdultPlayers = NaN(size(AdultPlayersMixed, 1), 27, NestSites) ;

LarvalPlayers = NaN(MaxNestSize, 18, NestSites) ;

for CurrentNest = 1:length(ActiveNestsidx)
    AdultPlayers(:, :, CurrentNest) = AdultPlayersMixed(:, :, ActiveNestsidx(CurrentNest)) ;
end 

for CurrentNest = 1:length(ActiveNestsidx)
    LarvalPlayers(:, :, CurrentNest) = LarvalPlayersMixed(:, :, ActiveNestsidx(CurrentNest)) ;
end 

% All active nests are at the start of the layers.


                end
%% Record Population Genic Values.


% Instead of mean values (which may fuck up because of NaNs or somehting i
% dont know) use queen genic value.

MeanAlleleRecord(Time, 1) = mean(AdultPlayers(1, 5, :), 3, 'omitnan') ; 
MeanAlleleRecord(Time, 2) = mean(AdultPlayers(1, 6, :), 3, 'omitnan') ; 
MeanAlleleRecord(Time, 3) = mean(AdultPlayers(1, 11, :), 3, 'omitnan') ; 
MeanAlleleRecord(Time, 4) = mean(AdultPlayers(1, 12, :), 3, 'omitnan') ; 


%figure(1);  % Create or activate Figure 1
%set(gcf, 'Name', 'GenicValues');  % Set the nae of the current figure
%plot(MeanAlleleRecord), hold on;
%ylim([-2,2]); 
%colors = ['b', 'r', 'g', 'k'];

%% Record Number of Available Nests (DEBUGGING)

%AvailableNests = sum(isnan(AdultPlayers(1, 1, :)));
%AvailableNestRecord(Time) = AvailableNests;

    end 
        
end

%% Larval Altruism Test.

% Record any instances of a change in gyne nutrition following emergence.



x = linspace(0, 1) ;
WorkerDevelopment = MeanAlleleRecord(1000, 2)*(x - 0.5) + MeanAlleleRecord(1000, 1) ;
LarvalAltruism = MeanAlleleRecord(1000, 4)*(x - 0.5) + MeanAlleleRecord(1000, 3) ;
figure;
plot(x, WorkerDevelopment, 'LineWidth', 1.5);
hold on;
plot(x, LarvalAltruism, 'LineWidth', 1.5)
plot(x, zeros(size(x)), '--k', 'LineWidth', 1); % Dashed black line at y=0
plot(x, ones(size(x)), '--k', 'LineWidth', 1);  % Dashed black line at y=1
xlim([0, 1]) ;
ylim([-2, 2]) ;
xlabel('Nutrition')
ylabel('Larval/Adult Altruism')
legend('Worker Development', 'Larval Altruism')
title('Larval and Adult Altruism in Response to Nutrition')
% Plot the entire history of available nest
figure('Name', 'AvailableNests');
plot(1:nTime, AvailableNestRecord, 'LineWidth', 1.5);
xlabel('Time Steps');
ylabel('Number of Available Nests');
title('Available Nests Over Time');
grid on;

% Check GynePool Nutrition
figure('Name','GynePool Adult Nutrition'); hist(GynePool(:, 13)); 
figure('Name','GynePool Larval Nutrition'); hist(GynePool(:, 14)); 

figure('Name','AdultPop Adult Nutrition'); hist(AdultPopulation2D(:, 13))
figure('Name','AdultPop Larval Nutrition'); hist(AdultPopulation2D(:, 14))


figure('Name','FoundingGynes Adult Nutrition'); hist(FoundingGynes(:, 13))
figure('Name','FoundingGynes Larval Nutrition'); hist(FoundingGynes(:, 14))


% Plot Food Distribution Function
betax = linspace(0, 1, 1000) ;
betay = betapdf(betax, Simulation_Parameters{SimID, 3}, Simulation_Parameters{SimID, 4}) ;
figure('Name','FoodDistribution') ;
plot(betax, betay, 'LineWidth', 2) ;
grid on;
xlim([0, 1]) ;
ylim([0, 2]) ;
title('Beta Distribution PDF') ;
xlabel('x') ;
ylabel('Probability Density') ;

histogram(sum(AdultPlayers(:, 15, AdultPlayers(1, 19, :) > 50) == 1, 1, 'omitnan'));
xlabel('Number of Workers');
ylabel('Frequency');
title('Worker Distribution on Nests > Age 50');

figure('Name', 'GyneFitnesses_3D');
scatter3(GynePool(:, 18), GynePool(:, 17), GynePool(:, 16), 'filled');
xlabel('Adult Nutrition (Column 13)');
ylabel('Larval Nutrition (Column 14)');
zlabel('Fitness (Column 16)');
title('3D Relationship: Nutrition Types vs Fitness');
hold on;
scatter3(FoundingGynes(:, 18), FoundingGynes(:, 17), FoundingGynes(:, 16), 'filled', 'color', 'r')
xlim([0,1]);
ylim([0,1]);
grid on;
hold on;

figure('Name', 'GyneFitnesses_3D - Nutrition');
scatter3(GynePool(:, 13), GynePool(:, 14), GynePool(:, 16), 'filled');
xlabel('Adult Nutrition (Column 13)');
ylabel('Larval Nutrition (Column 14)');
zlabel('Fitness (Column 16)');
title('3D Relationship: Nutrition Types vs Fitness');
xlim([0,1]);
ylim([0,1]);
grid on;
hold on;

figure(1);histogram(GynePool(:, 13));

figure(2);histogram(GynePool(:, 14));

histogram(AdultPopulation2D(:, 13));
hold on;
histogram(AdultPopulation2D(:, 14));

histogram(AdultPopulation2D(:, 21));
histogram(GynePool(:, 21))

find(AdultPopulation2D(:, 15) == 1)

% Foraging function:
% Create range of WorkerNumber values
WorkerNumber = 0:0.5:20;
% Calculate CurrentNestFood
CurrentNestFood = a*(1-exp(-h*WorkerNumber))/MaxLarvaeAge ; 
% Plot
figure;
plot(WorkerNumber, CurrentNestFood, 'LineWidth', 2);
grid on;
xlabel('Worker Number');
ylabel('CurrentNestFood');
title('CurrentNestFood vs Worker Number');


figure('Name', 'GyneFitnesses_3D');
scatter3(GynePool(:, 13), GynePool(:, 14), GynePool(:, 16), 'filled');
xlabel('Adult Nutrition (Column 13)');
ylabel('Larval Nutrition (Column 14)');
zlabel('Fitness (Column 16)');
title('3D Relationship: Nutrition Types vs Fitness');
grid on;
hold on;
%c = GynePool(:, 16);  % Use fitness values for coloring
%scatter3(GynePool(:, 13), GynePool(:, 14), GynePool(:, 16), 50, c, 'filled');
%colorbar;
%colormap(turbo);
view(45, 30);
xlim([0 1]);
ylim([0 1]);
[X, Y] = meshgrid(linspace(min(GynePool(:,13)), max(GynePool(:,13)), 20), ...
                  linspace(min(GynePool(:,14)), max(GynePool(:,14)), 20));
Z = griddata(GynePool(:,13), GynePool(:,14), GynePool(:,16), X, Y, 'linear');
surf(X, Y, Z, 'FaceAlpha', 0.7, 'EdgeColor', 'none', 'FaceColor', [0.7, 0.7, 0.7]);
hold on;
scatter3(FoundingGynes(:, 13), FoundingGynes(:, 14), FoundingGynes(:, 16), 'filled', 'r');

hold off;

figure('Name', 'All Larval Nutrition'); histogram(LarvalFoodOverTime(:));
figure('Name', 'Max Age Larval Nutrition'); histogram(MaxLarvalFoodOverTime(:));

figure('Name', 'Combined Nutrtion and Fitness'); scatter(GynePool(:, 13) .* GynePool(:, 14), GynePool(:, 16)); hold on;
scatter(FoundingGynes(:, 13) .* FoundingGynes(:, 14), FoundingGynes(:, 16), 'r');

% Display final allele values
fprintf('Final mean allele values:\n');
fprintf('Y Intercept: %.4f\n', MeanAlleleRecord(end, 1));
fprintf('Y Slope: %.4f\n', MeanAlleleRecord(end, 2));
fprintf('X Intercept: %.4f\n', MeanAlleleRecord(end, 3));
fprintf('X Slope: %.4f\n', MeanAlleleRecord(end, 4));

% Larval nutrition
LarvalPlayers2D = [] ;

for j = 1:NestSites
    LarvalPlayers2D = vertcat(LarvalPlayers2D, LarvalPlayers(:, :, j)) ;
end 
    
figure('Name', 'Larval Nutrition'); histogram(LarvalPlayers2D(:, 15)) ;

figure('Name', 'Larval Donations'); histogram(LarvalPlayers2D(:, 16)) ;

% Larval Nutrition on same age nests:

MaxNestAgeidx = find(AdultPlayers(1, 19, :) > 35);
LarvalPlayersMaxNestAge = LarvalPlayers(:, :, MaxNestAgeidx);

LarvalPlayersMaxNestAge2D = [] ;


for j = 1:length(MaxNestAgeidx)
    LarvalPlayersMaxNestAge2D = vertcat(LarvalPlayersMaxNestAge2D, LarvalPlayersMaxNestAge(:, :, j)) ;
end 

figure('Name', 'Max Nest Age Larval Nutrition'); histogram(LarvalPlayersMaxNestAge2D(:, 15)) ; 

figure(1);histogram(LarvalPlayersMaxNestAge2D(:, 16));

% Larval Nutrition on same nest of same age larvae:

LarvalPlayersMaxNestAgeMaxLarvalAge2D = LarvalPlayersMaxNestAge2D(LarvalPlayersMaxNestAge2D(:, 2) >= 4, :);

figure('Name', 'Max Nest Age Max Larval Age Larval Nutrition'); histogram(LarvalPlayersMaxNestAgeMaxLarvalAge2D(:, 15)) ; 

%% Save an Output File

% Save and export the output to a MAT file:
this_filename_to_use = sprintf('MATLAB_Larval_Altruism_Behavioural_Dim_Output_%d.mat',SimID) ;
save(this_filename_to_use)


% Print report:
"Outputs from this simulation have now been saved in a MAT file."
