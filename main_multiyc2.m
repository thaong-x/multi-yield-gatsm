clear
clc
close all
% This file is the main code for the estimation of Affine Term Structure
% Models (ATSM) with spanned (sp) variables and unspanned (unsp) variables,
% as in:
%
% - Joslin, S., M. Priebsch, and K. J. Singleton. 2012. "Risk premiums in
%   dynamic term structure models with unspanned macro risks." Working
%   paper, Stanford University,
%
% and we also use the canonical specification of:
%
% - Joslin, S., K. J. Singleton, and H. Zhu. 2011. "A new perspective on
%   Gaussian dynamic term structure models." Review of Financial Studies,
%   vol. 24(3), pp. 926-970.
%
% Also, unlike Joslin, Priebsch and Singleton (2012), the code can estimate
% the loadings on the spanned factors for multiple term structures at the
% same time. This ensure an efficient estimation of the paramters c_q,
% phi_q, and sig_q (see below for notations) that are shared by all term
% structures. Term structure are differentiated only by the rho_o and rho_1
% parameters of the short rate dynamics.
%
% The underlying model is as follows:
% 1) The latent factors F_t are assumed to follow a VAR(1) process
%    under the risk-neutral measure Q:
%
%    F_t+1 = c_q + phi_q*F_t + someLowerTriangularMatrix*eps_1,t+1,
%
%    where c_q is forced to be a vector of 0's and phi_q is forced to be
%    diagonal (cf. maximally flexible model of Dai and Singleton (2000):
%
%    - Dai, Q. and K. J. Singleton. 2000."Specification analysis of affine
%      term structure models." Journal of Finance, vol. 55(5), pp. 1943-
%      1978.
%
% 2) The principal components P_t are obtained, as usual, from a rotation
%    of the yields:
%
%    P_t = W*Y_t,
%
%    where W is a matrix containing in line the 2 or 3 first eigenvectors
%    (those associated with the highest eigenvalues) of the
%    variance-covariance matrix of the yields Y_t.
%
%    The principal components P_t (or "spanned" factors) are assumed to
%    follow a VAR(1) augmented with unspanned (macroeconomic) factors M_t
%    under the objective measure P:
%
%    Z_t+1 = c_p + phi_p*Z_t + sig_p*eps_2,t+1,
%
%    where Z_t=[P_t;M_t] (or another ordering) and sig_p is lower
%    triangular (choleski decomposition is imposed throughout the code).
%    However, the principal components are assumed to follow an autonomous
%    VAR(1) process under the risk-neutral measure Q:
%
%    P_t+1 = someColumnVector + someSquaredMatrix*P_t + sig_q*eps_3,t+1,
%
%    where sig_q corresponds to the elements of sig_p that refer to the
%    principal components. Note that sig_p does not refer to a sigma matrix
%    of principal components under the P measure but, rather, to the sigma
%    matrix of the Z_t (by Girsanov theorem, the sigma matrices should be
%    the same under both measures). The notation "sig_p" and "sig_q" is an
%    abuse.
%
% 3) The short rate evolves according to the following affine process under
%    the risk-neutral measure Q:
%
%    r_t = rho_0 + rho_1*F_t,
%
%    with rho_1 being a vector of just ones and zeros that selects how many
%    latent factors are priced. This is to differentiate between different
%    default risks (ratings) of various term structures. For instance,
%    assuming that there are four latent factors, the term structure for a
%    riskfree asset (e.g. American treasury bonds) could select the first
%    two factors with rho_1 = [1,1,0,0], while the term structure for a
%    risky asset of good quality (AAA corporate bonds) could be determined
%    by an additional (third) risk factor with rho_1 = [1,1,1,0], and the
%    term structure of a risky asset of less good quality (BBB corporate
%    bonds) could be priced by all four factors with rho_1 = [1,1,1,1].
%
% 4) Each term structure is determined according the following affine
%    function relating the yields to the principal components:
%
%    Y_t = A + B*P_t,
%
%    where Y_t = [Y_t,n;Y_t,n+1;...;Y_t,n+J], with "n" the maturity of the
%    bond. A is a column vector, B is a matrix. They are called "loadings".
%
% Main authors: Hans Dewachter and Leonardo Iania.
% Modifications: Bruno De Backer.
%
%
%
% This code has been further adapted for the case of multi yield curves.
% Modification: Thao Nguyen.

% Clean previous output


% Keep track of time
time = cputime;

% Turn off all warnings
warning('off','all');

% Change format of printed figures
format bank; % choose: 'bank' to display only 2 figures after the coma

% Enable underscores in names of factors on graphics
set(0,'DefaulttextInterpreter','none')

% Fix the seed for random draws (useful for Bayesian analysis and simulated
% annealing procedures)
seed = 100;
rand('twister',seed)
randn('state',seed)
clear  seed

% Indicate path to file containing functions
addpath(genpath('directories'))
addpath(genpath('data'))
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
display('%        Estimation of Affine Term Structure Models with       %')
display('%                  Unspanned Risks and Default                 %')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 0. Data and Options (user's choices)
%      The options are gathered in a structure, as follows:
%          -> options.modelname = name of the model used to save results
%                                 and figures;
%          -> options.mdl       = options allowed by the model;
%          -> options.nm        = names of the yields, factors, and term
%                                 structures;
%          -> options.est       = estimation method;
%          -> options.simul     = IRFs and scenario analysis.
%          -> options.fig       = whether to print figures or not.
%
%      Additional options can be set in the functions:
%          -> "prmsspannedfactorsfrq.m" for frequentist ML estimation;
%          -> "prmsspannedfactorsbsn.m" for Bayesian estimation.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Specify directory path to original data ---------------------------------
% yields
% The data should be in Excel with dates in the first column and
% maturities labels in the first row. There should be one term
% structure per sheet. All maturities and observation points should be
% the same across term structures. Missing values are not allowed. The
% name of the sheet will be the name of the term structure.
options.dataYieldsDirectory = [pwd,'/data/'];
yield_nature = 'zero-coupon'; % choose: 'par' 'zero-coupon' (par yields will be bootstrapped to zero-coupon yields and saved in same directory)
% THE TRANSFORMATION OF PAR YIELDS INTO ZERO-COUPON YIELDS NEEDS TO BE
% DOUBLE-CHECKED

% unspanned factors
options.dataUnspFactorsDirectory = [pwd,'/data/'];

% scenarios (if no scenario analysis, leave directories as empty
% matrices)
% Only "hard" restrictions (See Doan, Litterman, and Sims, 1986, or
% Luetkepohl, 2011). The horizons for scenarios imposed on different
% variables must be the same. The scenario must start in first line of
% data for all variables for which a scenario is imposed and end at the
% last line. Values of varibles for which no scenario is imposed must
% be -999.
% future paths
%         options.dataScenarPathDirectory = [pwd,'/data/Scenarios_paths.xlsx'];
options.dataScenarPathDirectory = [];
% future structural shocks
%         options.dataScenarShockDirectory = [pwd,'/data/Scenarios_shocks.xlsx'];
options.dataScenarShockDirectory = [];

% Options names (options.nm) ----------------------------------------------
% term structures
% The best-rated (or riskfree) yields should be ordered first


% Order from safest to riskiest. Each curve j>1 is priced by the factors of
% curve j-1 plus "nsrf_otherRatings" PCs of its spread over curve j-1.
% Later: {'AAA','AA','A','BBB'}.
options.nm.ts{1} = 'EA';       % safest curve (field name in data struct)
options.nm.ts{2} = 'US';       % second curve
options.mdl.nts  = length(options.nm.ts); % number of term structures

options.bootstrap.wantBootstrap = 0;  % 0: no bootstrap; 1: bootstrap after ML optimization (or loading of already estimated parameters, depending on "options.estimationAlreadyDone")
options.est.cutoff = 0;
load dataILS_All
%        j = find(data.(options.nm.ts{1}).month.timenum==datenum('28-June-2019'));

% Common sample across all term structures (same dates required)
commonTime = data.(options.nm.ts{1}).month.timenum(:);
for j = 2:options.mdl.nts
    commonTime = intersect(commonTime, data.(options.nm.ts{j}).month.timenum(:));
end
commonTime = commonTime(1:end-options.est.cutoff);

for j=1:options.mdl.nts
    [~,ix] = ismember(commonTime, data.(options.nm.ts{j}).month.timenum(:));
    jdata.(options.nm.ts{j}).maturities = data.(options.nm.ts{j}).maturities(:,[1:10]);
    jdata.(options.nm.ts{j}).zcy        = data.(options.nm.ts{j}).month.ils_adjusted(ix,[1:10]);
    jdata.(options.nm.ts{j}).year_month = [year(commonTime) month(commonTime)];
    jdata.(options.nm.ts{j}).dates      = jdata.(options.nm.ts{j}).year_month(:,1) + (jdata.(options.nm.ts{j}).year_month(:,2)-1)/12;
    % same maturities required across curves
    if ~isequal(jdata.(options.nm.ts{j}).maturities, jdata.(options.nm.ts{1}).maturities)
        error('Maturities of "%s" differ from those of "%s".', options.nm.ts{j}, options.nm.ts{1});
    end
    if any(isnan(jdata.(options.nm.ts{j}).zcy(:)))
        error('Missing values in yields of "%s" on the common sample.', options.nm.ts{j});
    end
end
clear j ix commonTime

% data = jdata;
clear data
% Options if estimation already done --------------------------------------
options.estimationAlreadyDone = 0; % 1: to use parameters already estimated, 0: to perform estimation
options.mdl.pc_type          = 0; % 0: standard PCA; 1: predefined PCs; 2: hybrid 
options.mdl.mat             	= jdata.(options.nm.ts{1}).maturities;         % must correspond to the names in original yield data file
options.mdl.nmat                = length(options.mdl.mat);           % number of maturities
options.mdl.nst = 0;  % number of term structures, I think
options.mdl.nsrf_bestRating     = 3;                  % number of spanned risk factors (here, principal components) to be extracted from the term structure of bonds with the best rating
options.mdl.nlsp                = 1;                  % number lags for spanned risk factors
options.mdl.nlocalunsp                    = 0;                 % number lags for unspanned risk factors
options.mdl.common_factors                = [1 2 3 4];          % cannot be empty. indicate common factors
options.mdl.country_specific_factors      = [5 6 7];
options.est.lasso                        = 0;                 % number lags for unspanned risk factors
options.mdl.nlunsp                        = 12;                 % number lags for unspanned risk factors
options.mdl.nsrf_otherRatings             = 3;                  % number of spanned risk factors (here, principal components) to be extracted from EACH additional term structure of bonds that have other (less good) ratings
options.mdl.non_fundamental_factors       = [];            % cannot be empty. indicate non-fundamental factors
% rho_1 is NOT set here: it is built automatically in "prmsspannedfactorsfrq.m"
% from nsrf_bestRating / nsrf_otherRatings (nested ratings structure).
options.mdl.lagimpact                     = 1;
options.mdl.freq                          = 12;                 % frequency: number of observations per year (used to scale down rho_0 and rho_1 for annualised rates)
options.mdl.IRFHor                        = 24;                 % impulse response functions horizon for graphs
options.mdl.varDecompHor                  = 24;                 % variance decomposition horizon for graphs
options.mdl.zeroRestrictions              = 0;                  % 0: no zero restrictions; 1: zero restrictions so that country-specific variables do not enter in equations of common and non-fundamental factors; 2: idem as 1 and cross-coefficients of principal components from same dataset is 0
if options.mdl.zeroRestrictions==2
    options.mdl.PC                         = [1 2 3];              % indicate PCs of OIS rates
end
options.mdl.penalty_complex_eigenvalues   = 0;                  % the constraint is valid if the VAR has only 1 lag and all parameters are free. 1: impose that the eigenvalues of "phi" are real numbers (to avoid oscilliating IRFs), 0: no constaint (OLS estimation).

options.mdl.lenza_primiceri  = 1;                    % lenzaprimiceri

% Factor names, in the order [spanned factors, unspanned factors]
pcNames  = {'Level','Slope','Curvature'};
oilNames = {'Oil supply','Commodities demand','Oil specific demand','Inventories'};
k = 0;
for i = 1:options.mdl.nsrf_bestRating
    k = k+1;
    if i <= numel(pcNames)
        options.nm.rf{k} = [options.nm.ts{1},' ',pcNames{i}];
    else
        options.nm.rf{k} = [options.nm.ts{1},' PC',num2str(i)];
    end
end
for j = 2:options.mdl.nts
    for i = 1:options.mdl.nsrf_otherRatings
        k = k+1;
        options.nm.rf{k} = [options.nm.ts{j},' spread PC',num2str(i)];
    end
end
for i = 1:numel(oilNames)
    k = k+1;
    options.nm.rf{k} = oilNames{i};
end
clear k i j pcNames oilNames




% Options name of the model (options.modelname) ---------------------------
% ATTENTION: the code saves the estimation results and figures
% automatically in a folder called "documents". Inside this folder, all
% files (or sub-folders) related to the model will start with
% "options.modelname".
% options.modelname = ['StructuralOilLags/Macro/noConstr',num2str(estOptions.end)];
% Options estimation method (options.est) ---------------------------------
options.est.mthd = 'frequentistMLE'; % choose: 'frequentistMLE' 'Bayesian';
if ~options.estimationAlreadyDone % enter only if estimation needs to be done (otherwise, keep options.est from where you loaded it)
    switch options.est.mthd
        case 'frequentistMLE' % in this case, the code runs a "simulated annealing" (SA) algorithm, then the fminsearch function (Nedler-Mead simplex), then the fminunc function (BFGS algorithm)
            % exemple: options.est.nIterSA = 300000, options.est.nIterFmin = 100000, and options.est.nLoops = 2; takes (+/-) 2.7 hours
            % exemple: options.est.nIterSA = 100000, options.est.nIterFmin = 100000, and options.est.nLoops = 2; takes (+/-) 0.75 hours
            options.est.nIterSA   = 100000; %100000 % max number of initial iterations in the simulated annealing algorithm (used to find the MLE) (see also function "optimix.m")
            options.est.nIterFmin = 100000;  %25000  % max number of iterations and likelihood evaluations allowed for the "fminsearch" and "fminunc" functions
            options.est.nLoops    = 1;      %2      % number of times the 3 algorithms are run, each time using the output of the preceding algorithm. Only valid for joint maximisation (2nd step of estimation).
        case 'Bayesian' % TO BE PROGRAMMED
            options.est.nburn = 100;  % number of "burned" draws discarded to allow for convergence (burn-in phase)
            options.est.nsave = 1000; % number of draws obtained after burn-in phase
    end
end
% options.est.resultsDirectory = [pwd,['/estimationPreCovid/']]; % directory where to store the estimation results
options.est.resultsDirectory = [pwd,['/estimationLenzaPrimiceriStrictPriorsErrorInventory/']]; % directory where to store the estimation results

% Options for the computation of market prices of risk
options.marketPricesRisk.wantMarketPricesRisk = 0; % 1: to compute risk premia, 0: otherwise

% Options for the computation of risk premia ------------------------------
options.riskPremia.wantRiskPremia = 1-options.bootstrap.wantBootstrap; % 1: to compute risk premia, 0: otherwise
if options.riskPremia.wantRiskPremia
    options.riskPremia.holdingPeriod = [12]; % Holding period(s) for which to compute risk premia, to be put in a vector. Ex.: [1 3 5] to compute risk premia for 1, 3, and 5 periods; or [1] to compute them for only 1 period (in the unit of the data frequency: months if data is monthly data). Do not put (much) more than "60".
end

%% Options bootstrap
% options.bootstrap.wantBootstrap = 0;  % 0: no bootstrap; 1: bootstrap after ML optimization (or loading of already estimated parameters, depending on "options.estimationAlreadyDone")
if options.bootstrap.wantBootstrap
    options.bootstrap.user_block_size = 6;
    options.bootstrap.draws     = 5000; %1000 % number of bootstrap draws (number of times history is reconstructed)
    options.bootstrap.nIterSA   = 5000; %2000 % max number of initial iterations in the simulated annealing algorithm at each bootstrap iteration
    options.bootstrap.nIterFmin = 5000;  %500  % max number of iterations and likelihood evaluations allowed for the "fminsearch" and "fminunc" functions at each bootstrap iteration
    options.bootstrap.nLoops    = 1;    %1    % number of times the 3 algorithms are run, each time using the output of the preceding algorithm, at each bootstrap iteration
end

% Options simulations (options.simul) -------------------------------------
% "options.simul.additional_shocks" is to compute IRFs to other shocks than
% 1 standard deviation shocks per factor (computed automatically). The
% number of rows must be equal to the number of factors (spanned +
% unspanned). The order is as in the rotated VAR (so, taking the new
% "order" above into account). The number of columns gives the number of
% additional shocks. The additional shocks are expressed in terms of
% standard deviations.
% ex.: say the model has 5 factors (spanned + unspanned). The factor
%      that you want to shock (be it spanned or unspanned) is in 4th
%      position in the SVAR (so it reacts contemporaneously to all shocks
%      but one). You want to simulate 3 additional shocks on this specific
%      factor (#columns = 3) equal to 1 time the StD, 2 times the StD and 3
%      times the StD. You should enter the following matrix:
%      options.simul.additional_shocks = [0 0 0;
%                                         0 0 0;
%                                         0 0 0;
%                                         1 2 3;
%                                         0 0 0];
% If no additional shock is wanted, then enter an empty matrix:
options.simul.additional_shocks = [];


options.simul.wantHistDecomp = 1-options.bootstrap.wantBootstrap; % 1: to perform historical decompositions, 0 otherwise
options.simul.wantIRF        = 1-options.bootstrap.wantBootstrap; % 1: to simulate impulse response functions, 0 otherwise
options.simul.wantVarDecomp  = 1-options.bootstrap.wantBootstrap; % 1: to perform variance decomposition analysis, 0 otherwise

% Options figures (options.fig) -------------------------------------------
options.fig.wantFigures      = 1-options.bootstrap.wantBootstrap; % applies to anything but not IRF. 1: to plot figures, 0: otherwise
options.fig.wantFiguresIRF   = 1-options.bootstrap.wantBootstrap; % applies only to IRF. 1: to plot IRF figures, 0: otherwise
options.fig.wantFiguresSaved = 1-options.bootstrap.wantBootstrap; % 1: to save figures, 0: otherwise
options.fig.figureDirectory  = [options.est.resultsDirectory,['/figures/',strjoin(options.nm.ts,'_')]]; % directory where to save figures



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 1. LOAD DATA
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

display(' ')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
display('Data work and options settings')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')

% Load original yield data and collect maturities names -------------------
switch yield_nature
    case 'par' % par yields will be bootstrapped to zero-coupon yields
        display(' ')
        display('Loading par yield curves...')
        [dataParYieldsTemp, txt] = xlsread(options.dataYieldsDirectory,options.nm.ts{1});
        dataParYields(:,:,1) = dataParYieldsTemp(:,2:end);
        for i = 2:options.mdl.nts
            dataParYieldsTemp= xlsread(options.dataYieldsDirectory,options.nm.ts{i});
            dataParYields(:,:,i) = dataParYieldsTemp(:,2:end);
        end
        clear dataParYieldsTemp
        display(' ')
        display('    ...done.')

        % Collect maturities names in vector "options.nm.mat" (must correspond to "options.mdl.mat" above)
        for i = 1:size(txt,2) % loop over maturities ("-1" because first column of "txt" is occupied by dates)
            options.nm.mat{i} = txt{1,i}; % "1+" because first column of "txt" is occupied by dates
        end

        % Transform par yields into zero-coupon yields and save
        display(' ')
        display('Transforming par yield curves into zero-coupon yield curves...')
        dataZCYields = Main_par2zeroCoupon(dataParYields,options.mdl.mat);
        for i = 1:options.mdl.nts % loop over the number of term structures
            xlswrite('data/Zero_coupon_yields_bootstrapped.xlsx',txt,options.nm.ts{i}); % put dates in first column and maturities' names in first row
            xlswrite('data/Zero_coupon_yields_bootstrapped.xlsx',dataZCYields(:,:,i),options.nm.ts{i},'B2'); % write zerco-coupon yields
        end
        display(' ')
        display('    ...done.')
        clear txt i dataParYields
    case 'zero-coupon'
        display(' ')
        display('Loading zero-coupon yield curves...')
        %         dataParYieldsTemp = load([options.dataYieldsDirectory,options.nm.ts{1}]);
        %         dataZCYields(:,:,1) = dataParYieldsTemp.yields(2:end,1:2:19)/100;
        %         for i = 2:options.mdl.nts
        %             dataParYieldsTemp= xlsread(options.dataYieldsDirectory,options.nm.ts{i});
        %             dataZCYields(:,:,i) =  dataParYieldsTemp(2:end,2:end);
        %         end
        for i = 1:options.mdl.nts
            dataParYieldsTemp = jdata.(options.nm.ts{i}).zcy(1:end,:);
            dataZCYields(:,:,i)  = dataParYieldsTemp(:,1:options.mdl.nmat);
        end
        for i = 1: size(options.mdl.mat,2)
            options.nm.mat{i} = [num2str(options.mdl.mat(i)),'yr'];
        end
        display(' ')
        display('    ...done.')
end


clear yield_nature Yields

%% LOAD BH DATA

% load('bh2023.mat')

data.bh                     = bhdata();
jdata.year_month_unsp = [data.bh.time_second_sample(:,1)+(data.bh.time_second_sample(:,2)-1)/12];
% jdata.(options.nm.ts{1}).year_month
options.est.endSpannedData  = find(jdata.year_month_unsp==jdata.(options.nm.ts{1}).dates(end));
options.est.beginSpannedData = find(jdata.year_month_unsp==jdata.(options.nm.ts{1}).dates(1));
% dp = diff(log(production));
data.unsp     = data.bh.second_sample(options.est.beginSpannedData:options.est.endSpannedData,:);
data.bh.second_sample = data.bh.second_sample(1:options.est.endSpannedData,:);
data.bh.time_second_sample = data.bh.time_second_sample(1:options.est.endSpannedData,:);
data.dates = jdata.(options.nm.ts{1}).year_month(:,1) + (jdata.(options.nm.ts{1}).year_month(:,2)-1)/12;
data.year_month = jdata.(options.nm.ts{1}).year_month;
% data.local = [data.(options.nm.ts{1}).inflation(:,1) data.(options.nm.ts{1}).indProd(:,1)];
data.local = [];
% data.b    = bh.b;
% data.d    = bh.d;
% data.yy1  = bh.y1(1:end-options.est.cutoff,:);
% clear bh
% Collect unspanned factor names (stored in vector "options.nm.rf" after
% names of spanned factors)
options.mdl.nsrf = options.mdl.nsrf_bestRating+options.mdl.nsrf_otherRatings*(options.mdl.nts-1); % total number of spanned risk factors

% Load data for scenario analysis -----------------------------------------
% Future paths given
data.scenar.path = [];
options.ind_scenarPath = [];
if isempty(options.dataScenarPathDirectory)==0 % enter if not empty
    data.scenar.path = [];
    for i = 1:options.mdl.nts
        [dataTemp, txtTemp] = xlsread(options.dataScenarPathDirectory,options.nm.ts{i});
        data.scenar.path    = [data.scenar.path, dataTemp];
    end
    options.ind_scenarPath = find(ismember(txtTempUnsp,txtTemp{2,1}))-1; % ind_scenarPath gives the observation number at which the scenario analysis starts (txtTemp{2,1} is the date at which the counterfactual analysis starts, "-1" because first line in txtTempUnsp contains the names of the variables)
    if isempty(options.ind_scenarPath) % if the date when the scenarios start (txtTemp{2,1}) is not in the dates of the data for unspanned factors (txtTempUnsp), then it is set as the first date after the end of the sample
        options.ind_scenarPath = size(data.unsp,1)+1;
    end

end
% Future structural shocks given
data.scenar.shock = [];
options.ind_scenarShock = [];
if isempty(options.dataScenarShockDirectory)==0 % enter if not empty
    data.scenar.shock = [];
    for i = 1:options.mdl.nts
        [dataTemp, txtTemp] = xlsread(options.dataScenarShockDirectory,options.nm.ts{i});
        data.scenar.shock   = [data.scenar.shock, dataTemp];
    end
    options.ind_scenarShock = find(ismember(txtTempUnsp,txtTemp{2,1}))-1; % ind_scenarShock gives the observation number at which the scenario analysis starts (txtTemp{2,1} is the date at which the counterfactual analysis starts)
    if isempty(options.ind_scenarShock) % if the date when the scenarios start (txtTemp{2,1}) is not in the dates of the data for unspanned factors (txtTempUnsp), then it is set as the first date after the end of the sample
        options.ind_scenarShock = size(data.unsp,1)+1;
    end
    clear dataTemp
end
options.dates = []; % collect dates
clear txtTempUnsp dataTemp txtTemp

% Minor preliminary work --------------------------------------------------
options.mdl.nurf = size(data.unsp,2) + size(data.local,2)  ;                 % number of unspanned risk factors

options.mdl.nfct = options.mdl.nsrf+options.mdl.nurf; % total number of factors (spanned plus unspanned)

% options.mdl.order = [6 7 8 9 10:9+(options.mdl.nlunsp -1)*(options.mdl.nurf-options.mdl.nlocalunsp) 4 5 1 2 3];      % country-specific variables need to be ordered last (so that they don't impact other variables)
% 4 oil factors, each 12 months lag => 48 unspanned factors
% Unspanned (current + lags) first, then ALL spanned factors last, in their
% original order (required by "indicatorsrotationsigma.m").
% With nsrf=3 this is identical to the former [4 5 6 7 8:51 1 2 3].
options.mdl.order = [options.mdl.nsrf+1 : options.mdl.nsrf+(options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp, 1:options.mdl.nsrf];

options.mdl.ord  = zeros(size(options.mdl.order,2));           % "options.mdl.ord" will be a square matrix containing a 1 in each column to indicate the position of each factor (put in column) in the VAR(1), and containing 0 elsewhere

for j=1:size(options.mdl.order,2)
    options.mdl.ord(j,options.mdl.order(j))=1;
end
%


clear order j
mkdir(options.est.resultsDirectory)                   % make directory to store the estimation results
if options.fig.wantFiguresSaved
    mkdir(options.fig.figureDirectory)                % make directory to store figures
end

% Data restructuring ------------------------------------------------------
% Put data on zero-coupon yields in the same matrix
data.ylds = -999*ones(size(dataZCYields,1),options.mdl.nmat*options.mdl.nts);
for i = 1:options.mdl.nts
    data.ylds(:,1+(i-1)*options.mdl.nmat:i*options.mdl.nmat) = dataZCYields(:,1:(options.mdl.nmat),i);
    % (not used in estimation: rho_0 is fixed and k_inf is concentrated out)
    if i == 1
        options.mdl.rho_0(i,1) = mean(dataZCYields(:,1,i));
    else
        options.mdl.rho_0(i,1) = mean(dataZCYields(:,1,i))-mean(dataZCYields(:,1,i-1)); % spread over curve just above
    end

end
clear i

% Display some summary statistics of zero-coupon yields -------------------
Summary_stats = cell(1+options.mdl.nmat,7);
Summary_stats(1,:) = {'Maturities','Mean','StD','Skew','Kurt','Autocorr1','Autocorr3'};
Summary_stats(2:end,1) = num2cell(options.mdl.mat');
for n=1:options.mdl.nts
    Summary_stats(2:end,2) = num2cell(mean(dataZCYields(:,:,n),1)');
    Summary_stats(2:end,3) = num2cell(std(dataZCYields(:,:,n),0,1)');
    Summary_stats(2:end,4) = num2cell(skewness(dataZCYields(:,:,n),0,1)');
    Summary_stats(2:end,5) = num2cell(kurtosis(dataZCYields(:,:,n),0,1)');
    Summary_stats(2:end,6) = num2cell(diag(corr([dataZCYields(2:end,:,n),dataZCYields(1:end-1,:,n)]),options.mdl.nmat));
    Summary_stats(2:end,7) = num2cell(diag(corr([dataZCYields(4:end,:,n),dataZCYields(1:end-3,:,n)]),options.mdl.nmat));
    display(' ')
    fprintf('Summary statistics of zero-coupon yields for "%s":\n',options.nm.ts{n})
    disp(Summary_stats)
end
clear n dataZCYields Summary_stats
W             = PCs_porfolio_weights(data.ylds,options.mdl.nmat,options.mdl.nsrf_bestRating,options.mdl.nsrf_otherRatings,options.nm,options.fig);
if options.mdl.pc_type==2 % hybrid between option 0 and 1
    options.mdl.w = 0*W;
    options.mdl.w(1,5) = 0;
    options.mdl.w(1,1:10) = [1:10]/sum([1:10]);
    f1 = mean(data.ylds(:,5:end),2);
    [a b c] = pca(data.ylds - repmat(data.ylds*options.mdl.w(1,1:10)',1,10));
    options.mdl.w(2,:) = a(:,1)';
    options.mdl.w(3,:) = a(:,2)';
    %     options.mdl.w(3,options.mdl.mat==1) = 1;
    %     options.mdl.w(3,find(options.mdl.mat==5)) = -2;
    %     options.mdl.w(3,end) = 1;
elseif options.mdl.pc_type==1 % pre-specified economic factors
    options.mdl.w = 0*W;
    options.mdl.w(1,:) = 1/options.mdl.nmat; % average yield
    options.mdl.w(2,1) = -1; % long minus short yield
    options.mdl.w(2,end) =1;
    options.mdl.w(3,1) = 1; % butterfly: short minus 2 medium plus long
    options.mdl.w(3,find(options.mdl.mat==5)) = -2;
    options.mdl.w(3,end) = 1;
else
    options.mdl.w = W;
end
% Construction of portfolios W --------------------------------------------
%W = [W(1:2,:);W(4,:);W(3,:)]; % TEST
% options.mdl.w(2,:) = (1-options.mdl.mat/sum(options.mdl.mat))/sum((1-options.mdl.mat/sum(options.mdl.mat)));
% options.mdl.w(3,:) = (1-options.mdl.mat/sum(options.mdl.mat))/sum((1-options.mdl.mat/sum(options.mdl.mat)));
% options.mdl.w(1,:) = 1/options.mdl.nmat;


clear W
data.sp       =  data.ylds*options.mdl.w'; % compute P_t
% Time line for historical decompositions
% options.fig.timeline = (start_date:1/12:end_date)';
options.fig.timeline  = data.dates;

% Some consistency checks -------------------------------------------------
% check whether the number of term structures is natural
if options.mdl.nts~=round(options.mdl.nts)
    display(' ')
    display('ATTENTION: IN THE MAIN FILE "main_sp_uns.m", THE NUMBER OF COLUMNS IN THE MATRIX OF YIELDS IS NOT CONSISTENT WITH THE NUMBER OF MATURITIES: WHEN DIVIDING THE FIRST BY THE SECOND, IT GIVES A NUMBER OF TERM STRUCTURES THAT IS NOT NATURAL.')
end
% data.unsp      = data.unsp(end-size(data.sp,1)+1 - options.mdl.nlunsp:end,:);
clear jdata


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 2. LAUNCH ESTIMATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% [out, prms] = estmobsrv(data,options); % main function of the code
% out.options = options;
% save(fullfile([options.est.resultsDirectory],[options.nm.ts{1}]),'out')


%%


% Launch bootstrap --------------------------------------------------------
if options.bootstrap.wantBootstrap == 1
    options.simul.wantHistDecomp = 0; % 1: to perform historical decompositions, 0 otherwise
    options.simul.wantIRF        = 0; % 1: to simulate impulse response functions, 0 otherwise
    options.simul.wantVarDecomp  = 0; % 1: to perform variance decomposition analysis, 0 otherwise

    % Options figures (options.fig) -------------------------------------------
    options.fig.wantFigures      = 0; % applies to anything but not IRF. 1: to plot figures, 0: otherwise
    options.fig.wantFiguresIRF   = 0; % applies only to IRF. 1: to plot IRF figures, 0: otherwise
    options.fig.wantFiguresSaved = 0; % 1: to save figures, 0: otherwise
    options.bootstrap.wantBootstrap = 0;
    [out, prms] = estmobsrv(data,options); % main function of the code
    options.bootstrap.wantBootstrap = 0;
    out.options = options;
    % load(fullfile([options.est.resultsDirectory],[options.nm.ts{1}]),'out')
    options.est.nIterSA   = options.bootstrap.nIterSA ; %100000 % max number of initial iterations in the simulated annealing algorithm (used to find the MLE) (see also function "optimix.m")
    options.est.nIterFmin = options.bootstrap.nIterFmin;  %25000  % max number of iterations and likelihood evaluations allowed for the "fminsearch" and "fminunc" functions
    options.est.nLoops    = options.bootstrap.nLoops;      %2      % number of times the 3 algorithms are run, each time using the output of the preceding algorithm. Only valid for joint maximisation (2nd step of estimation).
    out.options.bootstrap.draws =options.bootstrap.draws;
    out.options.bootstrap.user_block_size =options.bootstrap.user_block_size;
    display(' ')
    display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
    display('STEP 3: BOOTSTRAP')
    display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
    [bootData] = resampledata(out);
    % now create the input data for the boostraap
    parfor j =1:out.options.bootstrap.draws
        j
        % j =226
        tic
        [outBoot{j}, prms] = estmobsrvboot(data,options,bootData{j}); % main function of the code
        toc
    end
    out.outBoot = outBoot;

    % [out, prms] = estmobsrv(data,options); % main function of the code

    % resample the data

    save(fullfile([options.est.resultsDirectory],[strjoin(options.nm.ts,'_'),'_bootstraap_noBeta']),'out', '-v7.3')
else
    [out, prms] = estmobsrv(data,options); % main function of the code
    out.options = options;
    save(fullfile([options.est.resultsDirectory],[strjoin(options.nm.ts,'_')]),'out')
end



display(' ')
display('...estimation results were saved in:')
display(' ')
fprintf('%s \n',options.est.resultsDirectory)
display(' ')
display ('(see also MATLAB workspace)')

clear prms

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Clean end of code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

display(' ')
display(' ')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
display(' ')
fprintf('-> Total elapsed time to run the entire code: %3.4f hour(s). \n', (cputime-time)/3600);

clear time