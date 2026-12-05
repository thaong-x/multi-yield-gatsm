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

% Clean previous output
clc;
clear all;
close all;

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
options.dataUnspFactorsDirectory = [pwd,'/data/gDelt.mat'];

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
options.nm.ts{1} = 'uk';       % must correspond to sheet name in Excel file of the best-rated bonds (or riskfree bonds)
% UK data: yields curves starting on the 31-12-2001. Maturities 1,1.5,..10


%options.nm.ts{2} = 'Italy';   % must correspond to sheet name in Excel file, choose: 'Belgium' 'France' 'Germany' 'Italy' 'Spain'
% options.nm.ts{3} = 'Germany'; % must correspond to sheet name in Excel file, choose: 'Belgium' 'France' 'Germany' 'Italy' 'Spain'
% options.nm.ts{4} = 'France';  % must correspond to sheet name in Excel file, choose: 'Belgium' 'France' 'Germany' 'Italy' 'Spain'
% options.nm.ts{5} = 'Italy';   % must correspond to sheet name in Excel file, choose: 'Belgium' 'France' 'Germany' 'Italy' 'Spain'
% options.nm.ts{6} = 'Spain';   % must correspond to sheet name in Excel file, choose: 'Belgium' 'France' 'Germany' 'Italy' 'Spain'

% Options if estimation already done --------------------------------------
options.estimationAlreadyDone = 0; % 1: to use parameters already estimated, 0: to perform estimation
    % Specify path to estimated parameters if params already estimated
    if options.estimationAlreadyDone
        options.estimationAlreadyDoneDirectory = [pwd,'/documents/',options.nm.ts{2},'_estimation_100000_25000_2_2000_500_1'];
        load(fullfile([options.estimationAlreadyDoneDirectory],'Options'));  % DO NOT CHANGE (options are re-set below, but not the number of iterations in ML algorithms or number of bootstrap iterations)   
        options.estimationAlreadyDone = 1; % other it can be zero depending on what is loaded at previous line
        options.estimationAlreadyDoneDirectory = [pwd,'/documents/',options.nm.ts{2},'_estimation_100000_25000_2_2000_500_1']; % otherwise might not exist depending on what is loaded        
    end

% Options model (options.mdl) ---------------------------------------------
    % "order" gives the order in the choleski decomposition (lower
    % triangular)
    % ATTENTION THERE IS 1 RULE NOT TO BREAK:
    %     The block of spanned factors must remain ordered as in the
    %     original dataset.
    % ex.: Imagine there are 3 spanned factors and 2 unspanned factors.
    %      Recall also that the columns of the original dataset contains
    %      the spanned factors first and then the unspanned factors. Then,
    %      "order=[5 4 1 2 3]" means that the fifth column of the original
    %      dataset (the second unspanned factor) will be ordered first in
    %      the SVAR(1) (and be the slowliest variable to react to shocks
    %      from other variables), the fourth column of the original dataset
    %      (the first unspanned factor) will be ordered second in the SVAR,
    %      and the three spanned factors will be ordered last.
    %      => "order=[5 4 1 3 2]" is not allowed as the rule is violated
    %      (the 3d spanned factor comes before the 2nd).
options.mdl.mat                           = 1:0.5:10;         % must correspond to the names in original yield data file
options.mdl.nsrf_bestRating               = 4;                  % number of spanned risk factors (here, principal components) to be extracted from the term structure of bonds with the best rating
options.mdl.nsrf_otherRatings             = 0;                  % number of spanned risk factors (here, principal components) to be extracted from EACH additional term structure of bonds that have other (less good) ratings
options.mdl.order                         = [1 2 3 4 5 6]; % country-specific variables need to be ordered last (so that they don't impact other variables)
options.mdl.common_factors                = [1 2 3 4 5 6];          % cannot be empty. indicate common factors
options.mdl.country_specific_factors      = []; 
options.mdl.non_fundamental_factors       = [];            % cannot be empty. indicate non-fundamental factors
options.mdl.rho_1                         = [1 1 1 1 1 1];          % each line of options.mdl.rho_1 corresponds to the "rho_1" (see above) of a term structure. For each line, there must be ones before zeros. E.g.: [1 1 0 0] but not [1 1 0 1].
                                             
options.mdl.freq                          = 12;                 % frequency: number of observations per year (used to scale down rho_0 and rho_1 for annualised rates)
options.mdl.IRFHor                        = 1;                 % impulse response functions horizon for graphs
options.mdl.varDecompHor                  = 1;                 % variance decomposition horizon for graphs
options.mdl.zeroRestrictions              = 0;                  % 0: no zero restrictions; 1: zero restrictions so that country-specific variables do not enter in equations of common and non-fundamental factors; 2: idem as 1 and cross-coefficients of principal components from same dataset is 0
if options.mdl.zeroRestrictions==2
    options.mdl.PC                         = [1 2 3 4 5 6];              % indicate PCs of OIS rates
   % options.mdl.news             = [3];              % indicate PCs of euro area spreads
   % options.mdl.US10y                     = 10;                 % indicate US 10-year yield (cannot have lagged impact on country-specific macro variables, nor on ESI)
   % options.mdl.News                 = 3;                  % indicate ESI (cannot be impacted by US10y with lag, nor country-specific variables)
end
options.mdl.penalty_complex_eigenvalues   = 0;                  % the constraint is valid if the VAR has only 1 lag and all parameters are free. 1: impose that the eigenvalues of "phi" are real numbers (to avoid oscilliating IRFs), 0: no constaint (OLS estimation).
%options.mdl.sig_ylds = 'single';                                % number of standard deviation on the fitting errors

% Options names (options.nm) [continued] ----------------------------------
    % spanned risk factors (spanned factors first, then unspanned factors).
options.nm.rf{1} = 'Level';
options.nm.rf{2} = 'Slope';
options.nm.rf{3} = 'Curvature';
options.nm.rf{4} = '4th Factor';
options.nm.rf{5} = '5th Factor';
options.nm.rf{6} = '6th Factor';


% Options name of the model (options.modelname) ---------------------------
% ATTENTION: the code saves the estimation results and figures
% automatically in a folder called "documents". Inside this folder, all
% files (or sub-folders) related to the model will start with
% "options.modelname".
options.modelname = ['ExcessReturns'];

%options.modelname = [options.nm.ts{2}];

% Options estimation method (options.est) ---------------------------------
options.est.mthd = 'frequentistMLE'; % choose: 'frequentistMLE' 'Bayesian';
if ~options.estimationAlreadyDone % enter only if estimation needs to be done (otherwise, keep options.est from where you loaded it)
    switch options.est.mthd 
        case 'frequentistMLE' % in this case, the code runs a "simulated annealing" (SA) algorithm, then the fminsearch function (Nedler-Mead simplex), then the fminunc function (BFGS algorithm)
            % exemple: options.est.nIterSA = 300000, options.est.nIterFmin = 100000, and options.est.nLoops = 2; takes (+/-) 2.7 hours
            % exemple: options.est.nIterSA = 100000, options.est.nIterFmin = 100000, and options.est.nLoops = 2; takes (+/-) 0.75 hours        
            options.est.nIterSA   = 200000; %100000 % max number of initial iterations in the simulated annealing algorithm (used to find the MLE) (see also function "optimix.m")
            options.est.nIterFmin = 20000;  %25000  % max number of iterations and likelihood evaluations allowed for the "fminsearch" and "fminunc" functions
            options.est.nLoops    = 2;      %2      % number of times the 3 algorithms are run, each time using the output of the preceding algorithm. Only valid for joint maximisation (2nd step of estimation).
        case 'Bayesian' % TO BE PROGRAMMED
            options.est.nburn = 100;  % number of "burned" draws discarded to allow for convergence (burn-in phase) 
            options.est.nsave = 1000; % number of draws obtained after burn-in phase
    end
end
options.est.resultsDirectory = [pwd,['/data/']]; % directory where to store the estimation results

% Options for the computation of market prices of risk
options.marketPricesRisk.wantMarketPricesRisk = 0; % 1: to compute risk premia, 0: otherwise

% Options for the computation of risk premia ------------------------------
options.riskPremia.wantRiskPremia = 1; % 1: to compute risk premia, 0: otherwise
if options.riskPremia.wantRiskPremia
    options.riskPremia.holdingPeriod = [1 3 6 12]; % Holding period(s) for wich to compute risk premia, to be put in a vector. Ex.: [1 3 5] to compute risk premia for 1, 3, and 5 periods; or [1] to compute them for only 1 period (in the unit of the data frequency: months if data is monthly data). Do not put (much) more than "60".
end

% Options bootstrap
options.bootstrap.wantBootstrap = 0;  % 0: no bootstrap; 1: bootstrap after ML optimization (or loading of already estimated parameters, depending on "options.estimationAlreadyDone")
if options.bootstrap.wantBootstrap
    % with draws=1000, nIterSA=2000, nIterFmin=500, nLoops=1: 4.5 hours
    if options.estimationAlreadyDone
        options.bootstrapAlreadyDone = 0; % CAN BE CHANGED. 1: to use bootstrap already performed, 0: to perform bootstrap. It will load results from
    else
        options.bootstrapAlreadyDone = 0; % DO NOT CHANGE: bootstrap cannot be already done if the ML estimation was not.
    end
    if ~options.bootstrapAlreadyDone % enter only if bootstrap has not been done (otherwise, keep options.est from where you loaded it)
        options.bootstrap.draws     = 1000; %1000 % number of bootstrap draws (number of times history is reconstructed)
        options.bootstrap.nIterSA   = 2000; %2000 % max number of initial iterations in the simulated annealing algorithm at each bootstrap iteration
        options.bootstrap.nIterFmin = 500;  %500  % max number of iterations and likelihood evaluations allowed for the "fminsearch" and "fminunc" functions at each bootstrap iteration
        options.bootstrap.nLoops    = 1;    %1    % number of times the 3 algorithms are run, each time using the output of the preceding algorithm, at each bootstrap iteration
    end
    options.bootstrap.quantiles = [0.05, 0.95]; % vector of 2 elements for the confidence bands. Ex.: to get the 5-th and 95-th percentiles, enter [0.05, 0.95]. IRF confidence bands are [0.165, 0.835] by default.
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
% options.simul.additional_shocks = [];
options.simul.additional_shocks = [];
options.simul.wantHistDecomp = 0; % 1: to perform historical decompositions, 0 otherwise
options.simul.wantIRF        = 0; % 1: to simulate impulse response functions, 0 otherwise
options.simul.wantVarDecomp  = 0; % 1: to perform variance decomposition analysis, 0 otherwise

% Options figures (options.fig) -------------------------------------------
options.fig.wantFigures      = 0; % applies to anything but not IRF. 1: to plot figures, 0: otherwise
options.fig.wantFiguresIRF   = 0; % applies only to IRF. 1: to plot IRF figures, 0: otherwise
options.fig.wantFiguresSaved = 0; % 1: to save figures, 0: otherwise
options.fig.figureDirectory  = [pwd,['/documents/',options.modelname,'_figures']]; % directory where to save figures

% Time line for historical decompositions
start_date = 2015+81/260;
end_date = 2015+(80+960)/260;
options.fig.timeline = (start_date:1/260:end_date)';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
% CODE STARTS HERE: NO NEED TO CHANGE ANYTHING FROM HERE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 1. Estimation of model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

display(' ')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
display('Data work and options settings')
display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')

% Load original yield data and collect maturities names -------------------
options.mdl.nts  = length(options.nm.ts); % number of term structures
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
%         display(' ') 
%         display('Loading zero-coupon yield curves...')
%         [dataParYieldsTemp, txt] = xlsread(options.dataYieldsDirectory,options.nm.ts{1});
%         dataZCYields(:,:,1) = dataParYieldsTemp(2:end,2:end);
%         for i = 2:options.mdl.nts
%             dataParYieldsTemp= xlsread(options.dataYieldsDirectory,options.nm.ts{i});
%             dataZCYields(:,:,i) =  dataParYieldsTemp(2:end,2:end); 
%         end     
%         display(' ') 
%         display('    ...done.')

        display(' ') 
        display('Loading zero-coupon yield curves...')
        dataParYieldsTemp = load([options.dataYieldsDirectory,options.nm.ts{1}]);
        dataZCYields(:,:,1) = dataParYieldsTemp.yields;
        for i = 2:options.mdl.nts
            dataParYieldsTemp= xlsread(options.dataYieldsDirectory,options.nm.ts{i});
            dataZCYields(:,:,i) =  dataParYieldsTemp(2:end,2:end); 
        end     
        display(' ') 
        display('    ...done.')

        %         display(' ') 
%         display('Loading zero-coupon yield curves...')
%         load Yields_Adj
%         dataZCYields(:,:,1) = Yields/100;
%         display(' ')
%         display('    ...done.')

    options.nm.mat{1} = '12m';  
    options.nm.mat{2} = '18m';  
    options.nm.mat{3} = '24m';  
    options.nm.mat{4} = '30m';  
    options.nm.mat{5} = '36m';  
    options.nm.mat{6} = '42m';  
    options.nm.mat{7} = '48m';  
    options.nm.mat{8} = '54m';  
    options.nm.mat{9} = '60m';  
    options.nm.mat{10} = '66m';  
    options.nm.mat{11} = '72m';  
    options.nm.mat{12} = '78m';  
    options.nm.mat{13} = '84m';  
    options.nm.mat{14} = '90m';  
    options.nm.mat{15} = '96m';  
    options.nm.mat{16} = '102m';  
    options.nm.mat{17} = '108m';  
    options.nm.mat{18} = '114m';  
    options.nm.mat{19} = '120m';  
end
clear yield_nature Yields

% Load unspanned data and collect factor names ----------------------------
data.unsp = [];
% for i = 1:options.mdl.nts 
%     [dataTemp, txtTemp] = xlsread(options.dataUnspFactorsDirectory,options.nm.ts{i});
%     data.unsp           = [data.unsp, dataTemp(:,2:end)];
%     txt{:,:,i}          = txtTemp;
% end
%load gDelt



% Collect unspanned factor names (stored in vector "options.nm.rf" after
% names of spanned factors)
options.mdl.nsrf = options.mdl.nsrf_bestRating+options.mdl.nsrf_otherRatings*(options.mdl.nts-1); % total number of spanned risk factors
%options.nm.rf{3} =  'News';

% count = 0;
% for j = 1:options.mdl.nts
%     txtTempUnsp = txt{:,:,j};
%     for i = 1:size(txtTempUnsp,2) % loop over names ("-1" because first column of "txt" is occupied by dates)
%         count = count+1;
%         options.nm.rf{options.mdl.nsrf+count} = [txtTempUnsp{1,i}]; % "options.mdl.nsrf+" because stored after spanned factors names and "1+" because first column of "txt" is occupied by dates
%     end
% end 
% clear count j i txt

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
options.mdl.nmat = length(options.mdl.mat);           % number of maturities
options.mdl.nurf = size(data.unsp,2);                 % number of unspanned risk factors
options.mdl.nfct = options.mdl.nsrf+options.mdl.nurf; % total number of factors (spanned plus unspanned)
options.mdl.ord  = zeros(options.mdl.nfct);           % "options.mdl.ord" will be a square matrix containing a 1 in each column to indicate the position of each factor (put in column) in the VAR(1), and containing 0 elsewhere
for j=1:options.mdl.nfct,
    options.mdl.ord(j,options.mdl.order(j))=1;
end
clear order j
mkdir(options.est.resultsDirectory)                   % make directory to store the estimation results
if options.fig.wantFiguresSaved
    mkdir(options.fig.figureDirectory)                % make directory to store figures
end

% Data restructuring ------------------------------------------------------
    % Put data on zero-coupon yields in the same matrix
data.ylds = -999*ones(size(dataZCYields,1),options.mdl.nmat*options.mdl.nts);
for i = 1:options.mdl.nts
    data.ylds(:,1+(i-1)*options.mdl.nmat:i*options.mdl.nmat) = dataZCYields(:,:,i);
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

% Construction of portfolios W --------------------------------------------
W             = PCs_porfolio_weights(data.ylds,options.mdl.nmat,options.mdl.nsrf_bestRating,options.mdl.nsrf_otherRatings,options.nm,options.fig);
%W = [W(1:2,:);W(4,:);W(3,:)]; % TEST
options.mdl.w = W;
clear W 
data.sp       =  data.ylds*options.mdl.w'; % compute P_t

% Some consistency checks -------------------------------------------------
    % check whether the number of term structures is natural
if options.mdl.nts~=round(options.mdl.nts)
    display(' ')
    display('ATTENTION: IN THE MAIN FILE "main_sp_uns.m", THE NUMBER OF COLUMNS IN THE MATRIX OF YIELDS IS NOT CONSISTENT WITH THE NUMBER OF MATURITIES: WHEN DIVIDING THE FIRST BY THE SECOND, IT GIVES A NUMBER OF TERM STRUCTURES THAT IS NOT NATURAL.')
end

% Launch estimation -------------------------------------------------------
[out, prms] = estmobsrv(data,options); % main function of the code

% Launch bootstrap --------------------------------------------------------
if options.bootstrap.wantBootstrap == 1
    if strcmp(options.est.mthd,'frequentistMLE') % bootstrap only for MLE estimation (not Bayesian)
        display(' ')
        display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
        display('STEP 3: BOOTSTRAP')
        display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')        
        out.bootstrap = bootstrapanalysis(data,options,out);
    end
end

% Save everything in MATLAB format
if options.bootstrap.wantBootstrap==1
    display(' ')
    display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
    display('SAVE ESTIMATION RESULTS')
    display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')        
end
excessReturns = out.analysis.realizedriskPremia; 
yields_atsm  = out.analysis.yields_fit.lev{1,1} ;
save(fullfile([options.est.resultsDirectory],[options.nm.ts{1},'_excessreturns']),'excessReturns')
save(fullfile([options.est.resultsDirectory],[options.nm.ts{1},'_yields_atsm']),'excessReturns')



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