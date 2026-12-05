

%% --------------------- Description --------------------------------- %%
% Add description
% Name
% m = mai
% p = parabola function fot the measurement errors
% s = first SA then TA
% n = normal draw for the TA
% s = strict priors for the TA

%% ------------------- Model specifications -------------------------- %%
modSpec.optim.model     = 1; %   
modSpec.measVarNoError  = 4;        % tota l number of measured variables without error
modSpec.measVarFree     = 2;        % total number of measured variables with error (exluding the yields)
modSpec.measVarConstr   = 0;       % total number of measured variables
modSpec.measVar         = modSpec.measVarConstr +modSpec.measVarFree+modSpec.measVarNoError;       % total number of measured variables
modSpec.stateVar        = 5;        % total number of state variables
modSpec.untitVar        = 1;        % total number of latent variables with unit root
modSpec.statVar         = modSpec.stateVar - modSpec.untitVar;    % total number of stationary latent variables
modSpec.rating          = 0;        % number of corporate rating classes
load ISLData


modSpec.sigmaMeas     = 'full'; % 'parabola','full','beta' ('single' (?))
modSpec.posLrInfl(1)     = 5;       % Pos the 1 Year Long Run Inflation
modSpec.posLrInfl(2)     = 6;       % Pos the 10 Year Long Run Inflation
% modSpec.posConsens(1)    = 24+3;       % Pos the consensus 10 Year forecast 3 months ahead
% modSpec.posConsens(2)    = 25+3;       % Pos the consensus 10 Year forecast 12 months ahead
% modSpec.posConsens(3)    = 26+3;       % Pos the consensus 3 Months forecast 3 months ahead
% modSpec.posConsens(4)    = 27+3;       % Pos the consensus 3 Months forecast 12 months ahead
% modSpec.posConsensYd(1)  = 4;        % Pos of the forecasted yield
% modSpec.posConsensYd(2)  = 9;        % Pos of the forecasted yield
% Set the units conversion
modSpec.riccatiDiff     = 1e-4;
modSpec.riccatiCount    = 1000;
%% Data
% load the data
% load dataModelFeb2020
load inflexp 
 
y = [data.ylds(:,1) data.unsp,...
    inflexp(4:end,:)/100];  
y(:,2) = y(:,2) - mean(y(:,2)); 
   
par = setpriorsStateEq(modSpec); 
clear modSpec.var
% load resultsCointegration
% par.vec.est  =   results.optXSa;
% par.vec.full(par.vec.est2full)  =   par.vec.est;
%% Simulation
 
%% Set up the seed 
jobName = ['cointegration']; 
try
    load (jobName)
catch
    job = 0;
end
job  = job + 1;
save([jobName],'job')
% job  = 1;
% jobName = 'test';
results.Seed = 100*job + 100*sum(clock);
rand('twister',results.Seed)
randn('state',results.Seed)
par.vec.full(par.vec.est2full)  =   par.vec.est;
% ----------- Perform the Sa optimization --------------------------

% 1) Run the simulating annealing n-times to get a good initial value
x0 = par.vec.est;
results.optFSa   = Inf;
results.optXSa   = x0;
for j = 1:2
    lnPostTry = Inf;
    %     load test 
    while (lnPostTry > 1e+16)
        jXStart        = x0 + .01*max(sqrt((par.vec.bayes(:,3))),0.001).*randn(numel(x0),1);
        jXStart((par.vec.bayes(:,1)==5)) = ...
            x0(par.vec.bayes(:,1)==5) +  ...
            .01*rand(numel((par.vec.bayes(par.vec.bayes(:,1)==5))),1).* ...
            ((par.vec.bayes((par.vec.bayes(:,1)==5),3))-(par.vec.bayes((par.vec.bayes(:,1)==5),2)))/sqrt(12);
        lnPdf       = lnposteriorcointegration(jXStart,par.vec.bayes, par.vec.full, ...
            par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y);
        lnPostTry  = (lnPdf.lnPriors + lnPdf.lnLik);
    end  
    % Run the simulating annealing to get a good initial value of the chain
    % Most important parameter setting for the SA
    %     jXStart = best;
    saOpt.saStep    = .05;
    saOpt.blocks    = [1:numel(par.vec.est)];   % Optimize over all the parameters
    saOpt.dgYini    = 10;     % Initial average variation of the likelihood function
    saOpt.nMax      = 50000;  % Max numer of initial iterations
    saOpt.xTransf   = 1;      % = 1, means: Map the parameters to the [-1,+1] support
    % = 0, means: Perform a simple random walk
    % around the current paremeters values
    saOpt.nTemp1    = 2;      % Adjust the temperature if a lower value of
    % the posterior has been accepted saOpt.nTemp1*numel(parameter vector)
    saOpt.nTemp2    = 10;      % Adjust the temperature if the number of trials
    % have exceeded saOpt.nTemp2*numel  
    saOpt.extStp    = 2;   % (Up) Step vector adjustment: increase the step size for the
    % k-th parameter if the number of accepted movements
    % at the current temperature level exceed saOpt.ratMax * numb. Movements
    saOpt.shrStp    = .5;    % (Down) Step vector adjustment decrease the step size for the
    % k-th parameter if the number of accepted movements
    % at the current temperature level is below saOpt.ratMin * numb. Movements
    saOpt.ratMax    = .2;
    saOpt.ratMin    = .05;
    saOpt.xSubs     = .15;   % at each step move only saOpt.xSubs*numel(parameter vector)
    saOpt.tempAdjMin = .15;   % Lower bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMin
    saOpt.tempAdjMax = .90;   % Upper bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMax
    saOpt.Dir       = job;
    saOpt.Partial   = SaDirPartial1;
    % Run the SA
    tic 
    [jXOpt  jFSa stpMSt] = sa(@(x)lnposteriorcointegration(x,par.vec.bayes, par.vec.full, ...
        par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y),...
        jXStart,par.vec.lwBd,par.vec.upBd,saOpt);
    toc
    % Save the preliminary results
    if results.optFSa > jFSa % Update the best point if necessary
        results.optFSa   = jFSa;
        results.optXSa   = jXOpt;
        results.modSpecCoint   = modSpec;        
    end
    results.jOptimum(:,j) = jXOpt;
    results.jLnLik(:,j)   = jFSa;
    [jXOpt  jFSa] = fminsearch(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
        par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
        par.vec.lwBd,par.vec.upBd),...
        jXOpt,optimset(...
        'Display','iter',...
        'MaxFunEvals', Inf,...
        'MaxIter', 10000,...
        'TolFun', 1.0000e-0014,...
        'TolX', 1.0000e-0018,...
        'FunValCheck', 'on',...
        'DiffMaxChange',2e+1,...
        'DiffMinChange',1e-7));
    results.jOptimum(:,j) = jXOpt;
    results.jLnLik(:,j)   = jFSa;
    if results.optFSa > jFSa % Update the best point if necessary
        results.optFSa   = jFSa;
        results.optXSa   = jXOpt;
        results.modSpecCoint   = modSpec;
    end
    [jXOpt  jFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
        par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
        par.vec.lwBd,par.vec.upBd),...
        jXOpt,optimset(...
        'Display','iter',...
        'MaxFunEvals', Inf,...
        'MaxIter', 2000,...
        'TolFun', 1.0000e-0014,...
        'TolX', 1.0000e-0018));
    results.jOptimum(:,j) = jXOpt; 
    results.jLnLik(:,j)   = jFSa;
    if results.optFSa > jFSa % Update the best point if necessary
        results.optFSa   = jFSa;
        results.optXSa   = jXOpt;
        results.modSpecCoint   = modSpec;
    end
end
out = lnposteriorcointegration(par.vec.est,par.vec.bayes, par.vec.full, ...
    par.vec.trsf,par.vec.est2full, par.dim,par.full,modSpec,y);


