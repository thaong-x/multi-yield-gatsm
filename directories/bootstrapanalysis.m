function out = bootstrapanalysis(data,options,in,prms)

% Collect all variables present in the VAR(1). Spanned variables should
% come first (important for the choleski order, see function
% "indicatorsrotationsigma.m")
try options.bootstrap.quantilesFull 
catch 
    options.bootstrap.quantilesFull = [0.025, 0.165, 0.5, 0.835, 0.975];
end 
% Retrieve structural shocks and compute measurement errors
A = [];
B = [];
for i = 1:options.mdl.nts
    A = [A;in.step2Joint.loadings.lev.a{i}];
    B = [B;in.step2Joint.loadings.lev.b{i}];
end
yErr = (data.ylds' - (kron(A,ones(1,size(data.ylds,1)))+B*data.sp'))'; % measurement errors

% Indicate specification of parameters related to the spanned
% factors. Among other things: initial values in (first) maximum
% likelihood algorithm, lower and upper bounds, and which
% parameters to estimate when considering the joint likelihood of
% the two systems of equations. 

% Change (temporarily) values of MLE options to bootstrap options (to be
% able to use same function "optimix.m" and "outputconstruction.m")
    % For function "optimix.m"
options.est.nIterSA   = options.bootstrap.nIterSA;   % re-affect (temporarily) value to max number of iterations for SA
options.est.nIterFmin = options.bootstrap.nIterFmin; % re-affect (temporarily) value to max number of iterations for MATLAB "fmin" functions
options.est.nLoops    = options.bootstrap.nLoops;    % re-affect (temporarily) value to number of loops
    % For function "outputconstruction.m"
options.fig.wantFigures      = 0;                            % LEAVE AT 0: don't want a plot after each bootstrap iteration
options.fig.wantFiguresSaved = 0;                            % LEAVE AT 0: don't want to save figures after each bootstrap iteration
options.simul.wantHistDecomp = 0;                            % no bootstrap for the historical decomposition
options.simul.wantVarDecomp  = 0;                            % no bootstrap for the variance decomposition

% Perform bootstrap
if options.bootstrapAlreadyDone
    % Results are already loaded in out.bootstrap (loading in "estmobsrv.m", step 2 joint maximum likelihood estimation)
    out = in.bootstrap; % "out.bootstrap" in this function is called "in.bootstrap"
    out = rmfield(out,'analysis'); % remove fields because IRFS, var. decomp., etc, will be recomputed below (so the horizon of computations can change)
    display(' ')
    display('...bootstrap results loaded from: ')
    display(' ')
    fprintf('%s \n',options.estimationAlreadyDoneDirectory)    
else
    parfor j = 1:options.bootstrap.draws
        out{j} = parallelBootstraap(data,options,in,A,B,yErr,prms);
    display(['Iteration',num2str(j)]) 
    end 
end
return
