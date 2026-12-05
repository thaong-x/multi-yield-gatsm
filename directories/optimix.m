function [estimates, theta, llk] = optimix(z,sp,y,prms,opt,theta)
% Description of the function
% Leonardo Iania method (mixture simplex + simulated)
if opt.bootstrap.wantBootstrap
    options = optimset('Display','none','TolX',1e-08,'TolFun',1e-08,'MaxIter',opt.est.nIterFmin,'MaxFunEvals',opt.est.nIterFmin);
else
    options = optimset('Display','iter','TolX',1e-08,'TolFun',1e-08,'MaxIter',opt.est.nIterFmin,'MaxFunEvals',opt.est.nIterFmin);
end
for j = 1:opt.est.nLoops
    % run the 3 algorithms "opt.est.nLoops" times
    param_0 = theta; % starting point of first algorithm: input of function "optimix.m" if 1st loop OR output of the last algorithm in previous loop otherwise
    
    % Simulated annealing options -----------------------------------------
    if ceil(j/2) == j/2
        % display(' ')
        % display('-> Performing the bounded simulated annealing ----------')
        saOpt.saStep  = 0.005*ones(numel(param_0),1)/j;
        saOpt.xTransf = 1; % 1:map the parameters to the [-1,+1] support; 0: Perform a simple random walk around the current paremeters values
    else
        % display(' ')
        % display('-> Performing the unbounded simulated annealing --------')
        saOpt.saStep  = max((0.1/j)*abs(param_0),0.001);
        saOpt.xTransf = 0; % 1:map the parameters to the [-1,+1] support; 0: Perform a simple random walk around the current paremeters values
    end
    if opt.bootstrap.wantBootstrap
        saOpt.display    = 0;
        saOpt.blocks     = 1:numel(param_0);  % optimize over all the parameters
        saOpt.dgYini     = 0.1/(1*j*j);       % initial average variation of the likelihood function
        saOpt.nMax       = 5*opt.est.nIterSA*j; % max number of initial iterations
        saOpt.nTemp1     = 4*j;              % adjust the temperature if a lower value of the posterior has been accepted
        saOpt.nTemp2     = 20*j;             % adjust the temperature if the number of trials have exceeded saOpt.nTemp2*numel
        saOpt.extStp     = 1.5;               % (Up) Step vector adjustment: increase the step size for the k-th parameter if the number of accepted movements at the current temperature level exceed saOpt.ratMax * numb. Movements
        saOpt.shrStp     = .75;               % (Down) Step vector adjustment decrease the step size for the k-th parameter if the number of accepted movements at the current temperature level is below saOpt.ratMin * numb. Movements
        saOpt.ratMax     = .2;                %
        saOpt.ratMin     = .05;               %
        saOpt.xSubs      = .3;%1/numel(param_0);  % at each step move only saOpt.xSubs*numel(parameter vector)
        saOpt.tempAdjMin = .05;               % Lower bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMin
        saOpt.tempAdjMax = .95;               % Upper bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMax
    else
        saOpt.display    = 1;
        saOpt.blocks     = 1:numel(param_0);  % optimize over all the parameters
        saOpt.dgYini     = 0.1/(5*j*j);       % initial average variation of the likelihood function
        saOpt.nMax       = 5*opt.est.nIterSA*j; % max number of initial iterations
        saOpt.nTemp1     = 10*j;              % adjust the temperature if a lower value of the posterior has been accepted
        saOpt.nTemp2     = 100*j;             % adjust the temperature if the number of trials have exceeded saOpt.nTemp2*numel
        saOpt.extStp     = 1.5;               % (Up) Step vector adjustment: increase the step size for the k-th parameter if the number of accepted movements at the current temperature level exceed saOpt.ratMax * numb. Movements
        saOpt.shrStp     = .75;               % (Down) Step vector adjustment decrease the step size for the k-th parameter if the number of accepted movements at the current temperature level is below saOpt.ratMin * numb. Movements
        saOpt.ratMax     = .2;                %
        saOpt.ratMin     = .05;               %
        saOpt.xSubs      = .3;%1/numel(param_0);  % at each step move only saOpt.xSubs*numel(parameter vector)
        saOpt.tempAdjMin = .05;               % Lower bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMin
        saOpt.tempAdjMax = .95;               % Upper bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMax
    end
    saOpt.Dir        = pwd;
    saOpt.Partial    = pwd;
     [theta, ~, ~] = sa(@(xest)jointlnlik(z,sp,y,prms,opt,xest),param_0,[],[],saOpt);

     % Function "fminunc" -> BFGS algorithm (default, see "options") -------
     %     display(' ')
     %     display('-> Performing the BFGS algorithm -----------------------')
     param_0 = theta; 
     
     [theta, llk] = fminunc(@(xest)jointlnlik(z,sp,y,prms,opt,xest),param_0,options);
      
%     llk 
    param_0 = theta; % re-set initial parameters for next algorithm
    % Function "fminsearch" -> Nedler-Mead simplex ------------------------
%     display(' ')
%     display('-> Performing the Nedler-Mead simplex ------------------')
    [theta, ~] = fminsearch(@(xest)jointlnlik(z,sp,y,prms,opt,xest),param_0,options);
    %save(fullfile([opt.est.resultsDirectory],'resultsPartial'),'theta','llk'); % might be activated for long estimation procedures (many iterations and/or many loops)
    param_0 = theta; % re-set initial parameters for next algorithm
    % Function "simulated annealing" --------------------------------------    
    [theta, ~, ~] = sa(@(xest)jointlnlik(z,sp,y,prms,opt,xest),param_0,[],[],saOpt);
    %save(fullfile([opt.est.resultsDirectory],'resultsPartial'),'theta','llk'); % might be activated for long estimation procedures (many iterations and/or many loops)    
     
     
end

% Output of the function: theta contains the elements of sig_p
% (recall that even if only sig_q enters the second system of equations,
% the entire matrix sig_p changes in the joint likelihood estimation), the
% elements of phi_q, and the elements of rho_0
estimates = theta;
