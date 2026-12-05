function out = cointegrationvarfast(y,jOut,lag)
% clear 
% clc
% load y
% load jout
%% --------------------- Description --------------------------------- %%
% Add description
% Name
% m = mai 
% p = parabola function fot the m  easurement errors
% s = first SA then TA
% n = normal draw for the TA
% s = strict priors for the TA  
% lag = 3;  
% y(:,9) = jOut.x(:,end-1); 
% y2 = jOut.x(:,end); 
% y2 = y(:,10)-y(:,9);
 
% y1  =  [y(lag:end,3) y(lag:end,4)-y(lag:end,9) y(lag:end,5)-y(lag:end,9)-y2(lag:end,:) ]; 
% y1  =  [y(lag:end,1)-jOut.x(:,end-1) y(lag:end,2:3) y(lag:end,4)-jOut.x(:,end-1) y(lag:end,5)-jOut.x(:,end-1)-jOut.x(:,end) ]; 
y1  =  [y(lag:end,3) y(lag:end,4)-jOut.x(:,end-1) y(lag:end,5)-jOut.x(:,end-1)-jOut.x(:,end) y(lag:end,1)-jOut.x(:,end-1) y(lag:end,2) ]; 
  
VAR = varestimate(y1,lag); 
% VAR = varestimateexogshort(y1,1,y_lag(:,12:end)); 
y_lag = lagmatrix(y(:,1:5),lag); 
regr_rr = regstats(y(lag:end,13),jOut.x(:,end),'linear',{'tstat','rsquare'}); 
 
[modSpec.mu, modSpec.mu_lr,modSpec.phi, modSpec.sig] = ...
    companionform(VAR.b(:,1), VAR.b(:,2:end), VAR.sigma);
modSpec.sig_2 = sqrt((1./var(diff(y1)))'*var(diff(y1)))*.5;

modSpec.sig_2(eye(5)==0) = modSpec.sig_2(eye(5)==0)*.2;
modSpec.rr = regr_rr.tstat.beta; 
modSpec.sigStTrends = (jOut.prms.sig(end-1:end,end-1:end));  
modSpec.xStTrends0 = jOut.prms.x0(end-1:end);   

modSpec.lags = lag;
modSpec.stateNoLags     = 7;        % total number of measured variables with error (exluding the yields)
modSpec.stateStatioratyNoLags      = 5;        % total number of measured variables with error (exluding the yields)
modSpec.optim.model     = 1; %   
modSpec.measVarNoError  = 5*lag;        % total number of measured variables without error
modSpec.measVarFree     = 5;        % total number of measured variables with error (exluding the yields)
modSpec.measVarConstr   = 0;       % total number of measured variables
modSpec.measVar         = modSpec.measVarConstr +modSpec.measVarFree+modSpec.measVarNoError;       % total number of measured variables
modSpec.stateVar        = 5*lag + 2;        % total number of state variables
modSpec.untitVar        = 2;        % total number of latent variables with unit root
modSpec.statVar         = modSpec.stateVar - modSpec.untitVar;    % total number of stationary latent variables
modSpec.rating          = 0;        % number of corporate rating classes
modSpec.measFlex        =  1; 
modSpec.abpower         = 1;
% modSpec.tv            = zeros(modSpec.statVar,modSpec.untitVar);
modSpec.tv            = zeros(modSpec.stateStatioratyNoLags,modSpec.untitVar);
modSpec.tv(4,1) = 1; 
modSpec.tv(2,1) = 1; 
modSpec.tv(3,1) = 1;   
modSpec.tv(3,2) = 1;   
modSpec.tv = repmat(modSpec.tv,modSpec.lags,[]);
modSpec.tv(modSpec.stateStatioratyNoLags+1:end,:) = 0; 
modSpec.sigmaMeas     = 'full'; % 'parabola','full','beta' ('single' (?))
modSpec.posLrInflVar     = 4;
modSpec.posLrRRlVar     = 5;

[out.prms] = testvar(modSpec.mu, modSpec.phi, modSpec.sig, modSpec.sigStTrends, modSpec,modSpec.tv); 

