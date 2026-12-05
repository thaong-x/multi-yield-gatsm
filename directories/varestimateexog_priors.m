function OUT = varestimateexog_priors(y,l,exog,opt)
% clear 
% clc
% close all
% load varPriors

[N,T] = size(y);  
z     = [lagmatrix1(y,l) exog];
if N>T, y=y'; end
[N,T]=size(y);% Number of row and columns of y
OUT.y0    = y(:,1);
OUT.yMean = mean(y,2);
OUT.y     = y(:,(l+1:end));

OUT.b    = OUT.y*z/(z'*z);% Estimate coefficients

OUT.varianceSum = zeros(N);% Preallocate variance
for j=1:(T-l),% Estimate variance and errors
    OUT.errors(:,j) = OUT.y(:,j)-OUT.b*z(j,:)';
    OUT.varianceSum = OUT.varianceSum + OUT.errors(:,j) * OUT.errors(:,j)';
end
OUT.variance      = ((T-l)^(-1)) * OUT.varianceSum;
[~, OUT.sigma]     = checkcov(OUT.variance,'sqrt');
OUT.z = z;
zzsum           =   0*z(1,:)' * z(1,:);
for j=1:(T-l),% Estimate Standard Errors
    zzsum   =   zzsum + z(j,:)' * z(j,:);
end
OUT.stErrors       =    sqrt(diag(OUT.variance)*diag(inv(zzsum))');
% Prepare input for ML algorithms
try
    param_0            = [opt.bOpt,opt.sigmaOpt];
    saOpt.nMax       = 10000;     % max number of initial iterations
    options = optimset('Display','off','TolX',1e-04,'TolFun',1e-04,'MaxIter',1000,'MaxFunEvals',1000);

catch
    param_0            = [OUT.b,OUT.sigma];
    saOpt.nMax       = 50000;     % max number of initial iterations
    options = optimset('Display','off','TolX',1e-04,'TolFun',1e-04,'MaxIter',5000,'MaxFunEvals',5000);

end
    
param_0            = reshape(param_0,size(param_0,1)*size(param_0,2),1); % put in a vector
std_b = OUT.stErrors(:,2+N:end-4);
% llk_0              = VARlnlik_exogenous(y(:,(l+1:end)),z,param_0,std_b);

% display(' ')
% fprintf('Initial likelihood value (with unconstrainted OLS estimates): %12.8f \n',llk_0)

% MATLAB ML algorithms (fminsearch, fminunc) options

for j=1:opt.nLoops
    % Simulated annealing algorithm options
    if ceil(j/2) == j/2
%         display(' ')
%         display('-> Performing the bounded simulated annealing ----------')
        saOpt.saStep  = 0.001*ones(numel(param_0),1)/j;
        saOpt.xTransf = 1; % 1:map the parameters to the [-1,+1] support; 0: Perform a simple random walk around the current paremeters values
    else
%         display(' ')
%         display('-> Performing the unbounded simulated annealing --------')
        saOpt.saStep  = max((0.001/j)*abs(param_0),0.0001);
        saOpt.xTransf = 0; % 1:map the parameters to the [-1,+1] support; 0: Perform a simple random walk around the current paremeters values
    end
    saOpt.display    = 0;
    saOpt.blocks     = 1:numel(param_0);  % optimize over all the parameters
    saOpt.dgYini     = 0.1/(5*j*j);       % initial average variation of the likelihood function
    saOpt.nTemp1     = 5*j;              % adjust the temperature if a lower value of the posterior has been accepted
    saOpt.nTemp2     = 15*j;             % adjust the temperature if the number of trials have exceeded saOpt.nTemp2*numel
    saOpt.extStp     = 1.5;               % (Up) Step vector adjustment: increase the step size for the k-th parameter if the number of accepted movements at the current temperature level exceed saOpt.ratMax * numb. Movements
    saOpt.shrStp     = .75;               % (Down) Step vector adjustment decrease the step size for the k-th parameter if the number of accepted movements at the current temperature level is below saOpt.ratMin * numb. Movements
    saOpt.ratMax     = .2;                %
    saOpt.ratMin     = .05;               %
    saOpt.xSubs      = .33;  % at each step move only saOpt.xSubs*numel(parameter vector)
    saOpt.tempAdjMin = .05;               % Lower bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMin
    saOpt.tempAdjMax = .95;               % Upper bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMax
    saOpt.Dir        = pwd;
    saOpt.Partial    = pwd;
     
    % Function "simulated annealing" ----------------------------------
    [theta, ~, ~] = sa(@(xest)VARlnlik_exogenous(y(:,(l+1:end)),z,xest,std_b),param_0,[],[],saOpt);
    param_0 = theta; % re-set initial parameters for next algorithm
    
    % Function "fminsearch" -> Nedler-Mead simplex --------------------
%     display(' ')
%     display('-> Performing the Nedler-Mead simplex ------------------')
    [theta, ~] = fminsearch(@(xest)VARlnlik_exogenous(y(:,(l+1:end)),z,xest,std_b),param_0,options);
    param_0 = theta; % re-set initial parameters for next algorithm
    
    % Function "fminunc" -> BFGS algorithm (default, see "options") ---
%     display(' ')
%     display('-> Performing the BFGS algorithm -----------------------')
    [theta, ~] = fminunc(@(xest)VARlnlik_exogenous(y(:,(l+1:end)),z,xest,std_b),param_0,options);
end

% Likelihood value without penalty
% llk_f              = VARlnlik_exogenous(y(:,(l+1:end)),z,theta,std_b);
% display(' ')
% fprintf('Final likelihood value (with constrainted OLS estimates): %12.8f \n',llk_f)

% Recover parameters
params = reshape(theta,N,[]); 
OUT.b = params(1:N,1:end-N);
OUT.sig = params(1:N,end-N+1:end);

% 
% 
% zzsum = zeros(size(z,2));
% for j=1:(T-l),% Estimate Standard Errors
%     zzsum = zzsum + z(j,:)' * z(j,:);
% end
% OUT.stErrors       = sqrt(diag(OUT.variance)*diag(inv(zzsum))');
% 
