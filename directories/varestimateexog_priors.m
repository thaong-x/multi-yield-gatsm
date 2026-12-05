function OUT = varestimateexog_priors(y,l,exog,opt)
% clear
% clc
% close all
% load varpriors
% eexog = exog;
% exog = exog(:,1:end-4);
% erroil = eexog(:,end-N:end);
[N,T] = size(y);
z     = [lagmatrix1(y,l) exog];
if N>T, y=y'; end
[N,T]=size(y);% Number of row and columns of y
try
    z1 = z(opt.ind1==0,:);
catch
    z1 = z;
    opt.ind1 = zeros(size(z,1),1);
end
OUT.y0    = y(:,1);
OUT.yMean = mean(y,2);
OUT.y     = y(:,(l+1:end));
y1        = OUT.y(:,opt.ind1==0);

betaOil = z1(2:end,N+2:N+opt.nurf+1)'*z1(1:end-1,[1 N+2:end-opt.nurf])*inv(z1(1:end-1,[1 N+2:end-opt.nurf])'*z1(1:end-1,[1 N+2:end-opt.nurf]));
errOil =  z1(2:end,N+2:N+opt.nurf+1) -  z1(1:end-1,[1 N+2:end-opt.nurf]) * betaOil';
S = cov(errOil);
S_y = diag(var(diff(y')));
% betaPc = z(2:end,2:4)'*z(1:end-1,:)*inv(z(1:end-1,:)'*z(1:end-1,:));
% errPc =  z(2:end,2:4) -  z(1:end-1,:) * betaPc';
% S_pc = cov(errPc);


lags = opt.lags;
% OUT.b    = OUT.y*z/(z'*z);% Estimate coefficients
% c =
% See Doan (2013) for choices of values of hyperparameters (Minnesota-type prior)
lambda0=.5;     %overall confidence in prior
% lambda0=.262;     %overall confidence in prior
lambda1=1;       %confidence on higher-order lags (lambda1 = 0 gives all lags equal weight)
lambda2=1;       %confidence in other-than-own lags
lambda3=100;     %tightness of constant term
% ss = inv(z(:,N+2:end-4)'*z(:,N+2:end-4));
% meanss = mean(reshape(sqrt(diag(ss)),[],lags),2)';
% S = diag( mean(reshape(sqrt(diag(ss)),[],lags),2)');

% Estimate is: (z'*z)^(-1) * (z'*y)
% Assuming a prior for Beta N(b0,s*P^(-1))
% Estimate becomes: (z'*z+Pinv)^(-1) * (z'*y+Pinv*b0)

v1 = 2:lags+1; % here we create a vector of the same size of the lags
v1 = 1:lags; % here we create a vector of the same size of the lags
v1 = v1'.^(-2*lambda1); % here scale v1 by the tightness of the prior
v2 = 1./diag(S); % this vector scales for variance of the errors
v3 = kron(v1,v2); % this vector scales for variance of the errors
% v3 = lambda0^2*[lambda3^2;lambda3^2;lambda3^2;lambda3^2; v3; lambda3^(2); lambda3^(2); lambda3^(2); lambda3^(2) ];
% v3 = lambda0^2*[lambda3^2;lambda3^2;lambda3^2;lambda3^2; v3;];
% v3 = lambda0^2*[lambda3^2;lambda3^2;lambda3^2;lambda3^2; v3 ];
% v3 = lambda0^2*[v3;];
for j=1:N
    % THAO: adjust v4 to account for more spanned factors
    % v4 = lambda0^2*[lambda3^2;lambda3^2;lambda3^2;lambda3^2; v3*S_y(j,j);]; 
    v4 = lambda0^2*[repmat(lambda3^2, 1 + N, 1); v3*S_y(j,j);]; % N = number of regressands (was opt.nsrf; equal unless data.local is used)
    v5 = 1./v4;
    % v55(:,j) = v5;
    % v41 = lambda0^2*[lambda3^2;lambda3^2;lambda3^2;lambda3^2; v3;];
    % v51 = 1./v41;
    % v551(:,j) = v51;
    Pinv = diag(sqrt(v5));
    zNew = [z1(:,1:end-opt.nurf);Pinv];
    yNew = [y1 zeros(size(y1,1),size(Pinv,1))];
    OUT.b1(j,:)    = yNew(j,:)*zNew/(zNew'*zNew);
end
OUT.b    = OUT.b1;
% OUT.b    = y1*z1(:,1:end-opt.nurf)/(z1(:,1:end-opt.nurf)'*z1(:,1:end-opt.nurf));
OUT.varianceSum = zeros(N);% Preallocate variance
for j=1:(T-l),% Estimate variance and errors
    errors(:,j) = OUT.y(:,j)-OUT.b*z(j,1:end-opt.nurf)';
    % OUT.varianceSum = OUT.varianceSum + OUT.errors(:,j) * OUT.errors(:,j)';
end
% THAO: change berr because end-N only grabs the last 4 oil shocks (eta)
% when N is 3 (conveniently so). 
% berr = errors*z1(:,end-N:end)/(z1(:,end-N:end)'*z1(:,end-N:end));
berr = errors*z1(:,end-opt.nurf+1:end)/(z1(:,end-opt.nurf+1:end)'*z1(:,end-opt.nurf+1:end));

% boil = (OUT.errors*erroil)/(erroil'*erroil);
% err    = OUT.errors - (boil*erroil');
for j=1:(T-l),% Estimate variance and errors
    %OUT.errors(:,j) = errors(:,j)-berr*z1(j,end-N:end)';
    OUT.errors(:,j) = errors(:,j)-berr*z1(j,end-opt.nurf+1:end)';
    OUT.varianceSum = OUT.varianceSum + OUT.errors(:,j) * OUT.errors(:,j)';
end
OUT.b = [OUT.b berr];
% OUT.b    = y1*z1/(z1'*z1);

OUT.variance      = ((T-l)^(-1)) * OUT.varianceSum;
[~, OUT.sigma]     = checkcov(OUT.variance,'sqrt');
OUT.z = z;
zzsum           =   0*z(1,:)' * z(1,:);
for j=1:(T-l),% Estimate Standard Errors
    zzsum   =   zzsum + z(j,:)' * z(j,:);
end
OUT.stErrors       =    sqrt(diag(OUT.variance)*diag(inv(zzsum))');
% OUT.b = OUT.b(1:N,1:end-N);
% OUT.sig = OUT.b(1:N,end-N+1:end);
return

% Prepare input for ML algorithms
try
    param_0            = [opt.bOpt,opt.sigmaOpt];
    saOpt.nMax       = 100000;     % max number of initial iterations
    options = optimset('Display','iter','TolX',1e-04,'TolFun',1e-04,'MaxIter',100000,'MaxFunEvals',500000);

catch
    param_0            = [OUT.b,OUT.sigma];
    saOpt.nMax       = 500000;     % max number of initial iterations
    options = optimset('Display','iter','TolX',1e-04,'TolFun',1e-04,'MaxIter',1000,'MaxFunEvals',500000);

end

param_0            = reshape(param_0,size(param_0,1)*size(param_0,2),1); % put in a vector
std_b = OUT.stErrors(:,2+N:end-opt.nurf);
% llk_0              = VARlnlik_exogenous(y(:,(l+1:end)),z,param_0,std_b);
params1 = reshape(param_0,N,[]);
b = params1(1:N,1:end-N);
[r c] = size(b(:,N+1:end-5));

lags = c/4;
ss = inv(z(:,N+2:end-opt.nurf)'*z(:,N+2:end-opt.nurf));
meanss = mean(reshape(sqrt(diag(ss)),[],lags),2)';
inVar.ss = repmat(repmat(meanss,N,1),1,lags);
inVar.ss1 = 1*sqrt((reshape(repmat(1./([1:lags].^2),4*N,1),N,[])));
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
    %
    %     % Function "simulated annealing" ----------------------------------
    %     [theta, ~, ~] = sa(@(xest)VARlnlik_exogenous(y(:,(l+1:end)),z,xest,inVar),param_0,[],[],saOpt);
    %     param_0 = theta; % re-set initial parameters for next algorithm
    %
    %     % Function "fminsearch" -> Nedler-Mead simplex --------------------
    % %     display(' ')
    % %     display('-> Performing the Nedler-Mead simplex ------------------')
    %     [theta, ~] = fminsearch(@(xest)VARlnlik_exogenous(y(:,(l+1:end)),z,xest,inVar),param_0,options);
    %     param_0 = theta; % re-set initial parameters for next algorithm

    % Function "fminunc" -> BFGS algorithm (default, see "options") ---
    %     display(' ')
    %     display('-> Performing the BFGS algorithm -----------------------')
    [theta, ~] = fminunc(@(xest)VARlnlik_exogenous(y(:,(l+1:end)),z,xest,inVar),param_0,options);
end

% Likelihood value without penalty
% llk_f              = VARlnlik_exogenous(y(:,(l+1:end)),z,theta,std_b);
% display(' ')
% fprintf('Final likelihood value (with constrainted OLS estimates): %12.8f \n',llk_f)

% Recover parameters
params = reshape(theta,N,[]);
OUT.b1 = params(1:N,1:end-N);
% OUT.b = params(1:N,1:end-N);
OUT.sig = params(1:N,end-N+1:end);

%
%
% zzsum = zeros(size(z,2));
% for j=1:(T-l),% Estimate Standard Errors
%     zzsum = zzsum + z(j,:)' * z(j,:);
% end
% OUT.stErrors       = sqrt(diag(OUT.variance)*diag(inv(zzsum))');
%
