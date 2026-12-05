function [phi_p, sig_p] = penalizedVARlnlik(y,z,b,sigma)


% param_0 = [reshape(b,[],1); sigma(:,1) ; sigma(2:end,2) ; sigma(3,3)];
param_0 = [reshape(b,[],1)];
param_initial = param_0; 

llk_0              = penVARlnlik(y,z,param_0);
display(' ')
fprintf('Initial likelihood value (with unconstrainted OLS estimates): %12.8f \n',llk_0)

% MATLAB ML algorithms (fminsearch, fminunc) options
options = optimset('Display','final','TolX',1e-08,'TolFun',1e-08,'MaxIter',100000,'MaxFunEvals',1000000);

for j=1:1
    % Simulated annealing algorithm options
    if ceil(j/2) == j/2
        display(' ')
        display('-> Performing the bounded simulated annealing ----------')
        saOpt.saStep  = 0.005*ones(numel(param_0),1)/j;
        saOpt.xTransf = 1; % 1:map the parameters to the [-1,+1] support; 0: Perform a simple random walk around the current paremeters values
    else
        display(' ')
        display('-> Performing the unbounded simulated annealing --------')
        saOpt.saStep  = max((0.001/j)*abs(param_0),0.00001);
        saOpt.xTransf = 0; % 1:map the parameters to the [-1,+1] support; 0: Perform a simple random walk around the current paremeters values
    end
    saOpt.display    = 1;
    saOpt.blocks     = 1:numel(param_0);  % optimize over all the parameters
    saOpt.dgYini     = 0.1/(5*j*j);       % initial average variation of the likelihood function
    saOpt.nMax       = 10000000*j;     % max number of initial iterations
    saOpt.nTemp1     = 10*j;              % adjust the temperature if a lower value of the posterior has been accepted
    saOpt.nTemp2     = 100*j;             % adjust the temperature if the number of trials have exceeded saOpt.nTemp2*numel
    saOpt.extStp     = 1.5;               % (Up) Step vector adjustment: increase the step size for the k-th parameter if the number of accepted movements at the current temperature level exceed saOpt.ratMax * numb. Movements
    saOpt.shrStp     = .75;               % (Down) Step vector adjustment decrease the step size for the k-th parameter if the number of accepted movements at the current temperature level is below saOpt.ratMin * numb. Movements
    saOpt.ratMax     = .2;                %
    saOpt.ratMin     = .05;               %
    saOpt.xSubs      = 4/numel(param_0);  % at each step move only saOpt.xSubs*numel(parameter vector)
    saOpt.tempAdjMin = .05;               % Lower bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMin
    saOpt.tempAdjMax = .95;               % Upper bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMax
    saOpt.Dir        = pwd;
    saOpt.Partial    = pwd;
   
    % Function "simulated annealing" ----------------------------------
    [theta, ~, ~] = sa(@(xest)penVARlnlik(y,z,xest),param_0,[],[],saOpt);
    param_0 = theta; % re-set initial parameters for next algorithm
    
    % Function "fminsearch" -> Nedler-Mead simplex --------------------
    display(' ')
    display('-> Performing the Nedler-Mead simplex ------------------')
    [theta, ~] = fminsearch(@(xest)penVARlnlik(y,z,xest),param_0,options);
    param_0 = theta; % re-set initial parameters for next algorithm
    
    % Function "fminunc" -> BFGS algorithm (default, see "options") ---
    display(' ')
    display('-> Performing the BFGS algorithm -----------------------')
    [theta, ~] = fminunc(@(xest)penVARlnlik(y,z,xest),param_0,options);
end



phi_p = reshape(theta(1:end,1),3,[]);
% sig_p = [param_0(end-5:end-3,1), [0; param_0(end-2:end-1,1)], [0;0; param_0(end,1)]];
 
[ty,ny]   = size(y);
errVar    = (y - ((phi_p)*z')')';
% variance = ((ty-1)^(-1)) *sum(diag(errVar'*(errVar))); 
a0 = repmat(reshape(errVar,[],1),1,ny);
a1 = reshape(kron(errVar,ones(1,ny)),ny,[])';
a2 = a1.*a0; 
a3 = reshape(a2',9,[]);
a4 = sum(a3,2);
variance = ((ty-1)^(-1)) * reshape(a4,ny,[]);
[~, sig_p]       = checkcov(variance,'sqrt');

end 


% Compute the likelihood --------------------------------------------------



function llk_p = penVARlnlik(y,z,param_0)


phi_p = reshape(param_0(1:end,1),3,[]);
% sig_p = [param_0(end-5:end-3,1), [0; param_0(end-2:end-1,1)], [0;0; param_0(end,1)]];
 
[ty,ny]   = size(y);
errVar    = (y - ((phi_p)*z')')';
% variance = ((ty-1)^(-1)) *sum(diag(errVar'*(errVar))); 
a0 = repmat(reshape(errVar,[],1),1,ny);
a1 = reshape(kron(errVar,ones(1,ny)),ny,[])';
a2 = a1.*a0; 
a3 = reshape(a2',ny*ny,[]);
a4 = sum(a3,2);
variance = ((ty-1)^(-1)) * reshape(a4,ny,[]);
[~, sig_p]       = checkcov(variance,'sqrt');
logDetSig = log(det(sig_p*sig_p'));
invSigSq  = inv(sig_p*sig_p');
% llk_p     = 0.5*sum(diag(errVar'*(invSigSq)*(errVar)))+ ny*.5*log(2*pi)+ .5*logDetSig - 1*sum(log(normpdf(param_0(13:end-12,1),0,.02)));
llk_p     = 0.5*sum(sum(.5*errVar'*invSigSq.*errVar',2))+ ny*.5*log(2*pi)+ .5*logDetSig - 1*sum(log(normpdf(param_0(13:end-12,1),0,.02)));

end