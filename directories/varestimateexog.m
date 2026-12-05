function OUT = varestimateexog(y,l,penalty_complex_eigenvalues,mdl,exog,opt)

 
[N,T] = size(y);
z     = [lagmatrix1(y,l) exog];   
if N>T, y=y'; end
[N,T]=size(y);% Number of row and columns of y
OUT.y0    = y(:,1);
OUT.yMean = mean(y,2);
OUT.y     = y(:,(l+1:end));
if mdl.zeroRestrictions==0 % if no zero restrictions, all parameters are free
    if opt.lasso 
        OUT.b = [];
        for j = 1:size(OUT.y,1)
            [B,FitInfo] = lassoglm(z(:,2:end),OUT.y(j,:)','normal','CV',10);
            %                 [B,FitInfo] = lasso(z(:,2:end),OUT.y(j,:)','CV',100,'NumLambda',100,'LambdaRatio',1e-4)
            OUT.b  = [OUT.b; FitInfo.Intercept(FitInfo.IndexMinDeviance)  B(:,FitInfo.IndexMinDeviance)'];
        end
    else
        OUT.b    = OUT.y*z/(z'*z);% Estimate coefficients
    end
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%    
% elseif 1 %(Hans' zero and no country-specific effect on common and non-fundamental variables)
%     nurf_country_specific = length(mdl.country_specific_factors);
%     % ncs = not country specific
%     y_ncs = OUT.y(1:end-nurf_country_specific,:);
%     z_ncs = z(:,1:end-nurf_country_specific);
%     b_ncs = y_ncs*z_ncs/(z_ncs'*z_ncs);
%     % cs = country specific
%     y_cs  = OUT.y([end-nurf_country_specific+1:end-2 end],:); 
%     b_cs  = y_cs*z/(z'*z);
%     y_b   = OUT.y(12,:);
%     z_b   = z(:,[1:5 7:end]);
%     b_b   = y_b*z_b/(z_b'*z_b);
%     OUT.b = zeros (13,14);
%     OUT.b(1:8,1:9) = b_ncs;
%     OUT.b(9:11,:)  = b_cs(1:3,:);
%     OUT.b(12,1:5)  = b_b(1:5);
%     OUT.b(12,7:end)= b_b(6:end);
%     OUT.b(13,:)    = b_cs(end,:);
%     OUT.errors     = OUT.y-OUT.b*z';
%     OUT.variance   = cov(OUT.errors',1);
%     [~, OUT.sigma] = checkcov(OUT.variance,'sqrt');        
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
elseif mdl.zeroRestrictions==1 % zero restrictions to avoid that country-specific variables enter common and non-fundamental variables equations and make sure that principal components based on the same dataset are orthogonal to each other
    nurf_country_specific = length(mdl.country_specific_factors);
    % ncs = not country specific
    y_ncs = OUT.y(1:end-nurf_country_specific,:); 
    z_ncs = z(:,1:end-nurf_country_specific);
    b_ncs = y_ncs*z_ncs/(z_ncs'*z_ncs);
    % cs = country specific
    y_cs  = OUT.y(end-nurf_country_specific+1:end,:); 
    b_cs  = y_cs*z/(z'*z);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     % VAR for country-specific variables only
%     z_cs   = [ones(size(z,1),1),z(:,end-nurf_country_specific+1:end)];
%     b_cscs  = y_cs*z_cs/(z_cs'*z_cs)
%     real(eig(b_cscs(:,2:end)))
%     imag(eig(b_cscs(:,2:end)))
%     abs(eig(b_cscs(:,2:end)))
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Output
    OUT.b          = [b_ncs, zeros(size(b_ncs,1),nurf_country_specific);b_cs];
    OUT.errors     = OUT.y-OUT.b*z';
    OUT.variance   = cov(OUT.errors',1);
    [~, OUT.sigma] = checkcov(OUT.variance,'sqrt');    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     param_0        = [OUT.b,OUT.sigma]; % initial values for ML algorithms
%     param_0        = reshape(param_0,size(param_0,1)*size(param_0,2),1); % put in a vector
%     llk_0          = VARlnlik(y,param_0,0)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     % without complex eigenvalues
%         % rough deletion of imaginary part of complex eigenvalues
%     [V,D]   = eig(OUT.b(:,2:end));
%     phi_p_c = V*real(D)/V;
%     OUT.b_c = [OUT.b(:,1),phi_p_c];
%     real(eig(phi_p_c))
%     imag(eig(phi_p_c))
%     abs(eig(phi_p_c)) % modulus
%     errors     = OUT.y-OUT.b_c*z';
%     variance   = cov(errors',1);
%     [~, sigma] = checkcov(variance,'sqrt');    
%     param_0    = [OUT.b_c,sigma]; 
%     param_0    = reshape(param_0,size(param_0,1)*size(param_0,2),1); % put in a vector
%     llk_0_c    = VARlnlik(y,param_0,0)
%         % OLS 2 steps
%         % Y_t  = c_p + phi_p*Y_t-1
%         % Y_t  = c_p + V*D/V*Y_t-1
%         % Y*_t = c*_p + D*Y*_t-1 (by multiplying by V^(-1) to the left)
%     OUT.y_c_ols        = V\OUT.y; % variable transformation
%     z_c_ols            = [ones(size(OUT.y,2),1),(V\z(:,2:end)')']; % variable transformation
%     OUT.b_c_ols_interm = OUT.y_c_ols*conj(z_c_ols)/(z_c_ols'*conj(z_c_ols)); % "2nd" stage of OLS with conj(z)= conjugate of z
%     c_p_c_ols          = V*OUT.b_c_ols_interm(:,1); % times V to recover params of original model
%     phi_p_c_ols        = V*OUT.b_c_ols_interm(:,2:end)/V; % times V to recover params of original model
%     OUT.b_c_ols        = [c_p_c_ols,phi_p_c_ols];
%     real(eig(phi_p_c_ols))
%     imag(eig(phi_p_c_ols))
%     abs(eig(phi_p_c_ols))
%     errors      = OUT.y-OUT.b_c_ols*z';
%     variance    = cov(errors',1);
%     [~, sigma]  = checkcov(variance,'sqrt');    
%     param_0     = [OUT.b_c_ols,sigma]; 
%     param_0     = reshape(param_0,size(param_0,1)*size(param_0,2),1); % put in a vector
%     llk_0_c_ols = VARlnlik(y,param_0,0)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
else %mdl.zeroRestrictions==2
    OUT.b = zeros(size(OUT.y,1),size(OUT.y,1));
    for i = 1:size(OUT.y,1)
        ii = mdl.order(i); % find number of variables in original ordering (before Choleski)
        regressors_orig = mdl.order;
        if 0 % any(ii==mdl.non_fundamental_factors) % if non-fundamental variable
            to_exclude = [mdl.country_specific_factors mdl.US10y]; % exclude country-specific variables
            for j = 1:length(to_exclude)
                regressors_orig = regressors_orig(regressors_orig~=to_exclude(j)); % if variable is one of the OIS PCs, then the regressors are all variables but not the other OIS PCs and not the country-specific variables
            end
%             regressors_orig = [regressors_orig, ii]; % add back own lag
            [regressors_chol, ~] = find(mdl.ord(:,regressors_orig)); % position of regressors after Choleski ordering
            regressors_chol = sort(regressors_chol);
        elseif any(ii==mdl.PC_OIS) 
%             to_exclude = [mdl.PC_OIS mdl.PC_country_spreads mdl.PC_EA_spreads mdl.country_specific_factors mdl.US10y mdl.VIX mdl.F2S];
            to_exclude = [mdl.country_specific_factors mdl.US10y];
            for j = 1:length(to_exclude)
                regressors_orig = regressors_orig(regressors_orig~=to_exclude(j)); % if variable is one of the OIS PCs, then the regressors are all variables but not the other OIS PCs and not the country-specific variables
            end
%             regressors_orig = [regressors_orig, ii]; % add back own lag
            [regressors_chol, ~] = find(mdl.ord(:,regressors_orig)); % position of regressors after Choleski ordering
            regressors_chol = sort(regressors_chol);
        elseif any(ii==mdl.PC_country_spreads) 
%             to_exclude = [mdl.PC_OIS mdl.PC_country_spreads mdl.PC_EA_spreads mdl.US10y mdl.VIX mdl.F2S];
            to_exclude = [mdl.US10y mdl.PC_EA_spreads];
            for j = 1:length(to_exclude)
                regressors_orig = regressors_orig(regressors_orig~=to_exclude(j)); % if variable is one of the OIS PCs, then the regressors are all variables but not the other OIS PCs and not the country-specific variables
            end
%             regressors_orig = [regressors_orig, ii]; % add back own lag
            [regressors_chol, ~] = find(mdl.ord(:,regressors_orig)); % position of regressors after Choleski ordering
            regressors_chol = sort(regressors_chol);
        elseif any(ii==mdl.PC_EA_spreads) 
%             to_exclude = [mdl.PC_OIS mdl.PC_country_spreads mdl.PC_EA_spreads mdl.country_specific_factors mdl.US10y mdl.VIX mdl.F2S];
            to_exclude = [mdl.country_specific_factors mdl.US10y];
            for j = 1:length(to_exclude)
                regressors_orig = regressors_orig(regressors_orig~=to_exclude(j)); % if variable is one of the OIS PCs, then the regressors are all variables but not the other OIS PCs and not the country-specific variables
            end
%             regressors_orig = [regressors_orig, ii]; % add back own lag
            [regressors_chol, ~] = find(mdl.ord(:,regressors_orig)); % position of regressors after Choleski ordering
            regressors_chol = sort(regressors_chol);
        elseif any(ii==mdl.infl) % variable is country-specific but not a PC
            to_exclude = [mdl.US10y mdl.PC_EA_spreads];
            for j = 1:length(to_exclude)
                regressors_orig = regressors_orig(regressors_orig~=to_exclude(j)); % if variable is one of the OIS PCs, then the regressors are all variables but not the other OIS PCs and not the country-specific variables
            end            
            [regressors_chol, ~] = find(mdl.ord(:,regressors_orig)); % position of regressors after Choleski ordering
            regressors_chol = sort(regressors_chol);
        elseif any(ii==mdl.DoGDP) % variable is country-specific but not a PC
            to_exclude = [mdl.US10y mdl.PC_EA_spreads];
            for j = 1:length(to_exclude)
                regressors_orig = regressors_orig(regressors_orig~=to_exclude(j)); % if variable is one of the OIS PCs, then the regressors are all variables but not the other OIS PCs and not the country-specific variables
            end            
            [regressors_chol, ~] = find(mdl.ord(:,regressors_orig)); % position of regressors after Choleski ordering
            regressors_chol = sort(regressors_chol);
        elseif any(ii==mdl.country_specific_factors) % variable is country-specific but not a PC
%             to_exclude = [mdl.US10y];
            to_exclude = [mdl.US10y mdl.PC_EA_spreads];
            for j = 1:length(to_exclude)
                regressors_orig = regressors_orig(regressors_orig~=to_exclude(j)); % if variable is one of the OIS PCs, then the regressors are all variables but not the other OIS PCs and not the country-specific variables
            end            
            %regressors_orig = mdl.order;
            [regressors_chol, ~] = find(mdl.ord(:,regressors_orig)); % position of regressors after Choleski ordering
            regressors_chol = sort(regressors_chol);
        elseif any(ii==mdl.ESI) % if variable is ESI
%             to_exclude = [mdl.country_specific_factors mdl.US10y];
            to_exclude = [mdl.country_specific_factors mdl.US10y];
            for j = 1:length(to_exclude)
                regressors_orig = regressors_orig(regressors_orig~=to_exclude(j)); % if variable is one of the OIS PCs, then the regressors are all variables but not the other OIS PCs and not the country-specific variables
            end
            [regressors_chol, ~] = find(mdl.ord(:,regressors_orig)); % position of regressors after Choleski ordering
            regressors_chol = sort(regressors_chol);
        elseif any(ii==mdl.US10y)
%             to_exclude = [mdl.country_specific_factors mdl.VIX mdl.PC_OIS mdl.PC_country_spreads mdl.PC_EA_spreads mdl.F2S];
            to_exclude = [mdl.order];
            for j = 1:length(to_exclude)
                regressors_orig = regressors_orig(regressors_orig~=to_exclude(j)); % if variable is one of the OIS PCs, then the regressors are all variables but not the other OIS PCs and not the country-specific variables
            end
            regressors_orig = [regressors_orig, mdl.VIX ii]; % add back own lag            
            [regressors_chol, ~] = find(mdl.ord(:,regressors_orig)); % position of regressors after Choleski ordering
            regressors_chol = sort(regressors_chol);            
        elseif any(ii==mdl.VIX)
%             to_exclude = [mdl.country_specific_factors mdl.PC_OIS mdl.PC_EA_spreads mdl.US10y mdl.F2S];
            to_exclude = [mdl.country_specific_factors];
            for j = 1:length(to_exclude)
                regressors_orig = regressors_orig(regressors_orig~=to_exclude(j)); % if variable is one of the OIS PCs, then the regressors are all variables but not the other OIS PCs and not the country-specific variables
            end
            [regressors_chol, ~] = find(mdl.ord(:,regressors_orig)); % position of regressors after Choleski ordering
            regressors_chol = sort(regressors_chol);            
        elseif any(ii==mdl.F2S)
%             to_exclude = [mdl.country_specific_factors mdl.PC_OIS mdl.PC_EA_spreads mdl.US10y mdl.VIX];
            to_exclude = [mdl.country_specific_factors mdl.US10y];
            for j = 1:length(to_exclude)
                regressors_orig = regressors_orig(regressors_orig~=to_exclude(j)); % if variable is one of the OIS PCs, then the regressors are all variables but not the other OIS PCs and not the country-specific variables
            end
            [regressors_chol, ~] = find(mdl.ord(:,regressors_orig)); % position of regressors after Choleski ordering
            regressors_chol = sort(regressors_chol);            
        else % else the variable is a common variable (and not a PC) (can maybe be a non-fundamental variable as well) and the regressors are all the variables but not the country-specific variables
%             to_exclude = [mdl.country_specific_factors mdl.US10y];
            to_exclude = [mdl.country_specific_factors mdl.US10y];
            for j = 1:length(to_exclude)
                regressors_orig = regressors_orig(regressors_orig~=to_exclude(j)); % if variable is one of the OIS PCs, then the regressors are all variables but not the other OIS PCs and not the country-specific variables
            end
            [regressors_chol, ~] = find(mdl.ord(:,regressors_orig)); % position of regressors after Choleski ordering
            regressors_chol = sort(regressors_chol);
        end
        y_i = OUT.y(i,:);
        regressors_chol = regressors_chol+1; % "+1" for intercept in "z"
        z_i = z(:,[1 regressors_chol']);
        b_i = y_i*z_i/(z_i'*z_i);
        OUT.b(i,[1 regressors_chol']) = b_i;
    end    
    OUT.errors     = OUT.y-OUT.b*z';
    OUT.variance   = cov(OUT.errors',1);
    [~, OUT.sigma] = checkcov(OUT.variance,'sqrt');    
end
% Restrict estimation to real space for eigenvalues (optional) [to avoid
% oscilliating IRFs]
if l==1 && penalty_complex_eigenvalues
    % Check stationarity of VAR for unconstrained OLS estimates
    display(' ')
    display('Check for stationarity with unconstrained OLS estimates:')
    OLS_eigenvalues         = eig(OUT.b(:,2:end));
    OLS_eigenvalues_modulus = abs(OLS_eigenvalues);
    if OLS_eigenvalues_modulus<1
        display('    OK (the VAR is stationary)')
    else
        display('    Not OK (the VAR is not stationary)')
    end
    display('        -> the eigenvalues of phi_p are (modulus and not modulus):')
    fprintf('%5.4g         %5.4g + %5.4g i \n', [OLS_eigenvalues_modulus real(OLS_eigenvalues) imag(OLS_eigenvalues)].');
    
    % Prepare input for ML algorithms
    param_0            = [OUT.b,OUT.sigma]; % initial values for ML algorithms
    param_0            = reshape(param_0,size(param_0,1)*size(param_0,2),1); % put in a vector
    llk_0              = VARlnlik(y,param_0,0);
    display(' ')
    fprintf('Initial likelihood value (with unconstrainted OLS estimates): %12.8f \n',llk_0)
    
    % MATLAB ML algorithms (fminsearch, fminunc) options
    options = optimset('Display','final','TolX',1e-08,'TolFun',1e-08,'MaxIter',opt.nIterFmin,'MaxFunEvals',opt.nIterFmin);
    
    for j=1:opt.nLoops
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
        saOpt.nMax       = opt.nIterSA*j;     % max number of initial iterations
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
        [theta, ~, ~] = sa(@(xest)VARlnlik(y,xest,penalty_complex_eigenvalues),param_0,[],[],saOpt);
        param_0 = theta; % re-set initial parameters for next algorithm

        % Function "fminsearch" -> Nedler-Mead simplex --------------------
        display(' ')
        display('-> Performing the Nedler-Mead simplex ------------------')
        [theta, ~] = fminsearch(@(xest)VARlnlik(y,xest,penalty_complex_eigenvalues),param_0,options);
        param_0 = theta; % re-set initial parameters for next algorithm

        % Function "fminunc" -> BFGS algorithm (default, see "options") ---
        display(' ')
        display('-> Performing the BFGS algorithm -----------------------')
        [theta, ~] = fminunc(@(xest)VARlnlik(y,xest,penalty_complex_eigenvalues),param_0,options);
    end
    
    % Likelihood value without penalty
    llk_f = VARlnlik(y,theta,0);
    display(' ')
    fprintf('Final likelihood value (with constrainted OLS estimates): %12.8f \n',llk_f)
    
    % Recover parameters
    OUT.b        = reshape(theta(1:N+N^2),N,N+1);
    OUT.sigma    = reshape(theta(N+N^2+1:end),N,N);
    OUT.variance = OUT.sigma*OUT.sigma';
end

zzsum = zeros(size(z,2));
for j=1:(T-l),% Estimate Standard Errors
    zzsum = zzsum + z(j,:)' * z(j,:);
end
OUT.stErrors       = sqrt(diag(OUT.variance)*diag(inv(zzsum))');

