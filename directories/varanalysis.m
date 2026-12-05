function out = varanalysis(c,phi,sig,a,b,order,additional_shocks,IRFHor,varDecompHor,wantHistDecomp,wantIRF,wantVarDecomp,future_paths,future_shocks,ind_scenarPath,ind_scenarShock,options_mdl,riskFactors, ~)
% 
% AInvTilde = sig;
% AInvTilde(1:7,1:7) = sig(1:7,1:7)*inv(diag([diag(sig(1:3,1:3));BH.sigmautilde]));
% sigInd =  sig;  
% BH.sigmau(4) = BH.theta_max(5)*BH.sigmau(4); 
% sigInd(1:7,1:7) =  AInvTilde(1:7,1:7)*diag([diag(sig(1:3,1:3));BH.sigmau]); 
%  clear
%  load varanalysisdata 
[nmat, nfct] = size(b);  
% wantVarDecomp = 0;
%% Structural shocks (factors) --------------------------------------------
riskFactors_fit = zeros(size(riskFactors,1),size(riskFactors,2 ));
riskFactors_fit(1,:) = riskFactors(1,:); 
for t = 2:size(riskFactors,1)
    riskFactors_fit(t,:) = (c + phi*riskFactors(t-1,:)')';
end 
out.riskFactors_fit = riskFactors_fit; 
out.residuals_factors = riskFactors-riskFactors_fit;
out.residuals_factors(1,:) = 0; 
out.structural_shocks_factors = zeros(size(riskFactors,1),size(riskFactors,2));
out.structural_shocks_factors(:,1:options_mdl.nfct) = [zeros(1,options_mdl.nfct); (sig(1:options_mdl.nfct,1:options_mdl.nfct)^(-1)*out.residuals_factors(2:end,1:options_mdl.nfct)')'];
out.structural_shocks_factors(1,:) = 0;
%% Forecast error variance decomposition ----------------------------------
if wantVarDecomp %|| wantHistDecomp % variance decomposition results will be used as weights for the deterministic component in the historical decompositions
    % Preallocation 
    out.yieldsVarDecomp                   = zeros(nmat,nfct,varDecompHor);
    out.riskFactorsVarDecomp              = zeros(nfct,nfct,varDecompHor);
    out.yieldsRawVarDecomp                = zeros(nmat,nfct,varDecompHor);
    riskFactorsRawVarDecomp               = zeros(nfct,nfct,varDecompHor);
    riskFactorsRawVarDecomp_3setOfFactors = zeros(nfct,3,varDecompHor);
    out.yieldsRawVarDecomp_3setOfFactors  = zeros(nmat,3,varDecompHor);
    vecSig  = sparse(reshape(sig,[],1)); % put all elements of sig in a column vector
    prodSig = sparse(kron(eye(nfct),ones(nfct)).*(vecSig*vecSig'));
    kronPhi = sparse(kron(eye(nfct),phi));
    kronB   = sparse(kron(eye(nfct),b));
    jKronPhi = kronPhi^(1-1); 
    riskFactorsRawVarDecomp(:,:,1)  = reshape(diag(((jKronPhi)*prodSig*(jKronPhi)')),nfct,[]);
    out.riskFactorsVarDecomp(:,:,1) = riskFactorsRawVarDecomp(:,:,1)./repmat(sum(riskFactorsRawVarDecomp(:,:,1),2),1,nfct);
    out.yieldsRawVarDecomp(:,:,1)   = reshape(diag(kronB*((jKronPhi)*prodSig*(jKronPhi)')*kronB'),nmat,[]);
    out.yieldsVarDecomp(:,:,1)      = out.yieldsRawVarDecomp(:,:,1)./repmat(sum(out.yieldsRawVarDecomp(:,:,1),2),1,nfct);
    for j = 2:varDecompHor 
        jKronPhi = kronPhi^(j-1); 
        riskFactorsRawVarDecomp(:,:,j)  = riskFactorsRawVarDecomp(:,:,j-1) + reshape(diag(((jKronPhi)*prodSig*(jKronPhi)')),nfct,[]);
        out.riskFactorsVarDecomp(:,:,j) = riskFactorsRawVarDecomp(:,:,j)./repmat(sum(riskFactorsRawVarDecomp(:,:,j),2),1,nfct);
        out.yieldsRawVarDecomp(:,:,j)   = out.yieldsRawVarDecomp(:,:,j-1) + reshape(diag(kronB*((jKronPhi)*prodSig*(jKronPhi)')*kronB'),nmat,[]);
        out.yieldsVarDecomp(:,:,j)      = out.yieldsRawVarDecomp(:,:,j)./repmat(sum(out.yieldsRawVarDecomp(:,:,j),2),1,nfct);
    end
    out.yieldsVarDecomp                   = out.yieldsVarDecomp(:,1:options_mdl.nfct,:) ;
    out.riskFactorsVarDecomp              = out.riskFactorsVarDecomp(:,1:options_mdl.nfct,:);
    out.yieldsRawVarDecomp                = out.yieldsRawVarDecomp(:,1:options_mdl.nfct,:);

    % to group in 3 set of factors
    riskFactorsRawVarDecomp_country_specific_factors = sum(riskFactorsRawVarDecomp(:,options_mdl.country_specific_factors,:),2);
    riskFactorsRawVarDecomp_common_factors           = sum(riskFactorsRawVarDecomp(:,options_mdl.common_factors,:),2);
    riskFactorsRawVarDecomp_non_fundamental_factors  = sum(riskFactorsRawVarDecomp(:,options_mdl.non_fundamental_factors,:),2);
    yieldsRawVarDecomp_country_specific_factors      = sum(out.yieldsRawVarDecomp(:,options_mdl.country_specific_factors,:),2);
    yieldsRawVarDecomp_common_factors                = sum(out.yieldsRawVarDecomp(:,options_mdl.common_factors,:),2);
    yieldsRawVarDecomp_non_fundamental_factors       = sum(out.yieldsRawVarDecomp(:,options_mdl.non_fundamental_factors,:),2);
    for j = 1:varDecompHor
        riskFactorsRawVarDecomp_3setOfFactors(:,:,j)  = [riskFactorsRawVarDecomp_country_specific_factors(:,:,j),riskFactorsRawVarDecomp_common_factors(:,:,j),riskFactorsRawVarDecomp_non_fundamental_factors(:,:,j)];
        out.yieldsRawVarDecomp_3setOfFactors(:,:,j)   = [yieldsRawVarDecomp_country_specific_factors(:,:,j),yieldsRawVarDecomp_common_factors(:,:,j),yieldsRawVarDecomp_non_fundamental_factors(:,:,j)];
        out.riskFactorsVarDecomp_3setOfFactors(:,:,j) = riskFactorsRawVarDecomp_3setOfFactors(:,:,j)./repmat(sum(riskFactorsRawVarDecomp_3setOfFactors(:,:,j),2),1,3);
        out.yieldsVarDecomp_3setOfFactors(:,:,j)      = out.yieldsRawVarDecomp_3setOfFactors(:,:,j)./repmat(sum(out.yieldsRawVarDecomp_3setOfFactors(:,:,j),2),1,3);
    end
end   

%% Historical decompositions ----------------------------------------------
if wantHistDecomp
%     x0 = repmat(riskFactors(1,:)',1,nfct).*out.riskFactorsVarDecomp(:,:,end); % here we use results from the variance decomposition above
%     cc = repmat(c,1,nfct).*out.riskFactorsVarDecomp(:,:,end); % here we use results from the variance decomposition above
%     aa = repmat(a,1,nfct).*out.yieldsVarDecomp(:,:,end); % here we use results from the variance decomposition above
    x0 = repmat([riskFactors(1,1:options_mdl.nfct)'; riskFactors(1,options_mdl.nfct+1:end)'],1,nfct)./nfct; % here we use results from the variance decomposition above
     
    cc = repmat(c,1,nfct)./nfct; % here we use results from the variance decomposition above
%     cc(:,options_mdl.nfct+1:end) = 0; 
%     aa = repmat(a,1,nfct)./options_mdl.nfct; %options_mdl.nfct; % here we use results from the variance decomposition above
    aa = repmat(a,1,nfct)./nfct; %options_mdl.nfct; % here we use results from the variance decomposition above
    T  = size(riskFactors,1); % sample length
    out.yieldsHistDecomp        = zeros(nmat,options_mdl.nfct,T); % out.yieldsHistDecomp(1,:,j) = contribution of the k shocks to the the movements of the 1st variable at time j
    out.yieldsHistDetComp       = zeros(nmat,options_mdl.nfct,T);
    out.yieldsHistOriginal      = zeros(nmat,options_mdl.nfct,T);
    out.riskFactorsHistDecomp   = zeros(options_mdl.nfct,options_mdl.nfct,T);
    out.riskFactorsHistDetComp  = zeros(options_mdl.nfct,options_mdl.nfct,T);
    out.riskFactorsHistOriginal = zeros(options_mdl.nfct,options_mdl.nfct,T);
    riskFactorsHistDecomp   = (zeros(nfct,nfct));
    jriskFactorsHistDetComp = x0; 
    for j = 1:T     
        jriskFactorsHistDetComp            = cc + sparse(phi) * jriskFactorsHistDetComp; % deterministic component
        riskFactorsHistDecomp              = sparse(phi) * riskFactorsHistDecomp + sparse(sig) * sparse(diag(out.structural_shocks_factors(j,:)));
%         out.riskFactorsHistDetComp(:,:,j)  = jriskFactorsHistDetComp;
        out.riskFactorsHistDetComp(:,:,j)  = [jriskFactorsHistDetComp(1:options_mdl.nfct,1:options_mdl.nsrf) ...
            sum(reshape(jriskFactorsHistDetComp(1:options_mdl.nfct,options_mdl.nsrf+1:end),[],(options_mdl.nurf),options_mdl.nlunsp),3)]; 
        out.riskFactorsHistDecomp(:,:,j)   =[riskFactorsHistDecomp(1:options_mdl.nfct,1:options_mdl.nsrf) ...
            sum(reshape(riskFactorsHistDecomp(1:options_mdl.nfct,options_mdl.nsrf+1:end),[],(options_mdl.nurf),options_mdl.nlunsp),3)]; 
        out.riskFactorsHistOriginal(:,:,j) = out.riskFactorsHistDetComp(:,:,j) + out.riskFactorsHistDecomp(:,:,j);
        jYieldsHistDetComp = aa + b * jriskFactorsHistDetComp; 
        jYieldsHistDecomp = b * riskFactorsHistDecomp;
        out.yieldsHistDetComp(:,:,j)       = [jYieldsHistDetComp(:,1:options_mdl.nsrf) ...
            sum(reshape(jYieldsHistDetComp(:,options_mdl.nsrf+1:end),[],(options_mdl.nurf),options_mdl.nlunsp),3)]; 
        out.yieldsHistDecomp(:,:,j)        = [jYieldsHistDecomp(:,1:options_mdl.nsrf) ...
            sum(reshape(jYieldsHistDecomp(:,options_mdl.nsrf+1:end),[],(options_mdl.nurf),options_mdl.nlunsp),3)]; 
        out.yieldsHistOriginal(:,:,j)      = out.yieldsHistDetComp(:,:,j) + out.yieldsHistDecomp(:,:,j);
    end
%     out.yieldsHistDecomp        = out.yieldsHistDecomp(:,1:options_mdl.nfct,:); % out.yieldsHistDecomp(1,:,j) = contribution of the k shocks to the the movements of the 1st variable at time j
%     out.yieldsHistDetComp       = out.yieldsHistDetComp(:,1:options_mdl.nfct,:);
%     out.yieldsHistOriginal      = out.yieldsHistOriginal(:,1:options_mdl.nfct,:);
%     out.riskFactorsHistDecomp   = out.riskFactorsHistDecomp(:,1:options_mdl.nfct,:);
%     out.riskFactorsHistDetComp  = out.riskFactorsHistDetComp(:,1:options_mdl.nfct,:);
%     out.riskFactorsHistOriginal = out.riskFactorsHistOriginal(:,1:options_mdl.nfct,:);
 
    
    % to group in 3 sets of factors
    out.riskFactorsHistOriginal_country_specific_factors = sum(out.riskFactorsHistOriginal(:,options_mdl.country_specific_factors,:),2);
    out.riskFactorsHistOriginal_common_factors           = sum(out.riskFactorsHistOriginal(:,options_mdl.common_factors,:),2);
    out.riskFactorsHistOriginal_non_fundamental_factors  = sum(out.riskFactorsHistOriginal(:,options_mdl.non_fundamental_factors,:),2);
    out.yieldsHistOriginal_country_specific_factors      = sum(out.yieldsHistOriginal(:,options_mdl.country_specific_factors,:),2);
    out.yieldsHistOriginal_common_factors                = sum(out.yieldsHistOriginal(:,options_mdl.common_factors,:),2);
    out.yieldsHistOriginal_non_fundamental_factors       = sum(out.yieldsHistOriginal(:,options_mdl.non_fundamental_factors,:),2);
    for j = 1:T
        out.riskFactorsHistOriginal_3setOfFactors(:,:,j) = [out.riskFactorsHistOriginal_country_specific_factors(:,:,j),out.riskFactorsHistOriginal_common_factors(:,:,j),out.riskFactorsHistOriginal_non_fundamental_factors(:,:,j)];
        out.yieldsHistOriginal_3setOfFactors(:,:,j)      = [out.yieldsHistOriginal_country_specific_factors(:,:,j),out.yieldsHistOriginal_common_factors(:,:,j),out.yieldsHistOriginal_non_fundamental_factors(:,:,j)];
    end 
end

%% Impulse response functions ---------------------------------------------
% For the model P(t+1) = mu + phi * P(t) + sig * error(t+1),
% delta_P(t)/delta_error(t) = sig,
% delta_P(t+1)/delta_error(t) = phi * delta_P(t)/delta_error(t),
% delta_P(t+2)/delta_error(t) = phi * delta_P(t+1)/delta_error(t)
% ...
% delta_P(t+IRFHor)/delta_error(t) = phi*delta_P(t+IRFHor-1)/delta_error(t)
if wantIRF 
    % Preallocation
    out.yieldsIRF      = zeros(nmat,nfct,IRFHor); 
    out.riskFactorsIRF = zeros(nfct,nfct,IRFHor);
    out.yieldsIRFCum      = zeros(nmat,nfct,IRFHor);
    out.riskFactorsIRFCum = zeros(nfct,nfct,IRFHor);

    % time 1
    derivative_wrt_error      = sparse(sig * eye(nfct)); % 1 StD shock per factor
    out.riskFactorsIRF(:,:,1) = derivative_wrt_error;
    out.yieldsIRF(:,:,1)      = b * derivative_wrt_error;
    out.riskFactorsIRFCum(:,:,1) = derivative_wrt_error;
    out.yieldsIRFCum(:,:,1)      = b * derivative_wrt_error;
    % time 2 up to IRFHor
    for j = 2:IRFHor 
        derivative_previous       = derivative_wrt_error; 
        derivative_wrt_error      =  sparse(phi) * derivative_previous;
        out.riskFactorsIRF(:,:,j) = derivative_wrt_error;
        out.yieldsIRF(:,:,j)      =  b * derivative_wrt_error;
        out.riskFactorsIRFCum(:,:,j) = out.riskFactorsIRFCum(:,:,j-1)+derivative_wrt_error;
        out.yieldsIRFCum(:,:,j)      = out.yieldsIRFCum(:,:,j-1) + b * derivative_wrt_error;
    end
    out.yieldsIRF      = out.yieldsIRF(:,1:options_mdl.nfct,:);
    out.riskFactorsIRF = out.riskFactorsIRF(:,1:options_mdl.nfct,:);
    out.yieldsIRFCum      = out.yieldsIRFCum(:,1:options_mdl.nfct,:);
    out.riskFactorsIRFCum = out.riskFactorsIRFCum(:,1:options_mdl.nfct,:);
    
    if isempty(additional_shocks)==0 % same procedure for "additional shocks" (other than 1 StD per factor), if the matrix is not empty
        additional_shocks = order'*additional_shocks; % order of variables as before Choleski ordering
        % Preallocation
        n_add_shocks = size(additional_shocks,2);
        out.yieldsIRF_add      = zeros(nmat,n_add_shocks,IRFHor); 
        out.riskFactorsIRF_add = zeros(nfct,n_add_shocks,IRFHor);
        % time 1
        derivative_wrt_error          = sig * additional_shocks; % additional shocks
        out.riskFactorsIRF_add(:,:,1) = derivative_wrt_error;
        out.yieldsIRF_add(:,:,1)      = b * derivative_wrt_error;
        % time 2 up to IRFHor
        for j = 2:IRFHor 
            derivative_previous           = derivative_wrt_error; 
            derivative_wrt_error          = phi * derivative_previous;
            out.riskFactorsIRF_add(:,:,j) = derivative_wrt_error;
            out.yieldsIRF_add(:,:,j)      = b * derivative_wrt_error;
        end
    end
end

%% Scenario analysis ------------------------------------------------------
    
    % Future paths given and recover structural shocks
    % The methodology is taken from Doan, Litterman, and Sims (1986,
    % section "measuring the likelihood of alternative paths", p.26-30)
    % [and Luetkepohl (2011, section 8.4, p21)]. That is, when a path is
    % given, we recover structural shocks by using the "least square
    % solution" to the minimisation problem exposed in the papers above.
if isempty(future_paths)==0 % enter if not empty
        
        % Unconditional forecasts for the factors
    out.Unconditional_forecasts      = zeros(size(future_paths,1),size(riskFactors,2));
    out.Unconditional_forecasts(1,:) = (c+phi*riskFactors(ind_scenarPath-1,:)')';
    for t = 2:size(future_paths,1)
        out.Unconditional_forecasts(t,:) = (c+phi*out.Unconditional_forecasts(t-1,:)')';
    end
    
        % Differences unconditional forecasts and future paths of factors:
        % construction of vector "r"
    [ind_l,ind_c,v_future_paths] = find(future_paths+999); % "+999" to set to 0 the future values of variables for which no scenario is imposed
    future_paths = reshape(v_future_paths-999,size(future_paths,1),[]); % reshape non-zero elements of vector into matrix
    unique_ind_c = unique(ind_c); % keep only unique numbers of columns (indicates which variables have an imposed scenario)
    Unconditional_forecasts_scenar = out.Unconditional_forecasts(unique(ind_l),unique_ind_c); % retrieve unconditional forecasts corresponding to non-zeros scenario elements
    r = future_paths-Unconditional_forecasts_scenar; % residuals computed as difference
    r = reshape(r,[],1); % stack residuals in a column vector
        
        % Impulse responses of factors and construction of matrix "R"
    imp_resp        = zeros(size(riskFactors,2),size(riskFactors,2),size(future_paths,1));
    imp_resp(:,:,1) = sig;
    for t = 2:size(future_paths,1)
        imp_resp(:,:,t) = phi^(t-1)*sig;
    end
            % Intermediate "R"
    R_time1_per_variable = zeros(size(future_paths,1),size(riskFactors,2),size(riskFactors,2)); % corresponds to first 2x2 matrix in Doan, Litterman, and Sims (1986, eq42, p29)
    for t = 1:size(future_paths,1)
        for i = 1:length(unique_ind_c)
            R_time1_per_variable(t,:,unique_ind_c(i)) = imp_resp(unique_ind_c(i),:,t);
        end
    end
            % Other intermediate "R"
    R_per_variable = [];
    m_zeros = zeros(size(future_paths,1),size(riskFactors,2),size(riskFactors,2));
    for t = 1:size(future_paths,1)
        R_per_variable = [R_per_variable, [m_zeros(1:t-1,:,unique_ind_c);R_time1_per_variable(1:end-t+1,:,unique_ind_c)]];
    end
            % Final "R"
    R = [];
    for z = 1:size(R_per_variable,3)
        R = [R; R_per_variable(:,:,z)]; % stacked in same order as residuals "r"
    end
    
        % "Least square solution" (see above - Doan, Litterman, and Sims)
    v_struct_shocks = R'*(R*R')^(-1)*r;
    out.scenarPath_struct_shocks = reshape(v_struct_shocks,size(riskFactors,2),size(future_paths,1)); % put column vector in matrix form
    
        % Construction of conditional forecasts for the factors
        % (same as unconditional forecasts but with structural shocks)
    out.scenarPath_conditional_forecasts      = zeros(size(future_paths,1),size(riskFactors,2));
    out.scenarPath_conditional_forecasts(1,:) = (c+phi*riskFactors(ind_scenarPath-1,:)'+sig*out.scenarPath_struct_shocks(:,1))';
    for t = 2:size(future_paths,1)
        out.scenarPath_conditional_forecasts(t,:) = (c+phi*out.scenarPath_conditional_forecasts(t-1,:)'+sig*out.scenarPath_struct_shocks(:,t))';
    end
    
        % Conditional forecasts for the yields
    out.scenarPath_conditional_forecasts_yields      = zeros(size(future_paths,1),nmat);
    out.scenarPath_conditional_forecasts_yields(1,:) = (a+b*out.scenarPath_conditional_forecasts(1,:)')';
    for t = 2:size(future_paths,1)
        out.scenarPath_conditional_forecasts_yields(t,:) = (a+b*out.scenarPath_conditional_forecasts(t,:)')';
    end
    
        % Unconditional forecasts for the yields
    out.Unconditional_forecasts_yields      = zeros(size(future_paths,1),nmat);
    out.Unconditional_forecasts_yields(1,:) = (a+b*out.Unconditional_forecasts(1,:)')';
    for t = 2:size(future_paths,1)
        out.Unconditional_forecasts_yields(t,:) = (a+b*out.Unconditional_forecasts(t,:)')';
    end
end

    % Future structural shocks given and recover paths
if isempty(future_shocks)==0 % enter if not empty
    
        % Unconditional forecasts for the factors
    out.Unconditional_forecasts      = zeros(size(future_shocks,1),size(riskFactors,2));
    out.Unconditional_forecasts(1,:) = (c+phi*riskFactors(ind_scenarShock-1,:)')';
    for t = 2:size(future_shocks,1)
        out.Unconditional_forecasts(t,:) = (c+phi*out.Unconditional_forecasts(t-1,:)')';
    end
    
        % Construction of conditional forecasts for the factors
    [ind_l,ind_c]                 = find(future_shocks+999); % "+999" to set to 0 the future values of variables for which no structural shocks are imposed
    out.scenarShock_struct_shocks = zeros(size(riskFactors,2),size(future_shocks,1));
    unique_ind_c = unique(ind_c);
    for i = 1:length(unique_ind_c)
        out.scenarShock_struct_shocks(unique_ind_c(i),unique(ind_l)) = future_shocks(unique(ind_l),unique_ind_c(i))'; % retrieve non-zero future shocks
    end
    out.scenarShock_conditional_forecasts      = zeros(size(future_shocks,1),size(riskFactors,2));
    out.scenarShock_conditional_forecasts(1,:) = (c+phi*riskFactors(ind_scenarShock-1,:)'+sig*out.scenarShock_struct_shocks(:,1))';
    for t = 2:size(future_shocks,1)
        out.scenarShock_conditional_forecasts(t,:) = (c+phi*out.scenarShock_conditional_forecasts(t-1,:)'+sig*out.scenarShock_struct_shocks(:,t))';
    end
    
        % Construction of conditional forecasts for the yields
    out.scenarShock_conditional_forecasts_yields      = zeros(size(future_shocks,1),nmat);
    out.scenarShock_conditional_forecasts_yields(1,:) = (a+b*out.scenarShock_conditional_forecasts(1,:)')';
    for t = 2:size(future_shocks,1)
        out.scenarShock_conditional_forecasts_yields(t,:) = (a+b*out.scenarShock_conditional_forecasts(t,:)')';
    end
    
        % Unconditional forecasts for the yields
    out.Unconditional_forecasts_yields      = zeros(size(future_shocks,1),nmat);
    out.Unconditional_forecasts_yields(1,:) = (a+b*out.Unconditional_forecasts(1,:)')';
    for t = 2:size(future_shocks,1)
        out.Unconditional_forecasts_yields(t,:) = (a+b*out.Unconditional_forecasts(t,:)')';
    end
end
