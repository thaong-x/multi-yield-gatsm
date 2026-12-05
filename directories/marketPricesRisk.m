function marketPricesRisk = marketPricesRisk(loadings,in,options,sp,riskFactors)
% This function computes the market prices of risk for the model of Joslin,
% Priebsch, and Singleton (2012) with unspanned factors.
%
% Inputs:
%     loadings: loadings of the yields on the principal components and
%               latent factors;
%     in:       parameters estimates;
%     options:  options of the model (weighting matrix W, number of term
%               structures, number of spanned risk factors)
%
% Outputs:
%     marketPricesRisk: market prices of risk with time in line and
%                       "spanned factors" in columns
%
% Following Joslin, Priebsch, and Singleton (2012), equation 10 with our
% notations gives:
%
% lambda = (sig_q)^(-1)*(c_p_short+phi_p_short*Z_t-c_p_q-phi_p_q*P_t),
%
% with c_p_short and phi_p_short respectively denoting the lines in c_p and
% phi_p associated with the spanned factors.
%
% We need first to recover c_p_q and phi_p_q which give the VAR(1) dynamics
% of the spanned factors under the risk-neutral measure. They are obtained
% from the estimated dynamics of the latent factors under the
% risk-neutral measure. With:
%
% F_t = c_q + phi_q*F_t-1 + sig_q_F*eps_q_t
% Y_t = A + B*F_t,
%
% we have:
%
% P_t = W*Y_t = W*A+W*B*F_t
%     = W*A + W*B*(c_q + phi_q * F_t-1 + sig_q_F*eps_q_t)
%     = W*A + W*B*c_q + W*B*phi_q * F_t-1 + W*B*sig_q_F*eps_q_t
%     = W*A + W*B*c_q + W*B*phi_q * ((W*B)^(-1)*(P_t-1-W*A)) + W*B*sig_q_F*eps_q_t
%     = W*A + W*B*c_q - W*B*phi_q*(W*B)^(-1)*WA + W*B*phi_q*(W*B)^(-1)*P_t-1 + W*B*sig_q_F*eps_q_t
% => c_p_q   = W*A + W*B*c_q - W*B*phi_q*(W*B)^(-1)*WA
% => phi_p_q = W*B*phi_q*(W*B)^(-1)

% Need to stack loadings of different term structures (to be able to
% multiply by weighting matrix W)
aLatent = [];
bLatent = [];
for i = 1:options.mdl.nts
    aLatent = [aLatent;loadings.lev.aLatent{i}];
    bLatent = [bLatent;loadings.lev.bLatent{i}];
end

% Recovering the VAR(1) parameters for the unspanned factors under the
% risk-neutral measure
c_p_q                     = options.mdl.w*aLatent+options.mdl.w*bLatent*in.step2Joint.c_q-options.mdl.w*bLatent*in.step2Joint.phi_q*(options.mdl.w*bLatent)^(-1)*options.mdl.w*aLatent;
phi_p_q                   = options.mdl.w*bLatent*in.step2Joint.phi_q*(options.mdl.w*bLatent)^(-1);

% Compute time series of drifts of spanned factors (under both measures)
    % under the risk-neutral measure
drift_sp_q = repmat(c_p_q',size(sp,1),1)-sp*phi_p_q';
    % under the historical measure
c_p_short   = options.mdl.ord'*in.step2Joint.c_p; % rearrange as before Choleski
c_p_short   = c_p_short(1:options.mdl.nsrf); % keep only intercepts of spanned factors
phi_p_short = options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord; % rearrange as before Choleski
phi_p_short = phi_p_short(1:options.mdl.nsrf,:); % keep only lines of spanned factors
drift_sp_p  = repmat(c_p_short',size(riskFactors,1),1)-riskFactors*phi_p_short';

% Market prices of risk
marketPricesRisk = (drift_sp_p-drift_sp_q)*(in.step2Joint.sig_q^(-1))';
