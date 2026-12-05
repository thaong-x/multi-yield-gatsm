function marketPricesRisk = marketPricesRisk_wrong(loadings,in,options,riskFactors)
% We refer to Ang and Piazzesi:
%
% Ang, A. and M. Piazzesi. 2003."A no-arbitrage vector autoregression of
% term structure dynamics with macroeconomic and latent variables." Journal
% of Monetary Economics, vol. 50, pp. 745-787.
%
% (eq. 11, p. 759) ~lambda = ~lambda_0 + ~lambda_1*[P_t;M_t],
%
% where P_t contains the spanned factors and M_t the unspanned factors.
% [P_t;M_t] is a column vector and, thus, lambda_0 also and lambda_1 is a
% square matrix.
%
% In order to identify the market prices of risk related to the spanned
% factors (see multiplication with weighting matrix W later in the
% computations), we make the assumption that the market prices of risk
% related to the unspanned factors are 0 and we end up with:
%
%  _    _            _      _           _                _
% |lambda|          |lambda_0|         |lambda_1 0  ... 0 |
% |  0   |          |   0    |         | 0 ... 0 0  ... 0 |     _     _
% |  .   |          |   .    |         | .     . .  .   . |    |  P_t  |
% |  .   |    =     |   .    |     +   | .     . .   .  . |    |_ M_t _|
% |  .   |          |   .    |         | .     . .    . . |        
% |_ 0  _|          |_  0   _|         |_0 ... 0 0  ... 0_|
%
%
% From equations 17, the market prices or risk appear in the recursions.
% With our notations, this gives:
%
% (eq. 17, p. 760) A*_n+1 = A*_n + B*_n (c_p_sp-sig_q*lambda_0) + .5*B*_n*sig*sig'*B*_n' - rho_0
%                  B*_n+1 = B*_n (phi_p_sp-sig_q*lambda_1) - rho_1,
%
% with c_p_q = (c_p-sig*lambda_0) and phi_p_q = (phi_p-sig*lambda_1)
% denoting the VAR(1) parameters under the risk-neutral measure, c_p_sp
% refering to the elements of c_p that correspond to the spanned factors,
% and phi_p_sp refering to the elements of phi_p that correspond to the
% spanned factors. For the latter, it is a "WRONG ASSUMPTION" since we just
% break the phi_p that was estimated with OLS.
%
% The last element is to compute c_p_q and phi_p_q from the estimated
% dynamics of the latent factors under the risk-neutral measure. The VAR(1)
% dynamics of the spanned factors under the risk-neutral measure is
% obtained as follows.
%
% With:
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

% Retrieve parameters associated with spanned risk factors
c_p_sp = options.mdl.ord'*in.step2Joint.c_p; % rearrange as before Choleski
c_p_sp = c_p_sp(1:options.mdl.nsrf,:); % keep only params of spanned factors
phi_p_sp = options.mdl.ord'*in.step2Joint.phi_p*options.mdl.ord; % rearrange as before Choleski
phi_p_sp = phi_p_sp(1:options.mdl.nsrf,1:options.mdl.nsrf); % keep only params of spanned factors <= (WRONG) ASSUMPTION: delete last (rows and) columns of phi_p (for matrix dimensions to agree in case of multiplications)

% Computations
c_p_q                     = options.mdl.w*aLatent+options.mdl.w*bLatent*in.step2Joint.c_q-options.mdl.w*bLatent*in.step2Joint.phi_q*(options.mdl.w*bLatent)^(-1)*options.mdl.w*aLatent;
phi_p_q                   = options.mdl.w*bLatent*in.step2Joint.phi_q*(options.mdl.w*bLatent)^(-1);
lambda_0                  = in.step2Joint.sig_q^(-1)*(c_p_sp-c_p_q);
lambda_1                  = in.step2Joint.sig_q^(-1)*(phi_p_sp-phi_p_q);
lambda_1                  = [lambda_1 zeros(options.mdl.nsrf,options.mdl.nurf)]; % <= ASSUMPTION: unspanned risk get 0 weight
marketPricesRisk = repmat(lambda_0',size(riskFactors,1),1)+riskFactors*lambda_1';
