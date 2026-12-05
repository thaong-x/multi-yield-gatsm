function BT = sample_BT(yT, XT, alphaT, sigmaT, Q, B00, P00, n, p, T)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 'sample_BT' takes a sample of BT from the conditional posterior.
% Inputs:
%   yT : Y data
%   XT : X data
%   alphaT: current alphas at each t
%   sigmaT: current sigmas at each t
%   Q : current Q
%   B00: prior mean on the B
%   P00: prior variance of B
%   n : number of series in the system
%   p : number of lags
%   T : number of time periods
% Output:
%   BT : a matrix with a draw from the conditional posterior at each t,
%        where the draws over time are in a 'row vector'
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Innitialize some matrices
%   BT is going to be the matrix of the draws from the distribution
%   B_tt_mat is a matrix containing in each column the mean of B at time
%            t given information up to t
%   P_tt_mat is a matrix containing variance covariance matrices of B
%            at time t given information up to t.  They are in a 'row
%            vector'.
%   P_ttm1_mat is a matrix containing variance covariance matrices of B
%              at time t given information up to t-1.  They are in a 'row
%              vector'.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
BT = zeros(n * (1 + n * p), T + 1);
B_tt_mat = zeros(n * (1 + n * p), T + 1);
P_tt_mat = zeros(n * (1 + n * p), n * (1 + n * p) * (T + 1));
P_ttm1_mat = zeros(n * (1 + n * p), n * (1 + n * p) * (T + 1));


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Innitialize time zero values
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
B_tt = B00;
B_tt_mat(:, 1) = B_tt;
P_tt = P00;
P_tt_mat(:, 1:(n * (1 + n * p))) = P_tt;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Do the Kalman filtering
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for (t = 1:T)
  X_t = XT(:, ((t - 1) * n + 1):(t * n));
  y_t = yT(:, t);
  A_t = alpha2A(alphaT(:, t + 1));
  Sigma_t = diag(sigmaT(:, t + 1));

  P_tm1tm1 = P_tt;
  B_ttm1 = B_tt;

  P_ttm1 = P_tm1tm1 + Q;
  P_ttm1_mat(:, (t * n * (1 + n * p) + 1):((t + 1) * n * (1 + n * p))) = P_ttm1;

  K_t = P_ttm1 * X_t * inv(X_t' * P_ttm1 * X_t + ...
            inv(A_t) * Sigma_t * Sigma_t' * inv(A_t'));

  B_tt = B_ttm1 + K_t * (y_t - X_t' * B_ttm1);
  B_tt_mat(:, t + 1) = B_tt;

  P_tt = P_ttm1 - K_t * X_t' * P_ttm1;
  P_tt_mat(:, (t * n * (1 + n * p) + 1):((t + 1) * n * (1 + n * p))) = P_tt;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Take a draw from the posterior at T
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
cov_mat = tidy_cov_mat(P_tt);
B_t = mvnrnd(B_tt', cov_mat)';
BT(:, T + 1) = B_t;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Do the smoothing to get draws at all other t
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for (j = 1:T)
  t = T - j;
  P_tt = P_tt_mat(:, (t * n * (1 + n * p) + 1):((t + 1) * n * (1 + n * p)));
  P_tp1t = P_ttm1_mat(:, ((t + 1) * n * (1 + n * p) + 1):((t + 2) * n * (1 + n * p)));
  B_tp1 = B_t;
  B_tt = B_tt_mat(:, t + 1);
  P_ttp1 = P_tt - P_tt * inv(P_tp1t) * P_tt;
  B_ttp1 = B_tt + P_tt * inv(P_tp1t) * (B_tp1 - B_tt);
%   try
%       cov_mat = (P_ttp1+P_ttp1')/2;
%       B_t = mvnrnd(B_ttp1', cov_mat)';
%   catch
      cov_mat = tidy_cov_mat(P_ttp1);
      B_t = mvnrnd(B_ttp1', cov_mat)';
%   end
  BT(:, t + 1) = B_t;
end
