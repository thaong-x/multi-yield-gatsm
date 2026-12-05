function yieldForecasts = yieldforecast(a,b,c,phi,k,mat,z)
% This function computes risk premia for the model
% y(mat,t) = a(mat) + b(mat) * x(t)
% z(t+1)   = c + phi * z(t) + eps(t+1)
% 
% Other inputs:
%     k   = scalar, holding period (in unit of data frequency. Ex.: if
%           monthly data and k = 2, then k means "2 months".)
%     mat = vector, maturities of bonds ("m" will denote a specific
%           maturity, in unit of data frequency)
%     z   = matrix of risk factors (time in line, variables in columns)
%
% Output:
%    yieldForecasts = matrix containing yieldForecasts for each bond maturity in
%                 column and time in line
%
% yieldForecasts_k(t,m)  = E_t[y(m,t+k)] = a(m) + b(m) * E_t[z(t+k)]
%                        = E_t[y(m,t+k)] = a(m) +
%                        b(m)(c*sum[phi^(j-1)](j=1,...,k) + phi^k*z(t))
%                        = E_t[y(m,t+k)] = a(m) +
%                        b(m)(c*sum[phi^(j-1)](j=1,...,k)) + b(m)*phi^k*z(t)


% since E(z(t+1)) = c + phi*z(t)
%     E(z(t+2))   = c + phi*E(z(t+1))
%                 = c + phi*(c + phi*z(t)) 
%                 = c + phi*c + phi^2*z(t))
%     ...
%     E(z(t+k))   = c*sum[phi^(j-1)](j=1,...,k) + phi^k*z(t))

% the forecast of yields is an affine combination of state variables: 

% yieldForecasts_k(t,m)  =  a_f(m) + b_f(m)*z(t)
% with            a_f(m) = a(m) +  b(m)(c*sum[phi^(j-1)](j=1,...,k)
%                 b_f(m) = b(m)*phi^k*z(t)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Computations: 
% Computation of sum[phi^(j-1)](j=1,...,k)
mat = round(mat,0);
phicml = eye(size(phi,2));
if k>1
    for j=2:k
        phicml = phicml+phi^(j-1);
    end
end

% Computation of yieds' forecasts
yieldForecasts = zeros(numel(mat),1);
a_f = zeros(numel(mat),1);
b_f = zeros(numel(mat),size(z,2));
for j = 1:numel(mat)
            m              = mat(j);
            a_f(j)         = a(m) + b(m,:)*phicml*c; 
            b_f(j,:)       = b(m,:)*phi^k;
            yieldForecasts(j) = a_f(j) +  z(end,:)*b_f(j,:)';
end
