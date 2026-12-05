function [riskPremia, riskPremia_alternative, exp_price, known_price, a_rp, b_rp] = riskpremia(a,b,a_rf,b_rf,c,phi,k,mat,z,f,excess_wrt_best_rated_ts)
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
%     f   = scaler, frequency of data (number of observations per year)
%     excess_wrt_best_rated_ts = dummy. If 1, compute expected log returns
%                                in excess of a (really) risk-free rate
%                                taken from the best-rated term structure
%                                (where default could be absent). If 0, the
%                                reference risk-free rate is taken from the
%                                same term structure and "risk-free" is to
%                                be taken as the absence of uncertainty
%                                regarding the value of the ZC bond at
%                                maturity (price=1).
%
% Output:
%    riskPremia = matrix containing riskPremia for each bond maturity in
%                 column and time in line
%
% riskPremia_k(t,m)  = f/k*(E_t[ln(p(m-k,t+k) - ln(p(m,t)]) - y(k,t)
%                      [given: ln p(m,t) = -my(m,t)/f]
%                    = f/k*(-(m-k)*E_t[y(m-k,t+k)]/f + m*y(m,t)/f) - y(k,t)
%                    = -(m-k)/k*E_t[y(m-k,t+k)] + m/k*y(m,t) - y(k,t)
%
% with E_t[y(m-k,t+k)] = a(m-k) + b(m-k) * E_t[z(t+k)],
% and E(z(t+1)) = c + phi*z(t)
%     E(z(t+2)) = c + phi*E(z(t+1))
%               = c + phi*(c + phi*z(t)) 
%               = c + phi*c + phi^2*z(t))
%     ...
%     E(z(t+k)) = c*sum[phi^(j-1)](j=1,...,k) + phi^k*z(t))
% and y(m,t) = a(m) + b(m) * z(t) and y(k,t) = a(k) + b(k) * z(t)
% (ignoring measurement errors)
%
% Developing the formula:
%
% riskPremia_k(t,m)*k/f = -(m-k)*{a(m-k) + b(m-k)*[sum[phi^(j-1)](j=1,...,k)*c + phi^k*x(t)]}/f +  m*[a(m) + b(m)*x(t)]/f - [a(k) + b(k)*x(t)]*k/f
%                       = -(m-k)*[a(m-k) + b(m-k)*sum[phi^(j-1)](j=1,...,k)*c + b(m-k)*phi^k*x(t)]/f +  m*[a(m) + b(m)*x(t)]/f - [a(k) + b(k)*x(t)]*k/f
%                       = [-(m-k)*a(m-k) -(m-k)*b(m-k)*sum[phi^(j-1)](j=1,...,k)*c - (m-k)*b(m-k)*phi^k*x(t) + m*a(m) + m*b(m)*x(t) -  k*a(k) - k*b(k)*x(t)]/f
%                       = [m*a(m) -(m-k)*a(m-k) - k*a(k) -(m-k)*b(m-k)*sum[phi^(j-1)](j=1,...,k)*c - (m-k)*b(m-k)*phi^k*x(t) + m*b(m)*x(t) - k*b(k)*x(t)]/f
%                       = [m*a(m) -(m-k)*a(m-k) - k*a(k) -(m-k)*b(m-k)*sum[phi^(j-1)](j=1,...,k)*c]/f + [m*b(m)-(m-k)*b(m-k)*phi^k- k*b(k)]*x(t)/f
%                       = [m*a(m) - k*a(k) -(m-k)*a(m-k) - (m-k)*(b(m-k)*sum[phi^(j-1)](j=1,...,k)*c)]/f + [(m*b(m)-(m-k)*b(m-k)*phi^k - k*b(k))*x(t)]/f
%
% Rearranging:
%
% riskPremia_k(t,m)  =  a_rp(m) + b_rp(m)*x(t)
%
% where
%
% a(er,m) = f/k*[m*a(m) - k*a(k) -(m-k)*a(m-k) - (m-k)*(b(m-k)*sum[phi^(j-1)](j=1,...,k)*c)]/f
% b(er,m) = f/k*[m*b(m)-(m-k)*b(m-k)*phi^k - k*b(k)]/f
% a(er,m) =     [m*a(m) - k*a(k) -(m-k)*a(m-k) - (m-k)*(b(m-k)*sum[phi^(j-1)](j=1,...,k)*c)]/k
% b(er,m) =     [m*b(m)-(m-k)*b(m-k)*phi^k - k*b(k)]/k
%
% The function also allows to compute expected log returns in excess of a
% "risk-free" rate taken from the same term structure (risk-free in the
% sense that the price at maturity is 1), or in excess of a (really)
% risk-free rate taken from the best rated term structure (assumed to be
% really risk-free in the sense that default risk is absent).
%
% Computation of sum[phi^(j-1)](j=1,...,k)
phicml = eye(size(phi,2));
if k>1
    for j=2:k
        phicml = phicml+phi^(j-1);
    end
end

% Computation of risk premia
riskPremia = zeros(size(z,1),numel(mat));
riskPremia_alternative = zeros(size(z,1),numel(mat));
a_rp = zeros(numel(mat),1);
b_rp = zeros(numel(mat),size(z,2));
exp_price = zeros(size(z,1),numel(mat));
known_price = zeros(size(z,1),numel(mat));
for j = 1:numel(mat)
    m = mat(j);
    if m>k % enter only if maturity of bond is strictly greater than holding period, because cannot compute excess returns and thus risk premia otherwise (risk premia set to 0 in that case)
        if excess_wrt_best_rated_ts % computation of expected log returns in excess of (really) risk-free rate (rate to maturity of best rated term structure, assumed to be default free)
            a_rp(j)         = (m*a(m)- k*a_rf(k)-(m-k)*(a(m-k)+b(m-k,:)*phicml*c))/k;
            b_rp(j,:)       = (m*b(m,:)-(m-k)*b(m-k,:)*phi^k - k*b_rf(k,:))/k;
            riskPremia(:,j) = a_rp(j) +  z*b_rp(j,:)';
            riskPremia_alternative(:,j) = -(m-k)/k*(a(m-k)+(repmat((phicml*c)',size(z,1),1)+z*(phi^k)')*b(m-k,:)') + m/k*(a(m)+z*b(m,:)') - (a_rf(k)+z*b_rf(k,:)');
            exp_price(:,j)   = exp(-(m-k)/f*(a(m-k)+(repmat((phicml*c)',size(z,1),1)+z*(phi^k)')*b(m-k,:)')); % <= ignoring measurement errors
            known_price(:,j) = exp(-m/f*(a(m)+z*b(m,:)')); % <= ignoring measurement errors
        else % computation of expected log returns in excess of "risk-free" rate of the same term structure (risk-free in the sense that the price at maturity is 1)
            a_rp(j)         = (m*a(m)- k*a(k)-(m-k)*(a(m-k)+b(m-k,:)*phicml*c))/k;
            b_rp(j,:)       = (m*b(m,:)-(m-k)*b(m-k,:)*phi^k - k*b(k,:))/k;
            riskPremia(:,j) = a_rp(j) +  z*b_rp(j,:)';
            riskPremia_alternative(:,j) = -(m-k)/k*(a(m-k)+(repmat((phicml*c)',size(z,1),1)+z*(phi^k)')*b(m-k,:)') + m/k*(a(m)+z*b(m,:)') - (a(k)+z*b(k,:)');
            exp_price(:,j)   = exp(-(m-k)/f*(a(m-k)+(repmat((phicml*c)',size(z,1),1)+z*(phi^k)')*b(m-k,:)')); % <= ignoring measurement errors
            known_price(:,j) = exp(-m/f*(a(m)+z*b(m,:)')); % <= ignoring measurement errors
        end
    end
end
riskPremia = riskPremia * k/f; 
riskPremia_alternative =  riskPremia_alternative * k/f; 
a_rp = a_rp * k/f;
b_rp = b_rp * k/f;

