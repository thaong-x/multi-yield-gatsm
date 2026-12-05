function realizedriskpremia =  realizedriskpremia(y,yRf,k,mat,excess_wrt_best_rated_ts, f)
% This function computes realized (actual, observed) risk premia of yields
% "y" of maturities "mat" with respect to the "risk-free" yields "yRf" for
% a holding period k. Because all yields are not observed, the implied
% fitted yields "y" and "yRf" are taken to compute the realized risk
% premia.
%
% Author: Leonardo Iania
% Modifications: Bruno De Backer

% Computations:
% er(t+k,t,m) = k-periods excess returns for a bond of maturity m at time t
%             = [p(t+k,m-k))-p(t,m)] -k*y(t,k)/f]*f/k  
% With p(t,m) = -m*y(t,m)/f,
% er(t+k,t,m) = [-(m-k)*y(t+k,m-k)/f-[-(m)*y(t,m)/f]-k*y(t,k)/f]*f/k  
%             = -(m-k)*y(t+k,m-k)/k + m*y(t,m)/k - y(t,k)  

realizedriskpremia = NaN(size(y,1),numel(mat));
for j =1:numel(mat)
    m = mat(j);
    if m>k 
        if excess_wrt_best_rated_ts
            realizedriskpremia(1:end-k,j) = -(m-k)*y(1+k:end,m-k)/k + m*y(1:end-k,m)/k - yRf(1:end-k,k); 
        else
            realizedriskpremia(1:end-k,j) = -(m-k)*y(1+k:end,m-k)/k + m*y(1:end-k,m)/k - y(1:end-k,k); 
        end
    end
end
realizedriskpremia = realizedriskpremia * k/f; 
