function [lnPdf flag] = lnigammapdf(x,alpha,beta)
% -------------------- Description ----------------------------------------
% Probability density function of an inverse gamma random variable
% -------------------- Inputs  --------------------------------------------
% x             : can be a scalar, or a column vector
% alpha         : shape parameter, can be a scalar, or a column vector  
% beta          : scalar parameter, can be a scalar, or a column vector

% -------------------- Output  --------------------------------------------
% lnPdf           :  ln of Probability density function
% flag            :  takes value 1 if x outside the support of the distribution  
if any(x <= 0)
    flag = 1;
    lnPdf = -10e50;
    disp('The Draw of the inverse gamma distribution is outside the support')
else
    flag = 0;
    lnPdf   = (alpha .* log(beta) - gammaln(alpha)-...
        (alpha+1) .* log(x) - beta ./ x);
end