function [lnPdf flag] = lnbetapdf(x,alpha,beta)
% -------------------- Description ----------------------------------------
% Probability density function of a beta random variable
% -------------------- Inputs  --------------------------------------------
% x             : can be a scalar, or a column vector
% alpha         : shape parameter, can be a scalar, or a column vector  
% beta          : shape parameter, can be a scalar, or a column vector

% -------------------- Output  --------------------------------------------
% lnPdf           :  ln of Probability density function
% flag            :  takes value 1 if x outside the support of the distribution  
if any(x >= 1) ||any(x <= 0)
    flag = 1;
    lnPdf = -10e50;
    disp('The Draw of the beta distribution is outside the support')
else
    flag = 0;
    lnPdf = (-((gammaln(alpha)+ gammaln(beta)-gammaln(alpha+beta)))+(alpha-1).* log(x) + (beta-1).*log(1-x));
end