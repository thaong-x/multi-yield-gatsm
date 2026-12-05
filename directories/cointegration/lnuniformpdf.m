function [lnPdf flag] = lnuniformpdf(x,lwB,upB)
% -------------------- Description ----------------------------------------
% Probability density function of a uniform random variable
% -------------------- Inputs  --------------------------------------------
% x           : can be a scalar, or a column vector
% lwB         : Lower bound, can be a scalar, or a column vector  
% upB         : Upper bound, can be a scalar, or a column vector

% -------------------- Output  --------------------------------------------
% lnPdf           :  ln of Probability density function
% flag            :  takes value 1 if x outside the support of the distribution
if any(x < lwB)||any(x > upB)  
    flag = 1;  
    lnPdf = -10e50;
%     disp('The Draw of the uniform distribution is outside the support')
else 
    flag = 0;   
    lnPdf = log(1./(upB-lwB));
end
