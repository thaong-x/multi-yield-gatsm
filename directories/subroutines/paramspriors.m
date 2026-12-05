function out = paramspriors(in)
% Description:
% This function determine the parameters of the priors
% distribution functions.
%   "1" corresponds to the Beta Distribution : [0,1]
%   "2" corresponds to the Gamma Distribution [0,10*]
%   "3" corresponds to the Inverted Gamma Distribution
%   "4" corresponds to the Gaussian Distribution
%   "5" corresponds to the Uniform Distribution
% Inputs:
% in : [n,3]. The first column give the distribution used, the other two
%               give the velues of the two parameters characterizing the
%               function:
%               Beta Distribution:              [shape,shape]
%               Gamma Distribution:             [scale,shape]
%               Inverted Gamma Distribution:    [scale,shape]
%               Gaussian Distribution:          [mean,standard deviation]
%               Uniform Distribution:           [lower bound,upper bound]
params1 = zeros(size(in,1),1);
params2 = zeros(size(in,1),1);
for jj = 1:size(in,1)
    % Find you wich distribution is used
    switch in(jj)
        case 1 % Beta Distribution
            mu = (in(jj,2)/(1-in(jj,2)));
            params2(jj) =  (in(jj,2)^2 - mu*in(jj,3))/(mu*in(jj,3)*(mu+1));
            params1(jj) =  params2(jj)*mu;
        case 2 % Gamma Distribution
            params2(jj) = in(jj,3)/in(jj,2);
            params1(jj) = in(jj,3)/(params2(jj)^2);
        case 3 % Inverted Gamma Distribution
            params1(jj) = in(jj,2); %(in(jj,2)^2+2*in(jj,3)^2)/in(jj,3)^2; 
            params2(jj) = in(jj,3); %in(jj,2)*(params1(jj)-1);
        case 4 % Gaussian Distribution
            params1(jj) = in(jj,2);
            params2(jj) = in(jj,3);
        case 5 % Uniform Distribution
            params1(jj) = in(jj,2)-sqrt(3*in(jj,3));
            params2(jj) = 2*in(jj,2)-params1(jj);
    end
end
out = [params1 params2];
end