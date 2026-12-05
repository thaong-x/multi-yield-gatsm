function [x] = getlagmatrix(y,l)
% GOAL
% Transorm the matrix y in a matrix of lagged values x such that each row
% of x is made of 1 plus the lagged values of y, from lag 0 to lag l-1;
% INPUTS
% y = matrix of inputs
% l = number of lags
% OUTPUT
l = l(end);
[N T]   =   size(y);
if N >T, 
    y       = y'; 
    [N T]   =   size(y);
end
x      =   NaN(l*N, T);
for j = 1:l
    min = (j-1)*N+1;
    max = j*N;
    x(min:max,j+1:end) =  y(:,1:end-j);
end  
x     =   x';
%    