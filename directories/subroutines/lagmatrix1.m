function [x] = lagmatrix1(y,l)
% GOAL
% Transorm the matrix y in a matrix of lagged values x such that each row
% of x is made of 1 plus the lagged values of y, from lag 1 to lag l;
% INPUTS
% y = matrix of inputs
% l = number of lags
% OUTPUT
%
% Authors: Hans Dewachter and Leonardo Iania.

[N T]   =   size(y);
if N >T, 
    y       = y'; 
    [N T]   =   size(y);
end
x      =   zeros(l*N+1, T-l);
x(1,:) =   ones(1,T-l);
for j = 1:l
    min = (l*N+1) - j*N + 1;
    max = (l*N+1) - (j-1)*N;
    x(min:max,:) =  y(:,j:(end -(l -(j-1))));
end
x     =   x';
   