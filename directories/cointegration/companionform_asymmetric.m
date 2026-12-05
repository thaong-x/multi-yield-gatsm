function [a, a_lr, b, c] = companionform_asymmetric(a, b, c, d)
[row, col] = size(b);   


a_lr = inv(eye(size(a,1)) - [b(:,1:d) sum(reshape(b(:,d+1:end),row,row-d,[]),3)]) * a; 
a = [a;zeros(col-row,1)];         
b = [b;[zeros(col-row,d) eye(col-row) zeros(col-row,row-d)]]; 
c = [[c zeros(row,col-row)];zeros(col-row,col)]; 