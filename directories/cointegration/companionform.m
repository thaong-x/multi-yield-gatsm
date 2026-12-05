function [a,a_lr, b, c] = companionform(a, b, c)
[row, col] = size(b);   
a_lr = inv(eye(size(a,1)) - sum(reshape(b,row,row,[]),3)) * a; 
a = [a;zeros(col-row,1)];         
b = [b;[eye(col-row) zeros(col-row,row)]]; 
c = [[c zeros(row,col-row)];zeros(col-row,col)]; 

