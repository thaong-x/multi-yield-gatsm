function out = abpower(mu,phi,n1,n2,n3,n4,dim)
bPower = eye(dim);
aPower = zeros(dim,1);
bSum = zeros(dim);
aSum = zeros(dim,1);
bPowerYoY1 = zeros(dim);
aPowerYoY1 = zeros(dim,1);
for j = 1 : n1
    aPower  = aPower + bPower * mu;
    bPower  = bPower * phi;
    aSum    = aSum + aPower;
    bSum    = bPower + bSum;
    if j > n1 - 12
        aPowerYoY1 = aPower + aPowerYoY1;
        bPowerYoY1 = bPower + bPowerYoY1; 
    end
end
out.aPowerYoY1 = aPowerYoY1/12;
out.bPowerYoY1 = bPowerYoY1/12;
out.aAv1 = aSum/n1;
out.bAv1 = bSum/n1;
out.aPw1 = aPower;
out.bPw1 = bPower;
bPowerYoY2 = zeros(dim);
aPowerYoY2 = zeros(dim,1);
for j = n1 + 1 : n2
    aPower  = aPower + bPower * mu;
    bPower  = bPower * phi;
    aSum    = aSum + aPower;
    bSum    = bPower + bSum;
    if j > n2 - 12
        aPowerYoY2 = aPower + aPowerYoY2;
        bPowerYoY2 = bPower + bPowerYoY2;
    end
end
out.aPowerYoY2 = aPowerYoY2/12;
out.bPowerYoY2 = bPowerYoY2/12;
out.aAv2 = aSum/n2;
out.bAv2 = bSum/n2;
out.aPw2 = aPower;
out.bPw2 = bPower;
bPowerYoY3 = zeros(dim);
aPowerYoY3 = zeros(dim,1);
for j = n2 + 1 : n3
    aPower  = aPower + bPower * mu;
    bPower  = bPower * phi;
    aSum    = aSum + aPower;
    bSum    = bPower + bSum; 
    if j > n3 - 12
        aPowerYoY3 = aPower + aPowerYoY3;
        bPowerYoY3 = bPower + bPowerYoY3;
    end
end
out.aPowerYoY3 = aPowerYoY3/12;
out.bPowerYoY3 = bPowerYoY3/12;
out.aAv3 = aSum/n3;
out.bAv3 = bSum/n3;
out.aPw3 = aPower;
out.bPw3 = bPower;
bPowerYoY4 = zeros(dim);
aPowerYoY4 = zeros(dim,1);
if n3==n4
    out.aPowerYoY4 = aPowerYoY3/(n3-n2);
    out.bPowerYoY4 = bPowerYoY3/(n3-n2);
    out.aAv4 = out.aAv3;
    out.bAv4 = out.bAv3;
    out.aPw4 = out.aPw3;
    out.bPw4 = out.bPw3;
else
    for j = n3 + 1 : n4
        aPower  = aPower + bPower * mu;
        bPower  = bPower * phi;
        aSum    = aSum + aPower;
        bSum    = bPower + bSum;
        if j > n3
            aPowerYoY4 = aPower + aPowerYoY4;
            bPowerYoY4 = bPower + bPowerYoY4;
        end
    end
    out.aPowerYoY4 = aPowerYoY4/(n4-n3);
    out.bPowerYoY4 = bPowerYoY4/(n4-n3);
    out.aAv4 = aSum/n4;
    out.bAv4 = bSum/n4;
    out.aPw4 = aPower;
    out.bPw4 = bPower;
end
end
