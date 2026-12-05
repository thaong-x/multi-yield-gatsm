function out = lnposteriorsimp(x0,bayes, vecfull,trsf, est2full, dim, parfull,modSpec,y)
out = lnposterior(x0,bayes, vecfull,trsf, est2full, dim, parfull,modSpec,y);
out =  out.lnPriors + out.lnLik;
end