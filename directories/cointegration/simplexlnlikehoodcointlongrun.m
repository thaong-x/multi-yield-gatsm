function out = simplexlnlikehoodcointlongrun(x0,bayes, vecFull, vecTrsf, est2full, dim, full,modSpec,y,lwB,upB)
if any(x0 > upB) 
    out =  10e+50;
    return 
end
if any(x0 < lwB)
    out =  10e+50;
    return
end
out =  lnposteriorcointegrationlongrun(x0,bayes, vecFull, vecTrsf, est2full, dim, full,modSpec,y);
out =  min(out.lnPriors + out.lnLik,10e+50);
end

