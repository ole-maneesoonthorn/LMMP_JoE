function ll_LS_func = ll_LS_fsr_HFGARCH(theta,y_full,rHF,W,p,model,h)

y_fsr = quantile(y_full,p);

mu  = theta(1);
[sigma,~] = calcSigmaHorz_HFGARCHclass(theta,y_full,rHF,W,model,h);

if p<0.5
    I = y_full<y_fsr;
else
    I = y_full>y_fsr;
end

if p<0.5
    F_A = normcdf(y_fsr,mu,sigma);
else
    F_A = 1-normcdf(y_fsr,mu,sigma);
end
d =5.1482e-15;
F_A(F_A==1)=(1-d);
F_A(F_A==0)=d;

ll_LS_func = -sum(I.*log_normpdf2(y_full,mu,sigma)+(~I).*log(1-F_A));

