function ll_CRPS_func = ll_CRPS_HFGARCHclass(theta,y_full,rHF,W,model,h)
%closed form calculation of Gaussian CRPS
mu  = theta(1);
[sigma,~] = calcSigmaHorz_HFGARCHclass(theta,rdaily,rHF,W,model,h);

z_eval = (y_full-mu)./sigma;
ll_CRPS_func = mean((sigma).*(z_eval.*(2*normcdf(z_eval)-1)+2*normpdf(z_eval)-(1/sqrt(pi))));

