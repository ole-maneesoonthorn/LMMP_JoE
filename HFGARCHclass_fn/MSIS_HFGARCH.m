function [MSISval] = MSIS_HFGARCH(theta,rdaily,rHF,W,quant,model,h)

mu  = theta(1);
[sigma,~] = calcSigmaHorz_HFGARCHclass(theta,rdaily,rHF,W,model,h);

Fu = (1-((1-quant)/2));
Fl = (1-quant)/2;

yl = norminv(Fl,mu,sigma); 
yu = norminv(Fu,mu,sigma);

Ft = [yl(:) yu(:)];
MSISval = sum(MSISh1(rdaily,Ft,quant));


