function [ll_LS_func,sigma]= ll_HFGARCHclass_horz(theta,rdaily,rHF,W,model,h)

%base parameters
mu  = theta(1);
[sigma,~] = calcSigmaHorz_HFGARCHclass(theta,rdaily,rHF,W,model,h);
ll_LS_func = -sum(log_normpdf2(rdaily,mu,sigma));




