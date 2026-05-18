function [lp] = log_prior_HFGARCHclass(theta,W,model)


nbasis = size(W,2);

%%% log(p(mu)) and log(p(beta0))
privar = 10;
lmubeta = sum(log_normpdf2(theta(1:2),0,sqrt(privar)));
% dmubeta = -(1/privar)*theta(1:2);

%%p((beta1_t))
lbeta1=log_normpdf2(theta(3),0,1);
% dbeta1=-theta(3);


switch model
    case 'GARCH'
        ltmp=log_normpdf2(theta(4),0,1);
    case 'GARCHRV'
        ltmp=log_normpdf2(theta(4),0,1);
    case 'GJR'
        ltmp=log_normpdf2(theta(4),0,1)+log_normpdf2(theta(5),0,1);
    case 'HFGARCH'
        tmp=theta(4:(nbasis+3));
        ltmp=log_rpspline_prior(tmp);
    case 'HFGJR'
        tmp1=theta(4:(nbasis+3));
        tmp2=theta((nbasis+6):(2*nbasis+5))';
        ltmp=log_rpspline_prior(tmp1)+log_rpspline_prior(tmp2);
end

lp = lmubeta+lbeta1+ltmp;





