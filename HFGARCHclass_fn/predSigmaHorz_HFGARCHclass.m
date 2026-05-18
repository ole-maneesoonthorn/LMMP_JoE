function [pred_sigma,f] = predSigmaHorz_HFGARCHclass(theta,rdaily,rHF,rHFh,W,model,horz)

mu=theta(1);
log_beta0  = theta(2);
beta0=exp(log_beta0);
beta1s=theta(3);
beta1=normcdf(beta1s);
T=length(rdaily);
pred_sigma2=zeros(1,horz);
delt=(1/78);
error=rdaily-mu;
errsq=error.^2;

[sigma,f] = calcSigmaHorz_HFGARCHclass(theta,rdaily,rHF,W,model,horz);
sig2T=sigma(T)^2; 

switch model
    case 'GARCH'
        alphas=theta(4);
        alpha=normcdf(alphas);
        
        for h=1:horz
            pred_sigma2(h)=beta0+beta1*sig2T+alpha*errsq(T-(horz-h));
            sig2T=pred_sigma2(h);
        end

     case 'GJR'
        alphas=theta(4);
        alphap=normcdf(alphas);
        alphas=theta(5);
        alphan=normcdf(alphas);

        for h=1:horz
            pred_sigma2(h)=beta0+beta1*sig2T+alphap*errsq(T-(horz-h))*(error(T-(horz-h))>=0)+alphan*errsq(T-(horz-h))*(error(T-(horz-h))<0);
            sig2T=pred_sigma2(h);
        end 


    case 'GARCHRV'
        alphas=theta(4);
        alpha=normcdf(alphas);
        for h=1:horz
            tmprHF=rHFh(h,:);
            pred_sigma2(h)=beta0+beta1*sig2T+alpha*sum(tmprHF);
            sig2T=pred_sigma2(h);
        end


    case 'HFGARCH'
        nbasis = size(W,2);
        
        c=theta(4:(nbasis+3))'; 
        f=W*c;
        
        for h=1:horz
            tmprHF=rHFh(h,:);
            Ri = sum(tmprHF.*(exp(f'))) ;
            % Ri = (tmprHF*(exp(f))) ;
            pred_sigma2(h)=beta0+beta1*sig2T+Ri;
            sig2T=pred_sigma2(h);
        end

    case 'HFGJR'

        nbasis = size(W,2);
        
        c_pos = theta(4:(nbasis+3))'; 
        c_neg = theta((nbasis+6):(2*nbasis+5))'; 
   
        f_pos = W*c_pos;
        f_neg = W*c_neg;

        for h=1:horz
            tmprHF=rHFh(h,:);
            r_sign=sign(error(T-(horz-h)));
            Ri = sum(tmprHF.*exp(f_pos')).*(r_sign==+1) + sum(tmprHF.*exp(f_neg'))*(r_sign==-1) ;
            pred_sigma2(h)=beta0+beta1*sig2T+Ri;
            sig2T=pred_sigma2(h);
        end



end
if(abs(sig2T)==Inf||isnan(sig2T))
    sig2T=5*std(rdaily);
elseif(sig2T<=0)
    sig2T=std(rdaily);
end

pred_sigma=sqrt(sig2T);


