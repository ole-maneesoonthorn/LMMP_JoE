function [sigma,f] = calcSigmaHorz_HFGARCHclass(theta,rdaily,rHF,W,model,h)

mu=theta(1);
log_beta0  = theta(2);
beta0=exp(log_beta0);
beta1s=theta(3);
beta1=normcdf(beta1s);
T=length(rdaily);

switch model
    case 'GARCH'
        alphas=theta(4);
        alpha=normcdf(alphas);

        errors = [zeros(h,1); (rdaily(1:T-h)-mu)];
        RHS=beta0+alpha*(errors.^2);
        RHS(1)=RHS(1)+(beta1*var(rdaily));
        K=speye(T)-sparse(2:T,1:(T-1),beta1*ones(1,T-1),T,T);
        sigma = sqrt(K\RHS);
        f=[];
    case 'GJR'
        alphas=theta(4);
        alphap=normcdf(alphas);
        alphas=theta(5);
        alphan=normcdf(alphas);

        r_sign=[ones(h,1);sign(rdaily(1:T-h))];
        errors = [zeros(h,1); (rdaily(1:T-h)-mu)];
        RHS=beta0+alphap.*(r_sign==+1).*(errors.^2)+alphan.*(r_sign==-1).*(errors.^2);
        RHS(1)=RHS(1)+(beta1*var(rdaily));
        K=speye(T)-sparse(2:T,1:(T-1),beta1*ones(1,T-1),T,T);
        sigma = sqrt(K\RHS);
        f=[];
    
    case 'GARCHRV'
        alphas=theta(4);
        alpha=normcdf(alphas);

        % RHS=beta0+alpha.*sum(rHF,2);
        % K=speye(T)-sparse(2:T,1:(T-1),beta1*ones(1,T-1),T,T);
        % sigma = sqrt(K\RHS);
        f=[];

        sigma=zeros(T,1);
        rvlag=sum(rHF,2);
        for t = 1:T
            if(t==1)
                sigma(t) = sqrt(beta0+(alpha+beta1)*rvlag(t));
            else
                sigma(t) = sqrt(beta0+alpha*rvlag(t)+beta1*(sigma(t-1).^2));
            end
        end

    
    case 'HFGARCH'
        nbasis = size(W,2);
        
        c=theta(4:(nbasis+3))'; 
        f=W*c;
        Ri = rHF.*(exp(f)') ;
        R = sum(Ri,2);
        RV = beta0+R;
        K=speye(T)-sparse(2:T,1:(T-1),beta1*ones(1,T-1),T,T);
        sigma = sqrt(K\RV); %use sparse matrix to avoid loop
        f=exp(f);

    case 'HFGJR'
        r_sign=[ones(h,1);sign(rdaily(1:T-h))];

        nbasis = size(W,2);
        
        c_pos = theta(4:(nbasis+3))'; 
        c_neg = theta((nbasis+6):(2*nbasis+5))'; 
   
        f_pos = W*c_pos;
        f_neg = W*c_neg;
        Ri = rHF.*(exp(f_pos)').*(r_sign==+1) + rHF.*(exp(f_neg)').*(r_sign==-1)  ;
        R = sum(Ri,2);
        RV = beta0+R;
        K=speye(T)-sparse(2:T,1:(T-1),beta1*ones(1,T-1),T,T);
        sigma = sqrt(K\RV); %use sparse matrix to avoid loop
        f=[exp(f_pos) exp(f_neg)];
   
end