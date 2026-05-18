function h = genh_HF(z,h,mu,rhoh,sig2h,hbar,HFterm,horz)
% generate h from an SV(1) model with unit marginal variance using 
% a mixture of 7 normals approximation to a chi-sq(1).

zstar = log((z-mu).^2 + 0.0001) ; %mean-correct observations 
T = length(z);

%% normal mixture
pi = [0.0073 .10556 .00002 .04395 .34001 .24566 .2575];
mi = [-10.12999 -3.97281 -8.56686 2.77786 .61942 1.79518 -1.08819] - 1.2704;  %% means already adjusted!! %%
sigi = [5.79596 2.61369 5.17950 .16735 .64009 .34023 1.26261];
sqrtsigi = sqrt(sigi);

%% sample S from a 7-point distrete distribution
temprand = rand(T,1);
q = repmat(pi,T,1).*normpdf(repmat(zstar,1,7),repmat(h,1,7)+repmat(mi,T,1), repmat(sqrtsigi,T,1));
q = q./repmat(sum(q,2),1,7);
S = 7 - sum(repmat(temprand,1,7)<cumsum(q,2),2)+1;
    
%% sample h using the precision-based algorithm
% z* = h + d + epsilon*, epsilon* ~ N(0,Sig_y*),
% Hrho h = alpha-tilde + zeta, zeta ~ N(0,Sig_h),
% where 
% d_t = E(epsilon*_t), Sig_y* = diag(var(epsilon*_1), ..., epsilon*_T),
% Sig_h = diag(sig2/(1-phi^2), sig2, ..., sig2)
Hrho = speye(T)-sparse(2:T,1:(T-1),rhoh*ones(1,T-1),T,T);
invSigh = sparse(1:T,1:T,[(1-rhoh^2)/sig2h; 1/sig2h*ones(T-1,1)]);
d = mi(S)'; invSigystar = spdiags(1./sigi(S)',0,T,T);
HFtermall = [zeros(horz-1,1);HFterm(1:end-horz+1)];
alpha = Hrho\[hbar+HFtermall(1); ((1-rhoh)*hbar)*ones(T-1,1)+HFtermall(2:end)];
Kh = Hrho'*invSigh*Hrho + invSigystar;
Ch = chol(Kh,'lower');
hhat = Kh\(Hrho'*invSigh*Hrho*alpha + invSigystar*(zstar-d));
%hhat = Kh\(invSigystar*(zstar-d));
h = hhat + Ch'\randn(T,1);

end
