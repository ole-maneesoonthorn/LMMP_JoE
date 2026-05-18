function [rhoh,sig2h,hbar,rhoHR] = genhparam(rhoh,hbar,h,rhoHR,logHFterm,horz)
%priors for rhoh, sig2h, hbar, with rho = kappa2rho(kappaa);
mu0=0;
invVbar = (1/1000);
rho0 = 0;     % rho ~ N(0,Inf)I(0,1) is equivalent to rho~unif(0,1) which implies kappa ~ N(0,1)
invVrho = 0;
nu0=1.001;
S0=1.001;

% constants
T=length(h);
logHFtermall = [zeros(horz-1,1);logHFterm(1:end-horz+1)];

%% generate sig2h
b = S0 + sum([(h(1)-hbar-rhoHR*logHFtermall(1))*sqrt(1-rhoh^2); h(2:end)-rhoh*h(1:end-1)-hbar*(1-rhoh)-rhoHR*logHFtermall(2:end)].^2)/2;
a = nu0+T/2;
sig2h = 1/gamrnd(a,1/b); %IG(a,b) iterate = 1/Y, where Y~Gamma(a,1/b).

%% generate rhoh (MH)
Xrho = h(1:end-1)-hbar;
zrho = h(2:end) - hbar-rhoHR*logHFtermall(2:end);
Drho = 1/(invVrho + Xrho'*Xrho/sig2h);
rhohat = Drho*(invVrho*rho0 + Xrho'*zrho/sig2h);
rhoc = rhohat + sqrt(Drho)*randn;
g = @(x) sum(.5*log(1-x.^2)-.5*(1-x.^2)/sig2h*(h(1)-hbar-rhoHR*logHFtermall(1)).^2);
if ((rhoc<0.995) & (rhoc>0))
    alp = exp(g(rhoc)-g(rhoh));
    if alp>rand
        rhoh = rhoc;
    end
end 

%% 3. generate hbar    
Dbar = 1/(invVbar + ((T-1)*(1-rhoh)^2 + (1-rhoh^2))/sig2h);
hbarhat = Dbar*(invVbar*mu0 + ...
    sum(((1-rhoh^2)/sig2h)*(h(1)-rhoHR*logHFtermall(1))) + (1-rhoh)/sig2h*sum(h(2:end)-rhoh*h(1:end-1)-rhoHR*logHFtermall(2:end)));
hbar = hbarhat + sqrt(Dbar)*randn;


%% 4. generate rhoHR (MH)
Xrho = logHFtermall;
zrho = (h - hbar)-([0;rhoh*(h(1:end-1)-hbar)]);
Drho = 1/(invVrho + Xrho(2:end)'*Xrho(2:end)/sig2h+sum(Xrho(1).^2)/(sig2h/(1-rhoh^2)));
rhohat = Drho*(invVrho*rho0 + (Xrho(2:end)'*zrho(2:end)/sig2h)+Xrho(1)'*zrho(1)/(sig2h/(1-rhoh^2)));
rhoHR = rhohat + sqrt(Drho)*randn;
end