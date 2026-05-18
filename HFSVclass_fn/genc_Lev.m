function [c,logtau2,psit,logHFterm1,logHFterm2,num_ac] = genc_Lev(rHF,W,h,rhoh,sig2h,hbar,c,logtau2,psit,rhoHR1,rhoHR2,step,num_ac,Indy,horz)
blk=[5 5 4];

param = [c;logtau2;psit];
Eh = [hbar;hbar+rhoh*(h(1:end-1)-hbar)];
logRfunc = @(c) [zeros(horz-1,1);log(sum(rHF(1:(end-horz+1),:).*(exp(W*c)'),2))];


sigmaval = [sqrt(sig2h/(1-(rhoh^2)));sqrt(sig2h)*ones(size(h,1)-1,1)];
n = length(c);
B = n/2;
p = length(param);
logpost = @(theta) sum(log_normpdf2(h,Eh+rhoHR1*(logRfunc(theta(1:B)).*[zeros(horz-1,1); 0.5;Indy(1:(end-horz+1))])+ ...
    rhoHR2*(logRfunc(theta((B+1):(2*B))).*[zeros(horz-1,1);0.5 ;~Indy(1:end-horz+1)]),sigmaval))+log_rpspline_prior(theta([(1:B)';2*B+1;2*B+3]))+log_rpspline_prior(theta([((B+1):(2*B))';2*B+2;2*B+4]));
logpostold = logpost(param);
ind = 1:p;
indpermute = ind(randperm(length(ind)));

blength=length(blk);

for b=1:blength
    if(b==1)
        indb = indpermute(1:blk(b));
    else
        indb = indpermute(sum(blk(1:b-1))+1:sum(blk(1:b)));
    end
    param_new = param;
    param_new(indb) = normrnd(param(indb),step(indb)');
    
    lq_new = sum(log_normpdf2(param_new(indb),param(indb),step(indb)));
    lq_old = sum(log_normpdf2(param(indb),param_new(indb),step(indb)));
    
    logpostoldnew = logpost(param_new);
    
    alpha = min(1,exp(logpostoldnew-logpostold+lq_old-lq_new));
    if alpha>rand
        param = param_new;
        num_ac(indb) = num_ac(indb)+1;
        logpostold = logpostoldnew;
    end
end

c = param(1:end-4);
logtau2 = param((end-3):(end-2));
psit = param(end-1:end);
logHFterm1 = logRfunc(c(1:B));
logHFterm2 = logRfunc(c((B+1):end));