function [c,logtau2,psit,logHFterm,num_ac] = genc(rHF,W,h,rhoh,sig2h,hbar,c,logtau2,psit,rhoHR,step,num_ac,horz)
blk=[4 3];

param = [c;logtau2;psit];
Eh = [hbar;hbar+rhoh*(h(1:end-1)-hbar)];
logRfunc = @(c) [zeros(horz-1,1);log(sum(rHF(1:end-horz+1,:).*(exp(W*c)'),2))];
sigmaval = [sqrt(sig2h/(1-(rhoh^2)));sqrt(sig2h)*ones(size(h,1)-1,1)];

p = length(param);
logpost = @(theta) sum(log_normpdf2(h,Eh+rhoHR*logRfunc(theta(1:end-2)),sigmaval))+log_rpspline_prior(theta);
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
c = param(1:end-2);
logtau2 = param(end-1);
psit = param(end);

logRfunc2 = @(c) log(sum(rHF.*(exp(W*c)'),2));


logHFterm = logRfunc2(c);
end