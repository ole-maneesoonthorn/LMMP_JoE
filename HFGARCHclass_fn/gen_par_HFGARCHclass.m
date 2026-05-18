function [param,num_ac,logpostold] = gen_par_HFGARCHclass(param,negloglikely,step,num_ac,logpostold,blk,W,model)
%note all parameters are transformed, so unbounded
p = length(param);
logpost = @(x) -negloglikely(x)+log_prior_HFGARCHclass(x,W,model);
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
    param_new(indb) = normrnd(param(indb)',step(indb)');
    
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


