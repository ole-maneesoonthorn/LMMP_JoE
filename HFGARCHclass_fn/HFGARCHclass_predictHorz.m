function [dist,fbar] = HFGARCHclass_predictHorz(rdailyf,rHFf,rHFh,theta,W,model,horz)


num_select = size(theta,1);
numh=length(horz);
sigmaTph=zeros(num_select,numh);
tmpef=[];

for i=1:num_select
    tmptheta=theta(i,:);
    [pred_sigma,f] = predSigmaHorz_HFGARCHclass(tmptheta,rdailyf,rHFf,rHFh,W,model,horz);
    sigmaTph(i,:)=pred_sigma;
    if(i==1)
        tmpef=exp(f);
    else
        tmpef=tmpef+exp(f);
        % tmpf=[tmpf;f'];
    end
end
fbar=tmpef./num_select;
% fbar=sum(exp(tmpf))/num_select;

mu  = theta(:,1);
sigmaTph=sigmaTph(abs(sigmaTph(:,1))~=Inf,:);
mu=mu(abs(sigmaTph(:,1))~=Inf);
sigmaTph=sigmaTph(~isnan(sigmaTph(:,1)),:);
mu=mu(~isnan(sigmaTph(:,1)));
eps = 0.0000001;

temp_min = min(norminv(eps,mu,sigmaTph(:,1)));
temp_max = max(norminv(1-eps,mu,sigmaTph(:,1)));
if(temp_min==-Inf||isnan(temp_min))
    temp_min=min(rdailyf)-3*mean(sigmaTph(:,1));
end
if(temp_max==Inf||isnan(temp_max))
    temp_max=max(rdailyf)+3*mean(sigmaTph(:,1));
end
n_grid = 10000;
yt1_sp = (temp_min:(temp_max-temp_min)/(n_grid-1):temp_max)';
if(length(yt1_sp)~=n_grid)
     temp_min=min(rdailyf)-3*mean(sigmaTph(:,1));
     temp_max=max(rdailyf)+3*mean(sigmaTph(:,1));
     yt1_sp=(temp_min:(temp_max-temp_min)/(n_grid-1):temp_max)';
end


% max_min = max(norminv(eps,mu,sigmaTp1));
% min_max = min(norminv(1-eps,mu,sigmaTp1));
% 
% leftgrd = (temp_min:(max_min-temp_min)/(n_grid-1):max_min);
% middlegrid = (max_min:(min_max-max_min)/(100-1):min_max); 
% rightgrd = (min_max:(temp_max-min_max)/(n_grid-1):temp_max);
% 
% yt1_sp = unique([leftgrd middlegrid rightgrd])';  
%          

Y = repmat(yt1_sp,1,length(mu));
n = length(yt1_sp);

MU = repmat(mu',n,1);
for h=1:numh
    SIGMA = repmat(sigmaTph(:,h)',n,1);
    logdens=lnormpdf(Y,MU,SIGMA);
    %look through for any NaN or any extremely large positive
    idx=[];
    for i=1:length(sigmaTph)
        if(any(isnan(logdens(:,i)))||any(logdens(:,i)>100))
            idx=[idx i];
        end
    end
    %remove the draws with these extremes/nans
    logdens(:,idx)=[];

    %proceed with calculations
    pred_dens = exp(logsumexp(logdens,2)-log(length(sigmaTph(:,1)-length(idx))));
    if(any(isnan(pred_dens))||isempty(pred_dens))
        pdf_dens=normpdf(yt1_sp,mean(rdailyf),std(rdailyf));
    end
    
    output = pdfgrid2cdfgrid(yt1_sp,pred_dens);
    x = output.x;
    Fx = output.Fx;
    dist{h} = makedist('PiecewiseLinear','x',x,'Fx',Fx);
end