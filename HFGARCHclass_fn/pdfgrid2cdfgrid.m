function output = pdfgrid2cdfgrid(ygrid,pdfval)
%This function transforms a pdf grid to a strictily increasing cdf grid with
%last value of 1.
eps = 0.0000001; %For computational stability variable
n = length(ygrid);
if (~all(diff(ygrid) > 0))
    stop('ygrid must be a vector of ascending values.')
end
%--------------------------------------------------------------------------
%Computing cdf grid
Fx_raw = cumsum(pdfval(:))/sum(pdfval);
Fx_left = [0;Fx_raw(1:(n-1))];
%Using midpoint. F(X<=x_j)=(P_j+P_{j-1})/2
Fx = 0.5*(Fx_raw+Fx_left);   %We use F(x_j)=(Fx_raw(x_{j-1})+Fx_raw(x_j))/2
%--------------------------------------------------------------------------
%We compute the maximum/minimum value of the distrbution using a line in the last/first bin of the grid.
m_min= (ygrid(2)-ygrid(1))/(Fx(2)-Fx(1));   %slope of the line in the first segment
b_min=  ygrid(1)-min(m_min,1000)*Fx(1);  %intercept of the line in the first segment
x_min=b_min;
m_max= (ygrid(n)-ygrid(n-1))/max(0.0000001,(Fx(n)-Fx(n-1)));   %slope of the line in the last segment
b_max=  ygrid(n)-m_max*Fx(n);   %intercept of the line in the last segment
x_max= b_max+m_max*(Fx(n)+eps); %last point in the support
if (Fx(1)==0)
    x = [ygrid(:);x_max];
    Fx = [Fx(:);Fx(end)+eps];
else
    x = [x_min;ygrid(:);x_max];
    Fx = [0;Fx(:);Fx(end)+eps];
end
%--------------------------------------------------------------------------
%The lines below make sure that:
%1) Fx is an strictly increasing function
if (~all(diff(Fx)>=0))%Remove non-increasing values in Fx
    diffFx = [true;diff(Fx(:))>=0]; %Make stricly increasing
    x = x(diffFx);
    Fx = Fx(diffFx);
end
%2) The last value in Fx is 1.
if abs(Fx(end)-1)<0.0001  %Last cdf value mast be equal to one (will solve Chaya's issue)
    Fx = Fx/Fx(end);
else
    error('CDF tolerance violated')
end
%--------------------------------------------------------------------------

if x(1)==x(2) 
    x(1) = x(2)-eps;
end

if x(end)==x(end-1) 
    x(end) = x(end-1)+eps;
end

output.x =x;
output.Fx =Fx;
end
