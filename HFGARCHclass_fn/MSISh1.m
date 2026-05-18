function out = MSISh1(yobs,Ft,prob)
lt = Ft(:,1);
ut = Ft(:,2);
MSISt = (ut-lt)+(2/(1-prob))*(lt-yobs).*(yobs<lt)+(2/(1-prob))*(yobs-ut).*(yobs>ut);
out = -MSISt;
