function lpdf=lnormpdf(x,mu,sig)
%vectorized version of the log of normal pdf
z=(x-mu)./sig;
lpdf=-0.5*log(2*pi)-log(sig)-0.5.*(z.^2);
end