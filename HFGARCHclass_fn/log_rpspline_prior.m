function [g] = log_rpspline_prior(theta)

% Calculate log prior and its gradient for robust p-spline model
% Jacobian terms for transformations included in the various terms
% without further comment.

% atau=2.5; btau=0.5; %Klein&Knieb
atau=1; btau=1.5; %Used for all results
%atau=1; btau=1; %Alt 1
%atau=2; btau=1.5;  %Alt 2
%atau=3; btau=1.5;  %Alt 3

nt = length(theta);
nb = nt-2;
betap = theta(1:nb);
tau2 = exp(theta((nt-1)));
psi = 0.99/(1+exp(-theta(nt)));

gtaupsi = log(btau/atau)-(btau-1)*(log(tau2)-log(atau))-(1/(tau2*atau)^btau)-2*log(0.99)+log(psi)+log(0.99-psi);

% dgbeta = zeros(nb,1);
% dgstau = -(btau-1)/log(tau2)+btau*(1/(tau2*atau)^btau);
% dgspsi = (0.99-2*psi)/0.99;

Ppsi=Pmat(psi,nb);
% dPsi=diag(repmat(2*psi,nb,1),0)+diag(repmat(-1,nb-1,1),-1)+diag(repmat(-1,nb-1,1),1);
% dPsi(1,1)=0; dPsi(nb,nb)=0;
% 
outbeta=kron(betap,betap');
quadf = sum(sum(Ppsi.*outbeta));

gbeta=-nb/2*log(2*pi/tau2)+1/2*log(1-psi^2)-tau2/2*quadf;

% dgbeta=dgbeta-tau2*Ppsi*betap;
% dgstau = dgstau+(nb/(2*tau2)-1/2*quadf)*tau2;
% dgspsi = dgspsi-(psi/(1-psi^2)+tau2/2*sum(sum(dPsi.*outbeta)))*psi*(0.99-psi)/0.99;


g = gbeta+gtaupsi;

% dg = [dgbeta' dgstau dgspsi]';

end


