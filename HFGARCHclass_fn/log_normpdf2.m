function l_pdf = log_normpdf2(x,mu,sigma)
l_pdf = -0.5*log(2*pi)-0.5*log(sigma.^2)-0.5*((x-mu).^2)./(sigma.^2); 
