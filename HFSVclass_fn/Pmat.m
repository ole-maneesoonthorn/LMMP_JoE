function [ P ] = Pmat( psi,p )
% construct the precision matrix of a stationary AR(1) - up to proportionality 

Delta = speye(p)+sparse(diag(repmat(-psi,p-1,1),-1));
Delta(1,1) = sqrt(1-psi^2);
P = Delta'*Delta;

end

