% This function creates B basis functions from a uniform (equally spaced
% knots) B-spline of order l. The functions uses the minimum and maximum
% value of xdata to determine the range of the spline knots. The function
% automatically allocates the equally space knots to create a total number
% of B basis of order l. Some examples to use the function include:
%X = bspline_basis(0:0.01:1,10,0): Creation of 10 basis of order zero
%X = bspline_basis(rand(100),5,3): Creation of 5 basis of order three
function X = bspline_basis2(xdata,B,l)
%xdata:  The data for which basis are to be constructed
%B:  Number of basis to be produce for each element of xgrid
%l: Order of the bspline (see https://pages.mtu.edu/~shene/COURSES/cs3621/NOTES/spline/B-spline/bspline-basis.html)
if nargin ==2
    l=3; % The order of the spline
end
m = B+l+1; % Number of knots required to produce B basis
expnd=1;
lb=min(xdata)-expnd*range(xdata); %Selecting minimum value of bspline range
ub=max(xdata)+expnd*range(xdata); %Selecting maximum value of bspline range
sp=spmak(linspace(lb,ub,m),eye(B));
X=spval(sp,xdata)';