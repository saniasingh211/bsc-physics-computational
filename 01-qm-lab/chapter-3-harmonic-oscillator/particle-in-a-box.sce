clc
x=linspace(0,10^-10,1000)
y=linspace(0,10^-10,1000)
n=10
L=10^-10
for i=1:1000
    u(i)=sqrt(2/L)*sin(n*%pi*x(i)/L)*sin(n*%pi*y(i)/L)
end
//xgrid(5, 1, 7)
contour2d(x,y,u)


