clc
clear
funcprot(0)
function dy_dx=f1(x,y,z)
    //dy_dx=z
    dy_dx=z
endfunction

function d2y_dx2=f2(x,y,z)
    d2y_dx2=((l_*(l_+1))*y)/(x^2)
endfunction
C=2.5*10^-4
function y=f(x)
    y=C*x
endfunction
l_=0
exec("/Users/saniasingh/Desktop/project/rk4.sce",-1)
[X1,Y1,Z1]=rk4(10^-6,f(10^-6),C,6)
plot(X1,Y1)
