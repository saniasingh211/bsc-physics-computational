//rk4 2nd order
//u1-for small rho
clc
clear
funcprot(0)
function dy_dx=f1(x,y,z)
    //dy_dx=z
    dy_dx=z
endfunction

function d2y_dx2=f2(x,y,z)
    //d2y_dx2=((l*(l+1))*y)/(x^2)
    d2y_dx2=-sin(x)+2
endfunction

x0=99.9999
y0=9999.4735
z0=200.86207
h=-0.10101
X=[x0:h:0]
function y=f(x)
    y=sin(x)+(x^2)
endfunction
Y(1)=y0
Z(1)=z0
disp("calc Y(x)      actual Y(x)")
for i=1:length(X)-1
    x0=X(i)
    y0=Y(i)
    z0=Z(i)
    k1=h*f1(x0,y0,z0)
    l1=h*f2(x0,y0,z0)
    k2=h*f1((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
    l2=h*f2((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
    k3=h*f1((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
    l3=h*f2((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
    k4=h*f1((x0+h),(y0+k3),(z0+l3))
    l4=h*f2((x0+h),(y0+k3),(z0+l3))
    k=(k1+(2*k2)+(2*k3)+k4)/6
    l=(l1+(2*l2)+(2*l3)+l4)/6
    y1=y0+k
    z1=z0+l
    Y(i+1)=y1
    Z(i+1)=z1
    //disp([y1)
end
Y1=f(X)
disp([Y Y1'])
xset("thickness",8)
plot(X,Y,"b")
plot(X,Y1,"g--")
