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
    d2y_dx2=(x*(z^2))-y^2
endfunction

x0=0
y0=1
z0=0
n=100
h=0.2
//X=linspace(x0,xm,n)
X=linspace(0,10,100)
Y(1)=y0
Z(1)=z0
//h=X(2)-X(1)
for i=1:2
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
    disp(y1,z1)
end
plot(X,Y)

    
