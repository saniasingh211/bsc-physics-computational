//right ode

clear
funcprot(0)
function dy_dx=f1(x,y,z)
    //dy_dx=z
    dy_dx=z
endfunction

function d2y_dx2=f2(x,y,z)
    //d2y_dx2=((l*(l+1))*y)/(x^2)
    d2y_dx2=y
endfunction

function y=f(x)
    y=exp(-x)
endfunction
x0=10
xi=10^-6
n=1000-650+1
y0=f(x0)
z0=-f(x0)
Xold=linspace(10,xi,1000)
h=Xold(2)-Xold(1)
pmid=Xold(n)
X=Xold(1:n)
Y(1)=y0
Z(1)=z0
//disp("calc Y(x)    actual Y(x)")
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
hl=legend(["Y numerical","Y theoretical"])
