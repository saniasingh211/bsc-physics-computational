clc
clear
//solving from the left
funcprot(0)
l=0
function dy_dx=f1(x,y,z)
    dy_dx=z
endfunction

funcprot(0)
function d2y_dx2=f2(x,y,z)
    d2y_dx2=((l*(l+1))*y)/(x^2)
endfunction

x0=10^-6
y0=0  //u1(p) at p=0
z0=1  //u1'(p) at p=0
pmid=1
n=1000
X1=linspace(x0,pmid,n)
h=X1(2)-X1(1)

Y1(1)=y0   //u_left
Z1(1)=z0   //u' left (first derivative wrt rho(p))

//first solving u1 (left ode)
for i=1:length(X1)-1
    
    x0=X1(i)
    y0=Y1(i)
    z0=Z1(i)
    h=X1(2)-X1(1)
    k1=h*f1(x0,y0,z0)
    l1=h*f2(x0,y0,z0)
    k2=h*f1((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
    l2=h*f2((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
    k3=h*f1((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
    l3=h*f2((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
    k4=h*f1((x0+h),(y0+k3),(z0+l3))
    l4=h*f2((x0+h),(y0+k3),(z0+l3))
    k=(k1+(2*k2)+(2*k3)+k4)/6
    l_=(l1+(2*l2)+(2*l3)+l4)/6
    y1=y0+k
    z1=z0+l_       //since l is quantum number
    Y1(i+1)=y1
    Z1(i+1)=z1
    
end
plot(X1,Y1)
