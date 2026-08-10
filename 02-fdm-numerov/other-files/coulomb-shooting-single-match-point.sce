//rk4 2nd order
//u1-for small rho
clc
clear
funcprot(0)
l=1
function dy_dx=f1(x,y,z)
    dy_dx=z
endfunction

funcprot(0)
function d2y_dx2 = f2(x,y,z)
    d2y_dx2=((l*(l+1))*y)/(x^2)
endfunction

funcprot(0)
function d2y_dx2=f3(x,y,z)
    d2y_dx2=y
endfunction

x0=10^-8
y0=0  //u1(p) at p=0
z0=1  //u1'(p) at p=0
xm=10
ym=0
zm=-10^-7
n=1000
X=linspace(x0,xm,n)
pmid = X(700)
X1 = X(1:700)
X2=X(701:1000)
h=X(2)-X(1)

Y1(1)=y0   //u_left
Z1(1)=z0   //u' left (first derivative wrt rho(p))


//E_1=?  //uleft - uright
//E_2=? //u' difference
delta_z=[]
delta_y=[]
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
n2=length(X2)
Y2(n2)=ym
Z2(n2)=zm
//now solving u2 (right ode)
for i=1:n2-1
    j=n2+1-i
    x0=X2(j)  //starts at n2=j
    y0=Y2(j)
    z0=Z2(j)
    //h=-h
    k1=h*f1(x0,y0,z0)
    l1=h*f3(x0,y0,z0)
    k2=h*f1((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
    l2=h*f3((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
    k3=h*f1((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
    l3=h*f3((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
    k4=h*f1((x0+h),(y0+k3),(z0+l3))
    l4=h*f3((x0+h),(y0+k3),(z0+l3))
    k=(k1+(2*k2)+(2*k3)+k4)/6
    l_=(l1+(2*l2)+(2*l3)+l4)/6
    y1=y0-k
    z1=z0-l_       //since l is quantum number
    Y2(j-1)=y1
    Z2(j-1)=z1
end

plot(X1,Y1)
plot(Z1,Y1)
    
