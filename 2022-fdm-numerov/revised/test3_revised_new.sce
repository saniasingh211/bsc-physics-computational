clc
clear
funcprot(0)
p0=2.0004186
function dy_dx=f(x,y,z)
    //dy_dx=z
    dy_dx=z
endfunction

//-----------------LEFT ODE:-----------------------------------
function d2y_dx2=f_left(x,y,z)
     //with E=-13.6 guess
    l_=0
    //d2y_dx2=((l_*(l_+1))*y)/(x^2)
    d2y_dx2=(1-(p0/x))*y
endfunction

//ACTUAL u(p) soln from the left
function y=f_act1(x)
    y=C*x
endfunction
C=1
//-----------------------------------------------------------
//RIGHT ODE:
function d2y_dx2=f_right(x,y,z)
    
    d2y_dx2=(1+(p0/x))*y
endfunction

//ACTUAL u(p) sol from the right
function y=f_act2(x)
    y=exp(-x)
endfunction

//to reverse grid
function Q=reverse(P)
    n=length(P)
    Q=[]
    for i=1:n
        j=n+1-i
        a1=P(i)
        Q(j)=a1
    end
endfunction
/*--------------calculating p0---------------------------
function p0_new=p0_calc(E)
    e=1.60217663*(10^-19)  //charge on electron
    ep=8.8541878128*(10^(-12)) 
    E=-13.6*e //in eV
    k=sqrt(-(2*m*e)/(h_^2))) 
    m=9.1093837*(10^(-31))
    h_=(6.62607015/(2*%pi))*(10^-(34))
    p0_new=(m*(e^2))/(2*%pi*ep*(h_^2)*k)

endfunction*/

//---------------ALL FUNCTIONS DEFINED-------------------------------
//-----------------INITIAL CONDITIONS---------------------------------
xi=10^-6
yi=0
zi=C

xm=10
ym=f_act2(xm)
zm=-f_act2(xm)

h=0.0010101
X=[xi:h:xm]
n=length(X)
fraction=0.75
eps=0.001
disp("xmid     xmid_index     y2-y1        z2-z1")
//while y2_y1_diff>eps
xmid_index=6548
while xmid_index<6600


    xmid=X(xmid_index)
    X1=linspace(xi,xmid,1000)
    //X1=X
   
    Y1(1)=yi
    Z1(1)=zi
    //X2=[xm:-h:xi]
    X2=linspace(xm,xmid,1000)
    
   
    Y2(1)=ym
    Z2(1)=zm
    
//-------------------SOLVING LEFT ODE----------------------------------
    for i=1:length(X1)-1
        h=X1(2)-X1(1) //set step size
        x0=X1(i)
        y0=Y1(i)
        z0=Z1(i)
        k1=h*f(x0,y0,z0)
        l1=h*f_left(x0,y0,z0)
        k2=h*f((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
        l2=h*f_left((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
        k3=h*f((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
        l3=h*f_left((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
        k4=h*f((x0+h),(y0+k3),(z0+l3))
        l4=h*f_left((x0+h),(y0+k3),(z0+l3))
        k=(k1+(2*k2)+(2*k3)+k4)/6
        l=(l1+(2*l2)+(2*l3)+l4)/6
        y1=y0+k
        z1=z0+l
        Y1(i+1)=y1
        Z1(i+1)=z1
    end
    
    /*Y1_act=f_act1(X1)
    xset("thickness",8)
    plot(X1,Y1_act,"b")
    plot(X1,Y1,"g--")
    hl=legend(["Y numerical","Y theoretical"])*/
    
    //---------------NOW SOLVING RIGHT ODE--------------------
    //h=-h
    for i=1:length(X2)-1
        h=X2(2)-X2(1) //set step size
        x0=X2(i)
        y0=Y2(i)
        z0=Z2(i)
        k1=h*f(x0,y0,z0)
        l1=h*f_right(x0,y0,z0)
        k2=h*f((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
        l2=h*f_right((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
        k3=h*f((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
        l3=h*f_right((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
        k4=h*f((x0+h),(y0+k3),(z0+l3))
        l4=h*f_right((x0+h),(y0+k3),(z0+l3))
        k=(k1+(2*k2)+(2*k3)+k4)/6
        l=(l1+(2*l2)+(2*l3)+l4)/6
        y1=y0+k
        z1=z0+l
        Y2(i+1)=y1
        Z2(i+1)=z1
    end
    
    //-------------solved--------------------------------------
    
    y2_y1_diff=(Y2($)-Y1($))
    z2_z1_diff=(Z2($)-Z1($))
    disp(string(xmid)+"    "+string(xmid_index)+"    "+string(y2_y1_diff)+"     "+string(z2_z1_diff))
    xmid_index=xmid_index+1
end

//--------------PLOT------------------------------------
/*xset("thickness",8)

//plot(X1',Y1,"b")
plot(X2',Y2,"r")
//plot(X1',Z1,":m")
plot(X2',Z2,":g")

hl=legend(["u left","u right","du/dp (left)","du/dp(right)"])
//hl=legend(["u left","du/dp (left)"])




