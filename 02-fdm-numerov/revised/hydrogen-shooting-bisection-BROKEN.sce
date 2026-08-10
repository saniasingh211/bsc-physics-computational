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
//for revising E
/*function ld=f1(E1,A,A1,B,B1)
            ul=A($)
            dul=A1($)
            ur=B($)
            dur=B1($)
            ld=(ul*dur)-(ur*dul)   
endfunction */
//--------------calculating p0---------------------------
function p0_new=p0_calc(E1)
    e=1.60217663*(10^-19)  //charge on electron
    ep=8.8541878128*(10^(-12)) 
    E1=E1*e //in eV, energy guess
    m=9.1093837*(10^(-31))
    h_=(6.62607015/(2*%pi))*(10^-(34))
    k=sqrt(-(2*m*E1)/(h_^2))
    p0_new=(m*(e^2))/(2*%pi*ep*(h_^2)*k)

endfunction
//bisection



//---------------ALL FUNCTIONS DEFINED-------------------------------
//-----------------INITIAL CONDITIONS---------------------------------
xi=10^-6
yi=0
zi=C

xm=10
ym=f_act2(xm)
zm=-f_act2(xm)

xmid=6.6131257
X1=linspace(xi,xmid,1000)
Y1(1)=yi
Z1(1)=zi
X2=linspace(xm,xmid,1000)
Y2(1)=ym
Z2(1)=zm
y2_y1_diff=1
z2_z1_diff=1
E=-12 //initial guess
eps_y=10^-5
eps_z=10^-6
disp("y2-y1        z2-z1")
//while y2_y1_diff>eps_y || z2_z1_diff>eps_z
y2_y1_diff=1
z2_z1_diff=1
E_min=-15
E_max=-11

function log_der=func(E)
    p0=p0_calc(E)
        
//------------------------SOLVING LEFT ODE----------------------------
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
    
    
    //---------------NOW SOLVING RIGHT ODE--------------------
    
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
    funcprot(0)
    
    
    y2_y1_diff=(Y2($)-Y1($))
    z2_z1_diff=(Z2($)-Z1($))
    disp(string(y2_y1_diff)+"     "+string(z2_z1_diff))

        function ld=f1(E)
            ul=Y1($)
            dul=Z1($)
            ur=Y2($)
            dur=Z2($)
            ld=(ul*dur)-(ur*dul)   
        endfunction 
        
        ld=f1(E)
        disp("E",E,"ld",ld)
        log_der=ld
    
endfunction


function t=bisection(a1,b1)
    t=(a1+b1)/2
    while abs(func(t))>0.0004
        if func(t)*func(a1)<0 then
         b1=t //a to t
        elseif func(t)*func(b1)<0 then
        a1=t //[t to b ]
        
        end
    end
endfunction

ans=bisection(E_min,E_max)
disp(ans)





        
