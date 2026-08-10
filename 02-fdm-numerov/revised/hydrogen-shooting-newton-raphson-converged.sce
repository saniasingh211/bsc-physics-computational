clc
clear
funcprot(0)
e = 1.60217663D-19         //charge on electron
ep = 8.8541878128D-12                   //in eV, energy guess
m = 9.1093837D-31
h_ = (6.62607015/(2*%pi))*(1D-34)  //hbar
p0 = 2.0004186

function dy_dx = f(x, y, z)
  
    dy_dx = z
endfunction

//  LEFT ODE

function d2y_dx2 = f_left(x, y, z)
       //d2y_dx2 = ((l_*(l_+1))*y)/(x^2)
    d2y_dx2 = (1-(p0/x))*y
    
endfunction

//-----------ACTUAL u(p) soln from the left--------------------

function y = f_act1(x)
   y = C*x
   
endfunction
C = 1
//----------------------RIGHT ODE:-------------------------------

function d2y_dx2 = f_right(x, y, z)
    
    d2y_dx2 = (1+(p0/x))*y
    
endfunction

//--------------ACTUAL u(p) sol from the right---------------
function y = f_act2(x)
    
   y = exp(-x)
endfunction

//---------------ALL FUNCTIONS DEFINED-------------------------------


//-----------------INITIAL CONDITIONS---------------------------------
xi = 1D-6
yi = 0
zi = C

xm = 12
ym = f_act2(xm)
zm = -f_act2(xm)

xmid = 6.6131257


X1 = linspace(xi,xmid,1000)
Y1(1) = yi
Z1(1) = zi
    
X2 = linspace(xm,xmid,1000)  
Y2(1) = ym
Z2(1) = zm   
//h=0.0066197
function ld = func(E_guess)
    
    E = E_guess*e 
    k = sqrt((2*m*abs(E))/(h_^2))
    p0 = (m*(e^2))/(2*%pi*ep*(h_^2)*k)
    
    
     //SOLVING LEFT ODE
     

    for i = 1:length(X1)-1
        h = X1(2)-X1(1) //set step size
        x0 = X1(i)
        y0 = Y1(i)
        z0 = Z1(i)
        k1 = h*f(x0,y0,z0)
        l1 = h*f_left(x0,y0,z0)
        k2 = h*f((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
        l2 = h*f_left((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
        k3 = h*f((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
        l3 = h*f_left((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
        k4 = h*f((x0+h),(y0+k3),(z0+l3))
        l4 = h*f_left((x0+h),(y0+k3),(z0+l3))
        k = (k1+(2*k2)+(2*k3)+k4)/6
        l = (l1+(2*l2)+(2*l3)+l4)/6
        y1 = y0+k
        z1 = z0+l
        Y1(i+1) = y1
        Z1(i+1) = z1
    end
    
   
    //NOW SOLVING RIGHT ODE
    
    
    for i = 1:length(X2)-1
        h  =  X2(2)-X2(1)  //set step size
        x0  =  X2(i)
        y0 = Y2(i)
        z0 = Z2(i)
        k1 = h*f(x0,y0,z0)
        l1 = h*f_right(x0,y0,z0)
        k2 = h*f((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
        l2 = h*f_right((x0+(h/2)),(y0+(k1/2)),(z0+(l1/2)))
        k3 = h*f((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
        l3 = h*f_right((x0+(h/2)),(y0+(k2/2)),(z0+(l2/2)))
        k4 = h*f((x0+h),(y0+k3),(z0+l3))
        l4 = h*f_right((x0+h),(y0+k3),(z0+l3))
        k = (k1+(2*k2)+(2*k3)+k4)/6
        l = (l1+(2*l2)+(2*l3)+l4)/6
        y1 = y0+k
        z1 = z0+l
        Y2(i+1) = y1
        Z2(i+1) = z1
    end

   
//          solved both left and right ODEs


//      now computing logarithmic derivative

   uf = Y1($) 
   duf = Z1($)
   ub = Y2($)
   dub = Z2($)
    
   ld = (uf*dub)-(ub*duf)
    
endfunction

table_head = ["i","E (eV)","Tolerance"]

//E = input("enter initial guess: ")  //INITIAL GUESS
E = -13
tol = 1D-16
i = 1
table(i,1) = i
table(i,2) = E
table(i,3) = func(E)

while abs(func(E))>tol
    temp=E
    i = i+1   //counter for iterations
    E = E -(func(E)/numderivative(func,E)) //Newton Raphson f(x)/f'(x)
    table(i,1) = i
    table(i,2) = E
    table(i,3) = func(E)
    table(i,4) = E-temp
      
end


disp("Result: ")
mprintf('%4s%10s%15s',table_head)
disp(table)

//to get other eigenvalues, change xmax and xmid
