clc
clear
funcprot(0)
function dy_dx=f(x,y,z)
    //dy_dx=z
    dy_dx=z
endfunction

//LEFT ODE:
function d2y_dx2=f_left(x,y,z)
    l_=0
    d2y_dx2=((l_*(l_+1))*y)/(x^2)
endfunction

//ACTUAL u(p) soln from the left
function y=f_act1(x)
    y=C*x
endfunction
C=2*10^-3
//---------------------------------------------------
//RIGHT ODE:
function d2y_dx2=f_right(x,y,z)
    //d2y_dx2=((l*(l+1))*y)/(x^2)
    d2y_dx2=y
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
