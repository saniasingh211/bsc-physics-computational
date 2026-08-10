clc
clear
m = 938.2720813
e = 1 //charge on a proton 
k = 100 //100 MeV/fm^2
w = sqrt(k/m)
hbar = 197.326 //MeV/c
hbarw = hbar*w*1.5
disp("ans: 3/2 * hbar*w",hbarw)//MeV)
disp("E: in MeV")
r_i = 0
r_f = 5                    //rf = 5 fm
n = 1000
r = linspace(r_i,r_f,n)   //in fm
h = r(2)-r(1)
C_1 = -(hbar^2)/(2*m*(h^2))
p = n-2
x = (r(2:999))'
funcprot(0)
function [R, E]=harm_osc(b)
    funcprot(0)
    function v=V(d)      //d = r,a = screening length
       v = (0.5*k*(d^2))+((b*(d^3))/3)
    endfunction
    
    H = zeros(p,p)
    H(1,1) = (-2*C_1)+V(r(2))
    H(1,2) = C_1
    for i = 2:p-1
        H(i,i-1) = C_1
        H(i,i) = (-2*C_1)+V(r(i+1))
        H(i,i+1) = C_1
    end
    H(p,p-1) = C_1
    H(p,p) = (-2*C_1)+V(r(p+1))
    [u,E] = spec(H)
    //disp(" first energy eigenvalue")
    for i = 1:1
        table(i,1) = i
        table(i,2) = E(i,i)
        
    end
    table_head=['n','E(MeV)']
    //disp("b = ",b)
    disp("calculations: ")
    mprintf('%4s%10s',table_head)
    disp(table)//MeV)

    //normalization
    for i = 1:2
        ui = u(:,i)
        N = inttrap(x,ui^2)//normalization constant
        RR = (ui./x)/sqrt(N)
        R(:,i) = RR
        
    end
endfunction
[R1,E1]=harm_osc(0) //b=0
//[R2,E2]=harm_osc(10) //b=10
//[R3,E3]=harm_osc(30) //b=30
