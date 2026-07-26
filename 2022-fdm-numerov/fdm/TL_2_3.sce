clc
clear
funcprot(0)
e = 1.60217663*(10^-19)  //charge on electron
ep = 8.8541878128*(10^(-12)) 
K = 1/(4*%pi*ep)
Z = 1  
m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))
P = []
function v = V(d)
       v = (-Z*(e^2)*K)*(d^-1)
endfunction
funcprot(0)

function [c,d,H,rr]=f(r_i,r_f,n)
    
    //r_i = 0
    //r_f = 20*(10^(-10))
    //n = 1000
    h = (r_f-r_i)/n
    //r = [r_i:h:r_f]
    r = linspace(r_i,r_f,n)
    h = r(2)-r(1) //step size
    C_1 = -(h_^2)/(2*m*(h^2))
    p = n-2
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
    [c,d] = spec(H)
    rr=r'(2:n-1)
    // c  =  eigenfunction matrix
    //d =  eigenvalue matrix
endfunction

r_i = 0
r_f = 2D-10
n=1000
c=1
disp("variance with changing r_f : ")
while r_f<=30D-10
    disp("rf (A) :  ",r_f*1D+10)
    
    x(c) = r_f
    
    [u,E,rr,H]=f(r_i,r_f,n)
    
    table_head=["n","E_calc(eV)","E_th(eV)","% error"]

    for i = 1:5
        
        Ecalc = E(i,i)/e
        Eth = -13.6/(i^2)
        table(i,1) = i
        table(i,2) = Ecalc
        table(i,3) = Eth
        table(i,4) = abs((Ecalc-Eth)/(Eth))*100
         
    end
    disp("Bound state energies:  ")  
    mprintf('%4s%15s%10s%9s',table_head) 
    disp(table)
    r_f = r_f + 5D-10

end
