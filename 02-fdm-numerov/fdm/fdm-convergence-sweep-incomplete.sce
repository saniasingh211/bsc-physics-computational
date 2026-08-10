clc
clear
funcprot(0)
e = 1.60217663*(10^-19)  //charge on electron
ep = 8.8541878128*(10^(-12)) 
K = 1/(4*%pi*ep)
Z = 1  
m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))
P=[]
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

r_i_val = linspace(0,10D-10,20)
r_f_val = linspace(15D-10,50D-10,20)
n_val= linspace (500,2000,20)
for i =1:20
    
    r_i = r_i_val(i)
    r_f = 10D-10
    n = 1000
    
    [u,E,rr,H]=f(r_i,r_f,n)
    
        
        Ecalc = E(1,1)/e
        Eri(i) = Ecalc

end

for i =1:20
    
    r_i = 0
    r_f = r_f_val(i)
    n = 1000
    
    [u,E,rr,H]=f(r_i,r_f,n)
    
        Ecalc = E(1,1)/e
        Erf(i) = Ecalc

end

for i =1:20
    
    r_i = 0
    r_f = 10D-10
    n = n_val(i)
    
    [u,E,rr,H]=f(r_i,r_f,n)
    
        Ecalc = E(1,1)/e
        En = Ecalc

end

plot(n_val,En)
