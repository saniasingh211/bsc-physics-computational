//bohr radius for He+
clc
funcprot(0)
z = 2
e = 1.60217663*(10^-19)  //charge on electron
ep = 8.8541878128*(10^(-12)) 
E = 1/(4*%pi*ep)  
k = -z*(e^2)*E
function v = V(d)
   v = (k)*(d^-1)
endfunction
m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))
r_i = 0
r_f = 20*(10^(-10))
n = 1000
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
// c  =  eigenfunction matrix
//d =  eigenvalue matrix
//------------------------normalization of R(r)------------------------------
r1 = (r(2:n-1))'
for i = 1:3
    u = c(:,i)
    R1 = u./r1
    N = inttrap(r1,u^2) //normalization constant
    R1 = R1/sqrt(N)
    R(:,i) = R1
end

//---------------------calculating probability density------------------------

n1 = 900
rr = (r(2:n1+1))'   
col = (R(:,1)(1:n1)).*rr
P = col^2 
xgrid(1,1,1)
xset("thickness",6)
plot2d(rr*(10^10),P,[16])
xlabel("r Å)")
ylabel("P   ")
title("probability density plot for He+")
[m,k] = (max(P))
rad = rr(k)/(10^-10)
disp("Bohr radius of He+ observed at r =  "+string(rad)+" (Å)")
//disp(k)
