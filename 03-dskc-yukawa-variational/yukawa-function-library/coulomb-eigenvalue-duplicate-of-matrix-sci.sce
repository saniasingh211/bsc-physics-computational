//initial file to calculate matrix H,
//eigenfunctions and corresponding energy eigenvalues.
clc
clear
funcprot(0)
e = 1.60217663*(10^-13)   //charge on electron
m = 0.511 //MeV/c^2
h_ = (197.326)
r_i = 0
r_f = 20D-5
n = 1000
h = (r_f-r_i)/n
r = linspace(r_i,r_f,n)
C_1 = -(h_^2)/(2*m*(h^2))
p = n-2
ep = 8.8541878128*(10^(-12)) 
E = 1/(4*%pi*ep)  
k = -(e^2)*E

function v = V(d)
   v = (k/e)*(d^-1)
endfunction

x = r(2:n-1)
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
disp(d(1,1))







