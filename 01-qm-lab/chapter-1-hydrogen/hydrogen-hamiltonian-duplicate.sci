//initial file to calculate matrix H,
//eigenfunctions and corresponding energy eigenvalues.
clc
clear
funcprot(0)
e = 1.60217663*(10^-19)  //charge on electron
ep = 8.8541878128*(10^(-12)) 
E = 1/(4*%pi*ep)
Z = 1  
k = -Z*(e^2)*E
function v = V(d)
   v = (k)*(d^-1)
endfunction
m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))
r_i = 0
r_f = 20*(10^(-10))
n = 1000
h = (r_f-r_i)/n
//r = [r_i:h:r_f]
r = linspace(r_i,r_f,n)
p = n-2
r = r(2:n-1)
h = r(2)-r(1)
v1 = V(r)
C1 = -(h_^2)/((2*m)*(h^2))
H = zeros(p,p)
H(1,1) = (-2*C1)+v1(1)
H(1,2) = C1
for i = 2:p-2
    H(i,i-1) = C1
    H(i,i) = (-2*C1)+v1(i)
    H(i,i+1) = C1
end
H(p,p-1) = C1
H(p,p) = (-2*C1)+v1(p)
[u,E] = spec(H)

disp(E(1,1))
// c  =  eigenfunction matrix
//d =  eigenvalue matrix
