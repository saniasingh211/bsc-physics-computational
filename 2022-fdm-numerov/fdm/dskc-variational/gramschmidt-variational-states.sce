//initial file to calculate matrix H,
//eigenfunctions and corresponding energy eigenvalues.
clc
clear
funcprot(0)
e = 1.60217663*(10^-19)  //charge on electron
m = 1.67D-27
h_ = (6.62607015/(2*%pi))*(10^-(34))
r_i = -15D-15
r_f = 15D-15
n = 1000
h = (r_f-r_i)/n
r = linspace(r_i,r_f,n)
C_1 = -(h_^2)/(2*m*(h^2))
p = n-2
M=[]
w = 5.34D+21
x = (r(2:n-1))'

function v = V(d)
   v = (1/2)*m*(w^2)*(d^2)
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

function y = tr_f(x,b) //trial function
    y = 1/((x^2)+(b^2))
endfunction

b_values = 1d-15*(linspace(0.69,0.74,41))

for i = 1:length(b_values)
    b = b_values(i)
    for j = 1:length(x)
        u(j) = tr_f(x(j),b)
    end
    A = inttrap(x,u.*u)
    psi = (u)/sqrt(A)
    exp_H = inttrap(x, psi.*(H*psi))
    HH(i) = exp_H
    M1(:,i) = psi
    
end
[x1,x2] = min(HH)
psi1 = M1(:,x2)


function y = tr_f2(x,b) //trial function
    y = x*(exp(-b*(x^2)))
endfunction

b_values2 = 1d-15*(linspace(2.95,3.05,41))

for i = 1:length(b_values2)
    b = b_values2(i)
    for j = 1:length(x)
        u(j) = tr_f2(x(j),b)
    end
    A2 = inttrap(x,u.*u)
    psi = (u)/sqrt(A2)
    exp_H = inttrap(x, psi.*(H*psi))
    HH2(i) = exp_H
    M2(:,i) = psi
    
end

[y1,y2] = min(HH2)
psi2 = M2(:,y2) 
disp(inttrap(x,psi1.*psi2))
v1 = psi1
v2 = psi2

u1 = v1/norm(v1)
e2 = v2 - ((u1'*v2)*u1)
u2 = e2/norm(e2)
disp(inttrap(x,u1.*u2))




