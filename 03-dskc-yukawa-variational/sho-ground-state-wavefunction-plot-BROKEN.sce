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

w = 5.34D+21
function v = V(d)
   v = (1/2)*m*(w^2)*(d^2)
endfunction
x=r(2:n-1)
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
disp(d(1,1)/e)
disp(0.5*w*h_/e)
//so, this is right


b = -1
for i =1:length(x)
    f(i) = tr_f2(x(i),b)
end


plot(x,f)
/*
b_val = 1d-15*(linspace(1,10,41))

for i = 1:length(b_val)
    b = b_val(i)
    for j = 1:length(x)
        u(j) = tr_f2(x(j),b)
    end
    A = inttrap(x,u.*u)
    psi = (u)/sqrt(A)
    exp_H = inttrap(x, psi.*(H*psi))
    HH2(i) = exp_H
    M2(:,i) = psi
    
end

plot(b_val,HH2)










