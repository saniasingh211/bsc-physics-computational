//initial file to calculate matrix H,
//eigenfunctions and corresponding energy eigenvalues.
clc
clear
funcprot(0)
e = 1  //charge on electron
m = 938 //MeV/c^2
h_ = 197.326
r_i = -15
r_f = 15
n = 1000
h = (r_f-r_i)/n
r = linspace(r_i,r_f,n)
C_1 = -(h_^2)/(2*m*(h^2))
p = n-2
k = 0.297
w=sqrt(k/m)

function v = V(d)
   v = (1/2)*k*(d^2)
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
disp(d(2,2)/e)

disp("ES 1 theoretical: "+string(1.5*w*h_/e)+" MeV")
//so, this is right

B = linspace(0.035,0.05,100)
function y = tr_f2(x,b)
    y = x*exp(-b*(x^2))
endfunction
/*b = 0.09
for i =1:length(x)
    f(i) = tr_f2(x(i),b)
end
//plot(x,f)
A = inttrap(x,f.*f)
psi = (f)/sqrt(A)
exp_H = inttrap(x, psi.*(H*psi))
HH2(i) = exp_H
disp(exp_H)
*/

for i = 1:length(B)
    b = B(i)
    for j = 1:length(x)
        u(j) = tr_f2(x(j),b)
    end
    A = inttrap(x,u.*u)
    psi = (u)/sqrt(A)
    exp_H = inttrap(x, psi.*(H*psi))
    HH2(i) = exp_H
    M2(:,i) = psi
    
end
[a,b]= min(HH2)
disp("ES 1 calculated: "+string(a)+" MeV")
disp("<H> is min at b = "+string(B(b)))

plot(B,HH2)









