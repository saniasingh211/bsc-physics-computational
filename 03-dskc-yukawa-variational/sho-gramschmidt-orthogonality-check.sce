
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

function y = tr_f1(x,b)
    y = exp(-b*(x^2))
endfunction

function y = tr_f2(x,b)
    y = (exp(-b*(x^2)))
endfunction


u_1 = tr_f1(x,0.0422449)
u_2 = x.*tr_f2(x,0.0422727)
u_3 = -x^2.*tr_f2(x,0.0987755)
psi_1 = u_1/sqrt(inttrap(x,u_1.*u_1))
psi_2 = u_2/sqrt(inttrap(x,u_2.*u_2))
psi_3 = u_3/sqrt(inttrap(x,u_3.*u_3))


v1 = psi_1'
v2 = psi_2'
v3 = psi_3'

u1 = v1/norm(v1)
e2 = v2 - ((u1'*v2)*u1)
u2 = e2/norm(e2)
e3 = v3 - ((u1'*v3)*u1)+((u2'*v3)*u2)
u3 = e3/norm(e3)

exp_H_psi_2 = inttrap(x, psi_2'.*(H*psi_2'))
exp_H_e2 = inttrap(x, e2.*(H*e2))
exp_H_e3 = inttrap(x, e3.*(H*e3))
exp_H_psi_3 = inttrap(x, psi_3'.*(H*psi_3'))


disp("ES 1 theoretical: "+string(1.5*w*h_/e)+" MeV")
disp("ES 1 calculated (psi2):  "+string(exp_H_psi_2)+" MeV")
disp("ES 1 calculated (e2):  "+string(exp_H_e2)+" MeV")
disp("ES 2 calculated (psi3):  "+string(exp_H_psi_3)+" MeV")
disp("ES 2 calculated (e3):  "+string(exp_H_e3)+" MeV")

//plot(x,c(:,2)/sqrt(inttrap(x,c(:,2)^2)),"linewidth",4)
subplot(2,2,1)
plot(x,psi_2,"linewidth",4)
plot(x,e2,"r--","linewidth",4)
hl = legend("psi_2","e2")
subplot(2,2,2)
plot(x',psi_3,"linewidth",4)
plot(x',c(:,3)/sqrt(inttrap(x,c(:,3)^2)),"g--","linewidth",4)
hl = legend("trial WVF","spec wvf")
s1 = x
s2 = x^2

disp("for 2 orthogonal functions, epsilon: "+string(s1*s2'*h))
disp("for psi1 and psi2, epsilon: ")
s = psi_1*psi_2'*h
disp(s)

disp(psi_1*psi_3'*h)
