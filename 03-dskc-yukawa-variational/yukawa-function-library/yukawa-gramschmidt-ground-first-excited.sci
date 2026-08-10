//screened coulomb
clc
clear
funcprot(0)
e = 1.60217663*(10^-19)  //charge on electron
ep = 8.8541878128*(10^(-12)) 
E = 1/(4*%pi*ep)
Z = 1  
k= -Z*(e^2)*E
a = 3*10^-10
disp("a(A) = ",a*1d+10)
function v = V(d)      //d= r,a= screening length
   v= (k)*(d^-1)*exp(-d/a)
endfunction
m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))
r_i = 0
r_f = 5*10^-10
n = 999
r= linspace(r_i,r_f,n)
x = r(2:n-1)*(1d+10)
h = r(2)-r(1)
C_1= -(h_^2)/(2*m*(h^2))
p = n-2
H = zeros(p,p)
H(1,1)= (-2*C_1)+V(r(2))
H(1,2)= C_1
for i = 2:p-1
    H(i,i-1)= C_1
    H(i,i)= (-2*C_1)+V(r(i+1))
    H(i,i+1)= C_1
end
H(p,p-1)= C_1
H(p,p)= (-2*C_1)+V(r(p+1))
H = H/e
[c,d]= spec(H)

disp("theoretical eigenvalues (eV): ")
for i =1:3
    disp(d(i,i))
end

function y = f1(x,b)
    y = (x)*exp(-b*(x))
endfunction

function y = f2(x,b)
    y = exp(-b*(x))
endfunction

b_in = 1.5
b_f = 2.3

B = linspace(b_in,b_f,200)
for i = 1:length(B)
    b = B(i)
    for j = 1:length(x)
        u(j) = f1(x(j),b)
    end
    A = inttrap(x,u.*u)
    psi = (u)/sqrt(A)
    exp_H = inttrap(x, psi.*(H*psi))
    HH2(i) = exp_H
    M2(:,i) = psi
end

[a,b]= min(HH2)
psi_1 = M2(:,b)
disp("ES 1 calculated: "+string(a)+" eV")
disp("<H> is min at b = "+string(B(b)))

//trial wavefunctions

u_1 = x.*f2(x,1.8577889)
psi_1 = u_1/sqrt(inttrap(x,u_1.*u_1))
v1 = psi_1'
u1 = v1/norm(v1)

B2 = linspace(0.03,2,200)
for i = 1:length(B2)
    b = B2 (i)
    xi = x(i)
    u_2 = (x).*(f2(x,b))
    psi_2 = u_2/sqrt(inttrap(x,u_2.*u_2))
    v2 = psi_2'
    e2 = v2 - ((u1'*v2)*u1)
    u2 = e2/norm(e2)
    exp_H_e2 = inttrap(x, e2.*(H*e2))
    exp_H2(i) = exp_H_e2
    M2(:,i) = e2
end

subplot(221)
plot(B2,exp_H2)
[a2,b2] = min(exp_H2)
b2_opt = B2(b2)
e2_f = M2(:,b2)
u2 = e2_f/norm(e2_f)
subplot(222)
plot(x',e2_f,"r","linewidth",4)
//plot(x',c(:,2)/sqrt(inttrap(x,c(:,2)^2)),"g--","linewidth",4)
title("1st excited state")

/*
B3 = linspace(0.067,0.07,200)

for i = 1:length(B3)

    b = B3 (i)
    u_3 = (-x^2).*(tr_f1(x,b))
    psi_3 = u_3/sqrt(inttrap(x,u_3.*u_3))
    v3 = psi_3'
    e3 = v3 - ((u1'*v3)*u1)+((u2'*v3)*u2)
    u3 = e3/norm(e3)
    exp_H_e3 = inttrap(x, e3.*(H*e3))
    exp_H3(i) = exp_H_e3
    M3(:,i) = e3/sqrt(inttrap(x,e3^2))
    
end

//subplot(2,2,1)
//plot(B3,exp_H3)
//title("2nd Excited state: b vs <H>")
[a3,b3] = min(exp_H3)
b3_opt = B3(b3)
e3_f = M3(:,b3)
*/
exp_H_psi_1 = inttrap(x, psi_1'.*(H*psi_1'))

//and now, we check
disp("GS theoretical: "+string(d(1,1))+" MeV")
disp("GS calculated: "+string(exp_H_psi_1)+" MeV")

disp("ES 1 theoretical: "+string(d(2,2))+" MeV")
disp("ES 1 calculated (e2):  "+string(a2)+" MeV")
/*
disp("ES 2 theoretical: "+string(2.5*w*h_/e)+" MeV")
disp("ES 2 calculated (e3):  "+string(a3)+" MeV")
/*
subplot(2,2,2)
title("2nd excited state")
plot(x',psi_3,"r","linewidth",4)

plot(x',e3_f,"linewidth",4)
plot(x',c(:,3)/sqrt(inttrap(x,c(:,3)^2)),"g--","linewidth",4)
plot(x',c(:,3)/sqrt(inttrap(x,c(:,3)^2)),"k","linewidth",4)
hl = legend("orthogonal WVF (gram schmidt)","spec wvf")
*/

