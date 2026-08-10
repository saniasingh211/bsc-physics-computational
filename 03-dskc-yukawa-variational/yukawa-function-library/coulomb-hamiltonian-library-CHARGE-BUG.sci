//screening coulomb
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
subplot(2,1,1)
plot(B,HH2,"linewidth",4)
disp("GS calculated: "+string(a)+" eV")
disp("<H> is min at b = "+string(B(b)))
xlabel("b")
ylabel("<H>")

subplot(2,1,2)
plot(x',psi_1,"linewidth",4)
plot(x',-c(:,1)/sqrt(inttrap(x,c(:,1)^2)),"g--","linewidth",4)
hl = legend("calculated WVF","spec WVF")
