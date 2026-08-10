//screening coulomb
clc
clear
funcprot(0)
e = 1  //charge on electron
m = 938 //MeV/c^2
h_ = 197.326
r_i = -30
r_f = 30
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
//disp(d(1,1)/e)
disp("GS theoretical: "+string(2.5*w*h_/e)+" MeV")
//so, this is right

function y = trf_GS(x,b)
    y = (1-(x^2))*(exp(-b*(x^2)))
endfunction

function y = trf_ES_1(x,b)
    y = (1-(x^2))*(exp(-b*(x^2)))
endfunction

function y = f1(x,b)
    a = m*w*(x^2)/h_
    C = (m*w/%pi/h_)^(1/4)
    y = C*(1-(2*a))*(exp(-a/2))/sqrt(2)
   
endfunction

for i = 1:length(x)
    an_1(i) = f1(x(i))
end
b_in = 0.01
b_f = 0.05

B = linspace(b_in,b_f,200)

for i = 1:length(B)
    b = B(i)
    for j = 1:length(x)
        u(j) = trf_GS(x(j),b)
    end
    A = inttrap(x,u.*u)
    psi = (u)/sqrt(A)
    exp_H = inttrap(x, psi.*(H*psi))
    HH2(i) = exp_H
    M(:,i) = psi
    
end

[a,b]= min(HH2)
psi_1 = M(:,b) //wvf at b opt
subplot(2,2,1)
plot(B,HH2,"linewidth",4)
disp("GS calculated: "+string(a)+" MeV")
disp("<H> is min at b = "+string(B(b)))
xlabel("b")
ylabel("<H>")

subplot(2,2,2)
//plot(x',psi_1,"linewidth",4)
//plot(x',c(:,3)/sqrt(inttrap(x,c(:,3)^2)),"b--","linewidth",4)
plot(x',an_1,"g--","linewidth",4)
hl = legend("trial WVF","spec WVF")
