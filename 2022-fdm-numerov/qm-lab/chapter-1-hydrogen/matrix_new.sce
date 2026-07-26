//initial file to calculate matrix H,
//eigenfunctions and corresponding energy eigenvalues.
clc
funcprot(0)
e = 1.60217663*(10^-19)  //charge on electron
ep = 8.8541878128*(10^(-12)) 
E = 1/(4*%pi*ep)  
k = -(e^2)*E
function v = V(d)
   v = (k)*(d^-1)
endfunction

m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))
r_i = 0
r_f = 10*(10^(-10))
n = 999
h = (r_f-r_i)/n
r = linspace(r_i,r_f,n)
x = r(2:n-1)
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
H = H/e
[c,d] = spec(H)
// c  =  eigenfunction matrix
//d =  eigenvalue matrix
disp(d(1,1))

B = linspace(1,10,50)*1d-15
function y = tr_f2(x,b)
    y = (exp(-b*(x^2)))
endfunction
 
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
disp("GS calculated: "+string(a)+" MeV")
disp("<H> is min at b = "+string(B(b)))
//"<H> is min at b = 0.0422449"
plot(B,HH2,"linewidth",4)

xlabel("b")
ylabel("<H>")












