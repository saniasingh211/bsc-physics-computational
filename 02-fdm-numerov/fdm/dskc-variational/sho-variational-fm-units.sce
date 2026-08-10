clc
clear
m = 1.67D-27
e = 1.6D-19 //charge on a proton 
w = 5.34D+21
h_ = 1.054D-34 
r_i = 0
r_f = 1D-14
n = 1000
r = linspace(r_i,r_f,n)
r1 = (r(2:n-1))'

function v = V(d)      //d = r, whatever
       v = (0.5*m*(w^2)*(d^2))
endfunction
     //in fm

//function R = f(b)
    
    funcprot(0)
    h = r(2)-r(1)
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

function y = tr_f(x,b) //trial function
    y = 1/((x^2)+(b^2))
endfunction

b_values = linspace(1d-14,2d-14,10)
for i = 1:length(b_values)
    b = b_values(i)
    for j = 1:length(r1)
        u(j) = tr_f(r1(j),b)
    end
    A = inttrap(r1,u.*u) //normalization constant
    psi = (u)/sqrt(A)
    exp_H = inttrap(r1, psi.*(H*psi))
    HH(i) = exp_H
end
plot(b_values,HH,"r-o")
xlabel("b")
ylabel("<H>")



