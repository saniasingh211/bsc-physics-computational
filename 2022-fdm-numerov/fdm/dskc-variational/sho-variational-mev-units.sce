clc
clear
m = 938.2720813 //MeV/c^2
e = 1       //charge on a proton 
k = 100     //100 MeV/fm^2
w = sqrt(k/m)
h_ = 197.326    //MeV/c
h_w = h_*w*1.5
r_i = -5
r_f = 5
n = 1500
r = linspace(r_i,r_f,n)
x = (r(2:n-1))'

function v = V(d)      //d = r, whatever
       v = (0.5*k*(d^2))
endfunction
     //in fm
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

b_values = linspace(0.69,0.74,20)

for i = 1:length(b_values)
    b = b_values(i)
    for j = 1:length(x)
        u(j) = tr_f(x(j),b)
    end
    A = inttrap(x,u.*u)
    psi = (u)/sqrt(A)
    exp_H = inttrap(x, psi.*(H*psi))
    HH(i) = exp_H
    
end
psi1=psi

xlabel("b")
ylabel("<H>")
[x1,x2] = min(HH)
disp("<H> min: ",x1)
disp("b : ",b_values(x2))
plot(b_values,HH,"r-o")
hl=legend("<H>: "+string(x1)+"at b = "+string(b_values(x2)))





