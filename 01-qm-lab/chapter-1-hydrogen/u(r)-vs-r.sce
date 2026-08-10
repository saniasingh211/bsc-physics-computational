clc
funcprot(0)
e = 1.60217663*(10^-19) //charge on electron
ep = 8.8541878128*(10^(-12)) 
E = 1/(4*%pi*ep)  
k = -(e^2)*E
function v = V(d)
   v = (k)*(d^-1)
endfunction
m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))
r_i = 0
r_f = 50*(10^(-10))
n = 1000
h = (r_f-r_i)/n
r = [r_i:h:r_f]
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
[c,d] = spec(H)                    // c  =  eigenvector matrix
                                 // d  =  eigenvalue matrix

//---------------plotting u(r) vs r------------------

n1 = 200
rr = (r(2:n1+1))' //x values (200 points)
u1 = (c(:,1))(1:n1)
u2 = -(c(:,2))(1:n1)
u3 = -(c(:,3))(1:n1)

xset("thickness",5)
plot2d(rr,[u1 u2 u3],[16 9 5],leg = "u1@u2@u3")
xlabel("r","fontsize",3)
ylabel("u(r)","fontsize",3)
title("Plot of u(r) vs r","fontsize",3)
