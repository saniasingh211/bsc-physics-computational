clc
clear
m = 938.2720813
e = 1 //charge on a proton 
k = 100 //100 MeV/fm^2
w = sqrt(k/m)
h_ = 197.326 //MeV/c
r_i = 0
//r_f = (h_/(m*w))^0.5
r_f = 5
n = 1000
b = 0

funcprot(0)
function v = V(d,b)      //d = r,a = screening length
   v = (0.5*k*(d^2))+((b*(d^3))/3)
endfunction
r = linspace(r_i,r_f,n) //in fm
h = r(2)-r(1)
C_1 = -(h_^2)/(2*m*(h^2))
function [c] = SPEC(b)
    p = n-2
    H = zeros(p,p)
    H(1,1) = (-2*C_1)+V(r(2),b)
    H(1,2) = C_1
    for i = 2:p-1
        H(i,i-1) = C_1
        H(i,i) = (-2*C_1)+V(r(i+1),b)
        H(i,i+1) = C_1
    end
    H(p,p-1) = C_1
    H(p,p) = (-2*C_1)+V(r(p+1),b)
    [c,d] = spec(H)
endfunction

n1 = 599
r1 = (r(2:n1))'
u1 = SPEC(0)(:,1)(1:n1-1)
u2 = SPEC(10)(:,1)(1:n1-1)
u3 = SPEC(30)(:,1)(1:n1-1)
U = [u1 u2 u3]

for i = 1:3
    u = U(:,i)
    R1 = u./r1
    N = inttrap(r1,u^2) //normalization constant
    R1 = R1/sqrt(N)
    R(:,i) = R1
end
R(:,3) = -R(:,3)
xset("thickness",6)
plot2d(r1,R,[16 9 22],leg = "b = 0@b = 10@b = 30")
xlabel("r (fm)")
ylabel("R(r)   ")
title("Normalized wavefunction for b = 0,10,30Mev/fm^3")


