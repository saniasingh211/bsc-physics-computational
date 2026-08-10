//fidelity
clc
exec("/Users/saniasingh/Desktop/qm lab/chapter 1/matrix_new.sci" ,[-1]) 
/*executing initial matrix file to calculate 
eigenvector matrix "c" and eigenvalue matrix "d"
mode = -1 executes file without printing everything */


//          normalization of R(r)

r1 = (r(2:n-1))'

for i = 1:3
    
    u = c(:,i)
    R1 = u./r1
    N = inttrap(r1,u^2) //normalization constant
    disp(N)
    R1 = R1/sqrt(N)
    R(:,i) = R1
    
end
//  R theoretical
a = 5.29177210903*(10^(-11))

N = 1/sqrt(%pi)

Rth(:,1) = 2*((Z/a)^1.5)*exp(-Z.*r1/a)
Rth(:,2) = 2*((Z/(2*a))^1.5)*(1-(Z.*r1/(2*a))).*exp((-Z.*r1/(2*a)))
Rth(:,3) = 2*((Z/(3*a))^1.5)*(1-(2*Z.*r1/(3*a))+((2*Z.*(r1^2)/(27*a^2)))).*exp(((-Z.*r1/(3*a))))

for i = 1:3
    
    Rn = R(:,i)
    Rnum(:,i) = Rn
    Rt = Rth(:,i)
    F(i) = inttrap(r1,Rn.*Rt.*(r1^2))
    
end
disp("Fidelity",F)
xset("thickness",8)
plot_range=200
plot(r1(1:plot_range)*10^10,-Rnum(:,1)(1:plot_range),"b")
plot(r1(1:plot_range)*10^10,Rth(:,1)(1:plot_range),"r--")
xlabel("r (Å)")
ylabel("R(r)")
title("R overlap for n = 1")
hl = legend(["Rnumerical","Rtheoretical"])

