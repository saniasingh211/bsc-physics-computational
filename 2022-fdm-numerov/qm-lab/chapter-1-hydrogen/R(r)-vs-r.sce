clc
clear
funcprot(0)
e = 1.60217663*(10^-19) //charge on electron
ep = 8.8541878128*(10^(-12)) 
E = 1/(4*%pi*ep)  
Z = 1
k = -(e^2)*E
function v = V(d)
   v = (k)*(d^-1)
endfunction
m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))
r_i = 0
r_f = 40*(10^(-10))
n = 1000
h = (r_f-r_i)/n
r = linspace(r_i,r_f,n)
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
[u,E] = spec(H)
// u  =  eigenfunction matrix
//E =  eigenvalue matrix
x = r(2:n-1)'
xx = x*1D+10

//--------------------normalization-------------------------
    for i = 1:3
        ui = u(:,i)
        N = inttrap(x,ui^2)//normalization constant
        UU = (ui)/sqrt(N)
        RR = UU./x
        U_norm(:,i) = UU
        R_norm(:,i) = RR
        
    end
//------------------- plotting R(r) vs r-------------------------------------
R_norm(:,3)=-R_norm(:,3)

xset("thickness",4)
xgrid(1, 1, 5)
plot2d(xx,U_norm,[16 9 5])
hl=legend(['n=1';'n=2';'n=3'],[16,9,5], opt=1)
xlabel("r (A)","fontsize",4)
ylabel("u(r)   ","fontsize",4)
title("Normalized u(r) vs r")
figure

xset("thickness",4)
xgrid(1, 1, 2)
plot2d(xx,-R_norm,[16 9 5])
hl=legend(['n=1';'n=2';'n=3'],[16,9,5], opt=1)
xlabel("r (A)","fontsize",4)
ylabel("R(r)   ","fontsize",4)
title("Normalized R(r) vs r")*/
//---------------displaying eigenvalues---------------


disp("n     E(eV)   Eth(eV)         Accuracy")
for j = 1:5
    
    table(j,1) = j
    table(j,2) = E(j,j)/e
    table(j,3) = -13.6/(j^2)
    table(j,4) = 100*(1-abs((table(j,2)-table(j,3))/table(j,3)))
    

end
disp(table)


//  R theoretical
a = 5.29177210903*(10^(-11))
r1 = (r(2:n-1))'

N = 1/sqrt(%pi)
//evaluating theoretical wavefunction
Rth(:,1) = 2*((Z/a)^1.5)*exp(-Z.*r1/a)
Rth(:,2) = 2*((Z/(2*a))^1.5)*(1-(Z.*r1/(2*a))).*exp((-Z.*r1/(2*a)))
Rth(:,3) = 2*((Z/(3*a))^1.5)*(1-(2*Z.*r1/(3*a))+((2*Z.*(r1^2)/(27*a^2)))).*exp(((-Z.*r1/(3*a))))

for i = 1:3
    
    Rn = R_norm(:,i)
    Rnum(:,i) = Rn
    Rt = Rth(:,i)
    F(i) = inttrap(r1,Rn.*Rt.*(r1^2))
    
end
disp("Fidelity",F)
plot_range=300
xset("thickness",8)
xgrid(1,1,2)

plot(r1(1:plot_range)*10^10,-Rnum(:,1)(1:plot_range),"b")
plot(r1(1:plot_range)*10^10,Rth(:,1)(1:plot_range),"r--")
xlabel("r (Å)")
ylabel("R(r)")
title("R overlap for n = 1")
hl = legend(["Rnumerical","Rtheoretical"])
figure

xset("thickness",8)
xgrid(1,1,2)
plot(r1(1:plot_range)*10^10,-Rnum(:,2)(1:plot_range),"b")
plot(r1(1:plot_range)*10^10,Rth(:,2)(1:plot_range),"r--")
xlabel("r (Å)")
ylabel("R(r)")
title("R overlap for n = 2")
hl = legend(["Rnumerical","Rtheoretical"])
figure

xset("thickness",8)
xgrid(1,1,2)
plot(r1(1:plot_range)*10^10,Rnum(:,3)(1:plot_range),"b")
plot(r1(1:plot_range)*10^10,Rth(:,3)(1:plot_range),"r--")
xlabel("r (Å)")
ylabel("R(r)")
title("R overlap for n = 3")
hl = legend(["Rnumerical","Rtheoretical"])

//-------------------orthonormality check-----------------------------------


//------------------------normalization of u(r)------------------------------
rr = r(2:n-1)
for i = 1:5
    ui = u(:,i)
    N = inttrap(rr,ui^2)
    ui = ui/sqrt(N)
    U(:,i) = ui
end

disp("Checking orthogonality of eigenfunctions.")
disp("Integral evaluated for: ")
disp("Eigenfunctions "+"    Value of Integral")
for i = 1:4
    for j = i+1:5
        a = (inttrap(rr,U(:,i).*U(:,j)))
        disp("   u"+string(i)+" & "+"u"+string(j)+"    :     "+string(a))
    end
end
