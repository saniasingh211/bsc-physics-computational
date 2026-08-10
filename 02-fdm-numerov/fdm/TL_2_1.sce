//initial file to calculate matrix H,
//eigenfunctions and corresponding energy eigenvalues.
clc
clear
funcprot(0)
e = 1.60217663*(10^-19)  //charge on electron
ep = 8.8541878128*(10^(-12)) 
K = 1/(4*%pi*ep)
Z = 1  
m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))

function v = V(d)
       v = (-Z*(e^2)*K)*(d^-1)
endfunction
funcprot(0)

//function [c,d,H,rr]=f(r_i,r_f)
    
    r_i = 0
    r_f = 10*(10^(-10))
    n = 1000
    h = (r_f-r_i)/n
    //r = [r_i:h:r_f]
    r = linspace(r_i,r_f,n)
    h = r(2)-r(1) //step size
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
    rr=r'(2:n-1)
    // c  =  eigenfunction matrix
    //d =  eigenvalue matrix
//endfunction


// displaying eigenvalues
 
table_head=["n","E_calc(eV)","E_th(eV)","% error"]

for i=1:5
    
    Ecalc = E(i,i)/e
    Eth = -13.6/(i^2)
    table(i,1) = i
    table(i,2) = Ecalc
    table(i,3) = Eth
    table(i,4) = abs((Ecalc-Eth)/(Eth))*100
    
end

disp("Bound state energies:  ")

mprintf('%4s%15s%10s%9s',table_head)

disp(table)

// normalization

for i = 1:3
    
    ui = u(:,i)
    ri = ui./rr 
    N = sqrt(inttrap(rr,ui^2))
    U(:,i) = ui/N
    R(:,i) = ri/N
    P(:,i) = ui^2
end

//orthonormality check

disp("orthonormality check: ")
disp("Eigenfunctions "+"    Value of Integral")

for i = 1:3
    
    for j = i+1:3
        
        a = (inttrap(rr,U(:,i).*U(:,j)))
        //table(i,1) = "u"+string(i)
        //table(i,2) = "u"+string(j)
        //table(i,3) = string(a)
        disp("   u"+string(i)+" & "+"u"+string(j)+"    :     "+string(a))
        
    end
    
end



//plots

// normalized u(r) vs r

U(:,1)  =  -U(:,1)
xlabel ("r")
ylabel ("u(r)")
title ("normalized u(r) vs r")
plot2d(rr,U,[16 9 5],leg  =  "u1@u2@u3")
figure

//normalized R(r) vs r

xlabel("r")
ylabel("R(r)")
title("normalized R(r) vs r")
plot2d(rr,U,[16 9 5],leg  =  "R1@R2@R3")
figure


// probability density

xlabel("r (Å)")
ylabel("Probability   ")
title("probability density plot (Hydrogen Atom)")
[m,k] = (max(P(:,1)))
rad = rr(k)/(10^-10) //bohr radius in Å
disp("Bohr radius of Hydrogen atom observed at r = "+string(rad)+" Å.")
plot2d(rr*(10^10),P,[16 9 5],leg = "n = 1@n = 2@n = 3")
figure

// comparison plots

//  R theoretical
a = 5.29177210903*(10^(-11))

N = 1/sqrt(%pi)

Rth(:,1) = 2*((Z/a)^1.5)*exp(-Z.*rr/a)
Rth(:,2) = 2*((Z/(2*a))^1.5)*(1-(Z.*rr/(2*a))).*exp((-Z.*rr/(2*a)))
Rth(:,3) = 2*((Z/(3*a))^1.5)*(1-(2*Z.*rr/(3*a))+((2*Z.*(rr^2)/(27*a^2)))).*exp(((-Z.*rr/(3*a))))

for i = 1:3
    
    Rn = R(:,i)
    Rnum(:,i) = Rn
    Rt = Rth(:,i)
    F(i,1) = i
    F(i,2) = inttrap(rr,Rn.*Rt.*(rr^2))
    
end
disp("comparison: R(r) numerical vs theoretical ")
disp("n    Fidelity",F)

plot(rr*10^10,-Rnum(:,1),"b","linewidth",4)
plot(rr*10^10,Rth(:,1),"r--","linewidth",4)
xlabel("r (Å)")
ylabel("R(r)")
title("R overlap for n = 1")
hl = legend(["Rnumerical","Rtheoretical"])
figure

plot(rr*10^10,-Rnum(:,2),"b","linewidth",4)
plot(rr*10^10,Rth(:,2),"r--","linewidth",4)
xlabel("r (Å)")
ylabel("R(r)")
title("R overlap for n = 2")
hl = legend(["Rnumerical","Rtheoretical"])
figure


plot(rr*10^10,-Rnum(:,2),"b","linewidth",4)
plot(rr*10^10,Rth(:,2),"r--","linewidth",4)
xlabel("r (Å)")
ylabel("R(r)")
title("R overlap for n = 3")
hl = legend(["Rnumerical","Rtheoretical"])



