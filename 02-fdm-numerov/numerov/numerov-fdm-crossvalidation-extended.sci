//initial file to calculate matrix H,
//eigenfunctions and corresponding energy eigenvalues.

clc
clear
funcprot(0)
e = 1.60217663*(10^-19)         //charge on electron
ep = 8.8541878128*(10^(-12))    //epsilon_0
Z = 1                           //charge
k = -Z*(e^2)*(1/(4*%pi*ep))

function v_ = v(d)              //coulomb potential
   v_ = (k)*(d^-1)
endfunction

m = 9.1093837*(10^(-31))            //mass of electron
h_ = (6.62607015/(2*%pi))*(10^-(34)) //hbar
r_i = 1D-15
r_f = 5*(10^(-10))
n = 1000

r = linspace(r_i,r_f,n)
h = r(2)-r(1) //step size
C1 = -(h_^2)/(2*m)
p = n-2
x = r(2:n-1)'
V = diag(v(x))  //PE matrix

//---constucting matrix A------
A = zeros(p,p)
A(1,1) = -2
A(1,2) = 1
for i = 2:p-1
    A(i,i-1) = 1
    A(i,i) = -2
    A(i,i+1)= 1
end
A(p,p-1) = 1
A(p,p) = -2
A = A/(h^2)

//---constructing matrix B--------------

B = zeros(p,p)
B(1,1) = 10
B(1,2) = 1
for i = 2:p-1
    B(i,i-1) = 1
    B(i,i) = 10
    B(i,i+1)= 1
end
B(p,p-1) = 1
B(p,p) = 10
B = B/12

//----------------------------------------

KE = (C1*inv(B)*A)
H = KE + V          //hamiltonian (numerov)
[u,E1] = spec(H)
 
HH = (C1*A) + V     //hamiltonian (FDM)
[u1,E2]=spec(HH)

// now extracting all diagonal entries from eigenvalue matrices

for i = 1:n-2
    E_diag(i) = E1(i,i)/e //numerov
    E_fdm(i) = E2(i,i)/e //FDM
    
end 

//----------------------------------------------------------------

disp("Using FDM: The first 5 energy eigenvalues obtained in (eV):")
for i = 1:5
    
    disp(E_fdm(i))
    
end


disp("BEFORE sorting: ")   
disp("Using Numerov: first 5 energy eigenvalues obtained in (eV):")
for i = 1:5
    
    disp(E_diag(i))
    
end


[min_el,ind] = min(E_diag)
disp("minimum element = "+string(min_el)+" found at index: "+string(ind))

//sorting eigenvalues in ascending order 

E_num = gsort(E_diag,'g','i')   

disp("AFTER sorting: ")
disp("Using Numerov: first 5 energy eigenvalues obtained in (eV):")

for i = 1:5
    
    disp(E_num(i))
    
end



/*------ theoretical wavefunction overlap---------------
u(:,ind)=-u(:,ind)
a = 5.29177210903*(10^(-11))

N = inttrap(x,u(:,ind)^2)

R_num_1 = (u(:,ind)./x)/sqrt(N)

Rth_1 = 2*((Z/a)^1.5)*exp(-Z.*x/a)

//-----Graphs--------------------------

xx = x*1D+10

subplot(221)
xset("thickness",5)
plot(xx,u(:,ind),"b") //numerov

plot(xx,u1(:,1),"r--") //FDM
hl = legend(['numerov'],['FDM'])
xlabel("r (in A)")
ylabel("u(r)")
title("u(r) vs r for ground state-comparison")


subplot(222)
xset("thickness",5)
plot2d([2:1:n-1],[Enum,Efdm,E_diag],[16 9 5])
xlabel("n")
ylabel("E(eV)")
hl=legend(['numerov(sorted)'],['FDM'],['numerov(unsorted)'])
title("E vs n")


subplot(223)
xset("thickness",5)
plot(xx,Rth_1,"m")
plot(xx,R_num_1,"b--")
title("Overlap with theoretical wavefunction (ground state)")
xlabel("r (in A)")
ylabel("R(r)")
hl = legend(['Rtheoretical'],['Rnumerical'])







