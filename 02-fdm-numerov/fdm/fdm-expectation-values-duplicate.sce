//initial file to calculate matrix H,
//eigenfunctions and cornewesponding energy eigenvalues,.
clc
clear
funcprot(0)
e = 1.60217663*(10^-19)  //charge on electron
ep = 8.8541878128*(10^(-12)) 
E = 1/(4*%pi*ep)
Z = 1  
k = -Z*(e^2)*E
function v = V(d)
   v = (k)*(d^-1)
endfunction
m = 9.1093837*(10^(-31))
hbar = (6.62607015/(2*%pi))*(10^-(34))
r_i = 0
r_f = 10*(10^(-10))
n = 1000

//r = [r_i:h:r_f]
r = linspace(r_i,r_f,n)
h = r(2)-r(1) //step size
C_1 = -(hbar^2)/(2*m*(h^2))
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
rnew=r'(2:n-1)
Vnew=V(rnew)
// u  =  eigenfunction matrix
//E =  eigenvalue matrix

// normalization
num_BS = 3
for i = 1:num_BS
    
    ui = u(:,i)
    ri = ui./rnew 
    N = sqrt(inttrap(rnew,ui^2))
    WF(:,i) = ui/N
end
//the midpoint grids

for i=1:n-3
    rmid(i)=(rnew(i+1)+rnew(i))/2
end

for i=1:n-4
    rmid2(i)=(rmid(i+1)+rmid(i))/2
end

for i=1:n-3
    for j= 1:num_BS
    diffWF(i,j) = (WF(i+1,j)-WF(i,j))./h
    midWF(i,j) = (WF(i+1,j)+WF(i,j))/2
    end
end

for i=1:n-4
    for j = 1:num_BS
        diff2WF(i,j) = (diffWF(i+1,j)-diffWF(i,j))./h
        mid2WF(i,j) = (midWF(i+1,j)+midWF(i,j))/2
    end
end

//WF = normalized wavefunction matrix

//Potential Energy Expectation values,

for i = 1:num_BS
    exp_V(i) = inttrap(rnew,Vnew.*WF(:,i).*WF(:,i))/e //in eV
end

//-Expectation values, <r> and <r^2> 
disp("Result: ")
disp("Expectation values, <r> and <r^2>: ")
table_1_head = ["n","<r> (10^-10)","<r^2>(10^-19)"]
for i=1:num_BS
    
    exp_r(i) = inttrap(rnew,((WF(:,i))^2).*rnew)
    exp_r2(i)=inttrap(rnew,(WF(:,i).*rnew)^2)
    table_1(i,1) = i
    table_1(i,2) = (exp_r(i))*(10^10)
    table_1(i,3) = exp_r2(i)*(10^19)
    
end
mprintf('%4s%15s%15s',table_1_head)
disp(table_1)


//------------------------------------------------

//Variance and standard deviation in r

disp("Variance and standard deviation in r: ")
table_2_head = ["n","var(10^-21)","SD(10^-11)"]
for i=1:num_BS
    
    var_r(i) = exp_r2(i)-(exp_r(i)^2)
    sd_r(i) = sqrt(var_r(i))
    table_2(i,1) = i
    table_2(i,2) = (var_r(i))*(10^21)
    table_2(i,3) = sd_r(i)*(10^11)
    
end

mprintf('%4s%14s%12s',table_2_head)
disp(table_2)

//---------------------------------------------------------

//Expectation values, <p> and <p^2>

disp("Expectation values, <p> and <p^2> : ")
table_3_head = ["n","<p>(10^-27)","<p^2>(10^-48)"]

for i=1:num_BS
    
    exp_p(i) = inttrap(rmid,(midWF(:,i).*diffWF(:,i)))*(-hbar)
    exp_p2(i) = inttrap(rmid2,(mid2WF(:,i).*diff2WF(:,i)))*(-(hbar^2))
    table_3(i,1) = i
    table_3(i,2) = (exp_p(i))*(1D+27)
    table_3(i,3) = exp_p2(i)*(1D+48)
    
end
mprintf('%4s%15s%15s',table_3_head)
disp(table_3)


//-------------------------------------------------------------


//Variance and standard deviation in p

disp("Variance and standard deviation in p: ")
table_4_head = ["n","var(10^-48)","SD(10^-24)"]
for i=1:num_BS
    
    var_p(i) = exp_p2(i)-((exp_p(i))^2)
    sd_p(i) = sqrt(var_p(i))
    table_4(i,1) = i
    table_4(i,2) = (var_p(i))*(1D+48)
    table_4(i,3) = (sd_p(i))*(1D+24)
    
end

mprintf('%4s%14s%12s',table_4_head)
disp(table_4)

//----------------------------------------------------------
//Uncertainity Product σ(r)*σ(p) in units of hbar/2

disp("Uncertainity Product σ(r)*σ(p) in units of hbar/2 : ")
table_5_head = ["n","uncert_prod"]

for i=1:num_BS
    
    up(i) = (sd_r(i))*(sd_p(i))
    table_5(i,1) = i
    table_5(i,2) = (up(i))/(hbar/2)
    
end

mprintf('%4s%15s',table_5_head)
disp(table_5)

//---------------------------------------------------------
// Checking if <KE>+<PE>=<E>


disp("Checking if <KE>+<PE>=<E> : (all values, in eV)")

table_6_head = ["n","<E>","<KE>","<PE>","<KE> + <PE> "]

for i=1:num_BS
    
    exp_KE(i) = ((exp_p2(i))/(2*m))/e
    table_6(i,1) = i
    table_6(i,2) = E(i,i)/e
    table_6(i,3) = exp_KE(i)
    table_6(i,4) = exp_V(i)
    table_6(i,5) = exp_KE(i)+exp_V(i)
    
end

mprintf('%4s%10s%12s%12s%17s',table_6_head)

disp(table_6)

