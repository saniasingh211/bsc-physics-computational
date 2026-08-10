clc
clear
funcprot(0)
r_0 = 0.742
a = 1.44
e = 1.60217663D-19
D = 4.75  
function v = V1(d)
    
    r_prime = (d-r_0)/(r_0)
    v = D*((1-exp(-a*r_prime))^2)
    
endfunction


function v = V2(r)
    
    r_prime = (r-r_0)/(r_0)
    v = D*((exp(-2*a*r_prime))-2*(exp(-a*r_prime)))
    
endfunction

hbar = (6.62607015/(2*%pi))*(1D-34) //eV/c
m = 470 //eV/c^2
r_i = 0
r_f = 20D-10
n = 1000
r = linspace(r_i,r_f,n)
h = r(2)-r(1)
p = n-2
H = zeros(p,p)
C_1 = -(hbar^2)/((2*m)*(h^2))

H = zeros(p,p)
H(1,1) = (-2*C_1)+V1(r(2))
H(1,2) = C_1

for i = 2:p-1
    
    
    H(i,i-1) = C_1
    H(i,i) = (-2*C_1)+V1(r(i+1))
    H(i,i+1) = C_1
    
end

H(p,p-1) = C_1
H(p,p) = (-2*C_1)+V1(r(p+1))
[u,E] = spec(H)
disp("ground state energy for H2 molecule: ",E(1,1))

//plotting wavefunction
//normalization
rr=(r(2:999))'
for i=1:1
    ui=u(:,i)
    
    N=inttrap(rr,ui^2)
    //R1=ui./rr //normalization rronstant
    ui=ui/sqrt(N)
    U(:,i)=ui
end

plot2d(rr,U,[16 9 5],leg="n=1@n=2@n=3")
