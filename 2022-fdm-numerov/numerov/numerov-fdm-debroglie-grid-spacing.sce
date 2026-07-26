clc
clear
funcprot(0)
e = 1.60217663*(1D-19)     
ep = 8.8541878128*(1D-12) 
Z = 1  
k = -Z*(e^2)*(1/(4*%pi*ep))
m = 9.1093837*(1D-31)
hbar = ((6.62607015/(2*%pi)))*(1D-34)

function v_ = v(d) 
         
   v_ = ((k)*(d^-1))
   
endfunction

Em = 13.6*e               //maximum energy Em.

l = (hbar*2*%pi)/sqrt(2*m*Em)      //minimum local de Broglie wavelength λ

h = (l/(2*%pi))    //grid spacing = λ/2π
//h = 2.002D-12

xt = 1.057D-10         //classical turning point (n=1, E=-13.6 eV)

n = 25

//n=1000
r_i = 0
for i = 1:n
    r(i) = r_i+(i*h)
end

/*n = 1000
r_i = 2.002D-12
r_f = 20D-10
r = linspace(r_i,r_f,n)
h=r(2)-r(1)*/

I_ = zeros(n,n)
I_0 = eye(n,n)
I_1 = zeros(n,n)

for i = 2:n
    I_(i,i-1) = 1
end

for i = 1:n-1
    
    I_1(i,i+1) = 1
    
end 

//disp("I_-1",I_)
//disp("I_0",I_0)
//disp("I_1",I_1)

A = (I_-(2*I_0)+I_1)/(h^2)
//disp("A",A)

B = (I_+(10*I_0)+I_1)/12
//disp("B",B)

V = diag(v(r))

//disp("V",V)
HH = (((-(hbar^2))/(2*m))*(inv(B))*A)+V //Numerov
H = (((-(hbar^2))/(2*m))*A)+V //usual FDM
[u,E] = spec(H)
[u2,E2] = spec(HH)

disp("result: the first 3 energy eigenvalues obtained (usual FDM)")
for j = 1:3
    disp(E(j,j)/e)
end

disp("result: the first 3 energy eigenvalues obtained (Numerov)")
for j = 1:3
    disp(E2(j,j)/e)
end



