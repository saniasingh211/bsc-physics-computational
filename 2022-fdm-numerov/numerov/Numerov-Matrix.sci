//initial file to calculate matrix H,
//eigenfunctions and corresponding energy eigenvalues.

clc
clear
funcprot(0)
e = 1.60217663*(10^-19)  //charge on electron
ep = 8.8541878128*(10^(-12)) 
Z = 1  
k = -Z*(e^2)*(1/(4*%pi*ep))

function v_ = v(d)
   v_ = (k)*(d^-1)
endfunction

m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))
r_i = 1D-15
r_f = 10*(10^(-10))
n = 1000

r = linspace(r_i,r_f,n)
h = r(2)-r(1) //step size
C1 = -(h_^2)/(2*m)
p = n-2
x = r(2:n-1)'
V = diag(v(x))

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

//---------------------------------------------

KE = (C1*inv(B)*A)
H = KE + V          //hamiltonian (numerov)
[u,E] = spec(H)
 
HH = (C1*A) + V     //hamiltonian (FDM)
[u1,E1]=spec(HH)


disp("The first five energy eigenvalues obtained in (eV) using numerov method:")

for i = 1:5
    
    disp(E(i)/e)

end

//extracting all diagonal entries from eigenvalue matrix

for i = 1:n-2

    E_diag(i) = E(i,i)/e

end 
    
[min_el,ind] = min(E_diag)
disp("before sorting, minimum eigenvalue= "+string(min_el)+ " found at index: "+string(ind))

Enum = gsort(E_diag,'g','i')   //sorting eigenvalues in ascending order)


disp("The first five energy eigenvalues after sorting:")

for i = 1:5
    
    disp(Enum(i))
    
end








