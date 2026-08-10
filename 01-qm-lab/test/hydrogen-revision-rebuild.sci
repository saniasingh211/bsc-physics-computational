//lab exam prep
m = 9.1D-31
e = 1.6D-19
hbar = 1.054D-34
ri = 1D-15
rf = 1D-9
n = 1000
k = 9D+9
function v= V(r)
    v = -(e^2)*(k)*(r^-1)
endfunction
r = linspace(ri,rf,n)
h = r(2)-r(1)
C1 = -(hbar^2)/(2*m*(h^2))
p = n-2
A = zeros(p,p)
x = r(2:n-1)
P = diag(V(x))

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
A = A*C1 //KE matrix
H = A + P //KE + PE
[u,E] = spec(H)
for i = 1:3
    disp(E(i,i)/e)
end
