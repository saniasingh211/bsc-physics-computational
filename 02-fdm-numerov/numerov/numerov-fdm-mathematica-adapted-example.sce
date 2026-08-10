//Potential,desired max energy
clc
clear
em = 20; 
function v=V(s) 
    v=abs(s)
endfunction
//determine grid
//st=FindRoot[V[s]==em,{s,em}]\
st = 20;
ds = 1/sqrt(2*em);
//n=Round[2 (st/ds+4 \[Pi])];*)
n = 10
for i = 1:n
    s(i) = -(ds*(n+1)/2)+(ds*i)
end
//Numerov approximation to KE matrix*)
/*one[n_, d_] := DiagonalMatrix[1 + 0 Range[n - Abs[d]], d];
B = (one[n, -1] + 10 one[n, 0] + one[n, 1])/12.;
A = (one[n, -1] - 2 one[n, 0] + one[n, 1])/ds^2;
KE = -Inverse[B] . A/2;
K = -A/2;*/

A= (-2*eye(n,n) + diag(ones(n-1,1),1) + diag(ones(n-1,1),-1))/(ds^2)
B = (10*eye(n,n) + diag(ones(n-1,1),1) + diag(ones(n-1,1),-1))/12
//Hamiltonian
KE = -inv(B)*A/2
K = -A/2
H = KE + diag(V(s));
HH = K + diag(V(s));

//Energies,wavefunctions*)
[u1, e1] = spec(HH);
[u2, e2] = spec(H);
for i = 1:n
    efdm(i)=e1(i,i)
    enum(i)=e2(i,i)
end
disp(efdm)
/*
HHH=H
for i = 1:n
    for j=1:n
        if abs(H(i,j))<0.1
            HHH(i,j)=0
        end
    end
end
disp(HHH)
