clc
clear
funcprot(0)
e = 1.60217663*(10^-19)                   //charge on electron
ep = 8.8541878128*(10^(-12)) 
E = 1/(4*%pi*ep)
Z = 1  
k = -Z*(e^2)*E
m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))
r_i = 0
r_f = 50*10^-10
n = 1000
r = linspace(r_i,r_f,n)
h = r(2)-r(1)
C_1 = -(h_^2)/(2*m*(h^2))
A = linspace(50,500,20)
//x = [0:10:max(A)]
A = A*10^-10
for j = 1:length(A)
    a = A(j)
    function v = V(d)                         //d = r,a = screening length
       v = (k)*(d^-1)*exp(-d/a)
    endfunction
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
    [c,d] = spec(H)                           // c  =  eigenfunction matrix
                                               //d =  eigenvalue matrix
    egvl = d(1,1)/e
    energy(j) = egvl
    //disp(energy)
end
A = A*10^10
xset("thickness",4)
GS = repmat(-13.6,1,length(A))
plot(A,GS,'b'),
plot(A,energy,'+m')
hl=legend(['GS energy = -13.6 eV'],['En(α)'])
plot(50,-13.7,"o")
xlabel("screening length α (in Å) ","fontsize",4)
ylabel("Energy (eV) ","fontsize",4)
title("Ground state energy as a function of α ","fontsize",4)


