//26 july 2022
clc
clear
funcprot(0)
e = 1.60217663*(10^-19)  //charge on electron
ep = 8.8541878128*(10^(-12)) //epsilon_0
E = 1/(4*%pi*ep)
Z = 1  
k = -Z*(e^2)*E
function v = V(d)
   v = (k)*(d^-1)
endfunction
m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))
r_i = 2D-11
r_f = 10D-10
n = 1000
r = linspace(r_i,r_f,n)
xset("thickness",7)
xgrid(1,1,1)
plot2d(r*1D+10,V(r)/e,[16])
xlabel("r(A)","fontsize",4)
ylabel("V(r) (eV)","fontsize",4)

