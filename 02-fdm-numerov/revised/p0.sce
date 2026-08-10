//calculating p0
clc
clear
e=1.60217663*(10^-19)  //charge on electron
ep=8.8541878128*(10^(-12)) 
E=-1*13.6*e //in eV, energy guess
m=9.1093837*(10^(-31))
h_=(6.62607015/(2*%pi))*(10^-(34))
k = sqrt(-(2*m*E)/(h_^2))
p0=(m*(e^2))/(2*%pi*ep*(h_^2)*k)
disp("p0",p0)
disp("k",k)


