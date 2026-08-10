clc
funcprot(0)
e=1.60217663*(10^-19)  //charge on electron
ep=8.8541878128*(10^(-12)) 
E=1/(4*%pi*ep)
Z=1  
k=-Z*(e^2)*E
a=input("enter screening potential a (in Å): ")
a=a*10^-10
function v=V(d)      //d=r,a=screening length
   v=(k)*(d^-1)*exp(-d/a)
endfunction
m=9.1093837*(10^(-31))
h_=(6.62607015/(2*%pi))*(10^-(34))
r_i=0
r_f=50*10^-10
n=1000
h=(r_f-r_i)/n
//r=linspace(r_i,h,n)
r=[r_i:h:r_f]
n1=100
rr=r(2:n1)
for i=1:n1-1
    v(i)=V(rr(i))
end
v=v/e //eV
xset("thickness",5)
plot(rr',v)
xlabel("r")
ylabel("V(r)  (eV)")
title("screening potential vs r")
