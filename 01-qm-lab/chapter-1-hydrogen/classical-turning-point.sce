//26 july 2022
clc
funcprot(0)
e = 1.6*(10^-19)          //charge on electron
E = 9*(10^9) 
k = -(e^2)*E
function v = f(r)
   v = (k)*(r^-1)
endfunction
x_i = 1D-12
x_f = 30*(10^-10)
n = 1000
h = (x_f-x_i)/n
x = [x_i:h:x_f]
y = (f(x))/e
for i = 1:n+1
    g(i) = -13.6
end            //ground state energy
xset("thickness",5)
x = x'*10^10
y = y'
//sign change method to get intersection
dif = sign(y-g)
[m,k] = max(dif)
k = k(1)
xgrid(1,1,1)
plot2d(x,[g y],[14 9])
hl=legend(['E= -13.6 eV';'V(r)'],[16,9,5], opt=4)
xlabel("r (Å)")
ylabel("V (eV)")
plot(x(k),y(k),"o")
disp(" classical turning point is at r  =  "+string(x(k))+" Å")

