clc
clear
funcprot(0)
b = 30
function v = V(d)      //d = r
   v = (0.5*k*(d^2))+((b*(d^3))/3)
endfunction
//26 july 2022
clc
funcprot(0)
m = 938.2720813
e = 1 //charge on a proton 
k = 100 //100 MeV/fm^2
w = sqrt(k/m)
hbar = 197.326 //MeV/c
hbarw = hbar*w*1.5

x_i = 0
x_f = 2.5
n = 500
h = (x_f-x_i)/n
x = [x_i:h:x_f]
y = (V(x))
for i = 1:n+1
    g(i) = 96.629821
end            //ground state energy
xset("thickness",5)
x = x'
y = y'
//sign change method to get intersection
dif = sign(y-g)
[s,k] = max(dif)
k = k(1)
xgrid(1, 1, 1)
plot2d(x,[g y],[14 9])//,leg = "Ground state energy = 96.6 MeV@V(r)")
hl=legend(['Ground state energy = 96.6 MeV';'V(r)'],[14,9], opt=2)

xlabel("r (fm)","fontsize",3)
ylabel("V (MeV)","fontsize",3)
plot(x(k),y(k),"o")

disp(" classical turning point for b = "+string(b)+" is at r  =  "+string(x(k))+" fm")
ans = sqrt(3*hbar/(m*w))
disp("actual value of classical turning point (fm) : ",ans)
