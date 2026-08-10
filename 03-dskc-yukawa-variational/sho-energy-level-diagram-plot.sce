clc
clear
n = 1000
x = linspace(1,2,n)
//coulomb
y1 = -10.099113*ones(1,100)
y2 = -10.098234*ones(1,100)
x_gs = x(1:100)

y3 = -0.815184*ones(1,100)
y4 = -0.5264566*ones(1,100)
x_es = (201:300)

plot(x_gs,y1,"r")
plot(x_es,y2,"b")



