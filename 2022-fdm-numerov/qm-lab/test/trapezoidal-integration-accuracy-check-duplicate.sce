clc
h=0.000001
t=[1:h:10]
y=sin(t)
disp(inttrap(t,y))
disp(sum(y)*h)
