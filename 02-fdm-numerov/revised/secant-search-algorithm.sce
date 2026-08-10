//secant search algorithm
clc
clear
function y=f(x)
    y=(x^2)-4
endfunction
e=0.001
x0=0
x1=6
//finding root in this interval
for i=1:10
    temp=x1
    x1=x1-((f(x1)*(x1-x0))/(f(x1)-f(x0)))
    x0=temp
end
disp("root in interval [0,6]: ",x1)
