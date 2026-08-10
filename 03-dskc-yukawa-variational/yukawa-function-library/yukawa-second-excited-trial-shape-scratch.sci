clc
clear
function y = tr_f2(x,b)
    y = (x^4)*(exp(-b*(x^2)))
endfunction

r_i = -15
r_f = 15
n = 1000
h = (r_f-r_i)/n
r = linspace(r_i,r_f,n)
x = r(2:n-1)
for i = 1: length(x)
    y(i) = tr_f2(x(i),10)
end

plot(x,y)
