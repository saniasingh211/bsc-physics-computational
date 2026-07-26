clc
clear
funcprot(0)
r_i = 0
r_f = 20*10^-10
n = 799
r = linspace(r_i,r_f,n)
x = r(2:n-1)*1d+10

function y = f1(s,b)
    y = exp(-b*(s^2))
endfunction

function y = nrm(x,u)
    c = inttrap(x,u^2)
    y = u/sqrt(c)
endfunction
B = linspace(1d-6,1,10)
for i = 1:length(B)
    b = B(i)
    subplot(5,5,i)
    y = nrm(x,x.*f1(x,b))
    plot(x,y)
    hl = legend(string(b))
end

