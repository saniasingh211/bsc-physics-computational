/*exec("/Users/saniasingh/Desktop/Project/FDM/DSKC/14june_2sce.sce",-1)

function y = tr_f2(x,b) //trial function
    y = x*exp(-b*(x^2))
endfunction

b_values2 = linspace(0.7,0.9,20)

for i = 1:length(b_values2)
    b = b_values2(i)
    for j = 1:length(x)
        u2(j) = tr_f2(x(j),b)
    end
    A2 = inttrap(x,u2.*u2)
    psi2 = (u)/sqrt(A)
    exp_H = inttrap(x, psi2.*(H*psi2))
    HH2(i) = exp_H
    
end
*/
clc
clear

