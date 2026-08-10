exec("/Users/saniasingh/Desktop/Project/DSKC/SHO matrix.sce",-1)

B = linspace(1,2,100)
function y = tr_f2(x,b)
    y = x/((x^2)+(b^2))
endfunction

/*b = 0.09
for i =1:length(x)
    f(i) = tr_f2(x(i),b)
end
//plot(x,f)
A = inttrap(x,f.*f)
psi = (f)/sqrt(A)
exp_H = inttrap(x, psi.*(H*psi))
HH2(i) = exp_H
disp(exp_H)
*/

for i = 1:length(B)
    b = B(i)
    for j = 1:length(x)
        u(j) = tr_f2(x(j),b)
    end
    A = inttrap(x,u.*u)
    psi = (u)/sqrt(A)
    exp_H = inttrap(x, psi.*(H*psi))
    HH2(i) = exp_H
    M2(:,i) = psi
    
end
[a,b]= min(HH2)
disp("ES 1 calculated: "+string(a)+" MeV")
disp("<H> is min at b = "+string(B(b)))
plot(x,psi)

plot(B,HH2,"linewidth",4)
xlabel("b")
ylabel("<H>")





