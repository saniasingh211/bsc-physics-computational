exec("/Users/saniasingh/Desktop/Project/DSKC/SHO matrix.sce",-1)
// c  =  eigenfunction matrix
//d =  eigenvalue matrix
//disp(d(1,1)/e)
disp("GS theoretical: "+string(0.5*w*h_/e)+" MeV")
//so, this is right

B = linspace(0.03,0.05,50)
function y = tr_f2(x,b)
    y = (exp(-b*(x^2)))
endfunction
 
/*b = 0.05
for i =1:length(x)
    f(i) = tr_f2(x(i),b)
end
plot(x,f)
A = inttrap(x,f.*f)
psi = (f)/sqrt(A)
exp_H = inttrap(x, psi.*(H*psi))
HH2(i) = exp_H
disp(exp_H)*/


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
disp("GS calculated: "+string(a)+" MeV")
disp("<H> is min at b = "+string(B(b)))
//"<H> is min at b = 0.0422449"










