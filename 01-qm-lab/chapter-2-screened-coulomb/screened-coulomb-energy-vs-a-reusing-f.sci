clear
clc
exec("/Users/saniasingh/Desktop/qm lab/chapter 2/f.sci",-1)
funcprot(0)
A=linspace(50,500,20)

for j=1:length(A)
    a=A(j)
    [c,d,H]=f(a)                             //d= eigenvalue matrix
    egvl=d(1,1)/e
    energy(j)=egvl
    //disp(energy)
end
xset("thickness",4)
GS=repmat(-13.6,1,length(A))
plot(A,GS,'b',A,energy,'m+')
hl=legend("-13.6 eV","Energy")
xlabel("screening length (Å)")
ylabel("Energy (eV) ")
title("Ground state energy as a function of screening length")
plot(50,-13.7,"o")



