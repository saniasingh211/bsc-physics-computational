clc
exec("/Users/saniasingh/Desktop/qm lab/chapter 1/matrix_new.sci" ,[-1]) 
/*executing initial matrix file to calculate 
eigenvector matrix "c" and eigenvalue matrix "d"
mode=-1 executes file without printing everything */

//------------------------normalization of R(r)------------------------------
r1=(r(2:999))'
for i=1:3
    u=c(:,i)
    
    N=inttrap(r1,u^2)
    R1=u./r1 //normalization constant
    R1=R1/sqrt(N)
    R(:,i)=R1
end

//---------------------plotting R(r) vs r---------------------------------------

n1=998
  // DECIDING RANGE TO PLOT
//r_min=r(2)
//r_max=r(n1+1)
rr=(r(2:n1+1))' 
for i=1:3  
    col=(R(:,i)(1:n1)).*rr
    P(:,i)=(col)^2
end
xset("thickness",5)

plot2d(rr*(10^10),P,[16 9 5])
hl=legend(['n=1';'n=2';'n=3'],[16,9,5], opt=1)
xlabel("r (Å)")
ylabel("Probability   ")
title("probability density plot (Hydrogen Atom)")
[m,k]=(max(P(:,1)))
rad=rr(k)/(10^-10) //bohr radius in Å
disp("Bohr radius of Hydrogen atom observed at r= "+string(rad)+" Å.")














