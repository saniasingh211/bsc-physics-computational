clc
exec("/Users/saniasingh/Desktop/qm lab/chapter 2/matrix.sci" ,[-1]) 
/*executing initial matrix file to calculate 
eigenvector matrix "c" and eigenvalue matrix "d"
mode = -1 executes file without printing everything */


//-------------normalization of R(r)-------------

r1 = (r(2:999))'

for i = 1:2
    
    u = c(:,i)
    R1 = u./r1
    N = inttrap(r1,u^2)         //normalization constant
    R1 = R1/sqrt(N)
    R(:,i) = R1
    
end
//-------------plotting normalized R(r)-------------
xset("thickness",5)
plot2d(r1*(10^10),R,[16 11],leg = "n = 1@n = 2")
xlabel("r (Å)","fontsize",4)
ylabel("R(r)   ","fontsize",4)
title("Normalized R(r) vs r for α =  "+string(a*10^10)+" Å","fontsize",4)
