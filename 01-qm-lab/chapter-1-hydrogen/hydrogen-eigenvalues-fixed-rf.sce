//BACKUP
clc
funcprot(0)
e=1.60217663*(10^-19) //charge on electron
E=9*(10^(9)) 
k=-(e^2)*E
function v=V(d)
   v=(k)*(d^-1)
endfunction
m=9.1093837*(10^(-31))
h_=(6.62607015/(2*%pi))*(10^-(34))
r_i=0
r_f=20*(10^(-10))
n=1000
h=(r_f-r_i)/n
r=[r_i:h:r_f]
C_1=-(h_^2)/(2*m*(h^2))
p=n-2
H=zeros(p,p)
H(1,1)=(-2*C_1)+V(r(2))
H(1,2)=C_1
for i=2:p-1
    H(i,i-1)=C_1
    H(i,i)=(-2*C_1)+V(r(i+1))
    H(i,i+1)=C_1
end
H(p,p-1)=C_1
H(p,p)=(-2*C_1)+V(r(p+1))
[c,d]=spec(H)
disp("The first 5 eigenvalues are: ")
for j=1:5
    disp(d(j,j)/e)
    
end



