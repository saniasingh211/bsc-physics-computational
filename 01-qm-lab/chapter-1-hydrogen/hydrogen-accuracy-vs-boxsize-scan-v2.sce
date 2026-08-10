////VARIATION WITH range
clc
funcprot(0)
e=1.60217663*(10^-19) //charge on electron
ep=8.8541878128*(10^(-12)) 
E=1/(4*%pi*ep) 
k=-(e^2)*E
function v=V(d)
   v=(k)*(d^-1)
endfunction
m=9.1093837*(10^(-31))
h_=(6.62607015/(2*%pi))*(10^-(34))
for mltp=10:10:100
    disp("range (x10^10 m)",mltp)

    r_i=0
    r_f=mltp*(10^(-10))
    n=2000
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
    disp("mean accuracy: ")
    for j=1:5
        egvl=d(j,j)/e
        acvl=-13.6/(j^2)
        err(1,j)=abs(egvl-acvl)*100
    end
    disp(100-err)
end


