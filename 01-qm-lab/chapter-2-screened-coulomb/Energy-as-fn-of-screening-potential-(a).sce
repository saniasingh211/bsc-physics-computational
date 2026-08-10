clc
funcprot(0)
A=[3,5]//[0:0.5:10]*10^-10
for j=1:length(A)
    e=1.60217663*(10^-19)  //charge on electron
    ep=8.8541878128*(10^(-12)) 
    E=1/(4*%pi*ep)
    Z=1  
    k=-Z*(e^2)*E
    a=A(j)*10^-10
    function v=V(d)      //d=r,a=screening length
       v=(k)*(d^-1)*exp(-d/a)
    endfunction
    m=9.1093837*(10^(-31))
    h_=(6.62607015/(2*%pi))*(10^-(34))
    r_i=0
    r_f=50*10^-10
    n=1000
    h=(r_f-r_i)/n
    //r=linspace(r_i,h,n)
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
    // c = eigenfunction matrix
    //d= eigenvalue matrix
    E(j)=d(1,1)/e
end
xset("thickness",5)
plot(A*10^10,E)

xlabel("screening length (a) Å")
ylabel("Energy (eV) ")
title("Ground state energy as a function of screening length")

