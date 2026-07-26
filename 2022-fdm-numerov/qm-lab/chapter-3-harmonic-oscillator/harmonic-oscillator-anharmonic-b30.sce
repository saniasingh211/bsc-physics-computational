clc
clear
m=938.2720813
e=1 //charge on a proton 
k=100 //100 MeV/fm^2
w=sqrt(k/m)
h_=197.326 //MeV/c
h_w=h_*w*1.5
disp("ans: 3/2* h_w in MeV",h_w)//MeV)
disp("E: in MeV")
r_i=0
//r_f=(h_/(m*w))^0.5
r_f=5
n=1000
b=30
funcprot(0)
function v=V(d)      //d=r,a=screening length
   v=(0.5*k*(d^2))+((b*(d^3))/3)
endfunction
r=linspace(r_i,r_f,n) //in fm
h=r(2)-r(1)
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
disp(" first energy eigenvalue")
for i=1:3
    e1=d(i,i)
    e2=d(i+1,i+1)
    E1(i)=e2-e1
    E(i)=e1
end
disp(e1(1))//MeV)*/
//plot
r1=(r(2:999))'
for i=1:2
    u = c(:,i)
    R1 = u./r1
    N = inttrap(r1,u^2) //normalization constant
    R1 = R1/sqrt(N)
    R(:,i)=R1
end
R(:,1) = R(:,1)*-1
xset("thickness",5)
plot2d(r1,R,[16 9],leg="n=1@n=2")
xlabel("r (fm)")
ylabel("R(r)   ")
title("Normalized wavefunction for b=30")


