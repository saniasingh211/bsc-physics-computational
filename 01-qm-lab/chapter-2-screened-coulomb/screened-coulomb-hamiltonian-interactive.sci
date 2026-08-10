//sobolev inequality
clc
exec("/Users/saniasingh/Desktop/qm lab/chapter 2/constants.sci" ,[-1])
C=(2*(m)*(e^2))/((h_^2)*4*%pi*ep)
upper_bound=1.65/C
//upper_bound=50*10^-10
A=linspace(1.81*10^-10,0.3*10^-10,30)
disp("a (Å)"+"           no. of bound states ")
for j=1:length(A)
    a=A(j)
    e=1.60217663*(10^-19)  //charge on electron
    ep=8.8541878128*(10^(-12)) 
    E=1/(4*%pi*ep)
    Z=1  
    k=-Z*(e^2)*E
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
//---------------displaying  
    //---------------displaying eigenvalues---------------------------
    
    count=0 //set count=0
    for k=1:10
        egvl=d(k,k)/e
        if egvl<0
            count=count+1
        end
    
    end
    disp(" "+string(a*10^10)+"         " +string(count))

end


