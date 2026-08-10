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
r_f=(10^(-10))
n=1000
h=(r_f-r_i)/n

C_1=-(h_^2)/(2*m*(h^2))
p=n-2
H=zeros(p,p)
mltp=[10:10:100]
for l=1:3
    r_f=r_f*mltp(l)
    r=[r_i:h:r_f]
    disp("rf:,",r_f)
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
    disp("the first 4 eigenvalues are: ")
    for j=1:4
        
        disp(d(j,j)/e)
    //err=[]
    //for j=1:5
    //    eigenvalue=d(j,j)/e
    //    a=-13.6/(j^2)
    //    err=abs((eigenvalue-a)/a)*100
    //    err=100-err
    //    disp("accuracy(%)): ",err)

    //end
    end
    
end

//optimization

