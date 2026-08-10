//sobolev inequality
clc
clear
e = 1.60217663*(10^-19)
ep = 8.8541878128*(10^(-12)) 
m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))
Z = 1
E = 1/(4*%pi*ep)
k=-Z*(e^2)*E
r_i = 0
r_f = 50*10^-10
n = 1000
h = (r_f-r_i)/n
r = [r_i:h:r_f]
C_1 = -(h_^2)/(2*m*(h^2))
p = n-2 
C = (2*(m)*(e^2))/((h_^2)*4*%pi*ep)
upper_bound = 1.65/C
A = linspace(0,upper_bound,7) //values of screening length
ind=1

for j = 2:length(A)
    
    a = A(j) 
    
    function v = V(d)      //d = r,a = screening length
       v = (k)*(d^-1)*exp(-d/a)
    endfunction
   
    H = zeros(p,p)
    H(1,1) = (-2*C_1)+V(r(2))
    H(1,2) = C_1
    for i = 2:p-1
        H(i,i-1) = C_1
        H(i,i) = (-2*C_1)+V(r(i+1))
        H(i,i+1) = C_1
    end
    H(p,p-1) = C_1
    H(p,p) = (-2*C_1)+V(r(p+1))
    [c,d] = spec(H)
    // c  =  eigenfunction matrix
    //d =  eigenvalue matrix
//---------------displaying  
    //---------------displaying eigenvalues---------------------------
    
    count = 0 //set count = 0
    for k = 1:10
        egvl = d(k,k)/e
        if egvl<0
            count = count+1
        end
    
    end
    table(ind,1) = (a*10^10)
    table(ind,2) = C*a
    table(ind,3) = count
    ind=ind+1
    //disp(" "+string(a*10^10)+"         " +string(count))

end
table_head= ("α (Å)"+"        Cα   "+"  no. of bound states ")
disp(table_head)
disp(table)


