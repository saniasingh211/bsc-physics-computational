clc
clear
funcprot(0)
r_0 = 0.742
a = 1.44/r_0 //1.44=alpha*r0
D = 4.75
m = 470*(10^6)
h_ = 197*(10^6)*(10^-5) 


function v = V1(r)
    
    r_prime = (r-r_0)/(r_0)
    v = D*((1-exp(-a*r_prime))^2)
endfunction


function v = V2(r)
    
    r_prime = (r-r_0)/(r_0)
    v = D*((exp(-2*a*r_prime))-2*(exp(-a*r_prime)))
    
endfunction

function e1=E_th(n)
    nn=n+0.5
    we = (a)*sqrt(2*D/m)
    //disp(we)
    //we=2990*1D-7
    B = h_*we/(4*D)
    e1 = h_*we*(nn-B*(nn^2))
    
endfunction
 //
r_i = 0
r_f = 5
n = 1000

//r = [r_i:h:r_f]
r = linspace(r_i,r_f,n)
h = r(2)-r(1) //step size
C_1 = -(h_^2)/(2*m*(h^2))
p = n-2
x = r(2:n-1)
// for V1

    H1 = zeros(p,p)
    H1(1,1) = (-2*C_1)+V1(r(2))
    H1(1,2) = C_1
    for i = 2:p-1
        
        
        H1(i,i-1) = C_1
        H1(i,i) = (-2*C_1)+V1(r(i+1))
        H1(i,i+1) = C_1
    end
    
    H1(p,p-1) = C_1
    H1(p,p) = (-2*C_1)+V1(r(p+1))
    [u1,E1] = spec(H1)
//for V2
H1 = zeros(p,p)
    H2(1,1) = (-2*C_1)+V2(r(2))
    H2(1,2) = C_1
    for i = 2:p-1
        
        
        H2(i,i-1) = C_1
        H2(i,i) = (-2*C_1)+V2(r(i+1))
        H2(i,i+1) = C_1
    end
    
    H2(p,p-1) = C_1
    H2(p,p) = (-2*C_1)+V2(r(p+1))
    [u2,E2] = spec(H2)

//table_head= 
for i=1:5
    table(i,1)=i
    table(i,2)=(E1(i,i))
    table(i,3)=E2(i,i)
    table(i,4)=E_th(i)
    //table(i,5)=table(i,2)-table(i,4)
    
end
//disp(table_head)
disp(table)




