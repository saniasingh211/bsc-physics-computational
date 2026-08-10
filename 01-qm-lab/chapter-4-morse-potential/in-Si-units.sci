//initial file to calculate matrix H,
//eigenfunctions and corresponding energy eigenvalues.
clc
clear
funcprot(0)
r_0 = 1.27D-10
a = 2.38*(10^-10)/r_0
e = 1.60217663*(10^-19)
D = 4.62*e  //J
c = (e*1D+6)/(9D+16)

function v = V(r)
    
    r_prime = (r-r_0)/(r_0)
    v = D*((1-exp(-a*r_prime))^2)
    
endfunction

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
    we = (a/r_0)*sqrt(2*D/m)
    B = h_*we/(4*D)
    e1 = h_*we*(nn-B*(nn^2))
    
endfunction

m = 920.2*(c)
h_ = (6.62607015/(2*%pi))*(1D-34)
r_i = 0
r_f = 10*(10^-10)
n = 100

//r = [r_i:h:r_f]
r = linspace(r_i,r_f,n)
h = r(2)-r(1) //step size
C_1 = -(h_^2)/(2*m*(h^2))
p = n-2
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
    [u,E1] = spec(H1)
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
    [u,E2] = spec(H2)
// c  =  eigenfunction matrix
//d =  eigenvalue matrix
table_head=("n    E for V1       ΔE       E for V2      ΔE")//   Ei(V1)-Ei(V2)]")
for i=1:5
    table(i,1)=i
    table(i,2)=(E1(i,i)/e)
    table(i,3)=(E1(i+1,i+1)/e)-(E1(i,i)/e)
    table(i,4)=E2(i,i)/e
    table(i,5)=(E2(i+1,i+1)/e)-(E2(i,i)/e)
    table(i,6)=E_th(i)/e
    table(i,7)=E_th(i+1)/e - E_th(i)/e
    //table(i,6)=table(i,2)-table(i,4)
end
disp("result: ",table_head)
disp(table)
