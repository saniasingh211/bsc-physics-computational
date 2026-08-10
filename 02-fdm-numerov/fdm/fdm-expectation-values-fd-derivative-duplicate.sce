clc
clear
funcprot(0)
e = 1.60217663*(10^-19)  //charge on electron
ep = 8.8541878128*(10^(-12)) 
K = 1/(4*%pi*ep)
Z = 1  
m = 9.1093837*(10^(-31))
hbar = (6.62607015/(2*%pi))*(10^-(34))
//i_ = %i

funcprot(0)

function v = V(d)
       v = (-Z*(e^2)*K)*(d^-1)
endfunction

    
    r_i = 0
    r_f = 10*(10^(-10))
    n = 1000
    
    //
    //h = 1D-12
    //r = [r_i:h:r_f]
    r = linspace(r_i,r_f,n)
    n=length(r)
    h = r(2)-r(1) //step size
    C_1 = -(hbar^2)/(2*m*(h^2))
    p = n-2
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
    [u,E] = spec(H)
    rr = r'(2:n-1)
    // u  =  eigenfunction matrix
    //E =  eigenvalue matrix

// normalization

//D1=du/dr
//D2=du2/dr2*/

N1=sqrt(inttrap(rr,u(:,1)^2))
D1(:,1) = (u(:,2)/(2*h))
D2(:,1) = ((u(:,2)-(2*u(:,1)))/(h^2))///N1

for j = 2:p-1
    
    
    uj = u(:,j)
    N = sqrt(inttrap(rr,uj^2))
    uj_1 = u(:,j+1)
    uj_2 = u(:,j-1)
    D1(:,j) = ((uj_1-uj_2)/(2*h))/N
    D2(:,j) = ((uj_1-(2*uj)+uj_2)/(h^2))/N
    
end
N2=sqrt(inttrap(rr,u(:,p)^2))
D1(:,p) = (-u(:,p-1)/(2*h))/N2
D2(:,p) = (((-2*u(:,p))+u(:,p-1))/(h^2))/N2


for i = 1:p
    
    ui = u(:,i)
    ri = ui./rr 
    N = sqrt(inttrap(rr,ui^2))
    disp(N)
    u(:,i) = ui/N
end
//expectation value calculations

disp("n   <r>    <r^2>     σr ")
for i = 1:3
    ui = u(:,i)
    table(i,1) = i
    exp_r = ((inttrap(rr,(u(:,i))^2)))
    table(i,2) = exp_r
    table(i,3) = (inttrap(rr,(u(:,i).*rr)^2))
    table(i,4)= table(i,3)-(exp_r^2)
    
end

disp(table)

disp("n      <p>         <p^2>     <p>^2/2m    <p^2>/2m      σp")
for i = 1:3
   
    exp_p= (-hbar*((inttrap(rr,(u(:,i).*D1(:,i))))-(inttrap(rr,((u(:,i))^2)./rr))))
    
    exp_p2 = (-2*(hbar^2)*inttrap(rr,(u(:,i).*(D1(:,i)))./rr))
    
    table1(i,1) = i
    table1(i,2) = exp_p
    table1(i,3) = exp_p2
    table1(i,4) = (((exp_p)^2)/(2*m))/e
    table1(i,5) = ((exp_p2/(2*m)))/e
    table1(i,6) = (exp_p2-(exp_p^2))///(hbar/2)

end

disp(table1)


/*
// calculated first and second derivatives

exp_p= -hbar*((inttrap(rr,(U(:,1).*D1(:,1))))+(inttrap(rr,((U(:,1))^2)./rr)))
exp_p2= -2*(hbar^2)*inttrap(rr,(U(:,1).*(D1(:,1)))./rr)
exp_KE= ((exp_p)^2)/(2*m)
disp("expectation value of p (n=1): ",exp_p)
disp("expectation value of KE (n=1):",exp_KE/e)

exp_V=inttrap(rr,(U(:,1)^2).*V(rr))
disp("expectation value of U (n=1):",exp_V/e)
