clear
clc
//clf

m = 9.1D-31;
e = 1.602D-19;
k_e = 9D9;
hbar = 1.054D-34;

a = 5D+20;
tolmin = 1D-17;
//tolmin = input("Enter the value of Min. Tolerence: ");


//E_init = input("Enter the starting guess for energy (in eV): ")
//E_init = -10.970;
//E_init = -10.5;
E_init = -13;

E = E_init;

pmin = 1D-3;
pmax = 12;
pmid = 9;

function func1 = f(pf,xf)
         func1(1) = xf(2);
         func1(2) = (1 -((p0./pf).*exp(-pf./(k*a)))).*xf(1);
endfunction

function func2 = f2(E_g)

    E = E_g*e;
    k = sqrt(2*m*abs(E)/(hbar^2));
    p0 = 2*m*k_e*(e^2)/(k*(hbar^2));
    
    pf = pmin:0.001:pmid
    uf = ode([pmin;1],pmin,pf,f)
    
    pb = pmax:-0.001:pmid
    ub = ode([1D-6;1D-6],pmax,pb,f)
    
    [n1,m1] = size(uf);
    [n2,m2] = size(ub);
    
    uf_m = uf(1,m1);
    duf_m = uf(2,m1);
    
    ub_m = ub(1,m2);
    dub_m = ub(2,m2);
    
    //tol = abs((uf_m*dub_m)-(ub_m*duf_m));
    tol = (uf_m*dub_m)-(ub_m*duf_m);
    
    func2 = tol;
    
endfunction

//E_init = -10.970; //in eV

i = 1; //counter for iterations
E_iterated(1) = E_init;
//while (abs(f2(E))>tolmin)
while (abs(f2(E))>tolmin)
   i = i+1;
   disp(i)
   //mprintf ( ’%d:−\ t f ( %f )=%f\n ’ ,i ,x , fun ( x ) )
   E = E -(f2(E)/numderivative(f2,E)) ;
   disp(E)
   E_iterated(i) = E;
end

for j = 1:i
    Tolerence_iterated(j) = f2(E_iterated(j));
end

Tol_Final = f2(E);

disp("Complete. The final value of tolerence is: ")
disp(Tol_Final)
disp("which is reached at the energy (eV):")
disp(E)

disp("The summary of iterations is as follows:")
Table_Head = ["i"," E(eV) "," Tolerence(x 1D-19)"];
for jj = 1:i
  Table(jj,1) = jj;
  Table(jj,2) = E_iterated(jj);
  Table(jj,3) = Tolerence_iterated(jj)/1D-19;
end
mprintf('%4s%12s%11s',Table_Head);
disp(Table)

E = E*e;
k = sqrt(2*m*abs(E)/(hbar^2));
p0 = 2*m*k_e*(e^2)/(k*(hbar^2));

pf = pmin:0.001:pmid
uf = ode([pmin;1],pmin,pf,f)
    
pb = pmax:-0.001:pmid
ub = ode([1D-12;1D-12],pmax,pb,f);

plot(pf,uf(1,:),'r')
plot(pb,ub(1,:),'b')
title('Plot of u(p)')

figure
    
plot(pf,uf(1,:)./pf,'r')
plot(pb,ub(1,:)./pb,'b')
title('Plot of u(p)/p')
    
figure
    
plot(pf,uf(2,:),'r')
plot(pb,ub(2,:),'b')
title('Plot of du/dp')
 
