clc
clear
funcprot(0)
e = 1.60217663*(10^-19)  //charge on electron
ep = 8.8541878128*(10^(-12)) 
E = 1/(4*%pi*ep)
Z = 1  
k = -Z*(e^2)*E
a0 = 0.529
a = 5*(a0*Z)*1D-10
disp("Screening length a(A) = ",a*1d+10)

function v = V(d)      //d= r,a= screening length
   v= (k)*(d^-1)*exp(-d/a)
endfunction
m = 9.1093837*(10^(-31))
h_ = (6.62607015/(2*%pi))*(10^-(34))
r_i = 0
r_f = 5*10^-10
n = 999
r= linspace(r_i,r_f,n)
x = r(2:n-1)*(1d+10)
h = r(2)-r(1)
C_1= -(h_^2)/(2*m*(h^2))
p = n-2
H = zeros(p,p)
H(1,1)= (-2*C_1)+V(r(2))
H(1,2)= C_1
for i = 2:p-1
    H(i,i-1)= C_1
    H(i,i)= (-2*C_1)+V(r(i+1))
    H(i,i+1)= C_1
end
H(p,p-1)= C_1
H(p,p)= (-2*C_1)+V(r(p+1))
H = H/e
[c,d]= spec(H)

disp("theoretical eigenvalues (eV): ")
for i =1:3
    disp(d(i,i))
end

function y = f1(x,b)
    y = exp(-b*(x))
endfunction

function y = tr_f1(x,b)
    y = (x)*exp(-b*(x))
endfunction

function y = tr_f2(x,b)
    //y = (2-x)*exp(-b*(x/2))
    y = (x^2)*exp(-b*(x))
    
endfunction

function y = tr_f3(x,b)
    y = (x-x^2)*exp(-b*(x))
endfunction


b_in = 1.5
b_f = 2.3

B1 = linspace(b_in,b_f,200)
for i = 1:length(B1)
    b = B1(i)
    for j = 1:length(x)
        u(j) = tr_f1(x(j),b)
    end
    A = inttrap(x,u.*u)
    psi = (u)/sqrt(A)
    exp_H = inttrap(x, psi.*(H*psi))
    exp_H1(i) = exp_H
    M1(:,i) = psi
end


[a1,k1]= min(exp_H1)
b1_opt = B1(k1)
u_1 = x.*f1(x,b1_opt)
psi_1 = u_1/sqrt(inttrap(x,u_1.*u_1))
exp_H_psi_1 = inttrap(x, psi_1'.*(H*psi_1'))

disp("GS calculated: "+string(exp_H_psi_1)+" MeV")
disp("b1_opt:  "+string(b1_opt))

v1 = psi_1'
u1 = v1/norm(v1)

B2 = linspace(0.7,0.9,1001)
for i = 1:length(B2)
    b = B2(i)
    
    for j = 1:length(x)
        u_2(j) = tr_f2(x(j),b)
    end

    psi_2 = u_2'/sqrt(inttrap(x,u_2.*u_2))
    v2 = psi_2'
    e2 = v2 - ((u1'*v2)*u1)
    u2 = e2/norm(e2)
    exp_H_e2 = inttrap(x, e2.*(H*e2))
    exp_H2(i) = exp_H_e2
    M2(:,i) = e2
end

[a2,b2] = min(exp_H2)
b2_opt = B2(b2)
e2_f = M2(:,b2)
u2 = e2_f/norm(e2_f)



disp("1st Excited state calculated (e2):  "+string(a2)+" MeV")
disp("b2_opt:  "+string(b2_opt))


B3 = linspace(1,2.5,501)


for i = 1:length(B3)

    b = B3(i)
    for j = 1:length(x)
        u_3(j) = tr_f3(x(j),b)
    end
    psi_3 = u_3'/sqrt(inttrap(x,u_3.*u_3))
    v3 = psi_3'
    e3 = v3 - ((u1'*v3)*u1)+((u2'*v3)*u2)
    u3 = e3/norm(e3)
    e3 = e3/sqrt(inttrap(x,e3.*e3))
    exp_H_e3 = inttrap(x, e3.*(H*e3))
    exp_H3(i) = exp_H_e3
    M3(:,i) = e3/sqrt(inttrap(x,e3^2))
    
end


[a3,b3] = min(exp_H3)
b3_opt = B3(b3)
e3_f = M3(:,b3)

//disp("2nd Excited state theoretical: "+string(2.5*w*h_/e)+" MeV")
disp("2nd Excited state calculated (e3):  "+string(a3)+" MeV")
disp("b3_opt:  "+string(b3_opt))

subplot(221)
title("Ground state: b vs <H>")
plot(B1,exp_H1,"linewidth",4)
xlabel("b")
ylabel("<H>")

subplot(222)
title("1st Excited state: b vs <H>")
plot(B2,exp_H2,"linewidth",4)
xlabel("b")
ylabel("<H>")

subplot(223)
title("2nd Excited state: b vs <H>")
plot(B3,exp_H3,"linewidth",4)
xlabel("b")
ylabel("<H>")

figure()


subplot(2,2,1)
title("Ground state")
plot(x',psi_1,"linewidth",4)
plot(x',-c(:,1)/sqrt(inttrap(x,c(:,1)^2)),"g--","linewidth",4)
hl = legend("orthogonal WVF (gram schmidt)","spec wvf")


subplot(222)
plot(x',e2_f,"linewidth",4)
plot(x',c(:,2)/sqrt(inttrap(x,c(:,2)^2)),"g--","linewidth",4)
title("1st Excited state")
hl = legend("orthogonal WVF (gram schmidt)","spec wvf")


subplot(223)
title("2nd Excited state")
plot(x',e3_f,"linewidth",4)
plot(x',c(:,3)/sqrt(inttrap(x,c(:,3)^2)),"g--","linewidth",4)
hl = legend("orthogonal WVF (gram schmidt)","spec wvf")






