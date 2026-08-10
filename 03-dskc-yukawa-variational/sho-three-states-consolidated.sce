clc
clear
funcprot(0)
e = 1  //charge on electron
m = 938 //MeV/c^2
h_ = 197.326
r_i = -15
r_f = 15
n = 1000
h = (r_f-r_i)/n
r = linspace(r_i,r_f,n)
C_1 = -(h_^2)/(2*m*(h^2))
p = n-2
k = 0.297
w=sqrt(k/m)

function v = V(d)
   v = (1/2)*k*(d^2)
endfunction
x=r(2:n-1)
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
//disp(d(1,1)/e)

B1 = linspace(0.03,0.05,50)
function y = tr_f1(x,b)
    y = (exp(-b*(x^2)))
endfunction
 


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
u_1 = tr_f1(x,b1_opt)
psi_1 = u_1/sqrt(inttrap(x,u_1.*u_1))
exp_H_psi_1 = inttrap(x, psi_1'.*(H*psi_1'))

disp("GS theoretical: "+string(0.5*w*h_/e)+" MeV")
disp("GS calculated: "+string(exp_H_psi_1)+" MeV")
disp("b1_opt:  "+string(b1_opt))

//and now, we check

v1 = psi_1'
u1 = v1/norm(v1)

B2 = linspace(0.035,0.05,200)
for i = 1:length(B2)
    b = B2(i)
    xi = x(i)
    u_2 = x.*(tr_f1(x,b))
    psi_2 = u_2/sqrt(inttrap(x,u_2.*u_2))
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

disp("1st Excited state theoretical: "+string(1.5*w*h_/e)+" MeV")
disp("b2_opt:  "+string(b2_opt))
disp("1st Excited state calculated (e2):  "+string(a2)+" MeV")


B3 = linspace(0.03,0.05,501)


for i = 1:length(B3)

    b = B3(i)
    u_3 = (-x^2).*(tr_f1(x,b))
    psi_3 = u_3/sqrt(inttrap(x,u_3.*u_3))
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

disp("2nd Excited state theoretical: "+string(2.5*w*h_/e)+" MeV")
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
plot(x',c(:,1)/sqrt(inttrap(x,c(:,1)^2)),"g--","linewidth",4)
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






