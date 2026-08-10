//chapter 4
//october 18, 2022
//plot V(r) vs r morse potential
clc
clear
funcprot(0)
r_0 = 0.742
a = 1.44/r_0
D = 4.75 

function v = V1(r)
    
    r_prime = (r-r_0)/(r_0)
    v = D*((1-exp(-a*r_prime))^2)
endfunction


function v = V2(r)
    
    r_prime = (r-r_0)/(r_0)
    v = D*((exp(-2*a*r_prime))-2*(exp(-a*r_prime)))
    
endfunction

r_i = 0.4
r_f = 0.8
n = 1000
r = linspace(r_i,r_f,n)'
v1 = V1(r)
v2 = V2(r)
for i = 1:n
    g1(i) = 0.359163
    g2(i) = -4.390837 
end  
x=r
y=[v1,g1,v2,g2]
col = ["b","--r","m","--g"]
xset("thickness",6)
plot(x,v1,"b")
plot(x,g1,"--r")
plot(x,v2,"g")
plot(x,g2,"-.m")
xlabel("r (in Å) ","fontsize",3)
ylabel("Energy (eV)","fontsize",3)
hl=legend(['V1(r)'],['GS energy (V1) = 0.35 eV'],['V2(r)'],['GS energy(V2) = -4.39 eV'])





