exec("/Users/saniasingh/Desktop/project/FDM/matrix.sci",-1)
r_i = 0
r_f = 20D-10
[u,E,H,rr] = f(r_i,r_f)
// normalizing u(r)

for i = 1:3
    ui = u(:,i)
    N = sqrt(inttrap(rr,ui^2))
    U(:,i) = ui/N
end
xset("thickness",4)
U(:,1) = -U(:,1)
xlabel("r")
ylabel("u(r)")
title("normalized u(r) vs r")
plot2d(rr,U,[16 9 5],leg = "u1@u2@u3")
