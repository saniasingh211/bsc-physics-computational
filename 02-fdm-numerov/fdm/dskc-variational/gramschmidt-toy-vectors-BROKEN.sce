//gram schmidt orthogonalization
M(:,1) = v
v1 = [1;1;1;1]
v2 = [1;1;-1;-1]
v3 = [0;-1;2;1]
u1 = v1/norm(v1)
e2 = v2 - ((u1'*v2)*u1)
u2 = e2/norm(e2)
e3 = v3-((u1'*v3)*u1)-((u2'*v3)*u2)
u3 = e3/norm(e3)
disp(u1,u2,u3)
