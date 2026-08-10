//midpoint rule
clc
clear
n=1000
r_i=0
r_f=20*(10^(-10))
r=linspace(r_i,r_f,n)
num_BS=5
rnew=r(2:n-1)
for i=1:n-3
    rmid(i)=(rnew(i+1)+rnew(i))/2
end
for i=1:n-4
    rmid2(i)=(rmid(i+1)+rmid(i))/2
end

for i=1:n-3
    for j= 1:num_BS
    diffWF(i,j) = (WF(i+1,j)-WF(i,j))./dr
    MidWF(i,j) = (WF(i+1,j)+WF(i,j))/2
    end
end
for i=1:n-4
    for j = 1:num_BS
        diff2WF(i,j) = (diffWF(i+1,j)-diffWF(i,j))./dr
        mid2WF(i,j) = (midWF(i+1,j)+midWF(i,j))/2
    end
end

