clc
exec("/Users/saniasingh/Desktop/qm lab/chapter 2/matrix.sci" ,[-1]) 
//counting no. of bound states
count=0 //set count=0
for j=1:15
    egvl=d(j,j)/e
    if egvl<0
        count=count+1
    end
end
disp("no. of bound states = "+string(count))
