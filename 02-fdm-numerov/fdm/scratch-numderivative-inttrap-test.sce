clc
a=10
x=[0:0.01:a]
function y=f(x)
    y=sin(x)
endfunction
y=sin(x)
for i=1:length(x)
    y_(i)=numderivative(f,x(i))
    
end
num=inttrap(x,y'.*y_)
disp(num)
