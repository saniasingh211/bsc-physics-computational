//finite difference approximation
function y=f1(x)
    y = cos(x)
endfunction

function y=f2(x)
    y = sin(x)
endfunction
function y=f3(x)
    y= -sin(x)
endfunction
h=0.1
x=[1:h:10]
xx=x(2:length(x))
for i=2:length(x)-1
     xi= x(i)
    y1(i) = (f2(x(i+1))-f2(x(i-1)))/(2*h)
    y2(i) = f1(xi)
    y3(i) = (f2(x(i+1))+f2(x(i-1))-(2*f2(x(i))))/(h^2)
    y4(i) = f3(xi)
end
xset("thickness",5)
plot(xx,y3,"b")
plot(xx,y4,"y--")
