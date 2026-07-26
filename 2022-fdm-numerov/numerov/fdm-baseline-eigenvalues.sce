//fdm approximation applied to general functions
function y=f1(x)
    y=sin(x)
endfunction
function y=f2(x)
    y=-sin(x)
endfunction
h=0.01
x=[1:h:10]
n=length(x)
y1(1)=f1(x(2))-2*(f1(x(1)))
y1(n)=f1(x(n-1))-2*(f1(x(n)))
xx=x(2:n-1)
for i = 2:n-1
    y1(i)=(f1(x(i+1))+f1(x(i-1))-2*(f1(x(i))))/(h^2)
end
xset("thickness",7)
y1=y1(2:n-1)
y2=f2(xx)
plot(xx,y1,"r")
plot(xx,y2,"--cyan")
