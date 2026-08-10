clc
funcprot(0)
function Q=reverse(P)
    n=length(P)
    Q=[]
    for i=1:n
        j=n+1-i
        a1=P(i)
        Q(j)=a1
    end
endfunction

/*x=[1:0.1:10]
xnew=[1:0.001:5]
ynew=sin(xnew)
y=sin(x)
xset("thickness",8)
plot(x,y,"r")
plot(xnew,ynew,"b--")
