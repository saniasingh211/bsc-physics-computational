clc
clear
exec("/Users/saniasingh/Desktop/left ode.sci",-1)
Xleft=X
Yleft=Y
disp(Yleft($))
plot(Xleft',Yleft)
exec("/Users/saniasingh/Desktop/right ode.sci",-1)
Xright=X
Yright=Y
disp(Yright($))
plot(Xright',Yright,"r")
//hl=legend(["left ode","right ode"])
