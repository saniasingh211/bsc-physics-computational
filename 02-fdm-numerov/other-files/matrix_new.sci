//expectation value of 1/r
clc
"/Users/saniasingh/Desktop/qm lab/matrix_new.sci"
//------------------------normalization of R(r)------------------------------
r1=(r(2:999))'
for i=1:999
    u=c(:,i)
    R1=u./r1
    N=inttrap(r1,u^2) //normalization constant
    R1=R1/sqrt(N)
    R(:,i)=R1
end

//---------------------------<1/r>------
exp_vl=inttrap(r1,R^2.*r1)
disp(exp_vl)
