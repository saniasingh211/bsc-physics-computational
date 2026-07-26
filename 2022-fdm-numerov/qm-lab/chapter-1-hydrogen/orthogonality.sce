clc
exec("/Users/saniasingh/Desktop/qm lab/chapter 1/matrix_new.sci" ,[-1]) 
//------------------------normalization of u(r)------------------------------
rr = r(2:n-1)
for i = 1:5
    u = c(:,i)
    N = inttrap(rr,u^2)
    u = u/sqrt(N)
    U(:,i) = u
end

//------------------orthonormality check---------------------------------

disp("Checking orthogonality of eigenfunctions.")
disp("Integral evaluated for: ")
disp("Eigenfunctions "+"    Value of Integral")
for i = 1:4
    for j = i+1:5
        a = (inttrap(rr,U(:,i).*U(:,j)))
        disp("   u"+string(i)+" & "+"u"+string(j)+"    :     "+string(a))
    end
end
