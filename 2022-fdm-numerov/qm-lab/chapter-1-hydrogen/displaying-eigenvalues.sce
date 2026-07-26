clc
exec("/Users/saniasingh/Desktop/qm lab/chapter 1/matrix_new.sci" ,[-1]) 
disp("The first 5 energy eigenvalues for electron in hydrogen atom:  ")
disp("n     E(eV) ")
for j = 1:5
    
    table(j,1) = j
    table(j,2) = d(j,j)/e
    

end
disp(table)
