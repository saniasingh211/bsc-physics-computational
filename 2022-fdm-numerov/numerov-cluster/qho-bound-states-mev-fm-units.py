import numpy as np
from numpy.linalg import eig
import matplotlib.pyplot as plt
import math
#def cls():  
        # print("\n" * 10)
e = 1  #charge on electron
m = 938 #//MeV/c^2
hbar = 197.326
r_i = -15
r_f = 15
n = 1000
r = np.linspace(r_i,r_f,num=n)
C1 = -(hbar**2)/(2*m)
p = n-2
k = 0.297
w = math.sqrt(k/m)
h = r[1] - r[0]
x = r[1:n-1] #first and last r, r0 and rn excluded
p = n-2
def v(d):
    v_ = k*(d**2)/2
    return v_
#ending function

V = np.diag(v(x))

#---constucting matrix A= KE matrix------
A = np.zeros((p,p))
A[0][0] = -2
A[0][1] = 1
for i in range (1,p-1):
    A[i][i-1] = 1
    A[i][i] = -2
    A[i][i+1]= 1
A[p-1][p-2] = 1
A[p-1][p-1] = -2
A = A/(h**2)
#-------------------------------------
HH = (C1*A)+(V)
E1,u1 = eig(HH)
print("the first 5 eigenvalues are: \n",E1[0:4])

    
