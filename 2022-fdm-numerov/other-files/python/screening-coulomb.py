import numpy as np
from numpy.linalg import eig
import matplotlib.pyplot as plt
import math
#def cls():  
        # print("\n" * 10)

ep = 8.8541878128*(10**(-12)) 
e = 1.60217663*(10**-19)
hbar = 6.626*(10**-34)/(2*np.pi)
m = 9.1093837*(10**-31)
k = (4*np.pi*ep)**-1
a = 1e-9
def V(d):
    v = (-k*(e**2)/d)*math.exp(-d/a)
    return v
#ending function

r_i = 0
r_f = 20*(10**-10)
n = 999
r = np.linspace(r_i,r_f,num=n)
h = r[1] - r[0]
x = r[1:n-1] #first and last r, r0 and rn excluded
C1 = -(hbar**2)/(2*m*(h**2))
p = n-2

##create 2D numpy array with zeros
H = np.zeros((p, p))
H[0][0] = -(2*C1)+V(r[1])
H[0][1] = C1

for i in range(1,p-1):
  
    H[i][i-1] = C1
    H[i][i] = (-2*C1)+V(r[i+1])
    H[i][i+1] = C1

H[p-1][p-2] = C1
H[p-1][p-1] = (-2*C1)+V(r[p])

E,u = eig(H)
E.sort()
#print("the first 5 eigenvalues are: \n",E[0:4]/e)
print("n= ",n)
for i in range(0,5):
    print(round(E[i]/e,3))



