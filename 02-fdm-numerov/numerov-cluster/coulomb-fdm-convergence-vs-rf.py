import numpy as np
from numpy.linalg import eig
import matplotlib.pyplot as plt
Eg=[] #storing eigenvalues
ind=0
rfval=[]
def f(n,rf):
    
#def cls():  
        # print("\n" * 10)

    ep = 8.8541878128*(10**(-12)) 
    e = 1.60217663*(10**-19)
    hbar = 6.626*(10**-34)/(2*np.pi)
    m = 9.1093837*(10**-31)
    k = (4*np.pi*ep)**-1

    def v(d):
        v_ = -k*(e**2)/d
        return v_
    #ending function

    r_i = 0
    #r_f = 10*(10**-10)
    #n = 25
    r = np.linspace(r_i,r_f,num=n)
    h = r[1] - r[0]
    x = r[1:n-1] #first and last r, r0 and rn excluded
    C1 = -(hbar**2)/(2*m)
    p = n-2
    V = np.diag(v(x))

    #---constucting matrix A------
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
    #---constructing matrix B--------------
    B = np.zeros((p,p))
    B[0][0] = 10
    B[0][1] = 1
    for i in range(1,p-1):
        B[i,i-1] = 1
        B[i,i] = 10
        B[i,i+1]= 1
    B[p-1][p-2] = 1
    B[p-1][p-1] = 10
    B = B/12
    #-------------------------------------
    BB = np.linalg.inv(B)
    H = (C1*BB*A)+(V)
    HH = (C1*A)+(V)
    E,u = eig(H)
    E1,u1 = eig(HH)
    #print("the first 5 eigenvalues are: \n",E[0:4]/e)
    #print("n = ",n)
    #if E[0]<0:
    #for i in range(0,3):
       # print(round(E[i]/e,3))
    #print("\n"*1)
    eg=E1[0]/e
    return eg
   
n=10
r_f =2.5*(10**-10)
while r_f< 20*(10**-10):
    Eg.append(f(n,r_f))
    
    rfval.append(r_f*10**10)
    r_f=r_f+0.2*(10**-10)
    #ind1=ind1+1
#ax = plt.axes(projection='3d')

# Data for a three-dimensional line
#zline = np.linspace(0, 15, 1000)
#xline = np.sin(zline)
#yline = np.cos(zline)
#ax.plot3D(xline, yline, zline, 'gray')
plt.plot(rfval,Eg)
plt.xlabel("rf in A")
plt.ylabel("First energy eigen value")
plt.title("variation of E with rf, n="+str(n))
plt.show()    
