import numpy as np
from numpy.linalg import eig
import matplotlib.pyplot as plt
import scipy
print("NUMEROV METHOD: ")
Eg=[] #storing eigenvalues
ind=0
nval=[]
def f(n,rf):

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
    H = (C1*BB*A)+(BB*B*V)
    #HH = (C1*A)+(V)
    E,u = scipy.linalg.eigh(H)
    #E1,u1 = eig(HH)
    #print("the first 5 eigenvalues are: \n",E[0:4]/e)
    #print("n = ",n)
    #for i in range(0,5):
        #print(round(E1[i]/e,3))
    print((BB*B*V))
    print(V)
    eg=E[0]/e #first eigenvalue in eV
    return eg
#===========================================================

r_f = 0.7*(10**-10) #fixed
n = 4
eg=f(n,r_f)
Eg.append(eg)
nval.append(n)
while n<50:
    
    n=n+1
    eg=f(n,r_f)
    Eg.append(eg)
    nval.append(n)

index=Eg.index(min(Eg))

print("r_f fixed at ",round(r_f*10**10,2)," A")
print("minimum first eigenvalue: ",round(min(Eg),3)," at n= ",nval[index])
#print("max cutoff n = ",max(nval))
#print("First eigenvalue at n = ",max(nval)+1," is ",f(max(nval)+1,r_f))
print("\n")
plt.plot(nval,Eg)
plt.xlabel("n")
plt.ylabel("First energy eigen value")
plt.title("NUMEROV: variation of E1 with n, rf="+str(r_f))
plt.show()



