from math import *
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import scipy as sy
import pylab as plb  

data = plb.loadtxt('hl')  
x = data[:,0]
y = data[:,1]


Tc = 480.6

def func(T, Tcrit, a, b, c, d, e):

    Tr = T/Tc;
    return a*(1 - Tr)**(((e*Tr + d)*Tr + c)*Tr + b);


p0 = sy.array([480.6, 530000, 0.38795, 0.0, 0.0, 0.0])
#p0 = sy.array([480.6, 400000, 0.1, 0.1, 0.04, 0.0])

  
coeffs, matcov = curve_fit(func, x, y, p0, maxfev = 10000000)

yaj = func(x, coeffs[0], coeffs[1], coeffs[2], coeffs[3], coeffs[4], coeffs[5])

print "Coeffs are" 
print(coeffs)

print "convergence is " 
print(matcov)

plt.plot(x,y,'x',x,yaj,'r-')

#plt.plot(x,yaj,'r-')

plt.show()
