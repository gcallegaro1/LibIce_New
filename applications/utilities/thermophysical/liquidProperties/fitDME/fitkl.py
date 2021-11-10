from math import *
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import scipy as sy
import pylab as plb  

data = plb.loadtxt('kliq')  
x = data[:,0]
y = data[:,1]


def func(T, a, b, c, d, e, f ):
  return ((((f*T + e)*T + d)*T + c)*T + b)*T + a;


p0 = sy.array([1000,1,0, 0, 0,0])

coeffs, matcov = curve_fit(func, x, y, p0, maxfev = 10000000)

yaj = func(x, coeffs[0], coeffs[1], coeffs[2], coeffs[3], coeffs[4], coeffs[5])

print "Coeffs are" 
print(coeffs)

print "convergence is " 
print(matcov)

plt.plot(x,y,'x',x,yaj,'r-')

#plt.plot(x,yaj,'r-')

plt.show()
