from math import *
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import scipy as sy
import pylab as plb  

data = plb.loadtxt('kg')  
x = data[:,0]
y = data[:,1]


def func(T, a, b, c, d):
  return a*(T**b)/(1.0 + c/T + d/T/T);


p0 = sy.array([-0.070028, 0.38068, -7049.9, -2400500.0])

coeffs, matcov = curve_fit(func, x, y, p0, maxfev = 10000000)

yaj = func(x, coeffs[0], coeffs[1], coeffs[2], coeffs[3] )

print "Coeffs are" 
print(coeffs)

print "convergence is " 
print(matcov)

plt.plot(x,y,'x',x,yaj,'r-')

#plt.plot(x,yaj,'r-')

plt.show()
