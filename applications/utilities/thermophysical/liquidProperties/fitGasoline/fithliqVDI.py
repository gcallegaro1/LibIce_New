from math import *
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import scipy as sy
import pylab as plb  

data = plb.loadtxt('hliqVDI')  
x = data[:,0]
y = data[:,1]

MM = 72.15

def func(T, a, b, c ):
  return (a+b*T+c*T**2.0)/MM*1e+06;

p0 = sy.array([-144.67, -1.7028e-01, 8.4057e-05])

coeffs, matcov = curve_fit(func, x, y, p0, maxfev = 10000000)

yaj = func(x, coeffs[0], coeffs[1], coeffs[2])

print "Coeffs are" 
print(coeffs)

print "convergence is " 
print(matcov)

plt.plot(x,y,'x',x,yaj,'r-')

#plt.plot(x,yaj,'r-')

plt.show()
