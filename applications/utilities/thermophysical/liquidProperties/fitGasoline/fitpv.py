from math import *
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import scipy as sy
import pylab as plb  

data = plb.loadtxt('pv')  
x = data[:,0]
y = data[:,1]


def func(T, a, b, c, d, e):
  return np.exp(a + b/T + c*np.log(T) + d*(T**e))

#p0 = sy.array([67.2363666, 0.27373, 543.96, 0.2846])
p0 = sy.array([120.81, -7550, -16.111, 0.017099, 1.0])
coeffs, matcov = curve_fit(func, x, y, p0, maxfev = 1000000)

yaj = func(x, coeffs[0], coeffs[1], coeffs[2], coeffs[3], coeffs[4])

print "Coeffs are" 
print(coeffs)

print "convergence is " 
print(matcov)

plt.plot(x,y,'x',x,yaj,'r-')

#plt.plot(x,yaj,'r-')

plt.show()
