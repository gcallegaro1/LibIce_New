from math import *
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import scipy as sy
import pylab as plb  

data = plb.loadtxt('rho')  
x = data[:,0]
y = data[:,1]


def func(T, a, b, c, d):
    #b = np.max(0.00001,b)
    return a/(np.power(b, 1+np.power(1-T/480.6,  d)))
    
 #return a/(b**(1 + (1 - T/562)**d));
 #a_/pow(b_, 1 + pow(1 - T/c_, d_))

#p0 = sy.array([67.2363666, 0.27373, 562, 0.2846])
p0 = sy.array([10 , 0.1, 480.6, 0.1])
coeffs, matcov = curve_fit(func, x, y, p0, maxfev = 10000000)

yaj = func(x, coeffs[0], coeffs[1], coeffs[2], coeffs[3])

print "Coeffs are" 
print(coeffs)

print "convergence is " 
print(matcov)

plt.plot(x,y,'x',x,yaj,'r-')

#plt.plot(x,(y-yaj)/y)


#plt.plot(x,yaj,'r-')

plt.show()

