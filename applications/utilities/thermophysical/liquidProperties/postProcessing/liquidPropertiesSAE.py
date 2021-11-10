#!/usr/bin/python

from matplotlib.font_manager import FontProperties
from matplotlib import rc
import matplotlib.pyplot as plt
import numpy as np
from pylab import *
import scipy as sp
from scipy.interpolate import interp1d
import os
import string
import re
from operator import itemgetter
from matplotlib import gridspec

import sys
import getopt

import glob
from glob import glob
from glob import iglob
import glob

def autoscale(axes, axis, margin=0.1):
    ''' Autoscale an axis taking into account the limit along the other axis.
    
    Example use case: set the x-limits, then autoscale the y-axis using only
    the y-data within the x-limits. (Matplotlib's behaviour would be to use the
    full y-data.)
    
    Parameters
    ==========
    axes : matplotlib axes object
    axis : 'x' or 'y'
        The axis to autoscale
    margin : float
        The margin to add around the data limit, as a fraction of the data
        amplitude.
        
    Adapted from https://stackoverflow.com/a/35094823/4352108
    '''
    if axis not in ('x', 'y'):
        raise ValueError('invalid axis: '.format(axis))

    # determine axes data limits
    data_limits = []
    for line in axes.get_lines():
        # determine line data limits
        xdata = line.get_xdata()
        ydata = line.get_ydata()
        xmin, xmax = line.axes.get_xlim()
        ymin, ymax = line.axes.get_ylim()
        xdata_displayed = xdata[(ymin < ydata) & (ydata < ymax)]
        ydata_displayed = ydata[(xmin < xdata) & (xdata < xmax)]
        xmin = np.nanmin(xdata_displayed)
        xmax = np.nanmax(xdata_displayed)
        ymin = np.nanmin(ydata_displayed)
        ymax = np.nanmax(ydata_displayed)
        line_limits = (xmin, xmax), (ymin, ymax)
        data_limits.append(line_limits)
    data_limits = np.array(data_limits)
    xmin, ymin = np.min(data_limits, axis=(0, 2))
    xmax, ymax = np.max(data_limits, axis=(0, 2))

    # apply margin
    x_margin = (xmax - xmin) * margin / 2
    y_margin = (ymax - ymin) * margin / 2
    xmin -= x_margin
    xmax += x_margin
    ymin -= y_margin
    ymax += y_margin

    # scale axes
    if axis == 'x':
        axes.set_xlim(xmin, xmax)
    elif axis == 'y':
        axes.set_ylim(ymin, ymax)


rc('text',usetex=True)
rc('font',**{'family':'sans-serif','sans-serif':['Helvetica']})

# Group plots:
pltGroup = 0 #0 #1

topVal = .95;
wSpaceVal = 0;
hSpaceVal = 0.1;

#rc('axes', titlesize = 30.0)
#rc('axes', labelsize = 30.0)
#rc('ytick', labelsize = 32.0)
#rc('xtick', labelsize = 32.0)
#rc('legend', fontsize = 24.0)

col1 = ['bo-', 'ro-', 'go-', 'co-', 'mo-', 'yo-', 'ko-', 'bs-', 'rs-', 'gs-', 'cs-', 'ms-', 'ys-', 'ks-']


#fuelNames = ["Gasoline1","gasoline","IC8H18","KIVAGasoline","RON95"]
fuelNames = ["IC8H18","KIVAGasoline"]
legendStringsSAE = ["IC8H18","Gasoline"]

fileNames = []
for name in fuelNames:
    fileNames.append(name+".dat")

fsize = len(fuelNames)
TempValues = [fsize]

fuelProps = []

pvValues = [fsize]
rhoValues = [fsize]
hValues = [fsize]
cpValues = [fsize]
muValues = [fsize]
kValues = [fsize]
sigmaValues = [fsize]
hlValues = [fsize]


for name in fileNames:
    
    localTemp = []
    localpv = []
    localrho = []
    localh = []
    localcp = []
    localmu = []
    localk = []
    localsigma = []
    localhl = []  
    locallatentheat = []  
            
    allProps = []
            
    fi = open("../"+name)
    
    for s in fi.readlines()[10:]:
        values = re.split(r'[\t()\n ]+', s)

        for v in range(10):
            values[v]=float(values[v])

        localTemp.append(values[0])
        localpv.append(values[1])
        localrho.append(values[2])
        localh.append(values[4])
        localcp.append(values[5])
        localmu.append(values[6])
        localk.append(values[7])
        localsigma.append(values[8])
        localhl.append(values[9])
        locallatentheat.append(values[9])


        
    #TempValues.append(localTemp)    
    #pvValues.append(localpv)    
    #rhoValues.append(localrho)    
    #hValues.append(localh)    
    #cpValues.append(localcp)    
    #muValues.append(localmu)    
    #kValues.append(localk)    
    #sigmaValues.append(localsigma)    
    #hlValues.append(localhl)   
    
    #print localTemp
    #print localsigma
    
    allProps.append(localTemp)
    allProps.append(localpv)
    allProps.append(localrho)
    allProps.append(locallatentheat)
    allProps.append(localcp)
    allProps.append(localmu)
    allProps.append(localk)
    allProps.append(localsigma)
    #allProps.append(localhl)
    
    fuelProps.append(allProps)


colornames = ['ro','bs','go','cs','mo','ks']
linetypes = ['-',':','--','-',':','--']
props = ['Vapor Pressure [Pa]', 'Density [kg/m3]', 'Latent heat [kJ/kg]','Heat capacity [kJ/kgK]','Viscosity [Pa s]', 'Thermal conductivity [W/mK]','Surface tension [N/m]' ]
titleProps = ['(a) Vapor Pressure', '(b) Density', '(c) Latent heat','(d) Heat capacity','(d) Viscosity', '(e) Thermal conductivity','(f) Surface tension' ]
prosFileName = ['Pvap', 'Density', 'HeatOfVapour','Cp','Mu', 'Kappa','Sigma' ]
labels = ['(a)', '(b)', '(c)', '(d)', '(e)', '(f)', '(g)', '(h)', '(i)']

for propIndex in range(len(props)):
    
    print props[propIndex]

    GlobalTitle=titleProps[propIndex]

    if (pltGroup == 1):
        fig = plt.figure(num=None, figsize=(5, 10), dpi=80, facecolor='w', edgecolor='k')
        #fig.suptitle("Fuel injection summary", fontsize=26)
        ax = plt.subplot(221)
    elif (pltGroup == 0):
        fig = plt.figure(num=None, figsize=(7, 10), dpi=80, facecolor='w', edgecolor='k')
        #fig = plt.figure(num=None, figsize=(10, 7), dpi=80, facecolor='w', edgecolor='k')
        fig.suptitle(GlobalTitle, fontsize=32)
        ax = plt.subplot(111)

    for index in range(len(fuelNames)):

        tempValues = fuelProps[index][0]
        propValues = fuelProps[index][propIndex+1]        
        
#        plot(tempValues, propValues,   colornames[index], markersize=1, markeredgewidth=1, markeredgecolor='r', markerfacecolor='None' , linewidth=2.0, linestyle = linetypes[index], )
        plot(tempValues, propValues,   colornames[index], markersize=10, linewidth=2.0, linestyle = linetypes[index], markevery=5)


    legendStrings = fuelNames
    box = ax.get_position()
    ax.set_position([box.x0-box.width*0.05, box.y0, box.width*1.1, box.height*1.05])
    ax.legend(legendStringsSAE, loc='best',frameon=False, fontsize = 32)
    plt.xlabel(r'Temperature [K]',fontsize=32,fontweight='bold',fontname='Helvetica',family='sans-serif')
    plt.ylabel(props[propIndex],fontsize=32,fontweight='bold',fontname='Helvetica',family='sans-serif')
    plt.xlim(250,400)

    autoscale(ax, 'y')
    
    if(propIndex == 'Vapor Pressure [Pa]'):
        plt.ylim(0)

#    plt.xlabel(r'Temperature [K]',fontsize=20)
#    plt.ylabel(props[propIndex],fontsize=20)

    ax.tick_params(axis='x', labelsize=30)
    ax.tick_params(axis='y', labelsize=30)
    ax.yaxis.set_major_formatter(FormatStrFormatter('%g'))
    ax.xaxis.set_major_formatter(FormatStrFormatter('%g'))
#    plt.grid(True)

    #ax.text(-0.15, 1.02,  labels[propIndex], transform=ax.transAxes, fontsize=28, verticalalignment='top')


    plt.tight_layout()
    plt.subplots_adjust(top=0.9)
    plt.savefig(prosFileName[propIndex]+'.png', dpi = 150)
    plt.savefig(prosFileName[propIndex]+'.eps', dpi = 150)
    plt.show()
    
    


quit()



