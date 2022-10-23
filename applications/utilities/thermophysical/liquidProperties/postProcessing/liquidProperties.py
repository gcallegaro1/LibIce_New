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

def autoscale_y(ax,margin=0.1):
    """This function rescales the y-axis based on the data that is visible given the current xlim of the axis.
    ax -- a matplotlib axes object
    margin -- the fraction of the total height of the y-data to pad the upper and lower ylims"""

    import numpy as np

    def get_bottom_top(line):
        xd = line.get_xdata()
        yd = line.get_ydata()
        lo,hi = ax.get_xlim()
        y_displayed = yd[((xd>lo) & (xd<hi))]
        h = np.max(y_displayed) - np.min(y_displayed)
        bot = np.min(y_displayed)-margin*h
        top = np.max(y_displayed)+margin*h
        return bot,top

    lines = ax.get_lines()
    bot,top = np.inf, -np.inf

    for line in lines:
        new_bot, new_top = get_bottom_top(line)
        if new_bot < bot: bot = new_bot
        if new_top > top: top = new_top

    ax.set_ylim(bot,top)

rc('text',usetex=True)


# Group plots:
pltGroup = 0 #0 #1

topVal = .95;
wSpaceVal = 0;
hSpaceVal = 0;

rc('axes', titlesize = 26.0)
rc('axes', labelsize = 26.0)
rc('ytick', labelsize = 20.0)
rc('xtick', labelsize = 20.0)
rc('legend', fontsize = 20.0)

col1 = ['bo-', 'ro-', 'go-', 'co-', 'mo-', 'yo-', 'ko-', 'bs-', 'rs-', 'gs-', 'cs-', 'ms-', 'ys-', 'ks-']

fuelNames = ["C10H22", "vdiC10H20", "C6H6","vdiC12H26", "sazhinDiesel","gasoline"]
#fuelNames = ["vdiNC7H16"]
#fuelNames = ["vdiNC11H24"]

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
prosFileName = ['Pvap', 'Density', 'HeatOfVapour','Cp','Mu', 'Kappa','Sigma' ]

for propIndex in range(len(props)):
    
    print props[propIndex]

    GlobalTitle=props[propIndex]

    if (pltGroup == 1):
        fig = plt.figure(num=None, figsize=(15, 10), dpi=80, facecolor='w', edgecolor='k')
        fig.suptitle("Fuel injection summary", fontsize=26)
        ax = plt.subplot(221)
    elif (pltGroup == 0):
        fig = plt.figure(num=None, figsize=(15, 10), dpi=80, facecolor='w', edgecolor='k')
        fig.suptitle(GlobalTitle, fontsize=26)
        ax = plt.subplot(111)

    for index in range(len(fuelNames)):

        tempValues = fuelProps[index][0]
        propValues = fuelProps[index][propIndex+1]        
        
#        plot(tempValues, propValues,   colornames[index], markersize=1, markeredgewidth=1, markeredgecolor='r', markerfacecolor='None' , linewidth=2.0, linestyle = linetypes[index], )
        plot(tempValues, propValues,   colornames[index], markersize=10, linewidth=2.0, linestyle = linetypes[index], markevery=5)

    legendStrings = fuelNames
    box = ax.get_position()
    ax.set_position([box.x0-box.width*0.05, box.y0, box.width*1.1, box.height*1.05])
    ax.legend(legendStrings, loc='best')
    plt.xlabel(r'Temperature [K]',fontsize=20,fontweight='bold',fontname='Helvetica',family='sans-serif')
    plt.ylabel(props[propIndex],fontsize=20,fontweight='bold',fontname='Helvetica',family='sans-serif')
    #plt.ylim(0,1)
#    plt.xlabel(r'Temperature [K]',fontsize=20)
#    plt.ylabel(props[propIndex],fontsize=20)
    ax.tick_params(axis='x', labelsize=20)
    ax.tick_params(axis='y', labelsize=20)
    plt.grid(True)
    plt.savefig(prosFileName[propIndex]+'.png', dpi = 150)
    #plt.autoscale(enable = True, axis = 'y')
    #autoscale_y(plt)
    ax.set_xlim(250,400)
    autoscale_y(ax)
    plt.show()
    
    


quit()



