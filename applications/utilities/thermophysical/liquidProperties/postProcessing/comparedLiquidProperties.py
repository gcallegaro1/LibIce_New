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

fuel1 = "vdiNC7H16"
fuel2 = "vdiNC7H16"
fuelNames = [fuel1, fuel2]

pathNames = ["/home/tlucch/OpenFOAM/LibICE-2.2.x/applications/utilities/thermophysical/liquidProperties", "/home/tlucch/OpenFOAM/LibICE-8/applications/utilities/thermophysical/liquidProperties"]
legendNames = ["2.2.x", "8"]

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

curPath = 0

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
    localdiff = [] 
    localkappag = []
    localCpg = []
            
    allProps = []
            
    fi = open(pathNames[curPath]+"/"+name)
    
    for s in fi.readlines()[13:]:
        values = re.split(r'[\t()\n ]+', s)

        for v in range(13):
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
        localdiff.append(values[10])
        localkappag.append(values[11])
        localCpg.append(values[12])
        
        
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
    allProps.append(localdiff)
    allProps.append(localkappag)
    allProps.append(localCpg)
    
    #allProps.append(localdiff)
    #allProps.append(localkappag)
    #allProps.append(localCpg)
    
    #allProps.append(localhl)
    
    fuelProps.append(allProps)
    curPath = curPath+1

colornames = ['ro','bs','go','cs','mo','ks']
linetypes = ['-',':','--','-',':','--']
props = ['Vapor Pressure [Pa]', 'Density [kg/m3]', 'Latent heat [kJ/kg]','Heat capacity [kJ/kgK]','Viscosity [Pa s]', 'Thermal conductivity [W/mK]','Surface tension [N/m]', 'Mass diffusion coefficient', 'Gas Thermal conductivity [W/mK]', 'Gas Heat capacity [kJ/kgK]' ]
prosFileName = ['Pvap', 'Density', 'HeatOfVapour','Cp','Mu', 'Kappa','Sigma', 'Diff', 'gasKappa', 'gasCp' ]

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
        #print propValues     
        
#        plot(tempValues, propValues,   colornames[index], markersize=1, markeredgewidth=1, markeredgecolor='r', markerfacecolor='None' , linewidth=2.0, linestyle = linetypes[index], )
        plot(tempValues, propValues,   colornames[index], markersize=10, linewidth=2.0, linestyle = linetypes[index], markevery=5)

    legendStrings = legendNames
    box = ax.get_position()
    ax.set_position([box.x0-box.width*0.05, box.y0, box.width*1.1, box.height*1.05])
    ax.legend(legendStrings, loc='best')
    plt.xlabel(r'Temperature [K]',fontsize=20,fontweight='bold',fontname='Helvetica',family='sans-serif')
    plt.ylabel(props[propIndex],fontsize=20,fontweight='bold',fontname='Helvetica',family='sans-serif')
    plt.xlim(250)
    #plt.ylim(0,1)
#    plt.xlabel(r'Temperature [K]',fontsize=20)
#    plt.ylabel(props[propIndex],fontsize=20)
    ax.tick_params(axis='x', labelsize=20)
    ax.tick_params(axis='y', labelsize=20)
    plt.grid(True)
    plt.savefig(prosFileName[propIndex]+'.png', dpi = 150)
    plt.show()
    
    


quit()



