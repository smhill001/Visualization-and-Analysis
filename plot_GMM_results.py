#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Nov 16 16:04:58 2026

@author: shill
"""

from astropy.io import fits
import numpy as np
import matplotlib.pyplot as pl
from matplotlib.colors import ListedColormap 
from mpl_toolkits.axes_grid1 import make_axes_locatable
import matplotlib.ticker as mticker
from matplotlib import colors

ROI={"SED Hotspot":[98,100,61.0,2.0],
                  "SED in EZ(S)":[94,96,61.0,4.0],
                  "SED Cloud Plume":[96,97,52.0,1.5],
                  "SEB Reference":[101,102,55,8.0]
                  }

# red, green, blue, yellow, orange, pink, purple, gray
mycolors = [
    (1, 0.639, 0.639),
    (0.647, 1, 0.639),
    (0.639, 0.894, 1),
    (1, 0.996, 0.639),
    (1, 0.82, 0.639),
    (1, 0.639, 0.839),
    (0.937, 0.639, 1),
    (0.678, 0.678, 0.678),
]

n_comp = 6
cmap = ListedColormap(mycolors[:n_comp])
#cmap = ListedColormap(mycolors[:9])

darker_colors = list(map(lambda c: (c[0] - 0.2, c[1] - 0.2, c[2] - 0.2), cmap.colors))

dataobj={}
pthin="/mnt/data/Data/HST_V2 Clustering/20251016UTc-SEZ-SED-Ext/NH3_PCld/6_cl/"
pthout="/mnt/data/Data/L3 Plots/SCubed 2025/20251016UTc/"

fnin="2025-10-16T03:01:28_NH3_PCld_85-105_20-80_6_sys_1.fits"

hdulist=fits.open(pthin+fnin)
hdulist.info()
dataobj['hdr']=hdulist[0].header
dataobj['data']=hdulist[0].data
    
dataobj[1]=hdulist[1].data
dataobj[2]=hdulist[2].data
dataobj[3]=hdulist[3].data 
dataobj[4]=hdulist[4].data 
dataobj[5]=hdulist[5].data 
dataobj[6]=hdulist[6].data 
hdulist.close()

v_min, v_max = 0, n_comp
n = v_max - v_min

fig0,axs0=pl.subplots(1,1,figsize=(6,3), dpi=150, facecolor="white",
                    sharey=True,sharex=True)
#show=axs0.imshow(dataobj['data'],cmap=cmap,extent=[80,20,-15,5])

bounds = np.arange(v_min - 0.5, v_max + 0.5, 1)
print("bounds=",bounds)
norm = colors.BoundaryNorm(bounds, cmap.N)
   
masked_patch = np.ma.masked_invalid(dataobj['data'])
cmap.set_bad("black")
   
tx=np.linspace(v_max,v_min,n ,endpoint=True)

show=axs0.imshow(masked_patch,  origin='upper', interpolation = 'nearest', cmap = cmap, norm = norm,  
           extent=[80,20,-15,5],
           aspect="equal")
axs0.set_xlabel("Sys. 1 Long. (deg)")
axs0.set_ylabel("PG Lat. (deg)")
axs0.set_title("Gaussian Mixture Model - 6 Component Clusters")

# use make_axes_locatable to tie colorbar to axis

im_ratio=3

cbar_title = "Cluster Number"

divider = make_axes_locatable(axs0)
cax = divider.append_axes("right", size="2.5%", pad=0.15)

cbar = fig0.colorbar(show, cax=cax, ticks=np.arange(v_max), orientation='vertical')
cbar.set_ticklabels(np.arange(1, v_max + 1))
cbar.ax.set_ylabel(cbar_title, size=9, labelpad=5, y=0.5)

ROIcolors={"SED Hotspot":'r',
     "SED in EZ(S)":'g',
     "SED Cloud Plume":'b',
     "SEB Reference":'k'}           
for R in ROI:
    axs0.plot(np.array([ROI[R][2]+ROI[R][3],ROI[R][2]-ROI[R][3],
                  ROI[R][2]-ROI[R][3],ROI[R][2]+ROI[R][3],
                  ROI[R][2]+ROI[R][3]]),
                  90.-np.array([ROI[R][0],ROI[R][0],ROI[R][1],
                  ROI[R][1],ROI[R][0]]),ROIcolors[R],label=R)
    
axs0.legend(fontsize=7)


fig0.savefig(pthout+"GMM_map_plot.png", dpi=150)

###############################################################################
fig1,axs1=pl.subplots(3,2,figsize=(8,5), dpi=150, facecolor="white",
                    sharey=True,sharex=True)
fig1.suptitle("Cluster Membership Probabilities")

cluster_labels=['SED 5-micron Hotspot','Cloud Plume','SEB Transition','SED in EZ(S)','SEB','EZ(N) Gyre']


for i in range(0,3):
    #axs1[i,0].set_ylim(-15,5)
    axs1[i,0].set_ylabel("PG Lat. (deg)")
    for j in range(0,2):
        axs1[i,j].imshow(dataobj[2*i+j+1],cmap='afmhot',
                         extent=[80,20,-15,5])
        axs1[i,j].set_title(str(2*i+j+1)+": "+cluster_labels[2*i+j])
        if i==2:
            axs1[2,j].set_xlabel("Sys. 1 Long. (deg)")
            
fig1.savefig(pthout+"GMM_probabilities_plot.png", dpi=150)    