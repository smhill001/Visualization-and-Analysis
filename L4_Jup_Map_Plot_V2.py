import matplotlib.pyplot as pl

def ApplyContours(axs1,RGBaxs,fNH3_patch_mb,tx_fNH3,PCld_patch_mb,tx_PCld,
                  LatLims,LonLims,IRTFcollection=False,IRTFaxs='',
                  CH4889collection=False,CH4889plot=False,CH4889axs='',
                  HST=False):
    
    import plot_contours_on_patch as PC
    print("tx_fNH3",tx_fNH3)
    
    ##!!! Something weird about conventions used for LonLims for HST and SCT!!!
    ##!!! Should make this consistent
    if HST:
        Lons=[LonLims[0],LonLims[1]]
    else:
        Lons=[360-LonLims[1],360-LonLims[0]]
    temp=PC.plot_contours_on_patch(axs1[0],fNH3_patch_mb,LatLims,Lons,
                                    tx_fNH3, frmt='%3.0f', clr='k')
    temp=PC.plot_contours_on_patch(axs1[1],PCld_patch_mb,LatLims,Lons,
                                    tx_PCld, frmt='%3.0f', clr='r')
    temp=PC.plot_contours_on_patch(axs1[RGBaxs],fNH3_patch_mb,LatLims,Lons,
                                    tx_fNH3, frmt='%3.0f', clr='k')
    temp=PC.plot_contours_on_patch(axs1[RGBaxs],PCld_patch_mb,LatLims,Lons,
                                    tx_PCld, frmt='%3.0f', clr='r')
    if IRTFcollection:
        temp=PC.plot_contours_on_patch(axs1[IRTFaxs],fNH3_patch_mb,LatLims,[360-LonLims[1],360-LonLims[0]],
                                        tx_fNH3[-2:], frmt='%3.0f', clr='k')
        temp=PC.plot_contours_on_patch(axs1[IRTFaxs],PCld_patch_mb,LatLims,[360-LonLims[1],360-LonLims[0]],
                                        tx_PCld[:5], frmt='%3.0f', clr='r')
    if CH4889collection:
    #if CH4889plot:
        temp=PC.plot_contours_on_patch(axs1[CH4889axs],fNH3_patch_mb,LatLims,[360-LonLims[1],360-LonLims[0]],
                                        tx_fNH3[-2:], frmt='%3.0f', clr='k')
        temp=PC.plot_contours_on_patch(axs1[CH4889axs],PCld_patch_mb,LatLims,[360-LonLims[1],360-LonLims[0]],
                                        tx_PCld[:5], frmt='%3.0f', clr='r')

def RossbyWavePlot(collection,LonLims,CoLatLims,fNH3_patch_mb,PCld_patch_mb,figsz,pathmapplots,
                   LonSys,dataversion=2,boxcorrdegrees=5,LatSlices=[[11,8],[10,6],[6,3]]):
    

    import sys
    sys.path.append('C:/Astronomy/Projects/SAS 2021 Ammonia/Jupiter_NH3_Analysis_P3/Winds/')
    
    import numpy as np
    from matplotlib import pyplot as pl
    from Winds_1D_Zonal import _xcorr1d_circular

    LatSlices=np.array(LatSlices)
    Features=['Hot Spots','Cloud Plumes','NH3 Gyres']
    Features=['SEB Reference','SED Hot Spot','SED Cloud Plumes']
    #Features=['SED (in SEZ)','SED Cloud Plumes','SED Hotspot']
    print("LatSlices.shape()",LatSlices.shape[0])

    #######################################################################
    # Start loop over zonal (longitudinal) slices
    #######################################################################
    for i in range(0,LatSlices.shape[0]):

        figlc,axslc=pl.subplots(3,1,figsize=(figsz[0],figsz[1]), dpi=150, facecolor="white",
                              sharex=True)
        figlc.suptitle(collection)

        LatSlice=(90-CoLatLims[0])-LatSlices[i,:]
        if dataversion=='H':
            LatSlice=LatSlice*20
            lon_array=np.arange(LonLims[1],LonLims[0],-0.05)#+200
            PCldminmax=[1000,3000]
            fNH3minmax=[0,400]
            fnout=pathmapplots+collection+" HST Wave.png"
            hw_box = boxcorrdegrees*10 # 5deg = 50 pixel hw_box (2.5 deg then 2x)
        else:
            lon_array=np.arange(LonLims[1],LonLims[0],-1)
            PCldminmax=[1400,2400]
            fNH3minmax=[50,200]
            fnout=pathmapplots+collection+" SCT Wave.png"
            hw_box = boxcorrdegrees


        #######################################################################
        # PLOT FNH3 AND PCLD
        #######################################################################
        fNH3_array=np.mean(fNH3_patch_mb[LatSlice[0]:LatSlice[1],:],axis=0)
        PCld_array=np.mean(PCld_patch_mb[LatSlice[0]:LatSlice[1],:],axis=0)
        
        #!!!!!!!!! autocorrelated shift
        shift_px, peak, snr = _xcorr1d_circular(1.0/(PCld_array/np.mean(PCld_array)),
                                                fNH3_array/np.mean(fNH3_array))
        print("00000 shift_px, peak, snr=",shift_px, peak, snr)
        #axslc[i].plot(lon_array,fNH3_array,color='C2',label='fNH3')
        axslc[0].plot(lon_array,fNH3_array,color='C0',label='fNH3')
        #Shifted fNH3
        #axslc[i].plot(lon_array,np.roll(fNH3_array,-int(shift_px)),color='C0',
        #              alpha=0.3,label='fNH3 shifted '+str(-int(shift_px))+' deg')
        
        axslcp0=axslc[0].twinx()
        axslcp0.plot(lon_array,PCld_array,color='k',label='PCld')
        #axslcp.plot(lon_array,Cld_array,color='C2',label='PCld')
        axslc[0].set_ylim(fNH3minmax[0],fNH3minmax[1])
        axslcp0.set_ylim(PCldminmax[0],PCldminmax[1])
        axslcp0.invert_yaxis()
        axslc[0].legend(fontsize=8,loc='upper left',ncol=2,frameon=False)
        axslcp0.legend(fontsize=8,loc='upper right',frameon=False)
    
        axslc[0].grid(linewidth=0.2)
        axslc[0].tick_params(axis='both', which='major', labelsize=8)
        axslc[0].set_ylabel("fNH3 (ppm)",color='C0')

        axslc[0].set_xlim(LonLims[1],LonLims[0]) #For SCT convention on LonLims
        
        dataout=np.flipud(np.column_stack([lon_array,fNH3_array,PCld_array]))
        np.savetxt(fnout[:-4]+' '+str(LatSlices[i][1])+' to '+str(LatSlices[i][0])+'.csv', dataout, delimiter=',')

        axslcp0.set_ylabel("PCloud (mb)",color='k')
        axslcp0.tick_params(axis='both', which='major', labelsize=8)
        axslc[0].set_title(str(LatSlices[i][1])+" to "+str(LatSlices[i][0])+"deg PG Latitude: "+Features[i],fontsize=10)
        
        #######################################################################
        # COMPUTE NORMALIZED MEANS
        #######################################################################
        mean_fNH3 = np.nanmean(fNH3_array)
        amp_fNH3 = np.nanmax(np.abs(fNH3_array - mean_fNH3))
        norm_fnh3 = (fNH3_array - mean_fNH3) / amp_fNH3

        mean_PCld = np.nanmean(PCld_array)
        amp_PCld = np.nanmax(np.abs(PCld_array - mean_PCld))
        norm_PCld = (PCld_array - mean_PCld) / amp_PCld
        
        axslc[1].plot(lon_array,norm_fnh3,color='C0',label='fNH3')
        axslc[1].plot(lon_array,norm_PCld,color='k',label='PCld')
        axslc[1].set_ylim(-1.0,1.0)
        axslc[1].tick_params(axis='both', which='major', labelsize=8)
        axslc[1].set_title("Normalized Means")
        axslc[1].legend(fontsize=8,loc='upper left',ncol=1,frameon=False)

        #######################################################################
        # COMPUTE RESIDUALS
        #######################################################################
        resid = norm_fnh3 - norm_PCld
        
        nLons = len(lon_array) # number of columns
        
        n_steps = nLons - 2*hw_box
        cc = []#np.array(n_steps)
        
        for j in range(n_steps):
            cc.append(np.correlate(norm_fnh3[(j):(j+2*hw_box)], norm_PCld[(j):(j+2*hw_box)]))
        
        print("########## len(cc), np.max(np.abs(cc)= ",len(cc), np.nanmax(np.abs(cc)))
        cc_norm = cc / np.nanmax(np.abs(cc))

        axslc[2].plot(lon_array,resid,color='C0',label='Resid. (fNH3-PCld)')
        axslc[2].fill_between(lon_array,resid,color='C0',alpha=0.2)
        axslc[2].plot(lon_array[hw_box:(-hw_box)],cc_norm,color='k',label='Corr.coeff.')
        axslc[2].set_ylim(-1.0,1.0)
        axslc[2].tick_params(axis='both', which='major', labelsize=8)
        axslc[2].set_title("Normalized Residuals and Box Correlation")
        axslc[2].legend(fontsize=8,ncol=1,frameon=False)

        axslc[2].set_xlabel("System "+LonSys+" Longitude (deg)")
    
        Rossby=np.sin((lon_array+30)*9*np.pi/180.)*20+100
        #axslc[0].plot(lon_array,Rossby,color='k')
    
        figlc.subplots_adjust(bottom=0.07,top=0.92,left=0.10,right=0.90)

        figlc.savefig(fnout[:-4]+' '+str(LatSlices[i][1])+' to '+str(LatSlices[i][0]),dpi=150)


def figsize_and_aspect(lats,LonLims):
    aspectratio=(LonLims[1]-LonLims[0])/(lats[1]-lats[0])
    print("###############################")
    print(LonLims[1],LonLims[0],lats[1],lats[0])
    import time
    time.sleep(5)
    aspect_ratio_map = {
                        1/3.:  [2.5, 6.0],
                        1/2.:  [2.5, 6.0],
                        2/3.:  [2.5, 6.0],
                        3/4.:  [2.5, 6.0],
                        1:     [3.0, 6.0],
                        4/3.:  [3.5, 6.0],
                        3/2.:  [4.0, 6.0],
                        2:     [4.5, 6.0],
                        3:     [6.0, 6.0], #e.g. 120x360
                        4:     [7.05, 6.0],
                        6:     [8.5, 5.0],
                        9:     [10, 4.5],
                        12:    [12.0, 4.0] #e.g. 30x360
                        }
    
    #Aspect Ratio Customization
    adjust_params = {
    1/3.:  {'left': 0.21,  'bottom': 0.07, 'right': 0.79,  'top': 0.88,  'wspace': 0.0,  'hspace': 0.2},
    1/2.:  {'left': 0.21,  'bottom': 0.07, 'right': 0.79,  'top': 0.88,  'wspace': 0.0,  'hspace': 0.2},
    2/3.:  {'left': 0.21,  'bottom': 0.07, 'right': 0.79,  'top': 0.88,  'wspace': 0.0,  'hspace': 0.2},
    3/4.:  {'left': 0.21,  'bottom': 0.07, 'right': 0.79,  'top': 0.88,  'wspace': 0.0,  'hspace': 0.2},
    1:     {'left': 0.21,  'bottom': 0.07, 'right': 0.79,  'top': 0.88,  'wspace': 0.0,  'hspace': 0.2},
    4/3.:  {'left': 0.20,  'bottom': 0.07, 'right': 0.825, 'top': 0.86,  'wspace': 0.0,  'hspace': 0.2},
    3/2.:  {'left': 0.20,  'bottom': 0.07, 'right': 0.825, 'top': 0.86,  'wspace': 0.0,  'hspace': 0.2},
    2:     {'left': 0.20,  'bottom': 0.07, 'right': 0.825, 'top': 0.86,  'wspace': 0.0,  'hspace': 0.2},
    3:     {'left': 0.095, 'bottom': 0.07, 'right': 0.90,  'top': 0.88,  'wspace': 0.25, 'hspace': 0.2},
    4:     {'left': 0.035, 'bottom': 0.07, 'right': 0.94,  'top': 0.88,  'wspace': 0.25, 'hspace': 0.2},
    6:     {'left': 0.04,  'bottom': 0.08, 'right': 0.94,  'top': 0.865, 'wspace': 0.0,  'hspace': 0.2},
    9:     {'left': 0.04,  'bottom': 0.10, 'right': 0.94,  'top': 0.865, 'wspace': 0.0,  'hspace': 0.395},
    12:    {'left': 0.035, 'bottom': 0.1,  'right': 0.935, 'top': 0.84,  'wspace': 0.0,  'hspace': 0.3}
            }

    figsz = aspect_ratio_map[aspectratio]
    plot_adjust=adjust_params[aspectratio]
    
    return figsz,aspectratio,plot_adjust

def set_up_figure(figsz,collection,LonSys,RGBaxs=2):
    
    import numpy as np
    import matplotlib.pyplot as pl
    #Set up plots to be 3x1 or 4x1 if there's a 5 micron file

    rng=np.arange(0,RGBaxs+1)

    fig1,axs1=pl.subplots(rng[-1]+1,1,figsize=(figsz[0],figsz[1]), dpi=150, facecolor="white",
                          sharex=True,sharey=True)
    fig1.suptitle(collection+"\n Average")
    
    #Set up plot axes etc.
    for ix in rng:
        axs1[ix].grid(linewidth=0.2)
        axs1[ix].ylim=[-90.,90.]
        axs1[ix].xlim=[0.,360.]
        axs1[ix].set_xticks(np.linspace(450.,0.,31), minor=False)
        xticklabels=np.array(np.mod(np.linspace(450,0,31),360))
        axs1[ix].set_xticklabels(xticklabels.astype(int))
        axs1[ix].set_yticks(np.linspace(-90,90,13), minor=False)
        axs1[ix].tick_params(axis='both', which='major', labelsize=7)
        axs1[ix].set_ylabel("PG Latitude (deg)")
        #axs1[ix].set_adjustable('box') 

    fig1.text(0.99,0.01,"Dr. Steven Hill, PSI",ha='right',fontsize=10)
    axs1[RGBaxs].tick_params(axis='both', which='major', labelsize=7)
    axs1[RGBaxs].set_xlabel("Sys. "+LonSys+" Longitude (deg)",fontsize=9)
    axs1[RGBaxs].set_ylabel("PG Latitude (deg)")

    return fig1,axs1



def plot_optical_maps(LonLims,LatLims,collection,blendweightfNH3,
                      blendweightPCloud,blendweightTime,blendRGBweight,
                      ctbls,variance,fracfNH3,fracPCloud,RGBaxs,LonSys):
    """
    

    Parameters
    ----------
    LonLims : TYPE
        DESCRIPTION.
    LatLims : TYPE
        DESCRIPTION.
    collection : TYPE
        DESCRIPTION.
    blendweightfNH3 : TYPE
        DESCRIPTION.
    blendweightPCloud : TYPE
        DESCRIPTION.
    blendweightTime : TYPE
        DESCRIPTION.
    blendRGBweight : TYPE
        DESCRIPTION.
    ctbls : TYPE
        DESCRIPTION.
    variance : TYPE
        DESCRIPTION.
    fracfNH3 : TYPE
        DESCRIPTION.
    fracPCloud : TYPE
        DESCRIPTION.
    RGBaxs : TYPE
        DESCRIPTION.

    Returns
    -------
    fig1 : TYPE
        DESCRIPTION.
    fig2 : TYPE
        DESCRIPTION.
    axs1 : TYPE
        DESCRIPTION.
    axs2 : TYPE
        DESCRIPTION.
    fNH3_patch_mb : TYPE
        DESCRIPTION.
    PCld_patch_mb : TYPE
        DESCRIPTION.
    RGB_patch : TYPE
        DESCRIPTION.
    tx_fNH3 : TYPE
        DESCRIPTION.
    tx_PCld : TYPE
        DESCRIPTION.
    fNH3low : TYPE
        DESCRIPTION.
    fNH3high : TYPE
        DESCRIPTION.
    PCldlow : TYPE
        DESCRIPTION.
    PCldhigh : TYPE
        DESCRIPTION.
    blendweightTime_patch : TYPE
        DESCRIPTION.
    aspectratio : TYPE
        DESCRIPTION.
    RGB4Display : TYPE
        DESCRIPTION.
    RGBaxs : TYPE
        DESCRIPTION.

    """
    #import pylab as pl
    import numpy as np
    import plot_patch as PP
    import make_patch as MP
    #import map_cloudsurface as msurf
    
    ###########################################################################
    #BEGIN PLOTTING
    ###########################################################################
    # Determine figure size (inches) based on aspect ratio of data set
    figsz,aspectratio,plot_adjust = figsize_and_aspect(LatLims,LonLims)
    if RGBaxs==4:
        figsz[1]=figsz[1]*1.36
        
    ###########################################################################
    # Set up default ranges for clouds and ammonia. (If generalized for L2 data
    # will need to add EW ranges for NH3 and CH4). This code could be
    # simplified if I retire the "jet" color table.
    ctbl_settings = {
                    "jet": (70, 140, 1200, 2000),
                    "terrain_r": (60, 160, 1400, 2200),
                    "gray": (60, 160, 1400, 2200)
                }
                
    if ctbls[0] in ctbl_settings:
        fNH3low, fNH3high, PCldlow, PCldhigh = ctbl_settings[ctbls[0]]

    fig1,axs1=set_up_figure(figsz,collection,LonSys,RGBaxs=RGBaxs)
    ###########################################################################    
    #NH3 patch plot
    print("###############")
    print([360-LonLims[1],360-LonLims[0]])
    print(LatLims)
    fNH3_patch_mb=MP.make_patch(blendweightfNH3,LatLims,[360-LonLims[1],360-LonLims[0]],
                                     180,180)
    cbttl="Mean="+str(np.mean(fNH3_patch_mb))[:3]+" $\pm$ "+str(np.std(fNH3_patch_mb))[:2]
    fNH3_patch_mb,vn,vx,tx_fNH3,cbar=PP.plot_patch(fNH3_patch_mb,LatLims,[360-LonLims[1],360-LonLims[0]],
                                     180,180,ctbls[0],
                                     axs1[0],'%3.2f',n=6,
                                     vn=fNH3low,
                                     vx=fNH3high,
                                     cbar_title=cbttl)
    
    
    axs1[0].set_title('fNH3 (ppm)',fontsize=10)
    ###########################################################################
    # Add 6 degree FWHM resolution circle to NH3 plot   
    theta = np.linspace(0, 2*np.pi, 100) 
    r=3 #degrees radius seeing circle (FWHM)
    lonres=LonLims[1]-1.5*r
    print("############################# LonLims[1]-LonLims[0]=",LonLims[1]-LonLims[0])
    x = lonres+r*np.cos(theta)
    y = (90-LatLims[0])-1.5*r+r*np.sin(theta)
    axs1[0].plot(x,y,'k',clip_on=False)

    ###########################################################################
    #PCloud patch plot
    PCld_patch_mb=MP.make_patch(blendweightPCloud,LatLims,
                                [360-LonLims[1],360-LonLims[0]],180,180)
    cbttl="Mean = "+str(np.mean(PCld_patch_mb))[:4]+" $\pm$ "+str(np.std(PCld_patch_mb))[:3]

    PCld_patch_mb,vn,vx,tx_PCld,cbar=PP.plot_patch(PCld_patch_mb,LatLims,
                                              [360-LonLims[1],360-LonLims[0]],
                                              180,180,ctbls[1],
                                              axs1[1],'%3.2f',n=5,
                                              vn=PCldlow,
                                              vx=PCldhigh,
                                              cbar_title=cbttl,cbar_reverse=True)
    axs1[1].set_title('PCloud (mbar)',fontsize=10)
    
    blendweightTime_patch=MP.make_patch(blendweightTime,LatLims,
                                        [360-LonLims[1],360-LonLims[0]],
                                        180,180)

    ###########################################################################
    #Supports "Find local extrema - Without the NaN it messes up the graphics
    fNH3_patch_mb[np.where(fNH3_patch_mb==0)]=np.nan
    PCld_patch_mb[np.where(PCld_patch_mb==0)]=np.nan


    ###########################################################################
    # Done with IRTF branch, now, finally, do the RGB context image
    ###########################################################################
    RGB_patch=MP.make_patch(blendRGBweight,LatLims,[360-LonLims[1],360-LonLims[0]],
                            180,180)
    RGB4Display=np.power(np.array(RGB_patch).astype(float),1.0)
    show=axs1[RGBaxs].imshow(RGB4Display,
               extent=[LonLims[1],LonLims[0],90-LatLims[1],
                       90-LatLims[0]],
                       aspect="equal")

    im_ratio = RGB_patch.shape[0]/RGB_patch.shape[1]
    cbar = pl.colorbar(show, 
               orientation='vertical',cmap='gist_heat',
               ax=axs1[RGBaxs],fraction=0.046*im_ratio, pad=0.05)
    cbar.ax.tick_params(labelsize=6,color="k")#if iSession >1:
    cbar.ax.set_visible(False)

    ###########################################################################
    #PLOT variance of NH3 and PCld blended maps
    ###########################################################################
    if variance:
        fig2,axs2=set_up_figure(figsz,collection,LonSys,RGBaxs=RGBaxs)
    
        print("###############")
        print([360-LonLims[1],360-LonLims[0]])
        fracfNH3_patch_mb=MP.make_patch(fracfNH3,LatLims,[360-LonLims[1],360-LonLims[0]],
                                         180,180)

        fracfNH3_patch_mb,vn,vx,tx_fNH3frac=PP.plot_patch(fracfNH3_patch_mb,LatLims,[360-LonLims[1],360-LonLims[0]],
                                         180,180,"jet",
                                         axs2[0],'%3.2f',n=6,vn=0,vx=0.5,
                                         cbar_title="")
        print("vn,vx,tx_fNH3",vn,vx,tx_fNH3)
        axs2[0].set_title('fNH3 (fractional '+r'$\sigma$'+')',fontsize=10)
    
        fracPCld_patch_mb=MP.make_patch(fracPCloud,LatLims,[360-LonLims[1],360-LonLims[0]],
                                        180,180)

        fracPCld_patch_mb,vn,vx,tx_PCldfrac=PP.plot_patch(fracPCld_patch_mb,LatLims,[360-LonLims[1],360-LonLims[0]],
                                         180,180,"jet",
                                         axs2[1],'%3.2f',n=6,vn=0,vx=0.25,
                                         cbar_title="")
        axs2[1].set_title('PCloud (fractional '+r'$\sigma$'+')',fontsize=10)

        show=axs2[RGBaxs].imshow(RGB4Display,
                   extent=[LonLims[1],LonLims[0],90-LatLims[1],
                           90-LatLims[0]],
                           aspect="equal")
        cbar = pl.colorbar(show, 
                   orientation='vertical',cmap='gist_heat',
                   ax=axs2[RGBaxs],fraction=0.046*im_ratio, pad=0.05)
        cbar.ax.tick_params(labelsize=6,color="k")#if iSession >1:
        cbar.ax.set_visible(False)
        
    else:
        fig2,axs2=False,False
                
    return fig1,fig2,axs1,axs2,fNH3_patch_mb,PCld_patch_mb,RGB_patch,tx_fNH3,tx_PCld,\
        fNH3low,fNH3high,PCldlow,PCldhigh,blendweightTime_patch,aspectratio,\
        RGB4Display,RGBaxs,plot_adjust
            
def plot_5u_map(blendweightIRTF,LonLims,LatLims,axs1,axs2,variance,fracIRTF,IRTFaxs):
    import numpy as np
    import make_patch as MP
    import plot_patch as PP
    ###########################################################################
    #PLOT IRTF data
    ###########################################################################
    print("IN IRTF PLOT ######################")
    IRTF_patch=MP.make_patch(np.log10(blendweightIRTF,where=blendweightIRTF > 0),LatLims,
                             [360-LonLims[1],360-LonLims[0]],180,180)

    IRTF_patch,vn,vx,tx_IRTF=PP.plot_patch(IRTF_patch,LatLims,[360-LonLims[1],360-LonLims[0]],
                                     180,180,"gist_heat",
                                     axs1[IRTFaxs],'%3.2f',n=5,vn=1.5,vx=3.5,
                                     cbar_title="")
    axs1[IRTFaxs].set_title('IRTF',fontsize=10)

    if variance:
        fracIRTF_patch=MP.make_patch(fracIRTF,LatLims,[360-LonLims[1],360-LonLims[0]],
                                        180,180)

        fracIRTF_patch,vn,vx,tx_PCld=PP.plot_patch(fracIRTF_patch,LatLims,[360-LonLims[1],360-LonLims[0]],
                                         180,180,"jet",
                                         axs2[IRTFaxs],'%3.2f',n=6,vn=0,vx=0.50,
                                         cbar_title="")
        axs2[IRTFaxs].set_title('IRTF',fontsize=10)
        
    return

def plot_JALPO_map(blendweightCH4889,LonLims,LatLims,axs1,axs2,variance,CH4889axs):
    import numpy as np
    import make_patch as MP
    import plot_patch as PP
    ###########################################################################
    #PLOT IRTF data
    ###########################################################################
    CH4889_patch=MP.make_patch(blendweightCH4889,LatLims,
                               [360-LonLims[1],360-LonLims[0]],180,180)

    CH4889_patch,vn,vx,tx_889=PP.plot_patch(CH4889_patch,LatLims,[360-LonLims[1],360-LonLims[0]],
                                     180,180,"gray",axs1[CH4889axs],'%3.2f',
                                     n=5,vn=1,vx=256.0,cbar_title="")
    
    axs1[CH4889axs].set_title('889CH4',fontsize=10)

    if variance:
        frac889_patch=np.zeros(CH4889_patch.shape)

        frac889_patch,vn,vx,tx_PCld=PP.plot_patch(frac889_patch,LatLims,
                                         [360-LonLims[1],360-LonLims[0]],
                                         180,180,"jet",axs2[CH4889axs],'%3.2f',
                                         n=6,vn=0,vx=0.50,cbar_title="")
        axs2[CH4889axs].set_title('889CH4',fontsize=10)
        
    return

def make_bare_map(blendweight,ctbl,low,high,pathmapplots,collection,LonSys,env_data_type):
    """
    Make a PNG bare map from 0-360 longitude and -90 to +90 latitude for 
    projection and animation using WinJUPOS.

    Parameters
    ----------
    blendweight : TYPE
        DESCRIPTION.
    ctbl : TYPE
        DESCRIPTION.
    low : TYPE
        DESCRIPTION.
    high : TYPE
        DESCRIPTION.
    pathmapplots : TYPE
        DESCRIPTION.
    collection : TYPE
        DESCRIPTION.
    LonSys : TYPE
        DESCRIPTION.

    Returns
    -------
    None.

    """
    #import pylab as pl
    figpngfNH3,axspngfNH3=pl.subplots(1,figsize=(2.4,1.2), dpi=150, facecolor="black")
    axspngfNH3 = figpngfNH3.add_axes([0, 0, 1, 1],facecolor='black')
    axspngfNH3.imshow(blendweight,ctbl,vmin=low,vmax=high)
    axspngfNH3.axis('off')
    figpngfNH3.patch.set_facecolor('black')
    figpngfNH3.savefig(pathmapplots+collection+" "+env_data_type+" Mean Sys"+LonSys+" baremap.png",dpi=150)
    pl.show()
    
def L4_Jup_Map_Plot_V2(collection="20240129-20240202",IRTFcollection='20240205-20240205',
                    CH4889collection="20240131-20240201",LonSys='1',
                      LatLims=[0,180],LonLims=[0,360],figsz=[6.0,6.0],ROI=False,
                      variance=False,localmax=False,segment=False,
                      proj='AGU2025',ctbls=['terrain_r','Blues'],
                      cont=False,bare_maps=False,cb=False,
                      axNH3=False,axCH4=False,axRGB=False,axIRTF=False,
                      axCH4889=False,axNH3vCloud=False,axNH3vIRTF=False,
                      axIRTFvPCld=False,ax889vPCld=False,counter=0,countmax=0,
                      waveplot=False,meridplot=False,CH4889plot=False,
                      surfplot=False,L3style=False,smoothcont=0,dataversion=2):
    """
    Main program for making plots of blended, contiguous maps, including
    analysis tools and overplotting

    Parameters
    ----------
    collection : TYPE, optional
        DESCRIPTION. The default is "20240129-20240202".
    IRTFcollection : TYPE, optional
        DESCRIPTION. The default is '20240205-20240205'.
    CH4889collection : TYPE, optional
        DESCRIPTION. The default is "20240131-20240201".
    LonSys : TYPE, optional
        DESCRIPTION. The default is '1'.
    LatLims : TYPE, optional
        DESCRIPTION. The default is [0,180].
    LonLims : TYPE, optional
        DESCRIPTION. The default is [0,360].
    figsz : TYPE, optional
        DESCRIPTION. The default is [6.0,6.0].
    ROI : TYPE, optional
        DESCRIPTION. The default is False.
    variance : TYPE, optional
        DESCRIPTION. The default is False.
    localmax : TYPE, optional
        DESCRIPTION. The default is False.
    segment : TYPE, optional
        DESCRIPTION. The default is False.
    proj : TYPE, optional
        DESCRIPTION. The default is 'AGU2025'.
    ctbls : TYPE, optional
        DESCRIPTION. The default is ['terrain_r','Blues'].
    cont : TYPE, optional
        DESCRIPTION. The default is False.
    bare_maps : TYPE, optional
        DESCRIPTION. The default is False.
    cb : TYPE, optional
        DESCRIPTION. The default is False.
    axNH3 : TYPE, optional
        DESCRIPTION. The default is False.
    axCH4 : TYPE, optional
        DESCRIPTION. The default is False.
    axRGB : TYPE, optional
        DESCRIPTION. The default is False.
    axIRTF : TYPE, optional
        DESCRIPTION. The default is False.
    axCH4889 : TYPE, optional
        DESCRIPTION. The default is False.
    axNH3vCloud : TYPE, optional
        DESCRIPTION. The default is False.
    axNH3vIRTF : TYPE, optional
        DESCRIPTION. The default is False.
    axIRTFvPCld : TYPE, optional
        DESCRIPTION. The default is False.
    ax889vPCld : TYPE, optional
        DESCRIPTION. The default is False.
    counter : TYPE, optional
        DESCRIPTION. The default is 0.
    countmax : TYPE, optional
        DESCRIPTION. The default is 0.

    Returns
    -------
    None.

    """

    import sys
    import os
    import socket

    os.chdir('/mnt/data/git_repos/Visualization-and-Analysis')
    #import plot_profile_scatter as pps
    hostname = socket.gethostname()
    from config_VA import Host_path, Profile_code

    sys.path.append(Profile_code[hostname])
    sys.path.append('./Services')
    sys.path.append('./Maps')
    import make_patch as MP
    import numpy as np
    #import plot_contours_on_patch as PC #!!!! Disabled - need to make compatible with Apply Contours and imports
    import plot_patch as PP
    import make_lat_lon_str as MLLS
    import matplotlib.pyplot as pl
    import map_cloudsurface as msurf
    import map_and_context as mac
    import map_and_scatter as mas
    import read_fits_V2 as RF2
    import find_extrema as FX
    #import find_blob #!!!!!!!!Has to be commented out when running from L4_Jup_Map_Plot_V2, but commented IN when running from L4_map_script
    #import plot_roi_scatter as prs


    latstr,lonstr=MLLS.make_lat_lon_str(LatLims,LonLims)
    #path="C:/Astronomy/Projects/SAS 2021 Ammonia/Jupiter_NH3_Analysis_P3/Studies/"+proj+"/"
    pathmapplots=Host_path[hostname]+'/L4 Plots/'+proj+'/'
    if not os.path.exists(pathmapplots):
        os.makedirs(pathmapplots)


    if IRTFcollection and CH4889collection:
    #if IRTFcollection and CH4889plot:
        RGBaxs=4
        IRTFaxs=2
        CH4889axs=3
    elif IRTFcollection:
        RGBaxs=3
        IRTFaxs=2
    elif CH4889collection:
    #elif CH4889plot:
        RGBaxs=3
        CH4889axs=2
    else:
        RGBaxs=2
    print()
    print("####### LonSys,collection,IRTFcollection,CH4889collection",
          LonSys,collection,IRTFcollection,CH4889collection)
    print()
    ###########################################################################
    # READ L4 BLENDED MAPS (fNH3, PCld, and IGB)
    blendweightfNH3,fNH3stdv,fNH3frac,blendweightfNH3time,fNH3hdr,\
        blendweightPCloud,PCldstdv,PCldfrac,blendweightPCldtime,PCldhdr,\
        blendRGBweight,RGBstdv,RGBfrac,RGBtime,RGBhdr,\
        blendweightIRTF,IRTFstdv,IRTFfrac,IRTFtime,blendweightCH4889=\
        RF2.read_fits_map_L4(LonSys,collection=collection,
                              collectionIRTF=IRTFcollection,
                              collection889CH4=CH4889collection)

    ###########################################################################
    # PLOT L4 BLENDED MAPS (fNH3, PCld, and IGB)
    fig1,fig2,axs1,axs2,fNH3_patch_mb,PCld_patch_mb,RGB_patch,tx_fNH3,tx_PCld,\
        fNH3low,fNH3high,PCldlow,PCldhigh,blendweightTime_patch,aspectratio,\
            RGB4Display,RGBaxs,plot_adjust=\
                plot_optical_maps(LonLims,LatLims,
                              collection,blendweightfNH3,
                              blendweightPCloud,
                              blendweightfNH3time,
                              blendRGBweight,
                              ctbls,variance,
                              fNH3frac,PCldfrac,RGBaxs,LonSys)

    if IRTFcollection:
        plot_5u_map(blendweightIRTF,LonLims,LatLims,axs1,axs2,variance,IRTFfrac,IRTFaxs)

    if CH4889collection:
    #if CH4889plot:
        plot_JALPO_map(blendweightCH4889,LonLims,LatLims,axs1,axs2,variance,CH4889axs)

    if L3style:
        amfdata=1.0#(1.0/sza+1.0/eza)/2.0
        coef=[0,0]
        figxy=[8.0,4.0]
        LonRng=(LonLims[1]-LonLims[0])/2.
        PlotCM=np.mean(LonLims)
        showbands=False
        FiveMicron=False #!!!! Will need to fix this when I start including 5-micron data again -SMH 3/13/2026
        print(RGBhdr["DATE-OBS"][0:10]+'-'+ \
            RGBhdr["DATE-OBS"][11:13]+RGBhdr["DATE-OBS"][14:16]+'_')
        print("############## ",str(float(RGBhdr["DATE-OBS"][17:19])/60.)[2])
        RGBtimeformated=RGBhdr["DATE-OBS"][0:10]+'-'+ \
            RGBhdr["DATE-OBS"][11:13]+RGBhdr["DATE-OBS"][14:16]+'_'+ \
                str(float(RGBhdr["DATE-OBS"][17:19])/60.)[2]
        ###########################################################################
        ## Just RGB and Abundance
        ###########################################################################
        #cbttl="Mean="+str(np.mean(fNH3_patch_mb))[:3]+" $\pm$ "+str(np.std(fNH3_patch_mb))[:2]
        fNH3_patch_mb,TestfNH3,tx_fNH3,fnNH3,RGB4Display=mac.map_and_context(blendweightfNH3,
                                                           fNH3hdr["DATE-OBS"],fNH3hdr["BUNIT"],fNH3hdr["FILENAME"],
                                                           blendRGBweight,RGBtimeformated,
                                                           LonSys,LatLims,LonLims,
                                                           LonRng,PlotCM,
                                                           amfdata,coef[0],fNH3low,fNH3high,
                                                           showbands,FiveMicron,figxy,
                                                           ctbls[0],pathmapplots,Level='L3',cont=cont,
                                                           suptitle="Ammonia Mole Fraction",
                                                           cbar_title="Ammonia Mole Fraction (ppm)",
                                                           ROI=ROI,smoothcont=smoothcont)
        
    
        ###########################################################################
        ## Just RGB and Cloud Pressure
        ###########################################################################
        PCld_patch,TestPCld,tx_PCld,fnPCld,RGB4Display=mac.map_and_context(blendweightPCloud,
                                                            PCldhdr["DATE-OBS"],PCldhdr["BUNIT"],PCldhdr["FILENAME"],
                                                            blendRGBweight,RGBtimeformated,
                                                            LonSys,LatLims,LonLims,
                                                            LonRng,PlotCM,
                                                            amfdata,coef[1],PCldlow,PCldhigh,
                                                            showbands,FiveMicron,figxy,
                                                            ctbls[1],pathmapplots,Level='L3',cont=cont,
                                                            suptitle="Cloud Top Pressure",
                                                            cbar_rev=True,
                                                            cbar_title="Cloud Top Pressure (mb)",
                                                            ROI=ROI,smoothcont=smoothcont)        

        print("############### L4 fNH3_patch_mb,PCld_patch_mb= ",fNH3_patch_mb.shape,PCld_patch_mb.shape)
        dateobs,roilabel,mean1,stdv1,mean2,stdv2,meanamf=\
                mas.map_and_scatter(fNH3_patch_mb,PCld_patch,blendweightPCloud,blendweightfNH3time,LonSys,
                LatLims,LonLims,LonRng,PlotCM,fnNH3,
                amfdata,coef[0],tx_fNH3,fNH3low,fNH3high,PCldlow,PCldhigh,
                figxy,ctbls[1],pathmapplots,"PCloud & fNH3 (contours)",
                "PCloud vs fNH3",Level='L3',cbar_rev=True,cbar_title="Cloud-top Pressure (mb)",
                axis_inv=True,ROI=ROI,cont=cont,dataversion=dataversion)


    ###########################################################################
    # OVERPLOT CONTOURS
    ###########################################################################
    if cont:
        ApplyContours(axs1,RGBaxs,fNH3_patch_mb,tx_fNH3,PCld_patch_mb,tx_PCld,
                          LatLims,LonLims,IRTFcollection=False,IRTFaxs='',
                          CH4889plot=False,CH4889axs='')
        
    axs1[RGBaxs].set_title('RGB Context',fontsize=10)
    
    ###########################################################################

    fig1.subplots_adjust(**plot_adjust)     
    if variance:
        fig2.subplots_adjust(**plot_adjust)     

    if IRTFcollection and CH4889collection:
        
        axs1[3].set_title("CH4 889 nm",fontsize=8)
        axs1[4].set_title("RGB Context Image",fontsize=8)

        #box2 = axs1[2].get_position()
        #axs1[2].set_position([box2.x0-0.0, box2.y0-0.0, box2.width * 0.95, box2.height * 1.07])
        #box3 = axs1[3].get_position()
        #axs1[3].set_position([box3.x0-0.0, box3.y0-0.0, box3.width * 1.0, box3.height * 1.07])
        #box4 = axs1[4].get_position()
        #axs1[4].set_position([box4.x0+0.085, box4.y0-0.0, box4.width * 1.0, box4.height * 1.07])

    if ROI:
        for R in ROI:
            print("###################### R=",R)
            ##!!!! This color section was custom created for the NEZ ROIs 
            clr='C0'
            if "NH3" in R:
                clr='k'
            if "Plume" in R:
                clr='r'
            if "NEDF" in R:
                clr='y'
            if "NEB ref" in R:
                clr='brown'
            for iax in range(0,3):
                axs1[iax].plot(np.array([ROI[R][2]+ROI[R][3],ROI[R][2]-ROI[R][3],
                              ROI[R][2]-ROI[R][3],ROI[R][2]+ROI[R][3],
                              ROI[R][2]+ROI[R][3]]),
                              90.-np.array([ROI[R][0],ROI[R][0],ROI[R][1],
                              ROI[R][1],ROI[R][0]]),color=clr)
    if variance and ROI:
        for R in ROI:
            for iax in range(0,3):
                axs2[iax].plot(np.array([ROI[R][2]+ROI[R][3],ROI[R][2]-ROI[R][3],
                              ROI[R][2]-ROI[R][3],ROI[R][2]+ROI[R][3],
                              ROI[R][2]+ROI[R][3]]),
                              90.-np.array([ROI[R][0],ROI[R][0],ROI[R][1],
                              ROI[R][1],ROI[R][0]]))

    ###########################################################################
    # SURFACE PLOTS FOR OPTICAL DATA
    ###########################################################################
    #path="C:/Astronomy/Projects/SAS 2021 Ammonia/Jupiter_NH3_Analysis_P3/Studies/"+proj+"/"
    if surfplot:
        msurf.map_cloudsurface(PCld_patch_mb,fNH3_patch_mb,RGB4Display,
                               False,False,False,
                               LonSys,LatLims,[360-LonLims[1],360-LonLims[0]],
                               180,180,pathmapplots)

    ###########################################################################
    # WRITE LOCAL MAX AND MINS TO FILE
    ###########################################################################
    if localmax:
        print("IN LOCAL MAX")
        ###########################################################################
        # Call the function
        # !!!!!!!NEED FIX FOR ADDITIONAL AXES, E.G., 5um and 889CH4

        results_extrema = FX.process_extrema({
            "NH3": fNH3_patch_mb,
            "PCloud": PCld_patch_mb,
            #"RGB": np.mean(RGB_patch,axis=2)
            "RGB":RGB_patch[:,:,0]
        }, blendweightTime_patch, LatLims, LonLims)

        output_filename=pathmapplots+collection+" Mean Sys"+LonSys+" "+lonstr+" "+latstr+" extrema.csv"
        FX.export_extrema_to_csv(results_extrema, output_filename)
        FX.extrema_overplot_all(results_extrema,axes = {'axNH3': axs1[0], 
                                                        'axCH4': axs1[1], 
                                                        'axRGB': axs1[2]})

    ###########################################################################
    # Find 'blob' regions
    # !!!!! NEED FIX FOR ADDITIONAL AXES, E.G., 5um and 889CH4
    ###########################################################################
    if segment:
        #NH3thresh=135 #standard value
        NH3thresh=145 #alt value
        Cloudthresh=1800
        #NEDFthresh=1950
        NEDFthresh=2030
        fNH3_mask, labeled_fNH3, props_fNH3= \
            find_blob.process_blob(fNH3_patch_mb, PCld_patch_mb, LatLims, LonLims, 
                            timearray=blendweightTime_patch,
                            threshold_abs=NH3thresh, mode='max')
        print("******************")
        print("fNH3_mask.shape=",fNH3_mask.shape)
        Plum_mask, labeled_Plum, props_Plum= \
            find_blob.process_blob(PCld_patch_mb, fNH3_patch_mb, LatLims, LonLims, 
                            timearray=blendweightTime_patch, 
                            threshold_abs=Cloudthresh, mode='min')
        
        NEDF_mask, labeled_NEDF, props_NEDF= \
            find_blob.process_blob(PCld_patch_mb, fNH3_patch_mb, LatLims, LonLims, 
                            timearray=blendweightTime_patch, 
                            threshold_abs=NEDFthresh, mode='max')
        
        find_blob.export_regions_to_csv(props_fNH3, NH3thresh, 
                                 pathmapplots+collection+" Mean Sys"+LonSys+" "+lonstr+" "+latstr+" blobs "+str(NH3thresh)+" fNH3.csv")
        find_blob.export_regions_to_csv(props_Plum, Cloudthresh, 
                                 pathmapplots+collection+" Mean Sys"+LonSys+" "+lonstr+" "+latstr+" blobs "+str(Cloudthresh)+" Plum.csv")
        find_blob.export_regions_to_csv(props_NEDF, NEDFthresh, 
                                 pathmapplots+collection+" Mean Sys"+LonSys+" "+lonstr+" "+latstr+" blobs "+str(NEDFthresh)+" NEDF.csv")
        print("$$$$$$$$$$$$$$$$$$$$$$$$$",LatLims,LonLims)

        find_blob.plot_regions_on_axis(axs1[2], labeled_fNH3, props_fNH3,
                                lon_lims=LonLims,LatLims=LatLims,
                                plot_contours=False, plot_masks=True,
                                plot_labels=False,contour_color='C0')
        find_blob.plot_regions_on_axis(axs1[2], labeled_Plum, props_Plum,
                                lon_lims=LonLims,LatLims=LatLims,
                                plot_contours=False, plot_masks=True,
                                plot_labels=False, contour_color='white')
        find_blob.plot_regions_on_axis(axs1[2], labeled_NEDF, props_NEDF,
                                lon_lims=LonLims,LatLims=LatLims,
                                plot_contours=False, plot_masks=True,
                                plot_labels=False, contour_color='black')

    fig1.savefig(pathmapplots+collection+" Mean Sys"+LonSys+" "+lonstr+" "+latstr+" map.png",dpi=300)
    if variance:
        fig2.savefig(pathmapplots+collection+" Stdv Sys"+LonSys+" "+lonstr+" "+latstr+" map.png",dpi=300)
    #End of main map plots
    ###########################################################################
    ###########################################################################
    # WRITE BARE MAPS FOR ANIMATIONS ETC
    ###########################################################################
    if bare_maps:
        temp=make_bare_map(blendweightfNH3,ctbls[0],fNH3low,fNH3high,pathmapplots,collection,LonSys,"fNH3")
        temp=make_bare_map(blendweightPCloud,ctbls[1],PCldlow,PCldhigh,pathmapplots,collection,LonSys,"PCld")
        temp=make_bare_map(RGB4Display,ctbls[0],PCldlow,PCldhigh,pathmapplots,collection,LonSys,"RGB")
        if IRTFcollection:
            temp=make_bare_map(np.log10(blendweightIRTF),'gist_heat',1.0,3.0,pathmapplots,collection,LonSys,"IRTF")       

    ###########################################################################
    # Meridional Profiles
    ###########################################################################
    print("############### Before Computing Meridian Plots, meridplot=",meridplot)
    if meridplot:
        print("############### Computing Meridian Plots")
        #! Set up belt and zone boundaries (need to make this a common service!)             
        belt={"SSTB":[-39.6,-36.2],
              "STB":[-32.4,-27.1],
              "SEB":[-19.7,-7.2],
              "NEB":[6.9,17.4],
              "NTB":[24.2,31.4],
              "NNTB":[35.4,39.6]}
        
        zone={"STZ":[-36.2,-32.4],
              "STrZ":[-27.1,-19.7],
              "EZ":[-7.2,6.9],
              "NTrZ":[17.4,24.2],
              "NTZ":[31.4,35.4]}
    
        rngprofileplots=np.arange(0,RGBaxs)
        Coords=np.linspace(-89.5,89.5,180)
            
        arrays=[blendweightfNH3,blendweightPCloud]
        if blendweightIRTF.any():
            arrays=[blendweightfNH3,blendweightPCloud,blendweightIRTF]
            if blendweightCH4889.any():
                arrays=[blendweightfNH3,blendweightPCloud,blendweightIRTF,blendweightCH4889]
        elif blendweightCH4889.any():
            arrays=[blendweightfNH3,blendweightPCloud,blendweightCH4889]
    
        # 0. Convert zeros to NaNs first
        arrays = [np.where(arr == 0, np.nan, arr) for arr in arrays]
        # 1. Build a combined mask: True where ANY array has a NaN
        mask_any_nan = np.any([np.isnan(arr) for arr in arrays], axis=0)
        # 2. Apply the mask using masked arrays
        masked_arrays = [np.ma.array(arr, mask=mask_any_nan) for arr in arrays]
        # 3. Compute row-wise mean (axis=1), ignoring masked values
        means = [ma.mean(axis=1) for ma in masked_arrays]
        stdvs = [ma.std(axis=1) for ma in masked_arrays]
    
        figmp,axsmp=pl.subplots(rngprofileplots[-1]+1,1,figsize=(6,6), dpi=150, facecolor="white",
                              sharex=True)
        figmp.suptitle("Multi-parameter Meridional Profiles")
        blendweightfNH3nan=np.where(blendweightfNH3==0.0,np.nan,blendweightfNH3)
        
        axsmp[0].plot(Coords,means[0][::-1],color='C0')
        axsmp[0].fill_between(Coords, means[0][::-1]-stdvs[0][::-1], 
                              means[0][::-1]+stdvs[0][::-1],alpha=0.1,color='C0')
        axsmp[0].set_ylim(60,160)
    
        blendweightPCldnan=np.where(blendweightPCloud==0.0,np.nan,blendweightPCloud)
        axsmp[1].plot(Coords,means[1][::-1],color='C0')
        axsmp[1].fill_between(Coords, means[1][::-1]-stdvs[1][::-1], 
                              means[1][::-1]+stdvs[1][::-1],alpha=0.1,color='C0')
        axsmp[1].set_ylim(1400,2000)
        
        if blendweightIRTF.any() and IRTFcollection:
            print("&&&&&&&&& IRTFcollection,blendweightIRTF.any()=",IRTFcollection,blendweightIRTF.any())
            axs5um=axsmp[1].twinx()
            axs5um.plot(Coords,np.log10(means[2][::-1]),color='C1')
            axs5um.fill_between(Coords, np.log10(np.maximum(means[2][::-1]-stdvs[2][::-1],0.001)), 
                                  np.log10(means[2][::-1]+stdvs[2][::-1]),alpha=0.1,color='C1')
        
            axs5um.set_ylim(1,3)
            axs5um.tick_params(axis='y',labelsize=8)
            axs5um.set_ylabel("5-um Radiance (Log10)",fontsize=8)
        
    
            blendweightIRTFnan=np.where(blendweightIRTF==0.0,np.nan,blendweightIRTF)
            #axsmp[2].plot(np.nanmean(np.log10(blendweightIRTFnan),axis=1))
            axsmp[2].plot(Coords,np.log10(means[2][::-1]),color='C1')
            axsmp[2].fill_between(Coords, np.log10(np.maximum(means[2][::-1]-stdvs[2][::-1],0.001)), 
                                  np.log10(means[2][::-1]+stdvs[2][::-1]),alpha=0.1,color='C1')
            axsmp[2].set_ylim(1,3)
    
        if blendweightCH4889.any() and CH4889collection: 
            blendweightCH4889nan=np.where(blendweightCH4889==0.0,np.nan,blendweightCH4889)
            #axsmp[3].plot(np.nanmean(blendweightCH4889nan,axis=1))
            
            #!!!!Need to fix indexing of means when IRTF is missing (s/b 2 instead of 3
            axsmp[3].plot(Coords,means[3][::-1],color='C0')
            axsmp[3].fill_between(Coords, means[3][::-1]-stdvs[3][::-1], 
                                  means[3][::-1]+stdvs[3][::-1],alpha=0.1,color='C0')
        
            axsmp[3].set_ylim(50,200)
            #axsmp[3].set_ylim(-90,90)
        axsmp[RGBaxs-1].set_xlim(-30,30)
        
        plot_titles=["Ammonia Abundance "+collection,"Cloud Pressure "+collection,
                     "5-um Radiance "+str(IRTFcollection),"Methane CH4 Radiance "+str(CH4889collection)]
        ylabels=["fNH3 (ppm)","Cloud Pressure (mbar)","5-um Radiance (log10)","889nm CH4 Radiance"]
        count=0
        for a in axsmp:
            a.tick_params(axis='x',labelsize=8)
            a.tick_params(axis='y',labelsize=8)
            a.set_ylabel(ylabels[count],fontsize=8)
            a.yaxis.set_label_coords(-0.08,0.5)
            a.set_title(plot_titles[count],fontsize=10,y=0.95)
    
            for zb in belt:
                print(zb,belt[zb])
                a.fill_between([belt[zb][0],belt[zb][1]],np.array([0.,0.]),
                                        np.array([5000.,5000.]),color="0.5",alpha=0.2)
    
            count=count+1
    
        axsmp[RGBaxs-1].set_xlabel("PG Latitude")
        
        yb=51
        yz=51
        for zb in belt:
            axsmp[RGBaxs-1].annotate(zb,xy=[np.mean(belt[zb]),yb],ha="center")
        for zb in zone:
            axsmp[RGBaxs-1].annotate(zb,xy=[np.mean(zone[zb]),yz],ha="center")  
        
        
        figmp.subplots_adjust(bottom=0.07,top=0.92,left=0.10,right=0.92)
        
        figmp.savefig(pathmapplots+collection+" Mean Sys"+LonSys+" "+lonstr+" "+latstr+" Meridional Profile.png",dpi=300)
    
    
        print("###############",means[0].shape)

    ###########################################################################
    ###########################################################################
    # Create Stack Plot subplots on the axes objects passed into the procedure
    ###########################################################################
    if axNH3vCloud!=False: # fNH3 versus PCloud
        fNH3low=100
        fNH3high=150
        PCldlow=1600
        PCldhigh=2000
        #micronlow=0.5
        #micronhigh=3.5

        axNH3vCloud.tick_params(axis='both', which='major', labelsize=10)
        axNH3vCloud.set_title("Cloud-Top Pressure vs Ammonia Abundance: 2022-2025",fontsize=12)
        #bands=["SEB","SEZ","NEZ","NEB"]
        #colors=["C1","C2","C3","C4"]
        #bands=["STrZ","SEB","SEZ","NEZ","NEB","NTrZ"]
        #colors=["C0","C1","C2","C3","C4","C5"]
        #bands=["SEB","NEB"]
        bands=["SEZ","NEZ"]
        colors=["C0","C1"]


        print("##################### counter=",counter)
        if counter==0:
            leg=True
        else:
            leg=False
        if meridplot:
            pps.plot_profile_scatter(means[1][::-1],means[0][::-1],Coords,axNH3vCloud,PCldlow,PCldhigh,
                             fNH3low,fNH3high,False,bands,colors,Level="L3",
                             leg=leg,axis_inv=True,date=collection[2:8],counter=counter,countmax=countmax)
        
            axNH3vCloud.legend()
            
            xmin,xmax=axNH3vCloud.get_xlim()
            ymin,ymax=axNH3vCloud.get_ylim()
            
            axNH3vCloud.scatter(xmin+0.03*(xmax-xmin),ymax-0.02*(ymax-ymin),marker='o',c='k',s=50)
            axNH3vCloud.scatter(xmin+0.03*(xmax-xmin),ymax-0.08*(ymax-ymin),marker='^',c='k',s=50)
            axNH3vCloud.scatter(xmin+0.03*(xmax-xmin),ymax-0.14*(ymax-ymin),marker='s',c='k',s=50)
            axNH3vCloud.scatter(xmin+0.03*(xmax-xmin),ymax-0.20*(ymax-ymin),marker='D',c='k',s=50)
            
            axNH3vCloud.annotate('2022',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.02*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')
            axNH3vCloud.annotate('2023',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.08*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')
            axNH3vCloud.annotate('2024',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.14*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')
            axNH3vCloud.annotate('2025',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.20*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')
            
        #######################################################################

    if axNH3vIRTF!=False and blendweightIRTF.any(): # fNH3 versus IRTF
        fNH3low=100
        fNH3high=150
        IRTFlow=1
        IRTFhigh=3
        #micronlow=0.5
        #micronhigh=3.5

        axNH3vIRTF.tick_params(axis='both', which='major', labelsize=10)
        axNH3vIRTF.set_title("IRTF Radiance vs Ammonia Abundance: 2022-2025",fontsize=12)
        #bands=["SEB","SEZ","NEZ","NEB"]
        #colors=["C1","C2","C3","C4"]
        #bands=["STrZ","SEB","SEZ","NEZ","NEB","NTrZ"]
        #colors=["C0","C1","C2","C3","C4","C5"]
        #bands=["SEB","NEB"]
        bands=["SEZ","NEZ"]
        colors=["C0","C1"]


        print("##################### counter=",counter)
        if counter==0:
            leg=True
        else:
            leg=False
        pps.plot_profile_scatter(np.log10(means[2][::-1]),means[0][::-1],Coords,axNH3vIRTF,IRTFlow,IRTFhigh,
                         fNH3low,fNH3high,True,bands,colors,Level="L3",
                         leg=leg,axis_inv=True,date=collection[2:8],counter=counter,countmax=countmax)
        
        axNH3vIRTF.legend()
        
        xmin,xmax=axNH3vIRTF.get_xlim()
        ymin,ymax=axNH3vIRTF.get_ylim()
        
        axNH3vIRTF.scatter(xmin+0.03*(xmax-xmin),ymax-0.02*(ymax-ymin),marker='o',c='k',s=50)
        axNH3vIRTF.scatter(xmin+0.03*(xmax-xmin),ymax-0.08*(ymax-ymin),marker='^',c='k',s=50)
        axNH3vIRTF.scatter(xmin+0.03*(xmax-xmin),ymax-0.14*(ymax-ymin),marker='s',c='k',s=50)
        axNH3vIRTF.scatter(xmin+0.03*(xmax-xmin),ymax-0.20*(ymax-ymin),marker='D',c='k',s=50)
        
        axNH3vIRTF.annotate('2022',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.02*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')
        axNH3vIRTF.annotate('2023',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.08*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')
        axNH3vIRTF.annotate('2024',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.14*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')
        axNH3vIRTF.annotate('2025',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.20*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')

        #######################################################################
        
        axIRTFvPCld.tick_params(axis='both', which='major', labelsize=10)
        axIRTFvPCld.set_title("Cloud Pressure vs IRTF Radiance: 2022-2025",fontsize=12)
        #bands=["SEB","SEZ","NEZ","NEB"]
        #colors=["C1","C2","C3","C4"]
        #bands=["STrZ","SEB","SEZ","NEZ","NEB","NTrZ"]
        #colors=["C0","C1","C2","C3","C4","C5"]
        #bands=["SEB","NEB"]
        bands=["SEZ","NEZ"]
        colors=["C0","C1"]
        
        print("##################### counter=",counter)
        if counter==0:
            leg=True
        else:
            leg=False
        pps.plot_profile_scatter(means[1][::-1],np.log10(means[2][::-1]),Coords,axIRTFvPCld,
                         PCldlow,PCldhigh,IRTFlow,IRTFhigh,True,bands,colors,Level="L3",
                         leg=leg,axis_inv=True,date=collection[2:8],counter=counter,countmax=countmax)
        
        axNH3vIRTF.legend()
        
        xmin,xmax=axIRTFvPCld.get_xlim()
        ymin,ymax=axIRTFvPCld.get_ylim()
        
        axIRTFvPCld.scatter(xmin+0.03*(xmax-xmin),ymax-0.02*(ymax-ymin),marker='o',c='k',s=50)
        axIRTFvPCld.scatter(xmin+0.03*(xmax-xmin),ymax-0.08*(ymax-ymin),marker='^',c='k',s=50)
        axIRTFvPCld.scatter(xmin+0.03*(xmax-xmin),ymax-0.14*(ymax-ymin),marker='s',c='k',s=50)
        axIRTFvPCld.scatter(xmin+0.03*(xmax-xmin),ymax-0.20*(ymax-ymin),marker='D',c='k',s=50)
        
        axIRTFvPCld.annotate('2022',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.02*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')
        axIRTFvPCld.annotate('2023',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.08*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')
        axIRTFvPCld.annotate('2024',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.14*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')
        axIRTFvPCld.annotate('2025',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.20*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')

    ###########################################################################

    if ax889vPCld!=False and blendweightCH4889.any():
        CH4889low=100
        CH4889high=200
        IRTFlow=1
        IRTFhigh=3
        #micronlow=0.5
        #micronhigh=3.5

        ax889vPCld.tick_params(axis='both', which='major', labelsize=10)
        ax889vPCld.set_title("Cloud Pressure versus 889-nm Radiance: 2022-2025",fontsize=12)
        #bands=["SEB","SEZ","NEZ","NEB"]
        #colors=["C1","C2","C3","C4"]
        #bands=["STrZ","SEB","SEZ","NEZ","NEB","NTrZ"]
        #colors=["C0","C1","C2","C3","C4","C5"]
        #bands=["SEB","NEB"]
        bands=["SEZ","NEZ"]
        colors=["C0","C1"]


        print("##################### counter=",counter)
        if counter==0:
            leg=True
        else:
            leg=False
        pps.plot_profile_scatter(means[1][::-1],means[3][::-1],Coords,ax889vPCld,PCldlow,PCldhigh,
                         CH4889low,CH4889high,False,bands,colors,Level="L3",
                         leg=leg,axis_inv=True,date=collection[2:8],counter=counter,countmax=countmax)
        
        ax889vPCld.legend()

        xmin,xmax=ax889vPCld.get_xlim()
        ymin,ymax=ax889vPCld.get_ylim()
        
        ax889vPCld.scatter(xmin+0.03*(xmax-xmin),ymax-0.02*(ymax-ymin),marker='o',c='k',s=50)
        ax889vPCld.scatter(xmin+0.03*(xmax-xmin),ymax-0.08*(ymax-ymin),marker='^',c='k',s=50)
        ax889vPCld.scatter(xmin+0.03*(xmax-xmin),ymax-0.14*(ymax-ymin),marker='s',c='k',s=50)
        ax889vPCld.scatter(xmin+0.03*(xmax-xmin),ymax-0.20*(ymax-ymin),marker='D',c='k',s=50)
        
        ax889vPCld.annotate('2022',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.02*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')
        ax889vPCld.annotate('2023',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.08*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')
        ax889vPCld.annotate('2024',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.14*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')
        ax889vPCld.annotate('2025',xy=(xmin+0.03*(xmax-xmin),ymax-0.01*(ymax-ymin)), xycoords='data',xytext=(xmin+0.05*(xmax-xmin),ymax-0.20*(ymax-ymin)),fontsize=9,verticalalignment='center_baseline')

    ###########################################################################
    ###########################################################################
    # STACK MAP PLOTS
    ###########################################################################

    if axNH3!=False:
        fNH3low=60
        fNH3high=160
        PCldlow=1400
        PCldhigh=2200

        #lats=[100,120]
        #lats=[80,100]
        fNH3_patch_mb=MP.make_patch(blendweightfNH3,LatLims,[360-LonLims[1],360-LonLims[0]],
                                    180,180)
        print("######### cb=",cb)
        #plot_patch(patch,LatLims,LonLims,CM2,LonRng,colorscale,axis,
        #               cbarplot=True,cbar_title="Test",cbar_reverse=False,vn=0.10,vx=0.20,n=6)
        fNH3_patch_mb,vn,vx,tx_fNH3,cbar=PP.plot_patch(fNH3_patch_mb,LatLims,[360-LonLims[1],360-LonLims[0]],
                                         180,180,ctbls[0],
                                         axNH3,cbarplot=cb,n=5,
                                         vn=fNH3low,
                                         vx=fNH3high)
        axNH3.set_ylabel(collection.replace('-','\n'),rotation='horizontal',fontsize=6)
        axNH3.yaxis.set_label_coords(-0.10,0.15)
        axNH3.tick_params('y', labelleft=False)
        axNH3.tick_params('x', labelsize=8)


        PCld_patch_mb=MP.make_patch(blendweightPCloud,LatLims,[360-LonLims[1],360-LonLims[0]],
                                    180,180)
        PCld_patch_mb,vn,vx,tx_PCld,cbar=PP.plot_patch(PCld_patch_mb,LatLims,[360-LonLims[1],360-LonLims[0]],
                                         180,180,ctbls[1],
                                         axCH4,cbarplot=cb,
                                         n=5,vn=PCldlow,vx=PCldhigh)
        axCH4.set_ylabel(collection,rotation='horizontal',fontsize=6)
        axCH4.set_ylabel(collection.replace('-','\n'),rotation='horizontal',fontsize=6)
        axCH4.yaxis.set_label_coords(-0.10,0.15)
        axCH4.tick_params('y', labelleft=False)
        axCH4.tick_params('x', labelsize=8)

           
        RGB_patch=MP.make_patch(blendRGBweight,LatLims,[360-LonLims[1],360-LonLims[0]],180,180)
        RGB4Display=np.power(np.array(RGB_patch).astype(float),1.0)
        #RGB4Display=RGB4Display/RGB4Display.max()
        show=axRGB.imshow(RGB4Display,
                   extent=[LonLims[1],LonLims[0],90-LatLims[1],
                           90-LatLims[0]],
                           aspect="equal")
        axRGB.set_ylabel(collection.replace('-','\n'),rotation='horizontal',fontsize=6)
        axRGB.tick_params('y', labelleft=False)
        axRGB.yaxis.set_label_coords(-0.10,0.15)
        axRGB.tick_params('x', labelsize=8)

        Lons=[360-LonLims[1],360-LonLims[0]]

        """
        if cont:
            #ApplyContours(axs1,RGBaxs,fNH3_patch_mb,tx_fNH3,PCld_patch_mb,tx_PCld,
            #                  LatLims,LonLims,IRTFcollection=False,IRTFaxs='',
            #                  CH4889plot=False,CH4889axs='')

            temp=PC.plot_contours_on_patch(axNH3,fNH3_patch_mb,LatLims,Lons,
                                            tx_fNH3, frmt='%3.0f', clr='k')
            
            temp=PC.plot_contours_on_patch(axCH4,PCld_patch_mb,LatLims,Lons,
                                            tx_PCld, frmt='%3.0f', clr='r')
            temp=PC.plot_contours_on_patch(axRGB,fNH3_patch_mb,LatLims,Lons,
                                            tx_fNH3, frmt='%3.0f', clr='k')
            temp=PC.plot_contours_on_patch(axRGB,PCld_patch_mb,LatLims,Lons,
                                            tx_PCld, frmt='%3.0f', clr='r')
        """

        IRTF_patch_mb=MP.make_patch(blendweightIRTF,LatLims,[360-LonLims[1],360-LonLims[0]],
                                    180,180)
        IRTF_patch_mb,vn,vx,tx_fNH3,cbar=PP.plot_patch(np.log10(IRTF_patch_mb),LatLims,[360-LonLims[1],360-LonLims[0]],
                                         180,180,"gist_heat",
                                         axIRTF,cbarplot=cb,
                                         n=5,vn=1.5,vx=3.5)
        if IRTFcollection:
            #axIRTF.set_ylabel(IRTFcollection,rotation='horizontal',fontsize=6)
            axIRTF.set_ylabel(IRTFcollection.replace('-','\n'),rotation='horizontal',fontsize=6)
            axIRTF.yaxis.set_label_coords(-0.10,0.15)
            axIRTF.tick_params('y', labelleft=False)
            axIRTF.tick_params('x', labelsize=8)
        else:
            axIRTF.set_yticklabels([])
            


        CH4889_patch_mb=MP.make_patch(blendweightCH4889,LatLims,[360-LonLims[1],360-LonLims[0]],
                                    180,180)
        CH4889_patch_mb,vn,vx,tx_fNH3,cbar=PP.plot_patch(CH4889_patch_mb,LatLims,[360-LonLims[1],360-LonLims[0]],
                                         180,180,"gray",
                                         axCH4889,cbarplot=cb,
                                         n=5,vn=80,vx=230)
        
        axCH4889.set_ylabel(None)
        if CH4889collection:
        #if CH4889plot:
            axCH4889.set_ylabel(CH4889collection,rotation='horizontal',fontsize=6)
            axCH4889.set_ylabel(CH4889collection.replace('-','\n'),rotation='horizontal',fontsize=6)
            axCH4889.yaxis.set_label_coords(-0.10,0.15)
            axCH4889.tick_params('y', labelleft=False)
            axCH4889.tick_params('x', labelsize=8)
        else:
            axCH4889.set_yticklabels([])

        if localmax:
            FX.extrema_overplot_all(results_extrema,axes = {'axNH3': axNH3, 'axCH4': axCH4, 'axRGB': axRGB})

        if segment:
            find_blob.plot_regions_on_axis(axRGB, labeled_fNH3, props_fNH3,lon_lims=LonLims,LatLims=LatLims,
                         plot_contours=False, plot_masks=True,plot_labels=False,contour_color='C0')
            find_blob.plot_regions_on_axis(axRGB, labeled_Plum, props_Plum,lon_lims=LonLims,LatLims=LatLims,
                         plot_contours=False, plot_masks=True,plot_labels=False, contour_color='white')
            find_blob.plot_regions_on_axis(axRGB, labeled_NEDF, props_NEDF,lon_lims=LonLims,LatLims=LatLims,
                         plot_contours=False, plot_masks=True,plot_labels=False, contour_color='black')

    ###########################################################################
    ###########################################################################
    # YET ANOTHER SECTION: LONGITUDINAL CUTS!
    #!!!! Need to make MAPS! then use profiles modules to extract this!
    ###########################################################################
    print("Hello Hello Hello Hello Hello Hello Hello Hello Hello Hello Hello ")
    if waveplot:
        print("###################################################################")
        #print("#######PlotCM=",PlotCM)
        #print("PlotCM+LonRng,PlotCM-LonRng=",PlotCM+LonRng,PlotCM-LonRng)
        print("#######LonLims=",LonLims)
        #print("#######360-NH3LonLims=",360-np.array(LonLims))
        print("###################################################################")

        RossbyWavePlot(collection,LonLims,LatLims,fNH3_patch_mb,PCld_patch_mb,figsz,
                       pathmapplots,LonSys,LatSlices=[[-9,-11],[-4,-6],[-4,-6]])
    
    if segment:
        return(LatLims,blendweightPCloud,blendweightfNH3,blendRGBweight,
               labeled_fNH3, props_fNH3, 
                labeled_Plum, props_Plum, 
                labeled_NEDF, props_NEDF)
    else:
        return(LatLims,blendweightPCloud,blendweightfNH3,blendRGBweight)
    
    #return(fig1,axs1)