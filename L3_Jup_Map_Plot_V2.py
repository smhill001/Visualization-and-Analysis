import socket
import numpy as np
from scipy.signal import convolve2d
import plot_patch as pp
import matplotlib.pyplot as pl
import make_L2_L3_map_png_filenames as mfn
import csv
hostname = socket.gethostname()
from config_VA import Host_path, Profile_code
import plot_roi_scatter as prs

import sys
sys.path.append("/mnt/data/git_repos/Jupiter_NH3_Analysis_P3/Profiles/code/")
import Profile_Vertical_Fletcher

import urllib.request, urllib.error, urllib.parse

class readurllines:
    """
    Base class to read text filtes from a website
    """
    def __init__(self,URLtoRead):
        #print(URLtoRead)
        response = urllib.request.urlopen(URLtoRead)
        temp=response.read()
        self.URLLines=temp.splitlines()
        self.nrecords=len(self.URLLines)
        self.URLtoRead=URLtoRead
        print("Read "+str(self.nrecords)+" URL records")

class Galileo_Lower_Profile(readurllines):
    """
    Read observing conditions from the Suomi-net web site
    """
    pass
    def load_records(self):
        self.Time=[]  #Keyword for star identification
        self.Press=[]           #Target, e.g., component of a multiple star
        self.Temp=[]           #Target, e.g., component of a multiple star
        self.Dens=[]
        self.Alt=[]
        self.Grav=[]
        for recordindex in range(0,self.nrecords-1):
            self.Time.append(str(self.URLLines[recordindex][13:20]))
            self.Press.append(float(self.URLLines[recordindex][12:18]))
            self.Temp.append(float(self.URLLines[recordindex][24:34]))
            self.Dens.append(str(self.URLLines[recordindex][62:66]))                
            self.Alt.append(str(self.URLLines[recordindex][67:72]))                
            self.Grav.append(float(self.URLLines[recordindex][60:66]))                

class Galileo_Upper_Profile(readurllines):
    """
    Read observing conditions from the Suomi-net web site
    """
    pass
    def load_records(self):
        self.Time=[]  #Keyword for star identification
        self.Alt=[]           #Target, e.g., component of a multiple star
        self.Press=[]           #Target, e.g., component of a multiple star
        self.Temp=[]           #Target, e.g., component of a multiple star
        self.Dens=[]
        self.MolWt=[]
        self.Grav=[]
        for recordindex in range(0,self.nrecords-1):
            self.Time.append(str(self.URLLines[recordindex][1:9]))
            self.Alt.append(str(self.URLLines[recordindex][12:20]))                
            self.Press.append(float(self.URLLines[recordindex][21:33]))
            self.Temp.append(float(self.URLLines[recordindex][32:42]))
            self.Dens.append(str(self.URLLines[recordindex][45:55]))                
            #self.Grav.append(float(self.URLLines[recordindex][60:66]))    
            
def GMM_overplot(axscor,obskey,ROI_ID,xaxistitle,dataversion='H',fNH3factor=1.0,total_clusters=6):
    import json
    from matplotlib.colors import ListedColormap 

    from config_VA import Compare_data_path
    import socket
    hostname = socket.gethostname()
    # Load data with headers
    path=Compare_data_path[hostname]
    #fn="new_mahalanobis_clusters.json"
    #fn="new_mahalanobis_clusters 20260827.json"
    #fn="clusters - 20261113.json"
    fn="clusters - 20261120.json"
    print("222222222222 GMM_overplot: total_clusters= ",total_clusters)
    #return()


    # Using a context manager ensures the file closes automatically
    #GMM_file='C:/Astronomy/Projects/SAS 2021 Ammonia/Visualization-and-Analysis/mahalanobis_clusters_with_covariances.json'
    #GMM_file='C:/Astronomy/Projects/SAS 2021 Ammonia/Visualization-and-Analysis/new_mahalanobis_clusters.json'
    GMM_file=path+fn
    with open(GMM_file, "r", encoding="utf-8") as f:
        GMM_Mahalanobis = json.load(f)
    colors =[(1, 0.639, 0.639), (0.647, 1, 0.639), (0.639, 0.894, 1), 
             (1, 0.996, 0.639), (1, 0.82, 0.639), (1, 0.639, 0.839), 
             (0.937, 0.639, 1), (0.678, 0.678, 0.678)]
    cmap = ListedColormap(colors[:9])

    darker_colors = list(map(lambda c: (c[0] - 0.2, c[1] - 0.2, c[2] - 0.2), cmap.colors))


    if 'Ammonia' in xaxistitle:
        plottype='NH3_PCld'
        param1,param2='PCld','NH3'
    elif 'Color' in xaxistitle:
        plottype='AOI_CI'
        param1,param2='AOI','CI'
    else:
        plottype=False
    print("####################### plottype=",plottype)
    if plottype and dataversion=='H':
        print("4444444444444444444444444444")
        print("obskey+'-'+ROI_ID obskey+'-'+ROI_ID obskey+'-'+ROI_ID")
        print(obskey+'-'+ROI_ID)
        print(obskey+'-'+ROI_ID in GMM_Mahalanobis)
        if obskey+'-'+ROI_ID in GMM_Mahalanobis:
            if plottype in GMM_Mahalanobis[obskey+'-'+ROI_ID]:
                subdict=GMM_Mahalanobis[obskey+'-'+ROI_ID][plottype][str(total_clusters)]
                for cluster_number in range(0,int(total_clusters)):
                    mean1=float(subdict[param1][str(cluster_number+1)]['mean'])
                    mean2=float(subdict[param2][str(cluster_number+1)]['mean'])*fNH3factor
                    print("GMM Data*************************************************")
                    print(mean1,mean2)
                    Test_Mahal_GMM_covariance=np.array(json.loads(subdict['covariances']))[cluster_number,:,:]
                    print(Test_Mahal_GMM_covariance)
                    print("*********************************************************")
                    if plottype=='NH3_PCld':
                        prs.plot_Mahal_ellipse(np.flip(Test_Mahal_GMM_covariance),mean1,mean2,
                        #                   axscor,'C'+str(cluster_number),alpha=0.8)
                                           axscor,darker_colors[cluster_number],alpha=0.8)
                    elif plottype=='AOI_CI':
                        prs.plot_Mahal_ellipse(Test_Mahal_GMM_covariance,mean1,mean2,
                        #                   axscor,'C'+str(cluster_number),alpha=0.8)
                                           axscor,darker_colors[cluster_number],alpha=0.8)
                    #axscor.scatter([],[],label='GMM '+str(cluster_number+1))
                    axscor.scatter([],[],label='GMM '+str(cluster_number+1),c=darker_colors[cluster_number])

def compare_scatter_overplot(compare,axsscatter,axsmaps):
    #######################################################################
    # COMPARISON DATA OVERPLOT
    #######################################################################
    if compare:
        if 'MWR' in compare:
            if len(compare['MWR'])==2:
                low=compare['MWR'][0]
                high=compare['MWR'][1]
                header_names,xtmp,ytmp=Profile_Vertical_Fletcher.Juno_MWR()
                header_PC_lats=[float(s.replace('PC_lat', '')) for s in header_names[1:]]
                header_PG_lats=Profile_Vertical_Fletcher.Centric_to_Graphic(header_PC_lats)
                indices = np.where((np.array(header_PG_lats) >= low) & (np.array(header_PG_lats) <= high))[0]
                #for col in range(20,24):
                #for col in range(14,18): #-3.8 to -12 pg lat
                for col in indices:
                    axsscatter.plot(ytmp[:,col]*1e6,xtmp*1000,linestyle='dashed',linewidth=1.0,
                                    label="MWR "+f"{header_PG_lats[col]:.1f}"+r"$^\circ$N")
                    x_limits = axsmaps[0].get_xlim()
                    print(x_limits)
                    for i in range(0,3):
                        axsmaps[i].plot([x_limits[0],x_limits[1]],
                                        [header_PG_lats[col],header_PG_lats[col]],
                                        linestyle='dashed',linewidth=0.7)
    
        if 'GI2017' in compare:
            if compare['GI2017']:
                if 5 in compare['GI2017']:                        
                    tmp=np.array(Profile_Vertical_Fletcher.Giles2017(dataset="4b"))
                    axsscatter.plot(tmp[:,0]*1e6,tmp[:,1]*1000,linestyle='dashed',linewidth=1.0,
                                    label=r"Giles++ 2017, 5$^\circ$N")
                    axsscatter.fill_betweenx(tmp[:,1]*1000,tmp[:,2]*1e6,tmp[:,3]*1e6, alpha=0.1)
                    x_limits = axsmaps[0].get_xlim()
                    print(x_limits)
                    for i in range(0,3):
                        axsmaps[i].plot([x_limits[0],x_limits[1]],
                                        [5,5],
                                        linestyle='dashed',linewidth=1.0)
                if 8 in compare['GI2017']:
                    tmp=np.array(Profile_Vertical_Fletcher.Giles2017(dataset="4d"))
                    axsscatter.plot(tmp[:,0]*1e6,tmp[:,1]*1000,linestyle='dashed',linewidth=1.0,
                                    label=r"Giles++ 2017, 8$^\circ$N")
                    axsscatter.fill_betweenx(tmp[:,1]*1000,tmp[:,2]*1e6,tmp[:,3]*1e6, alpha=0.1)
                    x_limits = axsmaps[0].get_xlim()
                    print(x_limits)
                    for i in range(0,3):
                        axsmaps[i].plot([x_limits[0],x_limits[1]],
                                        [8,8],
                                        linestyle='dashed',linewidth=1.0)
                
        if 'GA2024' in compare:
            if compare['GA2024']:
                URL="https://atmos.nmsu.edu/pdsd/archive/data/gp-j-asi-3-entry-v10/gp_0001/data/asi/loweratm.tab"
                Lower_Atm=Galileo_Lower_Profile(URL)
                Lower_Atm.load_records()
                
                URL="https://atmos.nmsu.edu/pdsd/archive/data/gp-j-asi-3-entry-v10/gp_0001/data/asi/upperatm.tab"
                Upper_Atm=Galileo_Upper_Profile(URL)
                Upper_Atm.load_records()
    
                T=np.array(Lower_Atm.Temp)
                P=np.array(Lower_Atm.Press)
                OT_2=-(3.31e4/T**2)+(1.742e6/T**3)-(2.995E7/T**4)
                Psub=np.exp(15.96-(3537/T)+OT_2)
                fNH3_sat=Psub/P
                
                axsscatter.plot(fNH3_sat*1e6,P*1000,linewidth=1.0,
                                label=r"$NH_3$ sat. (Gapp++ 2024)")

        if 'BJ2018' in compare:
            if compare['BJ2018']:                        
                #Bjoraker++ 2018 (deep values only, not saturation level above 700mb)
                axsscatter.plot([200,200],[700,5000],linewidth=1.0,linestyle='solid',color='c',
                                label="Bjoraker++ 2018")
                axsscatter.fill_betweenx([700,5000],[150,150],[250,250],alpha=0.1,color='c')
                
        if 'FL2020' in compare:
            if compare['FL2020']:                        
                sys.path.append(Profile_code[hostname])
                pressavg,fNH3avg,fNH3std=Profile_Vertical_Fletcher.Profile_Vertical_Fletcher(plot=False)
                axsscatter.plot(np.array(fNH3avg),np.array(pressavg)*1000.,linestyle='solid',color='y',
                                linewidth=1.0,label='Fletcher++ 2020')
                axsscatter.fill_betweenx(pressavg*1000,fNH3avg-fNH3std,fNH3avg+fNH3std,alpha=0.1,color='y')
                
        if 'GA2024' in compare:
            if compare['GA2024']:                        
                tmp=np.array(Profile_Vertical_Fletcher.Gapp2024())
                tmpfNH3= np.geomspace(tmp[0,0],tmp[1,0], 100)
                tmpPCld=np.logspace(tmp[0,1],tmp[1,1])
                log_y = np.interp(
                    np.log10(tmpfNH3), 
                    np.log10([tmp[0,0],tmp[1,0]]), 
                    np.log10([tmp[0,1],tmp[1,1]])
                )
                tmpPCld = 10**log_y
                tmpfNH3 = np.append(tmpfNH3, tmp[2,0])
                tmpPCld = np.append(tmpPCld, tmp[2,1])
    
                axsscatter.plot((tmpfNH3*1e6),tmpPCld*1000,
                                label=r"Gapp++ 2024")
                
        if 'FO2000' in compare:
            if compare['FO2000']:                        
                tmp=np.array(Profile_Vertical_Fletcher.Fouchet2000())
                axsscatter.plot((tmp[:,0]*1e6)/0.865,tmp[:,1]*1000, #!!! Need to know if the mole fraction conversion is necessary
                                label=r"Fouchet++ 2000")
    

    axsscatter.legend(fontsize=6,ncols=3,labelcolor='mfc')

    return


def write_Mahal_out(Mahalanobis_out,pathmapplots,fnout):
    with open(pathmapplots+fnout.replace('.png','_Mahal2Parent.csv'), "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        # Write the header row
        writer.writerow(["roi", "D2", "D"])      
        # Process the lines
        for roi, vals in Mahalanobis_out['parent_results'].items():
            # Write the cleaned row to the CSV
            writer.writerow([roi, vals['D2'],vals['D']])
    # Open the CSV file for writing
    with open(pathmapplots+fnout.replace('.png','_MahalPairwise.csv'), "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        # Write the header row
        writer.writerow(Mahalanobis_out['pairwise']['labels'])      
        # Process the lines
        for i in range(0,len(Mahalanobis_out['pairwise']['labels'])):
            vals=Mahalanobis_out['pairwise']['D'][i,:]
            # Write the cleaned row to the CSV
            writer.writerow(vals)
    with open(pathmapplots+fnout.replace('.png','_MahalPairwiseROI.csv'), "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        # Write the header row
        writer.writerow(Mahalanobis_out['pairwise_roi']['labels'])      
        # Process the lines
        for i in range(0,len(Mahalanobis_out['pairwise_roi']['labels'])):
            vals=Mahalanobis_out['pairwise_roi']['D'][i,:]
            # Write the cleaned row to the CSV
            writer.writerow(vals)
            
def rolling_corr2d(A, B, wdeg,dataversion=2):
    
    if dataversion=='H':
        w=int(wdeg*20)
    else:
        w=int(wdeg*2)

    kernel = np.ones((w, w))
    N = w * w

    sumA  = convolve2d(A, kernel, mode='same', boundary='symm')
    sumB  = convolve2d(B, kernel, mode='same', boundary='symm')

    sumA2 = convolve2d(A*A, kernel, mode='same', boundary='symm')
    sumB2 = convolve2d(B*B, kernel, mode='same', boundary='symm')

    sumAB = convolve2d(A*B, kernel, mode='same', boundary='symm')

    numerator = N*sumAB - sumA*sumB

    denomA = N*sumA2 - sumA**2
    denomB = N*sumB2 - sumB**2

    denom = np.sqrt(denomA * denomB)

    r = numerator / denom

    return r

def residual_2d(A,B):
    
    mean_A = np.mean(A)
    amp_A = np.max(np.abs(A - mean_A))
    norm_A = (A - mean_A) / amp_A
    
    mean_B = np.mean(B)
    amp_B = np.max(np.abs(B - mean_B))
    norm_B = (B - mean_B) / amp_B
    
    resid_AB=norm_A-norm_B
    
    return norm_A,norm_B,resid_AB


def L3_Jup_Map_Plot_V2(obskey="20251016UTa",target="Jupiter",
                        CoLatLims=[45,135],LonRng=45,
                        CMpref='subobs',LonSys='2',showbands=False,
                        coef=[0.,0.],subproj='',figxy=[8.0,4.0],FiveMicron=False,
                        plotoptions=["contours","surface"],
                        ROI_ID=False,ROI=False,segment=False,
                        LimbCorrection=False,dataversion=2,smoothcont=0,smoothpatch=0,
                        compare=False,fNH3factor=1.0,GMM_clusters=0,plot_ellipse=True):
    """
    Created on Sun Nov  6 16:47:21 2022
    
    PURPOSE: Create MAPS of environmental parameters paired with RGB context
             maps. Based on Retrieve_Jup_Atm_2022_P3, which ALSO performed
             the calibration phase. So now I've separated that module into 
             a calibration module, make_L3_env_data.py and this plotting
             module.
             
    EXAMPLES:
        Map_Jup_Atm_P3(obskey="20240925UTa",
                                CoLatLims=[45,135],LonRng=45,
                                CMpref='subobs',LonSys='2',showbands=False,
                                coef=[0.,0.],subproj='',figxy=[8.0,4.0],
                                FiveMicron=False)
        
        Map_Jup_Atm_P3(obskey="20240730UTa",
                                CoLatLims=[45,135],LonRng=45,
                                CMpref='subobs',LonSys='2',showbands=False,
                                coef=[0.,0.],subproj='',figxy=[8.0,4.0],
                                FiveMicron=True)
    
    @author: smhil
    """    
    import sys
    drive='c:'
    sys.path.append(drive+'/Astronomy/Python Play')
    sys.path.append(drive+'/Astronomy/Python Play/Util_P3')
    sys.path.append(drive+'/Astronomy/Python Play/SpectroPhotometry/Spectroscopy')
    sys.path.append('./Services')
    sys.path.append('C:/Astronomy/Projects/SAS 2021 Ammonia/Data-Management-and-Access/processes')
    sys.path.append('C:/Astronomy/Projects/SAS 2021 Ammonia/Data-Management-and-Access/Tests')

    import os
    import read_fits_V2 as RF2
    import numpy as np
    from astropy.io import fits
    sys.path.append('./Maps')
    #import read_fits_map_L2_L3 as RFM
    import make_patch as MP
    import ROI_Script as ROIS
    import map_and_context as mac
    #import map_and_scatter as mas
    import map_and_scatter_SCubed as masc
    import map_cloudsurface as msurf
    import read_fits_V2 as RF2
    import L4_Jup_Map_Plot_V2 as L4M    
    import find_blob as FB
    ctbls=["terrain_r","Blues"]

    if  dataversion==1 or dataversion==2:
        fNH3low=0
        fNH3high=300
        PCldlow=1600
        PCldhigh=2200
    if dataversion=='H':
        fNH3low=0
        fNH3high=450
        PCldlow=500
        PCldhigh=3500
    AOIlow=0.0
    AOIhigh=0.4
    CIlow=0.35
    CIhigh=0.80
    
    micronlow=0.5
    micronhigh=3.5

    if abs(CoLatLims[0]-CoLatLims[1])>60:
        figxy=[8.0,5.5]
        if dataversion=='H':
            AOIlow=0.0
            AOIhigh=0.8
            CIlow=0.3
            CIhigh=0.9


    print("############### len(obskey)= ",len(obskey))
    #if len(obskey)==11:
    if len(obskey)==11 or len(obskey)==12:
        if (not FiveMicron) or FiveMicron=="png":
            if dataversion==2:
                PCldhdr,PClddata,fNH3hdr,fNH3data,RGB,RGB_CM,RGBtime= \
                                RF2.read_fits_map_L3_V2(obskey=obskey,
                                                        target=target,Level="L3",
                                                        LonSys=LonSys,
                                                        LimbCorrection=LimbCorrection,
                                                        dataversion=dataversion)
            elif dataversion==1:
                PCldhdr,PClddata,fNH3hdr,fNH3data,sza,eza,RGB,RGB_CM,RGBtime= \
                                RF2.read_fits_map_L3_V1(obskey=obskey,LonSys=LonSys,
                                                        Level="L3",
                                                        target=target,
                                                        LimbCorrection=LimbCorrection,
                                                        dataversion=dataversion)
            elif dataversion=="H":
                PCldhdr,PClddata,fNH3hdr,fNH3data,CIhdr,CIdata,AOIhdr,AOIdata,RGB,RGB_CM,RGBtime= \
                                RF2.read_fits_map_L3_V2(obskey=obskey,LonSys=LonSys,
                                                        Level="L3",
                                                        target=target,
                                                        LimbCorrection=LimbCorrection,
                                                        dataversion=dataversion)
                                
                # Normalize aka white balance the RGB channels with manual factors
                RGB[:,:,0]=RGB[:,:,0]/1.1
                RGB[:,:,1]=RGB[:,:,1]/1.0
                RGB[:,:,2]=RGB[:,:,2]/0.7
                
                #from scipy.ndimage import gaussian_filter               
                # Smooth with a standard deviation (sigma) of 1 pixel
                # Higher sigma values yield a heavier blur
                #fNH3data=gaussian_filter(fNH3data,sigma=3)
                #PClddata=gaussian_filter(PClddata,sigma=3)
                AOICM=AOIhdr['CM'+LonSys]
                CICM=CIhdr['CM'+LonSys]
            fNH3CM=fNH3hdr['CM'+LonSys]
            PCldCM=PCldhdr['CM'+LonSys]
        
    elif len(obskey)==17:
        print("@@@@@@@@@@@@@@@@")
        collection=obskey
        ###########################################################################
        # READ L4 BLENDED MAPS (fNH3, PCld, and IGB)
        fNH3data,fNH3stdv,fNH3frac,blendweightfNH3time,fNH3hdr,\
            PClddata,PCldstdv,PCldfrac,blendweightPCldtime,PCldhdr,\
            RGB,RGBstdv,RGBfrac,RGBtimearray,RGBhdr, \
            blendweightIRTF,IRTFstdv,IRTFfrac,IRTFtime,blendweightCH4889=\
            RF2.read_fits_map_L4(LonSys,collection=collection,
                                  collectionIRTF=False,
                                  collection889CH4=False)
        RGBtime=RGBhdr["DATE-OBS"]
        
    #elif FiveMicron=="fits":
    #    PCldhdr,PClddata,fNH3hdr,fNH3data,sza,eza,RGB,RGB_CM,RGBtime,micronhdr,microndatar= \
    #                    RFM.read_fits_map_L2_L3(obskey=obskey,LonSys=LonSys,
    #                                            Level="L3",
    #                                            target=target,FiveMicron=FiveMicron)
                    
    pathmapplots=Host_path[hostname]+'/L3 Plots/'+subproj+'/'
    if not os.path.exists(pathmapplots):
        os.makedirs(pathmapplots)
    ###########################################################################
    # Special for limb correction
    ###########################################################################             
    amfdata=1.0#(1.0/sza+1.0/eza)/2.0
    #figamf,axsamf=pl.subplots(figsize=(8.0,4.0), dpi=150, facecolor="white")
    #axsamf.imshow(amfdata,vmin=-5.,vmax=5.)
    if obskey=="20220730UTa":
        pathFITS='C:/Astronomy/Projects/Planets/Jupiter/Imaging Data/Mapping/'
        amf=fits.open(pathFITS+"2022-07-30-amf_CM2_L360_MAP-BARE.fit")
        amf.info()
        amfhdr=amf[0].header
        amfdata=5.*amf[0].data/65535.
        amf.close()
    elif obskey=="20220919UTa":                
        pathFITS='C:/Astronomy/Projects/Planets/Jupiter/Imaging Data/Mapping/'
        amf=fits.open(pathFITS+"2022-09-19-amf_CM2_L360_MAP-BARE.fit")
        amf.info()
        amfhdr=amf[0].header
        amfdata=5.*amf[0].data/65535.
        amf.close()

    #pl.imshow(amfdata)
    ###########################################################################
    # Set up figure and axes for plots
    ###########################################################################             
    if CMpref=='subobs':
        fNH3PlotCM=fNH3CM
        PCldPlotCM=PCldCM
        #if FiveMicron:
        #    micronPlotCM=micronhdr["CM"+LonSys]
    else:
        fNH3PlotCM=CMpref
        PCldPlotCM=CMpref
    NH3LonLims=[fNH3PlotCM-LonRng,fNH3PlotCM+LonRng]
    LonLimsEast=[360-NH3LonLims[1],360-NH3LonLims[0]]

    print("###################################################################")
    print("#######fNH3PlotCM=",fNH3PlotCM)
    print("fNH3PlotCM+LonRng,fNH3PlotCM-LonRng=",fNH3PlotCM+LonRng,fNH3PlotCM-LonRng)
    print("#######NH3LonLims=",NH3LonLims)
    print("#######360-NH3LonLims=",360-np.array(NH3LonLims))
    print("###################################################################")
    #amfpatch=MP.make_patch(amfdata,CoLatLims,NH3LonLims,fNH3PlotCM,LonRng,pad=True)

    ###########################################################################
    ## Just RGB and Abundance
    ###########################################################################
    #cbttl="Mean="+str(np.mean(fNH3_patch_mb))[:3]+" $\pm$ "+str(np.std(fNH3_patch_mb))[:2]
    fNH3_patch_mb,TestfNH3,tx_fNH3,fnNH3,RGB4Display=mac.map_and_context(obskey,fNH3data,
                                                       fNH3hdr["DATE-OBS"],fNH3hdr["BUNIT"],
                                                       fNH3hdr["FILENAME"],
                                                       RGB,RGBtime,
                                                       LonSys,CoLatLims,NH3LonLims,
                                                       LonRng,fNH3PlotCM,
                                                       amfdata,coef[0],fNH3low,fNH3high,
                                                       showbands,FiveMicron,figxy,
                                                       ctbls[0],pathmapplots,Level='L3',
                                                       param_name='fNH3',
                                                       cont=("contours" in plotoptions),
                                                       suptitle="Ammonia Mole Fraction",
                                                       cbar_title="Ammonia Mole Fraction (ppm)",
                                                       ROI=ROI,smoothcont=smoothcont,
                                                       dataversion=dataversion,noplot=False)
    

    ###########################################################################
    ## Just RGB and Cloud Pressure
    ###########################################################################
    PCld_patch,TestPCld,tx_PCld,fnPCld,RGB4Display=mac.map_and_context(obskey,PClddata,
                                                        PCldhdr["DATE-OBS"],PCldhdr["BUNIT"],PCldhdr["FILENAME"],
                                                        RGB,RGBtime,
                                                        LonSys,CoLatLims,NH3LonLims,
                                                        LonRng,PCldPlotCM,
                                                        amfdata,coef[1],PCldlow,PCldhigh,
                                                        showbands,FiveMicron,figxy,
                                                        ctbls[1],pathmapplots,Level='L3',
                                                        param_name='PCld',
                                                        cont=("contours" in plotoptions),
                                                        suptitle="Cloud Top Pressure",
                                                        cbar_rev=True,
                                                        cbar_title="Cloud Top Pressure (mb)",
                                                        ROI=ROI,smoothcont=smoothcont,
                                                        dataversion=dataversion,noplot=False)

    ###########################################################################
    ## AOI and CI just for HST
    ###########################################################################
    if dataversion=='H':
        AOI_patch,TestAOI,tx_AOI,fnAOI,RGB4Display=mac.map_and_context(obskey,AOIdata,
                                                            AOIhdr["DATE-OBS"],AOIhdr["BUNIT"],AOIhdr["FILENAME"],
                                                            RGB,RGBtime,
                                                            LonSys,CoLatLims,NH3LonLims,
                                                            LonRng,fNH3PlotCM,
                                                            amfdata,coef[1],AOIlow,AOIhigh,
                                                            showbands,FiveMicron,figxy,
                                                            'Greys_r',pathmapplots,Level='L3',
                                                            param_name='AOI',
                                                            cont=("contours" in plotoptions),
                                                            suptitle="Altitude Opacity Index",
                                                            cbar_rev=False,
                                                            cbar_title="AOI",
                                                            ROI=ROI,smoothcont=smoothcont,
                                                            dataversion=dataversion,noplot=False)

        CI_patch,TestCI,tx_CI,fnCI,RGB4Display=mac.map_and_context(obskey,CIdata,
                                                            CIhdr["DATE-OBS"],CIhdr["BUNIT"],CIhdr["FILENAME"],
                                                            RGB,RGBtime,
                                                            LonSys,CoLatLims,NH3LonLims,
                                                            LonRng,fNH3PlotCM,
                                                            amfdata,coef[1],CIlow,CIhigh,
                                                            showbands,FiveMicron,figxy,
                                                            'Spectral',pathmapplots,Level='L3',
                                                            param_name='CI',
                                                            cont=("contours" in plotoptions),
                                                            suptitle="Color Index",
                                                            cbar_rev=True,
                                                            cbar_title="CI",
                                                            ROI=ROI,smoothcont=smoothcont,
                                                            dataversion=dataversion,noplot=False)
       
    if "wave" in plotoptions:
        L4M.RossbyWavePlot(obskey,NH3LonLims,CoLatLims,fNH3_patch_mb*fNH3factor,PCld_patch,[6,6],
                           pathmapplots,LonSys,dataversion=dataversion,LatSlices=[[-11,-13],[-8,-10],[-6,-8]])

    ###########################################################################
    ## Just RGB and 5 micron
    ###########################################################################
    if FiveMicron:
        micron_patch,Testmicron,tx_micron,fn5um=mac.map_and_context(np.log10(microndatar),micronhdr,
                                                          RGB,RGBtime,
                                                          LonSys,CoLatLims,NH3LonLims,
                                                          LonRng,PCldPlotCM,
                                                          amfdata,0.0,micronlow,micronhigh,
                                                          showbands,FiveMicron,figxy,
                                                          "gist_heat",pathmapplots,Level='L3',
                                                          suptitle="5 micron Radiance (log10)",
                                                          cbar_title="Log10(5um radiance)")

   
    ###########################################################################
    ## Compute Band or ROI Scatter Plot (PCloud vs fNH3)
    ###########################################################################
    print("0000000000000000000000 GMM_clusters= ",GMM_clusters)
    #return()
    if "scatter" in plotoptions:
        maptitles=["Cloud Pressure (mb)",
                   "Context Image (673/502/395nm)",
                   "Ammonia Mole Fraction (ppm)"]
        ROIout,Mahalanobis_out,figscatter,axsscatter,axsmaps=masc.map_and_scatter_SCubed(obskey,ROI_ID,fNH3_patch_mb,PCld_patch,PClddata,RGB4Display,fNH3hdr['DATE-OBS'],LonSys,
            CoLatLims,NH3LonLims,LonRng,PCldPlotCM,
            amfdata,coef[0],tx_fNH3,tx_PCld,fNH3low,fNH3high,PCldlow,PCldhigh,
            figxy,ctbls,pathmapplots,"Blank","Ammonia Mole Fraction vs Cloud Pressure",
            Level='L3',maptitles=maptitles,
            cbar_rev=True,cbar_title="Cloud-top Pressure (mb)",
            axis_inv=True,ROI=ROI,cont=("contours" in plotoptions),
            smoothcont=smoothcont,smoothpatch=smoothpatch,
            dataversion=dataversion,fNH3factor=fNH3factor,
            GMM_clusters=GMM_clusters,plot_ellipse=plot_ellipse)
        print("############### ROIout= ",ROIout)
        print()
        
        # Open the CSV file for writing
        print("###############################")
        print("###############################")
        fnout=mfn.make_L2_L3_map_png_filenames(obskey,fnNH3,'L3',LonSys,CoLatLims,LonLimsEast,
                                     coef=0.0,FiveMicron=False,
                                     dataversion=dataversion,param_name='PCld_vs_fNH3')
        write_Mahal_out(Mahalanobis_out,pathmapplots,fnout)
        ROIS.flatten_json_agg_to_csv(ROIout, pathmapplots+fnout.replace('.png','_ROI.csv'))
        
        #######################################################################
        # Overplot Gaussian Mixture Model (GMM) Mahalanobis ellipses
        #######################################################################
        print("@@@@@@@@@@@@@@@@@@@@@ GMM_clusters= ",GMM_clusters)
        #return()
        if 3<GMM_clusters<7:
            GMM_overplot(axsscatter,obskey,ROI_ID,maptitles[2],dataversion='H',
                         fNH3factor=fNH3factor,total_clusters=GMM_clusters)

        #######################################################################
        # Overplot comparision data
        #######################################################################
        compare_scatter_overplot(compare,axsscatter,axsmaps)
            
        #######################################################################
        # BEGIN: EXPERIMENTAL CODE TO OVERPLOT JUNO'S GROUND TRACK
        # CURRENTLY HARDCODED FOR A GIVEN EPOCH
        #######################################################################
        Juno=False
        if Juno:
            import planetmapper as pm
            import spiceypy as spice
            import convert_system3_to_I_II_spice as convert
            Juno_Lat=[]
            Juno_Lon1=[]
            times = np.arange(
                np.datetime64('2025-10-17T14:25:00'),
                np.datetime64('2025-10-17T14:48:00'),
                np.timedelta64(1, 'm')
            )
            time_strings = np.datetime_as_string(times)
            for time in time_strings:
                bodyJUNO = pm.BodyXY('Jupiter', time, sz=500,observer='JUNO')
                Juno_Lat.append(bodyJUNO.subpoint_lat)
                D=convert.convert_system3_to_I_II_spice(time, bodyJUNO.subpoint_lon)
                Juno_Lon1.append(D["System I"])
            
            print("############################")
            print(Juno_Lon1,Juno_Lat)
            print(np.array(Juno_Lon1),np.array(Juno_Lat))
            axsmaps[0].scatter(np.array(Juno_Lon1),np.array(Juno_Lat),marker='+',c='k',s=0.5)
            axsmaps[1].scatter(np.array(Juno_Lon1),np.array(Juno_Lat),marker='+',c='k',s=0.5)
            axsmaps[2].scatter(np.array(Juno_Lon1),np.array(Juno_Lat),marker='+',c='k',s=0.5)
        #######################################################################
        # END: EXPERIMENTAL CODE TO OVERPLOT JUNO'S GROUND TRACK
        # CURRENTLY HARDCODED FOR A GIVEN EPOCH
        #######################################################################
            
        #######################################################################
        # BEGIN: SEGMENTATION CODE WITH TAILORING FOR HST AND SCT
        #######################################################################        
        if segment:
            if dataversion=='H':
                NH3thresh=170
                Cloudthresh=1800
                NEDFthresh=2500
                collection='HST'
            else:
                NH3thresh=135
                Cloudthresh=1800
                NEDFthresh=2030
                
            fNH3_mask, labeled_fNH3, props_fNH3= \
                FB.process_blob(fNH3_patch_mb, PCld_patch, CoLatLims, NH3LonLims, 
                                timearray='None',
                                threshold_abs=NH3thresh, mode='max',dataversion=dataversion)
            
            Plum_mask, labeled_Plum, props_Plum= \
                FB.process_blob(PCld_patch, fNH3_patch_mb, CoLatLims, NH3LonLims, 
                                timearray='None', 
                                threshold_abs=Cloudthresh, mode='min',dataversion=dataversion)
            
            NEDF_mask, labeled_NEDF, props_NEDF= \
                FB.process_blob(PCld_patch, fNH3_patch_mb, CoLatLims, NH3LonLims, 
                                timearray='None', 
                                threshold_abs=NEDFthresh, mode='max',dataversion=dataversion)
                
            import make_lat_lon_str as MLLS
            latstr,lonstr=MLLS.make_lat_lon_str(CoLatLims,NH3LonLims)

            fnout=mfn.make_L2_L3_map_png_filenames(obskey,fnNH3,'L3',LonSys,CoLatLims,LonLimsEast,
                                         coef=0.0,FiveMicron=False,
                                         dataversion=dataversion,param_name='Gyre')
            FB.export_regions_to_csv(props_fNH3, NH3thresh, 
                                     pathmapplots+fnout.replace('.png','.csv'))
            fnout=mfn.make_L2_L3_map_png_filenames(obskey,fnNH3,'L3',LonSys,CoLatLims,LonLimsEast,
                                         coef=0.0,FiveMicron=False,
                                         dataversion=dataversion,param_name='Plume')
            FB.export_regions_to_csv(props_Plum, Cloudthresh, 
                                     pathmapplots+fnout.replace('.png','.csv'))
            fnout=mfn.make_L2_L3_map_png_filenames(obskey,fnNH3,'L3',LonSys,CoLatLims,LonLimsEast,
                                         coef=0.0,FiveMicron=False,
                                         dataversion=dataversion,param_name='HotSpot')
            FB.export_regions_to_csv(props_NEDF, NEDFthresh, 
                                     pathmapplots+fnout.replace('.png','.csv'))

            FB.plot_regions_on_axis(axsmaps[1], labeled_fNH3, props_fNH3,dataversion=dataversion,
                                    lon_lims=NH3LonLims,LatLims=CoLatLims,
                                    plot_contours=False, plot_masks=True,
                                    plot_labels=False,contour_color='C0')
            FB.plot_regions_on_axis(axsmaps[1], labeled_Plum, props_Plum,dataversion=dataversion,
                                    lon_lims=NH3LonLims,LatLims=CoLatLims,
                                    plot_contours=False, plot_masks=True,
                                    plot_labels=False, contour_color='white')
            FB.plot_regions_on_axis(axsmaps[1], labeled_NEDF, props_NEDF,dataversion=dataversion,
                                    lon_lims=NH3LonLims,LatLims=CoLatLims,
                                    plot_contours=False, plot_masks=True,
                                    plot_labels=False, contour_color='black')
            
        figscatter.savefig(pathmapplots+fnout.replace('.png','_scatter.png'),dpi=300)
        
        if "surface" in plotoptions:
            print("#############",PCld_patch.shape,fNH3_patch_mb.shape)
            msurf.map_cloudsurface(PCld_patch,fNH3_patch_mb*fNH3factor,RGB4Display,
                                   PCldhdr,fNH3hdr,RGBtime,
                                   LonSys,CoLatLims,[360-NH3LonLims[1],360-NH3LonLims[0]],
                                   180,180,pathmapplots,dataversion=dataversion)
        
        #######################################################################
        # BEGIN: SPECIAL SCATTER/ROI HANDLING FOR HSI FOR AOI AND CI
        #######################################################################
        if dataversion=='H':
            ctbls=['Spectral','Greys_r']
            ROIout,Mahalanobis_out,figscatter,axsscatter,axsmaps=masc.map_and_scatter_SCubed(obskey,ROI_ID,CI_patch,AOI_patch,AOIdata,RGB4Display,AOIhdr['DATE-OBS'],LonSys,
                CoLatLims,NH3LonLims,LonRng,PCldPlotCM,
                amfdata,coef[0],tx_AOI,tx_CI,CIlow,CIhigh,AOIlow,AOIhigh,
                figxy,ctbls,pathmapplots,"Blank","Altitude Opacity Index vs Color Index",
                Level='L3',maptitles=["Altitude Opacity Index (AOI)",
                           "Context Image (673/502/395nm)",
                           "Color Index (CI)"],
                cbar_rev=False,cbar_title="Cloud-top Pressure (mb)",
                axis_inv=False,ROI=ROI,cont=("contours" in plotoptions),
                smoothcont=smoothcont,smoothpatch=smoothpatch,dataversion=dataversion,
                fNH3factor=1.0,GMM_clusters=GMM_clusters,plot_ellipse=plot_ellipse)
            fnout=mfn.make_L2_L3_map_png_filenames(obskey,fnNH3,'L3',LonSys,CoLatLims,LonLimsEast,
                                         coef=0.0,FiveMicron=False,
                                         dataversion=dataversion,param_name='AOI_vs_CI')
            write_Mahal_out(Mahalanobis_out,pathmapplots,fnout)
            ROIS.flatten_json_agg_to_csv(ROIout, pathmapplots+fnout.replace('.png','_ROI.csv'))
            print("############### ROIout= ",ROIout)
                
            figscatter.savefig(pathmapplots+fnout.replace('.png','_scatter.png'),dpi=300)

    if 'resid' in plotoptions:
        norm_A,norm_B,resid_AB=residual_2d(fNH3_patch_mb,PCld_patch)


        if 'correl' in plotoptions:
            #figc,axsc=pl.subplots(1,figsize=(5,5), dpi=150, facecolor="white")
            #figc.suptitle(obskey+" Correlation")
            boxwidthdeg=2.5
            cc2d=rolling_corr2d(norm_A,norm_B,boxwidthdeg,dataversion=dataversion)
            print("########### cc2d.shape= ",cc2d.shape,np.max(cc2d))

        ctbls=["seismic_r","BrBG"]
        cc2dlow, cc2dhigh, resid_ABlow, resid_ABhigh = -1, 1, -0.8, 0.8

        ROIout,Mahalanobis_out,figscatter,axsscatter,axsmaps=masc.map_and_scatter_SCubed(obskey,ROI_ID,cc2d,resid_AB,PClddata,RGB4Display,fNH3hdr['DATE-OBS'],LonSys,
            CoLatLims,NH3LonLims,LonRng,PCldPlotCM,
            amfdata,coef[0],tx_fNH3,tx_PCld,cc2dlow,cc2dhigh,resid_ABlow,resid_ABhigh,
            figxy,ctbls,pathmapplots,"Blank","Normalized fNH3 Residuals vs Box Correlation",
            Level='L3',maptitles=["Normalized Residuals (fNH3 - PCld)",
                       "Context Image (673/502/395nm)",
                       str(boxwidthdeg)+"x"+str(boxwidthdeg)+" deg Box Correlation"],cbar_rev=False,cbar_title="Cloud-top Pressure (mb)",
            axis_inv=False,ROI=ROI,cont=("contours" in plotoptions),
            smoothcont=smoothcont,smoothpatch=smoothpatch,dataversion=dataversion,
            fNH3factor=1.0,plot_ellipse=plot_ellipse)
        fnout=mfn.make_L2_L3_map_png_filenames(obskey,fnNH3,'L3',LonSys,CoLatLims,LonLimsEast,
                                     coef=0.0,FiveMicron=False,
                                     dataversion=dataversion,param_name='Resid_vs_Correl')
        write_Mahal_out(Mahalanobis_out,pathmapplots,fnout)
        ROIS.flatten_json_agg_to_csv(ROIout, pathmapplots+fnout.replace('.png','_ROI.csv'))

        figscatter.savefig(pathmapplots+fnout.replace('.png','_scatter.png'),dpi=300)

    ###########################################################################
    ## Compute Scatter Plot (PCloud vs 5um radiance)
    ###########################################################################
    if FiveMicron:
        mas.map_and_scatter(PCld_patch,micron_patch,np.log10(microndatar),fNH3hdr,LonSys,
                        CoLatLims,NH3LonLims,LonRng,PCldPlotCM,fnNH3,
                        coef[1],tx_PCld,PCldlow,PCldhigh,micronlow,micronhigh,
                        figxy,"gist_heat",pathmapplots,"5um Radiance & PCloud (contours)",
                        "PCloud vs 5um Radiance",Level='L3',FiveMicron=True,cbar_rev=False,swap_xy=True,
                        axis_inv=True,cbar_title="Log10(5um radiance)")

    ###########################################################################
    ## Compute Scatter Plot (fNH3 vs 5um radiance)
    ###########################################################################
    if FiveMicron:
        mas.map_and_scatter(fNH3_patch_mb,micron_patch,np.log10(microndatar),fNH3hdr,LonSys,
                        CoLatLims,NH3LonLims,LonRng,PCldPlotCM,fnNH3,
                        0.0,tx_fNH3,fNH3low,fNH3high,micronlow,micronhigh,
                        figxy,"gist_heat",pathmapplots,"fNH3 vs 5um Radiance",
                        "5um Radiance & fNH3 (contours)",Level='L3',FiveMicron=True,
                        cbar_rev=False,swap_xy=False,
                        axis_inv=True,cbar_title="Log10(5um radiance)")
   
    #if ROI:
        #print("#############################")
        #print("ROIout[obskey].keys()=",ROIout[obskey].keys())
        #print("ROIout[obskey]['cov_matrix'][0]=",ROIout[obskey]['cov_matrix'][0])
        #print("ROIout[obskey]['nsamples']=",ROIout[obskey]['nsamples'])
    #if "scatter" in plotoptions:
    #    return(ROIout)
    #return(dateobs,roilabel,mean1,stdv1,mean2,stdv2,meanamf)


def load_png(file_path):
    """
    Purpose: Properly load a 48-bit PNG file
    Read from KITTI .png file
    Args:
        file_path string: file path(absolute)
    Returns:
        data (numpy.array): data of image in (Height, Width, 3) layout
    
    FROM: https://www.programcreek.com/python/example/98900/png.Reader
    """
    import png
    import numpy as np

    flow_object = png.Reader(filename=file_path)
    flow_direct = flow_object.asDirect()
    flow_data = list(flow_direct[2])
    (w, h) = flow_direct[3]['size']

    flow = np.zeros((h, w, 3), dtype=np.float64)
    for i in range(len(flow_data)):
        flow[i, :, 0] = flow_data[i][0::3]
        flow[i, :, 1] = flow_data[i][1::3]
        flow[i, :, 2] = flow_data[i][2::3]

    return flow.astype(np.uint16) 

