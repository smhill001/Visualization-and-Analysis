def surface_helper(fig3d,ax3d,LonSys,Lons,Lats,zmin,zmax,title,aspect=30):
    from matplotlib import cm, colors
    import pylab as pl
    import numpy as np

    ax3d.set_zlim(zmin,zmax)
    ax3d.invert_xaxis()
    ax3d.set_box_aspect((np.ptp(Lons), np.ptp(Lats), aspect))
    #ax3d.view_init(30, -60, 0) 
    #ax3d.view_init(75 -60, 0) 
    #ax3d.view_init(45, -60, 0) 
    ax3d.view_init(60, -75, 0) 
    #ax3d.view_init(45, -45, 0) 
    #ax3d.view_init(30, -45, 0) 
    #ax3d.view_init(15, -15, 0) 
    ax3d.set_xlabel('Sys '+LonSys+' Longitude deg')
    ax3d.set_ylabel('PG Latitude (deg)')
    ax3d.set_title(title)

    if "on Pressure Surface" in title:
        ax3d.set_zlabel('Pressure (mb)')
        ax3d.invert_zaxis()
    elif "on Ammonia Surface" in title:
        ax3d.set_zlabel('fNH3 (ppm)')
    ax3d.set_axis_off()
    #fig3d.subplots_adjust(left=0.05, bottom=0.03, right=0.98, top=0.95)     
    fig3d.subplots_adjust(left=0.05, bottom=0.2, right=0.98, top=0.8)     


def map_cloudsurface(PCld_patch,fNH3_patch_mb,RGB4Display,
                     HDRCld,HDRfNH3,timeRGB,
                     LonSys,LatLims,LonLims,LonRng,PlotCM,pathout,
                     dataversion=2):

    import sys
    drive='c:'
    sys.path.append(drive+'/Astronomy/Python Play')
    sys.path.append(drive+'/Astronomy/Python Play/Util_P3')
    sys.path.append(drive+'/Astronomy/Python Play/SpectroPhotometry/Spectroscopy')
    sys.path.append('./Services')

    from matplotlib import cm, colors
    import pylab as pl
    import numpy as np

    fig3dCld, ax3dCld = pl.subplots(1,figsize=(12,8),subplot_kw={"projection": "3d","proj_type":"ortho"})
    fig3dboth, ax3dboth = pl.subplots(1,figsize=(12,8),subplot_kw={"projection": "3d","proj_type":"ortho"})
    fig3dRGBPCld, ax3dRGBPCld = pl.subplots(1,figsize=(12,8),subplot_kw={"projection": "3d","proj_type":"ortho"})
    fig3dRGBfNH3, ax3dRGBfNH3 = pl.subplots(1,figsize=(12,8),subplot_kw={"projection": "3d","proj_type":"ortho"})
    fig3dNH3, ax3dNH3 = pl.subplots(1,figsize=(12,8),subplot_kw={"projection": "3d","proj_type":"ortho"})
    fig3dIRTFPCld, ax3dIRTFPCld = pl.subplots(1,figsize=(12,8),subplot_kw={"projection": "3d","proj_type":"ortho"})
    
    # Make data.
    if dataversion==1 or dataversion==2:
        Lons = np.arange(360-int(LonLims[0]),360-int(LonLims[1]),-1)
        Lats = np.arange(90-LatLims[0],90-LatLims[1], -1.0)
    elif dataversion=='H': ##!!!!!!! Need to work on this
        Lons = np.arange(360-LonLims[0],360-LonLims[1],-0.05)
        Lats = np.arange(90-LatLims[0],90-LatLims[1], -0.05)
        
    zmin=0
    zmax=3000
    print(Lats)
    X, Y = np.meshgrid(Lons, Lats)
    Zraw = PCld_patch
    Wraw = fNH3_patch_mb
    Img=RGB4Display
    
    from scipy.ndimage import gaussian_filter
    
    # Smooth with a standard deviation (sigma) of 1 pixel
    # Higher sigma values yield a heavier blur
    if dataversion=='H':
        Z=gaussian_filter(PCld_patch,sigma=5)
        W=gaussian_filter(fNH3_patch_mb,sigma=5)
    else:
        Z=Zraw
        W=Wraw

    
    fnskeleton='_Sys'+LonSys+'_N'+\
                str(90-LatLims[0])+'-S'+str(LatLims[1]-90)+\
                '_Lon'+str(np.mod(360-int(LonLims[1]),360)).zfill(3)+'-'+\
                    str(np.mod(360-int(LonLims[0]),360)).zfill(3)
    print("############# fnskel=",fnskeleton)
    
    ###########################################################################
    # Plot the Cloud surface.
    print("############# X, Y, Z=",X.shape,Y.shape,Z.shape)
    ###########################################################################
    # Create PCld facecolors as 4th data set
    if dataversion=='H':
        norm = colors.Normalize(vmin=500, vmax=3500)
    else:
        norm = colors.Normalize(vmin=1600, vmax=2200)
    cmap = cm.get_cmap('Blues') 
    facecolors = cmap(norm(Zraw))
    ###########################################################################
    #from matplotlib.colors import LightSource
    #light = LightSource(
    #    azdeg=225, 
    #    altdeg=45,
    #    hsv_min_val=0.8, # Darkens the deepest shadows (Lower = higher contrast)
    #    hsv_max_val=1.0  # Brightens the highest peaks (Higher = punchier highlights)
    #)
    
    #shaded_colors = light.shade_rgb(facecolors, Z, blend_mode='overlay')
    
    surfPCld = ax3dCld.plot_surface(X, Y, Z, facecolors=facecolors, shade=True,
                                    #lightsource=light, 
                                    rstride=1, cstride=1, antialiased=False)


    #surfPCld = ax3dCld.plot_surface(X, Y, Z, cmap="Blues",linewidth=0, 
    #                                antialiased=False,
    #                                vmin=0,vmax=3000)
    
    title='Cloud Pressure Plotted on Pressure Surface'
    if HDRCld:
        title=title+'\n'+HDRCld['DATE-OBS']
    if dataversion=='H':
        aspect=10
    else:
        aspect=30
    surface_helper(fig3dCld,ax3dCld,LonSys,Lons,Lats,zmin,zmax,title,aspect=aspect)

    cbarCld=fig3dCld.colorbar(surfPCld, shrink=0.35, aspect=15, label='Pressure (mb)',
                       pad=0.2)
    cbarCld.set_ticks(ticks=[1400,1600,1800,2000,2200], labels=[1400,1600,1800,2000,2200])
    cbarCld.ax.invert_yaxis()
    if HDRCld:
        fig3dCld.savefig(pathout+HDRCld['FILENAME'][0:26]+'L3Surf_PonP'+fnskeleton+'.png',dpi=300)

    ###########################################################################
    # Create fNH3 facecolors as 4th data set
    if dataversion=='H':
        norm = colors.Normalize(vmin=0, vmax=450)
    else:
        norm = colors.Normalize(vmin=60, vmax=160)
    cmap = cm.get_cmap('terrain_r') 
    facecolors = cmap(norm(Wraw))

    ###########################################################################
    # Plot fNH3 on Pressure surface
    surfboth = ax3dboth.plot_surface(X, Y, Z, facecolors=facecolors, 
                                     rstride=1, cstride=1, antialiased=False)
    title='fNH3 Plotted on Pressure Surface'
    if HDRCld and HDRfNH3:
        title='fNH3 Plotted on Pressure Surface'
        title=title+'\nPressure:'+HDRCld['DATE-OBS']+' | fNH3: '+HDRfNH3['DATE-OBS']
    surface_helper(fig3dboth,ax3dboth,LonSys,Lons,Lats,zmin,zmax,title,aspect=aspect)
    cbarboth=fig3dboth.colorbar(surfboth, shrink=0.35, aspect=15, label='fNH3 (ppm)',
                       pad=0.2)
    cbarboth.set_ticks(ticks=[0,0.25,0.5,0.75,1.0], labels=[160,135,110,85,60])
    cbarboth.ax.invert_yaxis()
    #!! Need to fix this colorbar
    if HDRCld:
        fig3dboth.savefig(pathout+HDRCld['FILENAME'][0:26]+'L3Surf_NonP'+fnskeleton+'.png',dpi=300)

    ###########################################################################
    # Plot Context Image (RGB) on Pressure surface
    #light = LightSource(
    #    azdeg=225, 
    #    altdeg=45,
    #    hsv_min_val=0.8, # Darkens the deepest shadows (Lower = higher contrast)
    #    hsv_max_val=1.0  # Brightens the highest peaks (Higher = punchier highlights)
    #)
    #facecolors=np.clip(Img,0.0,1.0)
    #shaded_colors = light.shade_rgb(facecolors, Z, blend_mode='overlay')
    
    #surf = ax3dRGBPCld.plot_surface(X, Y, Z, facecolors=shaded_colors, shade=False,
    #                                #lightsource=light, 
    #                                rstride=1, cstride=1, antialiased=False)
    
    surf = ax3dRGBPCld.plot_surface(X, Y, Z, facecolors=np.clip(Img,0.0,1.0),
                                    rstride=1, cstride=1, antialiased=False)
    
    title='Context Image Plotted on Pressure Surface'
    if HDRCld and timeRGB:
        title=title+'\nPressure:'+HDRCld['DATE-OBS']+' | RGB: '+timeRGB+'Z'
    surface_helper(fig3dRGBPCld,ax3dRGBPCld,LonSys,Lons,Lats,zmin,zmax,title,aspect=aspect)
    cbarRGBPCld=fig3dCld.colorbar(surf, shrink=0.35, aspect=15, label='Pressure (mb)',
                       pad=0.2)
    cbarRGBPCld.ax.set_visible(False)
    if HDRCld:
        fig3dRGBPCld.savefig(pathout+HDRCld['FILENAME'][0:26]+'L3Surf_ConP'+fnskeleton+'.png',dpi=300)

    ###########################################################################
    # Plot IRTF/iSHELL image from 2025-10-16 for special case on Pressure surface
    
    if dataversion=='H':
    
        IRTF=pl.imread("jup56_104img_prof_Large-NH3spec2-CropRot_CM2_L360_MAP-BARE-Crop.png")
        
        #from skimage.transform import resize
        #enlarged_IRTF = resize(IRTF, (1200, 400), order=3)
        from scipy.ndimage import zoom
        enlarged_IRTF = zoom(IRTF, zoom=(10,10,1), order=3)
        print("##############################################")
        print("Z.shape=",Z.shape)
        print("IRTF.shape=",IRTF.shape)
        print("enlarged_IRTF.shape=",enlarged_IRTF.shape)
        print("##############################################")
        surf = ax3dIRTFPCld.plot_surface(X, Y, Z, facecolors=np.clip(enlarged_IRTF,0.0,1.0),
                                        rstride=1, cstride=1, antialiased=False)
        title='IRTF Image Plotted on Pressure Surface'
        if HDRCld and timeRGB:
            title=title+'\nPressure:'+HDRCld['DATE-OBS']+' | RGB: '+timeRGB+'Z'
        surface_helper(fig3dIRTFPCld,ax3dIRTFPCld,LonSys,Lons,Lats,zmin,zmax,title,aspect=aspect)
        #ax3dIRTFPCld.invert_xaxis()
        cbarRGBPCld=fig3dCld.colorbar(surf, shrink=0.35, aspect=15, label='Pressure (mb)',
                           pad=0.2)
        cbarRGBPCld.ax.set_visible(False)
        if HDRCld:
            fig3dIRTFPCld.savefig(pathout+HDRCld['FILENAME'][0:26]+'L3Surf_IonP'+fnskeleton+'.png',dpi=300)

    ###########################################################################
    # Plot Context Image on fNH3 surface
    surf = ax3dRGBfNH3.plot_surface(X, Y, W, facecolors=np.clip(Img,0.0,1.0), 
                                    rstride=1, cstride=1, antialiased=False)
    title='Context Image Plotted on Ammonia Surface'
    if HDRfNH3 and timeRGB:
        title=title+'\nfNH3:'+HDRfNH3['DATE-OBS']+' | RGB: '+timeRGB+'Z'
    surface_helper(fig3dRGBfNH3,ax3dRGBfNH3,LonSys,Lons,Lats,0,200,title,aspect=aspect)
    cbarRGBfNH3=fig3dCld.colorbar(surf, shrink=0.35, aspect=15, label='Pressure (mb)',
                       pad=0.2)
    cbarRGBfNH3.ax.set_visible(False)
    if HDRCld:
        fig3dRGBfNH3.savefig(pathout+HDRCld['FILENAME'][0:26]+'L3Surf_ConN'+fnskeleton+'.png',dpi=300)

    ###########################################################################
    # Plot the NH3 surface.
    surffNH3 = ax3dNH3.plot_surface(X, Y, W, cmap="terrain_r",
                           #linewidth=0, antialiased=False,vmin=60,vmax=160)        
                           linewidth=0, antialiased=False,vmin=0,vmax=450)        
    title='fNH3 Plotted on Ammonia Surface'
    if HDRfNH3:
        title=title+'\n'+HDRfNH3['DATE-OBS']
    surface_helper(fig3dNH3,ax3dNH3,LonSys,Lons,Lats,0,200,title,aspect=aspect)
    cbarNH3=fig3dboth.colorbar(surffNH3, shrink=0.35, aspect=15, label='fNH3 (ppm)',
                       pad=0.2)
    if HDRCld:
        fig3dNH3.savefig(pathout+HDRCld['FILENAME'][0:26]+'L3Surf_NonN'+fnskeleton+'.png',dpi=300)
