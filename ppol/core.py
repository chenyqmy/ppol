#!/usr/bin/env python

# Copyright 2019 John-Robert Scholz
#
# This file is part of Ppol.
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in
# all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

# -*- coding: utf-8 -*-


#####  python modules import  #####
import os
import sys
import time
import scipy
import shutil
import warnings
warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)
import datetime
import numpy as np
import pandas as pd


#####  matplotlib modules import  #####
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, FancyArrowPatch


#####  obspy modules import  #####
from obspy import read, read_events, UTCDateTime
from obspy.core.stream import Stream, Trace
from obspy.signal import rotate
from obspy.taup import TauPyModel
from obspy.geodetics.base import gps2dist_azimuth, kilometer2degrees


#####  ppol utils import  #####
from ppol import util


# P-wave polarization (most important functions)
def ppol_fit(func, BAZs, Orients, sigma=None, absolute_sigma=True, p0=None):

    """
    PERFORM PPOL FIT VIA A FIT FUNCTION
    -----------------------------------



    `func` is a function itself returning y-values in radiants.

    `BAZs` and `Orients` must be passed in degrees, not radiants.

    Check:
    https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.curve_fit.html

    Returns two lists: parameter fits and respective standard deviations
    """

    BAZs_rad               = BAZs * np.pi/180
    Orients_rad            = Orients * np.pi/180
    if np.array(sigma).any():
        sigma_rad = sigma * np.pi/180
    else:
        sigma_rad = np.array([])
    

    try:
        popt, pcov         = scipy.optimize.curve_fit(func, BAZs_rad, Orients_rad, sigma=sigma_rad, absolute_sigma=absolute_sigma, p0=p0)
        perr               = np.sqrt(np.diag( pcov ))

        if not np.isnan(popt).all() and np.isnan(perr).all():
            raise ValueError

        return popt * 180/np.pi, perr * 180/np.pi

    
    except TypeError:       # e.g. number measurements m < number parameters (n=5)
        print(u'WARNING: Ppol fit: %s measurements < %s fit parameters. Set to nan.' % (len(BAZs), 5))
        
        popt = np.ones( 5 ) * np.nan
        perr = np.ones( 5 ) * np.nan
        return popt, perr


    except ValueError:      # ppol fit too bad
        print(u'WARNING: Ppol fit: all errors are nan, indicating individual measurements do NOT cover enough back-')
        print(u'                   azimuthal range. Fit vlaues set to nan. Adjust your conditions for better fits.')        
        
        popt = np.ones( 5 ) * np.nan
        perr = np.ones( 5 ) * np.nan
        return popt, perr
def ppol_calc(comp_1, comp_2, comp_Z=None, fix_angles='EQ', Xoffset_in_samples_for_amplitude=None):

    """
    DO INDIVIDUAL PPOL MEASUREMENTS
    -------------------------------

    Take data arrays and perform 2-D and 3-D principle component
    analysis (2-D and 3-D PCA). Components must be of equal length
    and correspond to same start and thus end times.

    Useful for seismology, for example.

        ^  
        | comp_1
        |
        |
        |
        ‎⊙ -----> comp_2
      comp_z


    180° ambiguity:
    ---------------
    
      P-waves  -->  2-D data  -->  BAZ unknown  -->  180° ambiguity    (but if one knows expected first motion)
               -->  3-D data  -->  BAZ unknown  -->  no 180° ambiguity (because P-wave must arrive from below, i.e. INC must >0°, or because of known, expected first motion)
      R-waves  -->  3-D data  -->  BAZ unknown  -->  no 180° ambiguity (retrogradicity, however, this algoirthmus does not treat surface / Rayleigh waves).

    Note: an unknown event BAZ is the same as an unknown station orientation
          with a known event BAZ.

    
    For the covariance matrix, this algorithm runs 
    demean_before=True, bias=False
    """



    ### assign input arrays to numpy 
    # Do not demean here, this is important for option `EQ_like=False`, 
    # otherwise amplitude polarities that option `EQ_like=False` needs may be wrong.
    # Nonetheless, you have to pass demeaned data that were demeand on a larger window beforehand!
    if isinstance(comp_1, Trace):
        comp_1 = comp_1.data
    else:
        comp_1 = np.array( comp_1 )

    if isinstance(comp_2, Trace):
        comp_2 = comp_2.data
    else:
        comp_2 = np.array( comp_2 )

    if np.array( comp_Z ).any():
        if isinstance(comp_Z, Trace):
            comp_Z = comp_Z.data
        else:
            comp_Z = np.array( comp_Z )



    ### IF NO Z-COMPONENT GIVEN
    if not np.array( comp_Z ).any():
 

        ### 2-D phi, horizontal plane
        covariance_matrix_2D_hori      = util.covariance_matrix(comp_1, comp_2, demean_before=True, bias=False)            # does demeaning internally!
        eig_val_2D, eig_vec_2D         = np.linalg.eig(covariance_matrix_2D_hori)
        index_array_descending_eig_val = eig_val_2D.argsort()[::-1]
        eig_val_2D                     = eig_val_2D[index_array_descending_eig_val]                                   # E-values descending
        eig_vec_2D                     = eig_vec_2D[:,index_array_descending_eig_val]                                 # E-vectors sorted acc. to E-values
        eig_vec_2D_1                   = eig_vec_2D[:,0]
        
        # Derived
        PHI_2D                         = (np.arctan2( eig_vec_2D_1[1], eig_vec_2D_1[0] ) * 180/np.pi )%360
        PHI_err_2D                     = np.arctan( np.sqrt( eig_val_2D[1]/eig_val_2D[0] )) * 180/np.pi
        SNR_HOR_2D                     = (eig_val_2D[0] - eig_val_2D[1]) / eig_val_2D[1]                          # De Meersman et al. (2006)
        POL_HOR_2D                     = 1 - eig_val_2D[1]/eig_val_2D[0]                                               # rectilinearity in horizontal plane (1 for linearised, 0 for circular polarisation). Jurkevics (1988)
        comp_R_2D, comp_T_2D           = rotate.rotate_ne_rt(comp_1, comp_2, PHI_2D)
        
        # Others
        PHI_3D                         = np.nan
        PHI_err_3D                     = np.nan
        INC_2D                         = np.nan
        INC_err_2D                     = np.nan
        INC_3D                         = np.nan
        INC_err_3D                     = np.nan
        SNR_3D                         = np.nan
        SNR_RZp_2D                     = np.nan
        SNR_RZp_3D                     = np.nan
        POL_3D                         = np.nan
        POL_RZp_2D                     = np.nan
        POL_RZp_3D                     = np.nan
        comp_R_3D                      = np.nan*comp_R_2D
        comp_T_3D                      = np.nan*comp_T_2D
        eig_val_3D                     = np.nan*eig_val_2D[index_array_descending_eig_val]                             # E-values descending
        eig_vec_3D                     = np.nan*eig_vec_2D[:,index_array_descending_eig_val]    


        ### AMBIGUITY 180°
        if fix_angles=='EQ':         # Nothing we can do solving the 180° ambiguity in 2D (this code doesn't make use of first motion information)
            pass


        elif fix_angles=='AMP':
            amp_1  = comp_1[Xoffset_in_samples_for_amplitude:][np.argmax(np.abs(comp_1[Xoffset_in_samples_for_amplitude:]))]
            amp_2  = comp_2[Xoffset_in_samples_for_amplitude:][np.argmax(np.abs(comp_2[Xoffset_in_samples_for_amplitude:]))]
            
            sign_1 = np.sign( amp_1 )
            sign_2 = np.sign( amp_2 )

            if abs(amp_1)>=abs(amp_2):
                if sign_1==1:
                    if PHI_2D>=90 and PHI_2D<=270:
                        PHI_2D = (PHI_2D+180)%360
                else:
                    if PHI_2D<=90 or PHI_2D>=270:
                        PHI_2D = (PHI_2D-180)%360
            else:
                if sign_2==1:
                    PHI_2D = PHI_2D%180
                else:
                    PHI_2D = (PHI_2D%180)+180


        else:
            pass



    ### IF Z-COMPONENT GIVEN
    elif np.array( comp_Z ).any():


        ### 2-D phi, horizontal plane
        covariance_matrix_2D_hori      = util.covariance_matrix(comp_1, comp_2, demean_before=True, bias=False)     # does demeaning internally!
        eig_val_2D, eig_vec_2D         = np.linalg.eig(covariance_matrix_2D_hori)
        index_array_descending_eig_val = eig_val_2D.argsort()[::-1]
        eig_val_2D                     = eig_val_2D[index_array_descending_eig_val]                                 # E-values descending
        eig_vec_2D                     = eig_vec_2D[:,index_array_descending_eig_val]                               # E-vectors sorted acc. to E-values
        eig_vec_2D_1                   = eig_vec_2D[:,0]
        
        # Derived
        PHI_2D                         = (np.arctan2( eig_vec_2D_1[1], eig_vec_2D_1[0] ) * 180/np.pi )%360
        PHI_err_2D                     = np.arctan( np.sqrt( eig_val_2D[1]/eig_val_2D[0] )) * 180/np.pi
        SNR_HOR_2D                     = (eig_val_2D[0] - eig_val_2D[1]) / eig_val_2D[1]                            # De Meersman et al. (2006)
        POL_HOR_2D                     = 1 - eig_val_2D[1]/eig_val_2D[0]                                            # rectilinearity in horizontal plane (1 for linearised, 0 for circular polarisation). Jurkevics (1988)
        comp_R_2D, comp_T_2D           = rotate.rotate_ne_rt(comp_1, comp_2, PHI_2D)


        ### 2-D phi, radial-vertical plane
        comp_R_2D, comp_T_2D             = rotate.rotate_ne_rt(comp_1, comp_2, PHI_2D)
        covariance_matrix_2D_radZ        = util.covariance_matrix(comp_Z, comp_R_2D, demean_before=True, bias=False)
        eig_val_2D_radZ, eig_vec_2D_radZ = np.linalg.eig(covariance_matrix_2D_radZ)
        index_array_descending_eig_val   = np.argsort( eig_val_2D_radZ )[::-1]
        eig_val_2D_radZ                  = eig_val_2D_radZ[index_array_descending_eig_val]                          # E-values descending
        eig_vec_2D_radZ                  = eig_vec_2D_radZ[:,index_array_descending_eig_val]                        # E-vectors sorted acc. to E-values
        eig_vec_2D_radZ_1                = eig_vec_2D_radZ[:,0]

        # derived
        INC_2D                           = np.arctan( eig_vec_2D_radZ_1[1] / eig_vec_2D_radZ_1[0] ) * 180/np.pi
        INC_err_2D                       = np.arctan( np.sqrt( eig_val_2D_radZ[1]/eig_val_2D_radZ[0] )) * 180/np.pi
        SNR_RZp_2D                       = (eig_val_2D_radZ[0] - eig_val_2D_radZ[1]) / eig_val_2D_radZ[1]           # De Meersman et al. (2006)
        POL_RZp_2D                       = 1 - eig_val_2D_radZ[1]/eig_val_2D_radZ[0]                                # rectilinearity in radial-vertical plane (1 for linearised, 0 for circular polarisation). Jurkevics (1988)


        ### 3-D
        covariance_matrix_3D             = util.covariance_matrix(comp_1, comp_2, comp_Z, demean_before=True, bias=False)
        eig_val_3D, eig_vec_3D           = np.linalg.eig(covariance_matrix_3D)
        index_array_descending_eig_val   = np.argsort( eig_val_3D )[::-1]
        eig_val_3D                       = eig_val_3D[index_array_descending_eig_val]                               # E-values descending
        eig_vec_3D                       = eig_vec_3D[:,index_array_descending_eig_val]                             # E-vectors sorted acc. to E-values
        eig_vec_3D_1                     = eig_vec_3D[:,0]

        # derived
        PHI_3D                           = (np.arctan2( eig_vec_3D_1[1], eig_vec_3D_1[0] ) * 180/np.pi) % 360
        PHI_err_3D                       = np.arctan( np.sqrt( eig_val_3D[2]/(eig_val_3D[1]+eig_val_3D[0]) )) * 180/np.pi
        SNR_3D                           = (eig_val_3D[0] - (eig_val_3D[1] + eig_val_3D[2])) / (eig_val_3D[1] + eig_val_3D[2])  # De Meersman et al. (2006)        
        POL_3D                           = 1 - ( eig_val_3D[1]+eig_val_3D[2] )/( 2*eig_val_3D[0] )                  # rectilinearity in 3-D. (1 for linearised, 0 for circular polarisation). Jurkevics (1988)
        comp_R_3D, comp_T_3D             = rotate.rotate_ne_rt(comp_1, comp_2, PHI_3D)


        ### 3-D phi, radial & Z-comp plane
        comp_R_3D, comp_T_3D             = rotate.rotate_ne_rt(comp_1, comp_2, PHI_3D)
        covariance_matrix_3D_radZ        = util.covariance_matrix(comp_Z, comp_R_3D, demean_before=True, bias=False)
        eig_val_3D_radZ, eig_vec_3D_radZ = np.linalg.eig(covariance_matrix_3D_radZ)
        index_array_descending_eig_val   = np.argsort( eig_val_3D_radZ )[::-1]
        eig_val_3D_radZ                  = eig_val_3D_radZ[index_array_descending_eig_val]                          # E-values descending
        eig_vec_3D_radZ                  = eig_vec_3D_radZ[:,index_array_descending_eig_val]                        # E-vectors sorted acc. to E-values
        eig_vec_3D_radZ_1                = eig_vec_3D_radZ[:,0]

        # derived
        INC_3D                           = np.arctan( eig_vec_3D_radZ_1[1] / eig_vec_3D_radZ_1[0] ) * 180/np.pi
        INC_err_3D                       = np.arctan( np.sqrt( eig_val_3D_radZ[1]/eig_val_3D_radZ[0] )) * 180/np.pi
        SNR_RZp_3D                       = (eig_val_3D_radZ[0] - eig_val_3D_radZ[1]) / eig_val_3D_radZ[1]           # De Meersman et al. (2006)
        POL_RZp_3D                       = 1 - eig_val_3D_radZ[1]/eig_val_3D_radZ[0]                                # rectilinearity in radial-vertical plane (1 for linearised, 0 for circular polarisation). Jurkevics (1988)


        ### AMBIGUITY 180°
        if fix_angles=='EQ':    # However, correct baz must deliver incidence angle>0, therefore can solve ambiguity
            if INC_2D < 0:
                PHI_2D         = (PHI_2D+180)%360
                INC_2D         = abs(INC_2D)
                comp_R_2D, comp_T_2D = util.rotate_2D(comp_R_2D, comp_T_2D, 180)
            if INC_3D < 0:
                PHI_3D         = (PHI_3D+180)%360
                INC_3D         = abs(INC_3D)
                comp_R_3D, comp_T_3D = util.rotate_2D(comp_R_3D, comp_T_3D, 180)


        elif fix_angles=='AMP':
            amp_Z  = comp_Z[Xoffset_in_samples_for_amplitude:][np.argmax(np.abs(comp_Z[Xoffset_in_samples_for_amplitude:]))]
            amp_1  = comp_1[Xoffset_in_samples_for_amplitude:][np.argmax(np.abs(comp_1[Xoffset_in_samples_for_amplitude:]))]
            amp_2  = comp_2[Xoffset_in_samples_for_amplitude:][np.argmax(np.abs(comp_2[Xoffset_in_samples_for_amplitude:]))]
            
            sign_Z = np.sign( amp_Z )
            sign_1 = np.sign( amp_1 )
            sign_2 = np.sign( amp_2 )

            if abs(amp_1)>=abs(amp_2):
                if sign_1==1:
                    if PHI_2D>=90 and PHI_2D<=270:
                        PHI_2D = (PHI_2D+180)%360
                else:
                    if PHI_2D<=90 or PHI_2D>=270:
                        PHI_2D = (PHI_2D-180)%360
            else:
                if sign_2==1:
                    PHI_2D = PHI_2D%180
                else:
                    PHI_2D = (PHI_2D%180)+180

            if abs(amp_1)>=abs(amp_2):
                if sign_1==1:
                    if PHI_3D>=90 and PHI_3D<=270:
                        PHI_3D = (PHI_3D+180)%360
                else:
                    if PHI_3D<=90 or PHI_3D>=270:
                        PHI_3D = (PHI_3D-180)%360
            else:
                if sign_2==1:
                    PHI_3D = PHI_3D%180
                else:
                    PHI_3D = (PHI_3D%180)+180

            INCa_2D = (abs(IN_2D)*sign_Z)%180       # incidence angle 0..180°
            INCa_3D = (abs(IN_3D)*sign_Z)%180       # incidence angle 0..180°
        

        else:
            pass
    


    ### OUTPUT
    output = PHI_2D, PHI_err_2D, PHI_3D, PHI_err_3D,        \
             INC_2D, INC_err_2D, INC_3D, INC_err_3D,        \
             SNR_HOR_2D, SNR_3D, SNR_RZp_2D, SNR_RZp_3D,    \
             POL_HOR_2D, POL_3D, POL_RZp_2D, POL_RZp_3D,    \
             comp_R_2D, comp_T_2D, comp_R_3D, comp_T_3D,    \
             eig_vec_2D, eig_val_2D, eig_vec_3D, eig_val_3D

    return output
def ppol_plot(comp_N, comp_E, comp_Z=None, ppol_results=None, title='', verticals=(), outfile_plot=None, show=True):

    """
    PLOT INDIVIDUAL PPOL MEASUREMENT
    --------------------------------


    Either provide num,py lists or Obspy traces.
    Always plots 2-D angle
    Expects that all traces have same start time and same amount of samples!
    """


    ### LABELS PREPARATION & DEMEANING (should be done)
    if isinstance(comp_N, Trace):
        label_N = '<--  %s  -->' % comp_N.stats.channel
        comp_N.detrend('demean')
    else:
        label_N = '<--  N  -->'
        comp_N  = Trace(np.array(comp_N))
        comp_N.stats.channel=['N']
        comp_N.detrend('demean')

    if isinstance(comp_E, Trace):
        label_R = '<--  %s  -->' % (comp_E.stats.channel[:-1] + 'R')
        label_E = '<--  %s  -->' %  comp_E.stats.channel
        comp_E.detrend('demean')
    else:
        label_R = '<--  R  -->'
        label_E = '<--  E  -->'
        comp_E  = Trace(np.array(comp_E))
        comp_E.stats.channel=['E']
        comp_E.detrend('demean')        
    
    if isinstance(comp_Z, Trace):
        label_Z = '<--  %s  -->' % comp_Z.stats.channel
        comp_Z.detrend('demean')
    else:
        label_Z = '<--  Z  -->'
        comp_Z = Trace(np.array(comp_Z))
        comp_Z.stats.channel=['Z']
        comp_Z.detrend('demean')

    st     = Stream(traces=(comp_Z, comp_N, comp_E))
    N_data = comp_N.data
    E_data = comp_E.data
    Z_data = comp_Z.data        # will be empty if no Z was given


    ### Ppol (either give or retrieve)
    if not ppol_results:
        ppol_results = ppol_calc(N_data, E_data, Z_data)
   
    BAZ_2D     = ppol_results[0]
    BAZ_err_2D = ppol_results[1]
    INC_2D     = ppol_results[4]
    INC_err_2D = ppol_results[5]
    R_data     = ppol_results[16]   # comp_R_2D
    eigvecs    = ppol_results[22]   # eig_vec_3D



    ### PLOT WAVEFORMS
    # Figure instance
    fig = plt.figure(figsize=(12,8))
    fig.suptitle(title, fontsize=11)
    gs  = fig.add_gridspec(2, 3)

    ax1 = fig.add_subplot(gs[0, :])
    ax1 = util.quick_plot(*st, verts=verticals, ylabel='Amplitudes', xlabel='Time', legend_loc='upper right', axis=ax1)



    ### SMALL HACKS to make sure for small amplitudes everything works out (precisely: arrow head of angle indicators)
    factor      = 1
    factor_str  = ''

    if Z_data.any():
        if max( [max(abs(Z_data)), max(abs(N_data)), max(abs(E_data)), max(abs(R_data))] ) <= 1e-3:
            factor        = 1e9
            factor_str    = '%.0g' % (factor**-1)
            Z_data *= factor
            N_data *= factor
            E_data *= factor
            R_data *= factor

    else:
        if max( [max(abs(N_data)), max(abs(E_data)), max(abs(R_data))] ) <= 1e-3:
            factor        = 1e9
            factor_str    = '%.0g' % (factor**-1)
            N_data *= factor
            E_data *= factor



    ### PLOT PPOL
    # Variables needed for (beautiful) plotting
    colours = [[0, 0, 1-0.6*i/len(N_data)] for i in range(len(E_data))]
    
    maxi    = max( list(np.abs(N_data))+list(np.abs(E_data)) ) * 1.05
    
    xx      = np.linspace(-maxi, maxi, 100)
    yy      = 1/np.tan(BAZ_2D*np.pi/180) * xx
    yy_be   = 1/np.tan((BAZ_2D-BAZ_err_2D)*np.pi/180) * xx
    yy_af   = 1/np.tan((BAZ_2D+BAZ_err_2D)*np.pi/180) * xx
    
    x       = maxi/2*np.sin( (BAZ_2D-7)*np.pi/180 )
    y       = maxi/2*np.cos( (BAZ_2D-7)*np.pi/180 )
    x2      = maxi/2*np.sin( (BAZ_2D+2)*np.pi/180 )
    y2      = maxi/2*np.cos( (BAZ_2D+2)*np.pi/180 )

    # Set-up
    ax2 = fig.add_subplot(gs[1, 0])
    ax2.grid(ls='-.', lw=0.5)
    ax2.set(xlabel=label_E, ylabel=label_N)
    ax2.set_ylim([-maxi, maxi])
    ax2.set_xlim([-maxi, maxi])
    ax2.set_aspect('equal', adjustable='box')
    ax2.text(1, 0, title+' %s points' % len(N_data), ha='right', color='red', transform=ax2.transAxes, fontsize=6, bbox=dict(boxstyle='round,pad=0', fc='white', ec="white", lw=0))
    ax2.text(0, 1, factor_str, ha='center', color='black', transform=ax2.transAxes, fontsize=9, bbox=dict(boxstyle='round,pad=0', fc='white', ec="white", lw=0))
    
    ax2.spines['right'].set_color('none')
    ax2.spines['top'].set_color('none')
    ax2.spines['left'].set_color('none')
    ax2.spines['bottom'].set_color('none')  
    
    # Plot commands; data & Phi angle + erorrs
    if (BAZ_2D+BAZ_err_2D)//180 != BAZ_2D//180.001 or BAZ_2D == 0:
        ax2.fill_betweenx(yy_af, xx, facecolor='red', alpha=0.075)
        ax2.fill_betweenx(yy,    xx, facecolor='red', alpha=0.075)
    else:
        ax2.fill_between(xx, yy, yy_af, facecolor='red', alpha=0.075)       # error area of PHI
    if (BAZ_2D-BAZ_err_2D)//180 != BAZ_2D//180.001 or BAZ_2D == 0:
        ax2.fill_betweenx(yy_be, xx, facecolor='red', alpha=0.075)
        ax2.fill_betweenx(yy,    xx, facecolor='red', alpha=0.075)
    else:
        ax2.fill_between(xx, yy_be, yy, facecolor='red', alpha=0.075)       # error area of PHI
    ax2.plot([-maxi, maxi], [0, 0], 'k', lw=1)                              # centered horizontal line
    ax2.plot([0, 0], [-maxi, maxi], 'k', lw=1)                              # centered vertical line
    ax2.scatter(E_data, N_data, s=7, c=colours)                             # data
    a = FancyArrowPatch([E_data[-1],N_data[-1]], [10*E_data[-1]-9*E_data[-2],10*N_data[-1]-9*N_data[-2]], mutation_scale=20, lw=1.5, arrowstyle="-|>", color=colours[-1])
    ax2.add_artist(a)
    ax2.plot( xx, yy, 'indianred', lw=1.5)                                  # PHI results
            
    # Angle arc + arrow head
    ax2.add_patch( Arc([0,0], maxi,  maxi, 90, -BAZ_2D, 0, color='indianred', lw=1.5 ))
    a = FancyArrowPatch([x,y], [x2,y2], mutation_scale=20, lw=1.5, arrowstyle="-|>", color="indianred")
    ax2.add_artist(a)       

    # Legend
    scatter_proxy = mpl.lines.Line2D([0],[0], c="indianred", marker='>')
    ax2.legend([scatter_proxy], ['BAZ_2D=(%.1f\u00B1%.1f)\u00b0' % (BAZ_2D, BAZ_err_2D)], numpoints=1, loc='upper right', prop={'size': 8})


    # plot axis (part) 2 and 3, if there's Z-data
    if Z_data.any():

        # Variables needed for (beautiful) plotting
        maxi  = max( list(np.abs(R_data))+list(np.abs(Z_data)) ) * 1.05
        
        xx    = np.linspace(-maxi/1.05*0.9, maxi/1.05*0.9, 100)
        yy    = 1/np.tan( INC_2D*np.pi/180) * xx
        yy_be = 1/np.tan((INC_2D-INC_err_2D)*np.pi/180) * xx
        yy_af = 1/np.tan((INC_2D+INC_err_2D)*np.pi/180) * xx
        
        x     = maxi/2*np.sin( (INC_2D-7)*np.pi/180 )
        y     = maxi/2*np.cos( (INC_2D-7)*np.pi/180 )
        x2    = maxi/2*np.sin( (INC_2D+2)*np.pi/180 )
        y2    = maxi/2*np.cos( (INC_2D+2)*np.pi/180 )
        
        # Set-up
        ax3 = fig.add_subplot(gs[1, 1])
        ax3.grid(ls='-.', lw=0.5)
        ax3.set(xlabel=label_R, ylabel=label_Z)
        ax3.set_ylim([-maxi, maxi])
        ax3.set_xlim([-maxi, maxi])
        ax3.set_aspect('equal', adjustable='box')
        ax3.text(1, 0, title+' %s points' % len(E_data), horizontalalignment='right', color='red', transform=ax3.transAxes, fontsize=6, bbox=dict(boxstyle='round,pad=0', fc='white', ec="white", lw=0))
        ax3.text(0, 1, factor_str, ha='center', color='black', transform=ax3.transAxes, fontsize=9, bbox=dict(boxstyle='round,pad=0', fc='white', ec="white", lw=0))
    
        ax3.spines['right'].set_color('none')
        ax3.spines['top'].set_color('none')
        ax3.spines['left'].set_color('none')
        ax3.spines['bottom'].set_color('none')  
    
        # Plot commands; data & Phi angle + erorrs
        if (INC_2D+INC_err_2D)//180 != INC_2D//180.001 or INC_2D == 0:
            ax3.fill_betweenx(yy_af, xx, facecolor='red', alpha=0.075)
            ax3.fill_betweenx(yy,    xx, facecolor='red', alpha=0.075)
        else:
            ax3.fill_between(xx, yy, yy_af, facecolor='red', alpha=0.075)           # error area of INC
        if (INC_2D-INC_err_2D)//180 != INC_2D//180.001 or INC_2D == 0:
            ax3.fill_betweenx(yy_be, xx, facecolor='red', alpha=0.075)
            ax3.fill_betweenx(yy,    xx, facecolor='red', alpha=0.075)
        else:
            ax3.fill_between(xx, yy_be, yy, facecolor='red', alpha=0.075)           # error area of INC         
        ax3.plot([-maxi, maxi], [0, 0], 'k', lw=1)
        ax3.plot( [0, 0], [-maxi, maxi], 'k', lw=1)
        ax3.scatter(R_data, Z_data, s=5, c=colours)
        a = FancyArrowPatch([R_data[-1],Z_data[-1]], [10*R_data[-1]-9*R_data[-2],10*Z_data[-1]-9*Z_data[-2]], mutation_scale=20, lw=1.5, arrowstyle="-|>", color=colours[-1])
        ax3.add_artist(a)
        ax3.plot( xx, yy, 'indianred', lw=1.5)

        # Angle arc + arrow head
        ax3.add_patch( Arc([0,0], maxi,  maxi, 90, -INC_2D, 0, color='indianred', lw=1.5, zorder=10 ))
        a = FancyArrowPatch([x,y], [x2,y2], mutation_scale=20, lw=1.5, arrowstyle="-|>", color="indianred")
        ax3.add_artist(a)
        
        # Legend
        scatter_proxy = mpl.lines.Line2D([0],[0], c="indianred", marker='>')
        ax3.legend([scatter_proxy], ['INC_2D=(%.1f\u00B1%.1f)\u00b0' % (INC_2D, INC_err_2D)], loc='upper right', prop={'size': 8})



        ## 3-D plot
        # Variables needed for (beautiful) plotting
        mean_E   = np.average(E_data)
        mean_N   = np.average(N_data)
        mean_Z   = np.average(Z_data)
        maxi     = max( list(np.abs(Z_data))+list(np.abs(N_data))+list(np.abs(E_data)) ) * 1.05
        max_dist = np.sqrt(3*(maxi*2)**2)

        # Set-up
        ax4 = fig.add_subplot(gs[1, 2], projection='3d')
        ax4.set_xlabel(label_E, labelpad=5, fontsize=10)
        ax4.set_ylabel(label_N, labelpad=5, fontsize=10)
        ax4.zaxis.set_rotate_label(False)    # disable automatic rotation
        ax4.set_zlabel(label_Z, labelpad=5, fontsize=10, rotation=90)
        ax4.set_xlim( [-maxi,maxi] )
        ax4.set_ylim( [-maxi,maxi] )
        ax4.set_zlim( [-maxi,maxi] )
        ax4.view_init(elev=15, azim=-135)
        ax4.text(0, 1, 1, factor_str, ha='center', color='black', transform=ax4.transAxes, fontsize=9, bbox=dict(boxstyle='round,pad=0', fc='white', ec="white", lw=0))


        # Plot commands
        ax4.scatter(E_data, N_data, Z_data, c=colours, s=5, depthshade=False, zorder=-1)
        ax4.scatter([mean_E], [mean_N], [mean_Z], s=20, c='white', edgecolors='k', depthshade=False)

        # eigenvectors
        eigvecs  = [ unit_vector(eigvecs[:,0]), unit_vector(eigvecs[:,1]), unit_vector(eigvecs[:,2]) ]
        for l, eigvec in enumerate( eigvecs ):
            length = (0.7-l*0.15) * max_dist/2      # arbitrary length, not related to actual eigen values
            a = util._Arrow3D(np.array( [mean_E,eigvec[1]] )*length,
                              np.array( [mean_N,eigvec[0]] )*length,
                              np.array( [mean_Z,eigvec[2]] )*length,
                             mutation_scale=20, lw=1.5, arrowstyle="-|>", color="indianred", zorder=20)
            ax4.add_artist(a)

        # legend
        scatter_proxy = mpl.lines.Line2D([0],[0], c="indianred", marker='>')
        ax4.legend([scatter_proxy], ['eigen vectors'], loc='upper right', prop={'size': 8})


    # Figure save / close
    plt.tight_layout()
    if outfile_plot:
        plt.savefig(outfile_plot)
    if show:
        plt.show()
    plt.close()
def ppol_eval(config_file, ppol_results_file_all):

    """
    EVALUATE ALL INDIVIDUAL PPOL MEASUREMENTS
    (STATISTICS PER STATION)
    -----------------------------------------


    APPLY CONDITIONS AND ADD STATISTICS AT BOTTOM OF INPUT FILE. PRINT STATION ORIENTATION PLOT.
    """



    ### CONFIG VARIABLES
    params     = util.read_config(config_file)
    
    N_comp     = params['general']['components']['N_comp']

    conditions = params['statistics']['conditions']
    culling    = params['statistics']['culling']
    errors     = params['statistics']['sigmas']
    
    
    
    ### READ INPUT FILE (output txt-file of `ppol_main`)
    results_all = pd.read_fwf(ppol_results_file_all, header=0, comment='# ')
    results_all.dropna(axis=0, how='all', inplace=True)             # delete empty rows: hack to circumvent pandas bug (not minding `skip_blank_lines=True` command for read_fwf)
    station     = results_all['ID'][0]
    output_retained_file = ppol_results_file_all.replace('all.txt', 'retained.txt')
    output_retained_plot = output_retained_file.replace('retained.txt', 'retained.pdf')



    ### DO STATISTICS BASED ON THE CONFIG FILE CONDITIONS
    # Apply valid conditions (not those that run on only nan columns) and get new orientations in 2D and 3D
    conditions_apply = []
    results_new      = results_all
    if conditions:                                              # one or more conditions given 
        for condition in conditions.keys():

            if results_new.loc[:,condition].isna().all(axis=0): # if column consists only of nan values, e.g. when not using Z-component for POL_3D
               continue
            
            conditions_apply.append( condition + conditions[condition] )
            condition_command = "results_new['" + condition + "']" + conditions[condition]
            results_new       = results_new.loc[eval(condition_command) ]

    orientations_2D = results_new.loc[:,'ORI_2D']
    orientations_3D = results_new.loc[:,'ORI_3D']

    # Error calculation for means / meadians (cirular statistics)
    mean2D, ang_deviation2D, circ_STD2D, median2D, mad2D, smad2D = util.circ_stat(orientations_2D)
    mean3D, ang_deviation3D, circ_STD3D, median3D, mad3D, smad3D = util.circ_stat(orientations_3D)

    STD_factor       = errors['mean']
    SMAD_factor      = errors['median']

    ang_deviation2D *= STD_factor                                   # use angular deviation for error, which is close to circ_STD (matter of choice)
    ang_deviation3D *= STD_factor                                   # use angular deviation for error, which is close to circ_STD (matter of choice)
    smad2D          *= SMAD_factor
    smad3D          *= SMAD_factor

    # Culling of data (retain only measurement within errors and re-calculate circ means/medians + errors)
    if culling:
        cull_string                         = 'data culled'

        # circular mean 2D
        lower_bound                         = (mean2D - ang_deviation2D) % 360
        upper_bound                         = (mean2D + ang_deviation2D) % 360
        if lower_bound<upper_bound:
            results_mean2D                  = results_new.loc[ (results_new['ORI_2D']>=lower_bound) & (results_new['ORI_2D']<=upper_bound)  ]
        else:    # case were upper bound went over 360° and thus is set to something >0 ..
            results_mean2D                  = results_new.loc[ (results_new['ORI_2D']>=lower_bound) | (results_new['ORI_2D']<=upper_bound)  ]
        mean2D, ang_deviation2D, _, _, _, _ = util.circ_stat( results_mean2D.loc[:,'ORI_2D'] )
        ang_deviation2D                    *= STD_factor
        ang_deviation2D                     = np.min([ang_deviation2D, 180])
        
        # circular median 2D
        lower_bound                         = (median2D - smad2D) % 360
        upper_bound                         = (median2D + smad2D) % 360
        if lower_bound<upper_bound:
            results_median2D                = results_new.loc[ (results_new['ORI_2D']>=lower_bound) & (results_new['ORI_2D']<=upper_bound)  ]
        else:    # case were upper bound went over 360° and is thus set to something >0 ..
            results_median2D                = results_new.loc[ (results_new['ORI_2D']>=lower_bound) | (results_new['ORI_2D']<=upper_bound)  ]
        _, _, _, median2D, _, smad2D        = util.circ_stat( results_median2D.loc[:,'ORI_2D'] )
        smad2D                             *= SMAD_factor
        smad2D                              = np.min([smad2D, 180])
        
        # circular mean 3D
        lower_bound                         = (mean3D - ang_deviation3D) % 360
        upper_bound                         = (mean3D + ang_deviation3D) % 360
        if lower_bound<upper_bound:
            results_mean3D                  = results_new.loc[ (results_new['ORI_3D']>=lower_bound) & (results_new['ORI_3D']<=upper_bound)  ]
        else:    # case were upper bound went over 360° and is thus set to something >0 ..
            results_mean3D                  = results_new.loc[ (results_new['ORI_3D']>=lower_bound) | (results_new['ORI_3D']<=upper_bound)  ]
        mean3D, ang_deviation3D, _, _, _, _ = util.circ_stat( results_mean3D.loc[:,'ORI_3D'] )
        ang_deviation3D                    *= STD_factor
        ang_deviation3D                     = np.min([ang_deviation3D, 180])
        
        # circular median 3D
        lower_bound                         = (median3D - smad3D) % 360
        upper_bound                         = (median3D + smad3D) % 360
        if lower_bound<upper_bound:
            results_median3D                = results_new.loc[ (results_new['ORI_3D']>=lower_bound) & (results_new['ORI_3D']<=upper_bound)  ]
        else:   # case were upper bound went over 360° and is thus set to something >0 ..
            results_median3D                = results_new.loc[ (results_new['ORI_3D']>=lower_bound) | (results_new['ORI_3D']<=upper_bound)  ]
        _, _, _, median3D, _, smad3D        = util.circ_stat( results_median3D.loc[:,'ORI_3D'] )
        smad3D                             *= SMAD_factor
        smad3D                              = np.min([smad3D, 180])

    else:
        cull_string                         = 'data not culled'

        results_mean2D   = results_new
        results_median2D = results_new
        results_mean3D   = results_new
        results_median3D = results_new



    ### PPOL FIT ANISOTROPY AND DIPPING DISCONTINUITIES
    x_mean2D                         = results_mean2D['EVE_BAZ']
    y_mean2D                         = results_mean2D['ORI_2D']
    y_sigma_mean2D                   = results_mean2D['BAZ_ERR_2D']
    initial_guesses                  = [mean2D, 1, 1, 1, 1]
    fits_mean2D, fits_err_mean2D     = ppol_fit(util.fit_function1, x_mean2D, y_mean2D, sigma=y_sigma_mean2D, p0=initial_guesses)
    residual_mean2D                  = y_mean2D-util.fit_function1(x_mean2D, *fits_mean2D)
    dof_mean2D                       = len(x_mean2D) - 5
    Xsq_red_mean2D                   = np.sum( (residual_mean2D / y_sigma_mean2D) ** 2) / dof_mean2D
    
    x_median2D                       = results_median2D['EVE_BAZ']
    y_median2D                       = results_median2D['ORI_2D']
    y_sigma_median2D                 = results_median2D['BAZ_ERR_2D']
    initial_guesses                  = [median2D, 1, 1, 1, 1]
    fits_median2D, fits_err_median2D = ppol_fit(util.fit_function1, x_median2D, y_median2D, sigma=y_sigma_median2D, p0=initial_guesses)
    residual_median2D                = y_median2D-util.fit_function1(x_median2D, *fits_median2D)
    dof_median2D                     = len(x_median2D) - 5
    Xsq_red_median2D                 = np.sum( (residual_median2D / y_sigma_median2D) ** 2) / dof_median2D
    
    x_mean3D                         = results_mean3D['EVE_BAZ']
    y_mean3D                         = results_mean3D['ORI_3D']
    y_sigma_mean3D                   = results_mean3D['BAZ_ERR_3D']
    initial_guesses                  = [mean3D, 1, 1, 1, 1]
    fits_mean3D, fits_err_mean3D     = ppol_fit(util.fit_function1, x_mean3D, y_mean3D, sigma=y_sigma_mean3D, p0=initial_guesses)
    residual_mean3D                  = y_mean3D-util.fit_function1(x_mean3D, *fits_mean3D)
    dof_mean3D                       = len(x_mean3D) - 5
    Xsq_red_mean3D                   = np.sum( (residual_mean3D / y_sigma_mean3D) ** 2) / dof_mean3D
    
    x_median3D                       = results_median3D['EVE_BAZ']
    y_median3D                       = results_median3D['ORI_3D']
    y_sigma_median3D                 = results_median3D['BAZ_ERR_3D']
    initial_guesses                  = [median3D, 1, 1, 1, 1]
    fits_median3D, fits_err_median3D = ppol_fit(util.fit_function1, x_median3D, y_median3D, sigma=y_sigma_median3D, p0=initial_guesses)
    residual_median3D                = y_median3D-util.fit_function1(x_median3D, *fits_median3D)
    dof_median3D                     = len(x_median3D) - 5
    Xsq_red_median3D                 = np.sum( (residual_median3D / y_sigma_median3D) ** 2) / dof_median3D
    
    # Ppol fits: A1 must be >=0° & <360° (for very bad fits it's not)
    fits_mean2D[0]                   = fits_mean2D[0]   % 360                   
    fits_median2D[0]                 = fits_median2D[0] % 360
    fits_mean3D[0]                   = fits_mean3D[0]   % 360
    fits_median3D[0]                 = fits_median3D[0] % 360

    # assing chosen sigma multiplicator
    FIT_STD_factor                   = errors['ppol_fit']
    fits_err_mean2D                  = fits_err_mean2D   * FIT_STD_factor
    fits_err_median2D                = fits_err_median2D * FIT_STD_factor
    fits_err_mean3D                  = fits_err_mean3D   * FIT_STD_factor
    fits_err_median3D                = fits_err_median3D * FIT_STD_factor
    
    # there is such thing as maximum error, 180°     (if error is nan, nan is minimum)
    fits_err_mean2D[0]               = np.min([180, fits_err_mean2D[0]  ])     #
    fits_err_median2D[0]             = np.min([180, fits_err_median2D[0]])
    fits_err_mean3D[0]               = np.min([180, fits_err_mean3D[0]  ])
    fits_err_median3D[0]             = np.min([180, fits_err_median3D[0]])



    ### PREPARE TEXT OF STATISTICS
    indices_used_mean2D     = list(results_mean2D.loc[:,'EVE_TIME'].index)
    indices_used_median2D   = list(results_median2D.loc[:,'EVE_TIME'].index)
    indices_used_mean3D     = list(results_mean3D.loc[:,'EVE_TIME'].index)
    indices_used_median3D   = list(results_median3D.loc[:,'EVE_TIME'].index)
    indices_used_all_unique = sorted( set( indices_used_mean2D   + \
                                           indices_used_median2D + \
                                           indices_used_mean3D   + \
                                           indices_used_median3D ))

    results_new             = results_new.loc[indices_used_all_unique,:]        # because culling may have thrown out some measurements
    unique_earthquakes_all  = sorted( set( results_all.loc[:,'EVE_TIME'] ))
    unique_earthquakes_new  = sorted( set( results_new.loc[:,'EVE_TIME'] ))
    conditions_str          = ['CONDITION' if len(conditions_apply)==1 else 'CONDITIONS' for _ in range(1)][0]
    timestamp               = datetime.datetime.now().strftime('%Y-%m-%dT%H:%M:%S')

    statistic = [u'%s %s APPLIED: %s' % (len(conditions_apply), conditions_str, ', '.join(conditions_apply)),
                 u'' ,
                 u'RETAINED %4d OUT OF %5d INDIVIDUAL MEASUREMENTS (USED!=0, %s), coming from'                                  % (len(indices_used_all_unique), len(results_all), cull_string) ,
                 u'         %4d OUT OF %5d UNIQUE EARTHQUAKES'                                                                  % (len(unique_earthquakes_new), len(unique_earthquakes_all)) ,
                 u'' ,
                 u'Orientations-2D (N --> %s):'                                                                                 % N_comp,
                 u'    - mean       = %5.1f\u00B1%5.1f (%s\u03C3, n=%4d)'                                                       % (mean2D,   ang_deviation2D, STD_factor,   len(results_mean2D)) ,
                 u'    - fit mean   = %5.1f\u00B1%5.1f (%s\u03C3, n=%4d, A2=%4.1f, A3=%4.1f, A4=%4.1f, A5=%4.1f, Xsq_red=%4.f)' % ((fits_mean2D[0],   fits_err_mean2D[0],   FIT_STD_factor, len(results_mean2D))   + tuple(fits_mean2D[1:]) + (Xsq_red_mean2D,)) ,
                 u'    - median     = %5.1f\u00B1%5.1f (%s\u03C3, n=%4d)'                                                       % (median2D, smad2D,  SMAD_factor,          len(results_median2D)) ,
                 u'    - fit median = %5.1f\u00B1%5.1f (%s\u03C3, n=%4d, A2=%4.1f, A3=%4.1f, A4=%4.1f, A5=%4.1f, Xsq_red=%4.f)' % ((fits_median2D[0], fits_err_median2D[0], FIT_STD_factor, len(results_median2D)) + tuple(fits_median2D[1:]) + (Xsq_red_median2D,)) ,
                 u'' ,
                 u'Orientations-3D (N --> %s):'                                                                                 % N_comp,
                 u'    - mean       = %5.1f\u00B1%5.1f (%s\u03C3, n=%4d)'                                                       % (mean3D,   ang_deviation3D, STD_factor,   len(results_mean3D)) ,
                 u'    - fit mean   = %5.1f\u00B1%5.1f (%s\u03C3, n=%4d, A2=%4.1f, A3=%4.1f, A4=%4.1f, A5=%4.1f, Xsq_red=%4.f)' % ((fits_mean3D[0],   fits_err_mean3D[0],   FIT_STD_factor, len(results_mean3D))   + tuple(fits_mean3D[1:]) + (Xsq_red_mean3D,)) ,
                 u'    - median     = %5.1f\u00B1%5.1f (%s\u03C3, n=%4d)'                                                       % (median3D, smad3D,  SMAD_factor,          len(results_median3D)) ,
                 u'    - fit median = %5.1f\u00B1%5.1f (%s\u03C3, n=%4d, A2=%4.1f, A3=%4.1f, A4=%4.1f, A5=%4.1f, Xsq_red=%4.f)' % ((fits_median3D[0], fits_err_median3D[0], FIT_STD_factor, len(results_median3D)) + tuple(fits_median3D[1:]) + (Xsq_red_median3D,)) ,
                 u'' ,
                 u"USED: 0 -> not used, a -> mean2D, b -> median2D, c -> mean3D, d -> median3D. E.g., abcd -> all .." ,
                 u'Timestamp: %s'                                                                                               % timestamp]

    # create good-looking output for later
    len_max_line  = max( [len(line) for line in statistic] )
    formatter_str = "\n#   | %-" + str(len_max_line) + 's |'

    statistic = [formatter_str % line for line in statistic]
    statistic.insert(0,              '\n\n#   +-' +  '-' * len_max_line + '-+'   )
    statistic.insert(len(statistic),   '\n#   +-' +  '-' * len_max_line + '-+\n' )



    ### MARK USED MEASUREMENTS IN INPUT FILE / ADD STATISTICS AT BOTTOM OF INPUT FILE
    with open(ppol_results_file_all, 'r') as fp_in:
        lines = fp_in.readlines()

    with open(ppol_results_file_all, 'w') as fp_out:

        for k, line in enumerate(lines):

            if line[:5].lstrip().isdigit():

                used = '0'
                if k-1 in indices_used_mean2D:
                    used  = 'a'
                if k-1 in indices_used_median2D:
                    used += 'b'
                if k-1 in indices_used_mean3D:
                    used += 'c'
                if k-1 in indices_used_median3D:
                    used += 'd'
                
                # assign correct `#USED` factor to `results_new` for later output
                if k-1 in indices_used_all_unique:
                    results_new.loc[k-1,'#USED'] = '%5s' % used

                line = '%5s' % used + line[5:]
                    
            fp_out.write(line)

        for line in statistic:
            fp_out.write(line)



    ### CREATE OUTPUT FILE ONLY CONTAINING RETAINED MEASUREMENTS
    with open(ppol_results_file_all, 'r') as fp_in:
        lines = fp_in.readlines()
    
    k = 0
    with open(output_retained_file, 'w') as fp_out:

        for line in lines:
            if not line.startswith('    0'):
                fp_out.write(line)
                k += 1

            if k-1>=len(indices_used_all_unique):   # avoid writing out earlier statistics, too
                break

        for line in statistic:
            fp_out.write(line)



    ### PLOT STATION ORIENTATION (indifual measurements, orientations, ppol-fits)
    results = [[x_mean2D,   y_mean2D,   y_sigma_mean2D,   mean2D,   ang_deviation2D, fits_mean2D,   fits_err_mean2D,   '%s Mean 2D '  % station, len(results_mean2D),   N_comp],
               [x_median2D, y_median2D, y_sigma_median2D, median2D, smad2D,          fits_median2D, fits_err_median2D, '%s Median 2D' % station, len(results_median2D), N_comp],
               [x_mean3D,   y_mean3D,   y_sigma_mean3D,   mean3D,   ang_deviation3D, fits_mean3D,   fits_err_mean3D,   '%s Mean 3D'   % station, len(results_mean3D),   N_comp],
               [x_median3D, y_median3D, y_sigma_median3D, median3D, smad3D,          fits_median3D, fits_err_median3D, '%s Median 3D' % station, len(results_median3D), N_comp]]

    util._station_orientation_plot(results, outfile=output_retained_plot, show=False)



    ### OUTPUT TO SHELL
    print()
    print(u'CALCULATED STATISTIC AND ADDED SUMMARY TO RESULTS FILE. HERE (SOME OF) THE RETAINED MEASUREMENTS:')
    with pd.option_context("display.max_rows", 200):
        columns = ['#USED', 'EVE_TIME','EVE_MAG', 'EVE_BAZ', 'BAZ_2D', 'ORI_2D', 'BAZ_ERR_2D', 'BAZ_3D', 'ORI_3D', 'BAZ_ERR_3D', 'INC_2D', 'INC_3D', 'SNR_HOR', 'SNR_RZp', 'POL_3D', 'POL_HOR', 'POL_RZp']
        print( results_new.loc[:,columns] )
    print()
    print(u'STATISTICS FOR %s:' % station)
    for line in statistic:
        print(line.strip('\n'))
    print()
    print(u'Created files:')
    print(output_retained_file)
    print(output_retained_plot)
def ppol_main(config_file):

    """
    PERFORM ALL NEEDED PPOL TASKS
    -----------------------------


    Also calls, at the end, `ppol_eval()` to determine
    statistics for chosen station.
    """

    now = time.time()



    ### CONFIG VARIABLES
    params                     = util.read_config(config_file=config_file)
    
    data_folder                = params['general']['waveform_data']['data_folder']
    file_pattern               = params['general']['waveform_data']['file_pattern']
    network_ID                 = params['general']['station']['network_ID']
    station_ID                 = params['general']['station']['station_ID']
    channel_ID                 = params['general']['station']['channel_ID']
    station_lat                = params['general']['station']['latitude']
    station_lon                = params['general']['station']['longitude']
    station_ele                = params['general']['station']['elevation']
    
    Z_comp                     = params['general']['components']['Z_comp']
    N_comp                     = params['general']['components']['N_comp']
    E_comp                     = params['general']['components']['E_comp']
    catalog_file               = params['general']['catalog_file']
    output_dir                 = params['general']['output_dir']
    save_individual_ppol_plots = params['general']['save_individual_ppol_plots']
    
    v_model                    = params['phase']['v_model']
    phase_list                 = params['phase']['phase_list']
    
    linear                     = params['pre_processing']['linear']
    demean                     = params['pre_processing']['demean']
    taper                      = params['pre_processing']['taper']
    
    filters                    = params['measurement']['filters']
    presets                    = params['measurement']['presets']
    offsets                    = params['measurement']['offsets']



    ### OTHER VARIABLES
    files           = util.get_files(data_folder, pattern=file_pattern)
    net_sta_cha_ID  = '%s.%s.%s' % (network_ID, station_ID, channel_ID)
    outfile_text    = os.path.join( output_dir, '%s_ppol_results_file_all.txt' % net_sta_cha_ID)
    if save_individual_ppol_plots:
        output_dir_plot = os.path.join(output_dir, 'individual_ppol_plots')
        if os.path.exists(output_dir_plot):
            shutil.rmtree(output_dir_plot)
        os.makedirs( output_dir_plot )


    measurements    = []
    print()
    print('----------' + len(net_sta_cha_ID)*'-')
    print(u'PPOL for: %s' % net_sta_cha_ID)
    print('----------' + len(net_sta_cha_ID)*'-')



    ### READ CATALOG
    try:
        catalog = read_events( catalog_file )
        print()
        print(catalog)
        #print(catalog.__str__(print_all=True))
    except Exception as err:
        print(u"ERROR: Seems likes there is no (proper) catalog file given:")
        print(err)
        sys.exit()



    ### READ FILES' META-DATA (headonly=True)
    files_container = []
    for file in files:
        try:
            files_container.append( read(file, headonly=True) )
        except:
            pass



    ### LOOP STATION / EVENT / PHASE / FILTER PAIRS and CALCULATE PPOL FOR EACH
    header          = u'#USED           ID    STA_LAT    STA_LON  STA_ELE             EVE_TIME    EVE_LAT    EVE_LON    EVE_DEP  EVE_MAG  EVE_EPI  EVE_DIS  EVE_BAZ  PHA_NAM  PHA_INC  PHA_TTs              PHA_ARR  FILTER                PRESET  OFFSET  BAZ_2D  ORI_2D  BAZ_ERR_2D  BAZ_3D  ORI_3D  BAZ_ERR_3D  INC_2D  INC_ERR_2D  INC_3D  INC_ERR_3D   SNR_HOR_2D       SNR_3D   SNR_RZp_2D   SNR_RZp_3D  POL_HOR_2D  POL_3D  POL_RZp_2D  POL_RZp_3D'
    line_formatter  = u'%5d  %11s  %9.4f  %9.4f  %7.1f  %15s  %9.4f  %9.4f  %9.1f  %7.1f  %7.1f  %7.1f  %7.1f  %7s  %7.1f  %7.1f  %15s  %-20s  %6.1f  %6.1f  %6.1f  %6.1f  %10.1f  %6.1f  %6.1f  %10.1f  %6.1f  %10.1f  %6.1f  %10.1f  %11.1f  %11.1f  %11.1f  %11.1f  %10.3f  %6.3f  %10.3f  %10.3f'
    print()
    print(u'Running Analysis:')

    for l, event in enumerate(catalog):

        # event parameter
        event_time    = catalog[l].preferred_origin().time              or catalog.events[l].origins[0].time 
        event_lat     = catalog[l].preferred_origin().latitude          or catalog.events[l].origins[0].latitude
        event_lon     = catalog[l].preferred_origin().longitude         or catalog.events[l].origins[0].longitude
        event_dep     = catalog[l].preferred_origin().depth/1000.       or catalog.events[l].origins[0].depth/1000.     # in km
        event_mag     = catalog[l].preferred_magnitude().mag            or catalog[l].magnitudes[0].mag           
        event_magtype = catalog[l].preferred_magnitude().magnitude_type or catalog[l].magnitudes[0].magnitude_type
        event_dist_m, AZ_stat2event, AZ_event2stat = gps2dist_azimuth(station_lat, station_lon, event_lat, event_lon, a=6378137.0, f=0.0033528106647474805)
        event_dist_epic                            = kilometer2degrees(event_dist_m/1000., radius=6371)                 # in degree
        event_dist_km = event_dist_m/1000.
        event_BAZth   = AZ_stat2event

        # theoretical travel time and incidence angle. For more, check:
        # https://docs.obspy.org/packages/autogen/obspy.taup.helper_classes.Arrival.html#obspy.taup.helper_classes.Arrival
        model    = TauPyModel(model=v_model)
        arrivals = model.get_travel_times_geo(event_dep, event_lat, event_lon, station_lat, station_lon, phase_list=phase_list)

        for arrival in arrivals:

            phase_name    = arrival.name
            phase_INCth   = arrival.incident_angle  
            phase_TT      = arrival.time
            phase_arrival = UTCDateTime(event_time) + phase_TT
            
            for preset in presets:
                for offset in offsets:

                    start_ppol_window = phase_arrival - preset
                    end_ppol_window   = phase_arrival + offset

                    # find desired data. In the end, have stream with at least 2 or 3 components (if Z-component specified), e.g. 'ZNE' or 'Z12' or '12'
                    stream_ppol = Stream()
                    for k, stream in enumerate(files_container):
                        for m, trace in enumerate(stream):
                            if net_sta_cha_ID in trace.id:
                                if trace.stats.starttime<=start_ppol_window and trace.stats.endtime>=end_ppol_window:
                                    #print('Added stream')
                                    stream_ppol += read(files[k])[m:m+1]

                    num_unique_comps = [tr.id for tr in stream_ppol]
                    if Z_comp:
                        if len(num_unique_comps)<3:
                            continue
                    else:
                        if len(num_unique_comps)<2:
                            continue

                    # Check if any filter is given (also if no filtering is wished, a filter must be specified)
                    if not filters:
                        print(u'WARNING: Ppol Main: At least one filter must be given to run calculations.')
                        print(u'                    If no filtering is wished, set one filter to `False`.')
                        sys.exit()
                    else:
                        print('Processing event: %s (preset=%ss, offset=%ss)' % (event_time.strftime('%Y-%m-%dT%H:%M:%S'), preset, offset))

                    # loop of specified filter. For each, run `ppol_calc`
                    for filter_num in filters.keys():
                        stream_ppol_filt = stream_ppol.copy()
                        filter_type      = filters[filter_num]['type']
                        filter_options   = filters[filter_num]['options']
                        filter_string    = filters[filter_num]['string']

                        if not filter_type or filter_type.lower()=='none':
                            pass
                        else:
                            # pre-process waveforms if a valid filter is specified
                            if linear:
                                stream_ppol_filt.detrend('linear')
                            if demean:
                                stream_ppol_filt.detrend('demean')
                            if taper:
                                stream_ppol_filt.taper(taper['max_percentage'], **taper['options'])
                            stream_ppol_filt.filter(filter_type, **filter_options)
                        stream_ppol_filt.trim(starttime=start_ppol_window, endtime=end_ppol_window)             # all traces important to have same start time & number of samples! 

                        if Z_comp or Z_comp.lower()=='none':
                            Z_trace = stream_ppol_filt.select(channel=Z_comp)[0]
                        else:
                            Z_trace = Trace(np.array([]))
                        N_trace = stream_ppol_filt.select(channel=N_comp)[0]
                        E_trace = stream_ppol_filt.select(channel=E_comp)[0]

                        # ppol_calc
                        ppol_results = ppol_calc(N_trace.data, E_trace.data, Z_trace.data)
                        BAZ_2D       = ppol_results[0]
                        BAZ_err_2D   = ppol_results[1]
                        BAZ_3D       = ppol_results[2]
                        BAZ_err_3D   = ppol_results[3]
                        INC_2D       = ppol_results[4]
                        INC_err_2D   = ppol_results[5]
                        INC_3D       = ppol_results[6]
                        INC_err_3D   = ppol_results[7]
                        SNR_HOR_2D   = ppol_results[8]
                        SNR_3D       = ppol_results[9]
                        SNR_RZp_2D   = ppol_results[10]
                        SNR_RZp_3D   = ppol_results[11]
                        POL_HOR_2D   = ppol_results[12]
                        POL_3D       = ppol_results[13]
                        POL_RZp_2D   = ppol_results[14]
                        POL_RZp_3D   = ppol_results[15]

                        # calculate station (mis-)orientation
                        orientation_2D = (event_BAZth-BAZ_2D) % 360             # Clockwise from geographic North to stated `N_comp` in config file
                        orientation_3D = (event_BAZth-BAZ_3D) % 360             # Clockwise from geographic North to stated `N_comp` in config file

                        # get together measurement information
                        measurement    = 0                                           ,\
                                         net_sta_cha_ID                              ,\
                                         station_lat                                 ,\
                                         station_lon                                 ,\
                                         station_ele                                 ,\
                                         event_time.strftime('%Y-%m-%dT%H:%M:%S')    ,\
                                         event_lat                                   ,\
                                         event_lon                                   ,\
                                         event_dep                                   ,\
                                         event_mag                                   ,\
                                         event_dist_epic                             ,\
                                         event_dist_km                               ,\
                                         event_BAZth                                 ,\
                                         phase_name                                  ,\
                                         phase_INCth                                 ,\
                                         phase_TT                                    ,\
                                         phase_arrival.strftime('%Y-%m-%dT%H:%M:%S') ,\
                                         filter_string                               ,\
                                         preset                                      ,\
                                         offset                                      ,\
                                         BAZ_2D                                      ,\
                                         orientation_2D                              ,\
                                         BAZ_err_2D                                  ,\
                                         BAZ_3D                                      ,\
                                         orientation_3D                              ,\
                                         BAZ_err_3D                                  ,\
                                         INC_2D                                      ,\
                                         INC_err_2D                                  ,\
                                         INC_3D                                      ,\
                                         INC_err_3D                                  ,\
                                         SNR_HOR_2D                                  ,\
                                         SNR_3D                                      ,\
                                         SNR_RZp_2D                                  ,\
                                         SNR_RZp_3D                                  ,\
                                         POL_HOR_2D                                  ,\
                                         POL_3D                                      ,\
                                         POL_RZp_2D                                  ,\
                                         POL_RZp_3D                

                        # store measurements
                        measurements.append( line_formatter % measurement )
                        #print( line_formatter % measurement )

                        # create outplot, if wished
                        if save_individual_ppol_plots:
                            title        = '%s_EQ%s_%s%s_Phase%s_Preset%s_Offset%s_Filter%s' % (net_sta_cha_ID, event_time.strftime('%Y-%m-%dT%H:%M:%S'), event_magtype, event_mag, phase_name, preset, offset, filter_string)
                            outfile_plot = os.path.join( output_dir_plot, title+'.png' )
                            ppol_plot(N_trace, E_trace, Z_trace, ppol_results=ppol_results, verticals=[phase_arrival], outfile_plot=outfile_plot, show=False)
                            print(outfile_plot)



    ### OUTPUT FILE
    np.savetxt(outfile_text, measurements, fmt='%s', header=header, comments='')
    print(outfile_text)



    ### ADD STATISTICS TO RESULTS & PLOT STATION ORIENTATION
    ppol_eval(config_file, outfile_text)



    ### FINAL OUTPUT SHELL  
    print()
    print(u'Done in:   %s (h:m:s).' % util.sec2hms( time.time()-now ))


####  _ _ N A M E _ _ = = " _ _ M A I N _ _ "  ####
if __name__ == "__main__":
    pass