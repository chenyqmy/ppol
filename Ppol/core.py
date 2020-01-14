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
import time
import scipy
import inspect
import warnings
warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)
import numpy as np


#####  matplotlib modules import  #####
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, FancyArrowPatch


#####  obspy modules import  #####
from obspy.core.stream import Stream, Trace
from obspy.signal import rotate


#####  ppol utils import  #####
from ppol import util


# P-wave polarization (most important functions)
def ppol_fit(fit_func, BAZs, orientations, sigma=None, absolute_sigma=True, p0=None):

    """
    Perfom Ppol fit via a specified fit function.

    Detailed discription ...


    Parameters:
    -----------
    func : function
        should return y-values in radiants.
    BAZs : list)
        jkfdslagwfsil
    orientations : list)
        dsftlögjedsflh
    sigma : bool
        sklgjsag
    absolute_sigma : bool
        djskaygj
    p0 : list
        dffe



    .. _scipy.optimize.curve_fit: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.curve_fit.html
    """

    BAZs_rad           = BAZs * np.pi/180
    Orients_rad        = orientations * np.pi/180
    num_fit_parameters = len(inspect.signature(fit_func).parameters)-1   #-1, because x-values do not count (want only number fit parameters)


    # convert absolute sigmas into radiants
    if np.array(sigma).any():
        sigma_rad = sigma * np.pi/180
    else:
        sigma_rad = np.array([])
    

    # perform fit
    try:
        popt, pcov         = scipy.optimize.curve_fit(fit_func, BAZs_rad, Orients_rad, sigma=sigma_rad, absolute_sigma=absolute_sigma, p0=p0)
        perr               = np.sqrt(np.diag( pcov ))

        if not np.isnan(popt).all() and np.isnan(perr).all():
            raise ValueError

        return popt * 180/np.pi, perr * 180/np.pi

    
    except TypeError:       # e.g. number measurements m < num_fit_parameters
        print(u'WARNING: Ppol fit: %s measurements < %s fit parameters.' % (len(BAZs), num_fit_parameters))
        print(u'                   Fit values and errors set to nan. Adjust your conditions for better fits.')
        
        popt = np.ones( num_fit_parameters ) * np.nan
        perr = np.ones( num_fit_parameters ) * np.nan
        return popt, perr


    except ValueError:      # ppol fit too bad
        print(u'WARNING: Ppol fit: all errors are nan, indicating individual measurements do NOT cover enough backazimuthal range.')
        print(u'                   Fit values and errors set to nan. Adjust your conditions for better fits.')        
        
        popt = np.ones( num_fit_parameters ) * np.nan
        perr = np.ones( num_fit_parameters ) * np.nan
        return popt, perr
def ppol_calc(comp_1, comp_2, comp_Z=None, fix_angles='EQ', Xoffset_in_samples_for_amplitude=None):

    """
    DO INDIVIDUAL PPOL MEASUREMENTS

    Take data arrays and perform 2-D and 3-D principle component
    analysis (2-D and 3-D PCA). Components must be of equal length
    and correspond to same start and thus end times.

    Useful for seismology, for example.

    |      ^  
    |      | comp_1
    |      |
    |      |
    |      |
    |      x---------> comp_2
    |    comp_Z 
    |  (pointing to you)


    180° ambiguity:
    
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

            INC_2D = (abs(INC_2D)*sign_Z)%180       # incidence angle 0..180°
            INC_3D = (abs(INC_3D)*sign_Z)%180       # incidence angle 0..180°
        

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
    ax2.text(1, 0, title+', %s points' % len(N_data), ha='right', color='red', transform=ax2.transAxes, fontsize=6, bbox=dict(boxstyle='round,pad=0', fc='white', ec="white", lw=0))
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
        ax3.text(1, 0, title+', %s points' % len(E_data), horizontalalignment='right', color='red', transform=ax3.transAxes, fontsize=6, bbox=dict(boxstyle='round,pad=0', fc='white', ec="white", lw=0))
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
        eigvecs  = [ util.unit_vector(eigvecs[:,0]), util.unit_vector(eigvecs[:,1]), util.unit_vector(eigvecs[:,2]) ]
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
def ppol_print(ppol_results):

    """


    if stream_Z:
        print()
        print('P-POL CALCULATIONS (%s):' % title)
        print('   %11s : %-5.1f ± %3.1f' % ('BAZ_2D',     ppol_results[0], ppol_results[1]))
        print('   %11s : %-5.1f ± %3.1f' % ('BAZ_3D',     ppol_results[2], ppol_results[3]))
        print('   %11s : %-5.1f ± %3.1f' % ('INC_2D',     ppol_results[4], ppol_results[5]))
        print('   %11s : %-5.1f ± %3.1f' % ('INC_3D',     ppol_results[6], ppol_results[7]))
        print('   %11s : %-10.1g'        % ('SNR_HOR_2D', ppol_results[8]))
        print('   %11s : %-10.1g'        % ('SNR_3D',     ppol_results[9]))
        print('   %11s : %-10.1g'        % ('SNR_RZp_2D', ppol_results[10]))
        print('   %11s : %-10.1g'        % ('SNR_RZp_3D', ppol_results[11]))
        print('   %11s : %-10.3f'        % ('POL_HOR_2D', ppol_results[12]))
        print('   %11s : %-10.3f'        % ('POL_3D',     ppol_results[13]))
        print('   %11s : %-10.3f'        % ('POL_RZp_2D', ppol_results[14]))
        print('   %11s : %-10.3f'        % ('POL_RZp_3D', ppol_results[15]))   
    else:
        print()
        print('P-POL CALCULATIONS (%s):' % title)
        print('   %11s : %-5.1f ± %3.1f' % ('BAZ_2D',     ppol_results[0], ppol_results[1]))
        print('   %11s : %-10.1g'        % ('SNR_HOR_2D', ppol_results[8]))
        print('   %11s : %-10.3f'        % ('POL_HOR_2D', ppol_results[12]))    

#####  _ _ N A M E _ _ = = " _ _ M A I N _ _ "  #####
if __name__ == "__main__":
    pass