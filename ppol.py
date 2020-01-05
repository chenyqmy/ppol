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
import re
import sys
import time
import glob
import yaml
import scipy
import shutil
import fnmatch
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
import matplotlib.dates as mdates
import matplotlib.ticker as mticker
from matplotlib.patches import Arc, FancyArrowPatch
from mpl_toolkits.mplot3d import Axes3D, proj3d


#####  obspy modules import  #####
from obspy import read, read_inventory, read_events, UTCDateTime
from obspy.core.stream import Stream, Trace
from obspy.signal import rotate
from obspy.taup import TauPyModel
from obspy.core.event import Catalog
from obspy.geodetics.base import gps2dist_azimuth, kilometer2degrees


# Convenient helpers
def sec2hms(seconds, digits=0):

    """
    Convert seconds given as float into hours, minutes and seconds.
    Optional 'digits' determines position after decimal point.

    Returns string.
    """


    string = str( datetime.timedelta(seconds=seconds) )
    parts  = string.split('.')

    try:
        frac_sec = parts[1]
        parts[1] = frac_sec[:digits]

    except IndexError:
        if digits>0:
            parts += [digits*'0']

    string = '.'.join(parts)
    string = string.rstrip('.')

    return string
def get_files(this, pattern='*'):

    """
    Return all files in dir 'this' (and sub-directories) if 'this' is dir,
    or return file (if 'this' is file). You may use 'pattern' to search only for
    certain file name patterns (eg: file endings, station names, ..).

    Script uses os.walk and thus lists all files in a directory, meaning also
    those in sub-directories. Bash wildcards are understood, python regex not. 

    :type this: str
    :param this: file or dir (bash wildcards work)

    :type pattern: str
    :param pattern: pattern to filter file(s) (bash wildcards work)
    
    :return: list of files (or empty list, if no matching files were found)
    """
    

    ### get files from 'this' to loop over
    uber  = glob.glob(this)
    files = []

    try:
        for u in uber:
            if os.path.isfile(u):
                files.append(u)

            else:
                # walk trough (sub)-directory and put ALL files into 'files'
                for root, dirs, files_walk in os.walk(u):
                    for file_walk in files_walk:

                        # take care on 'pattern'
                        file = os.path.join( root,file_walk )
                        if fnmatch.fnmatch( os.path.basename(file), pattern ) and not file in files:
                            files.append( file )

    except Exception:
        files = []

    return sorted(files)
def read_config(config_file=os.path.join( os.path.dirname(__file__), 'config.yml')):

    """
    Read yaml config file via `full_load`. See details in:
    https://github.com/yaml/pyyaml/wiki/PyYAML-yaml.load(input)-Deprecation
    """

    with open(config_file, 'r') as yamlfile:
        params = yaml.full_load(yamlfile) 

    return params
def sort_catalog(catalog, chronologic=True):

    """
    Sort ObsPy event catalog by origin times/dates 
    (True=recent events first), as e.g. two merged catalogs will not be date-time
    sorted anymore.
    
    :return: obspy catalogue object or False
    """

    try:
            
        dummy   = [[event, event.origins[0].time] for event in catalog]
        dummy.sort(key=lambda x: x[1], reverse=chronologic)
        events  = [event[0] for event in dummy]
        catalog = Catalog(events=events)

    except Exception as err:
        print(u'WARNING: sort catalog: %s' % err)
        catalog = False

    return catalog
def merge_catalogs(*catalogs, remove_duplicates=True, output='/Users/john/Desktop/catalog.ml', chronologic=True):

    """
    Merge earthquake catalogs and sort them. Identic events will be trown out
    if `remove_duplicates=True`.

    `chronologic=True` means oldest events are first in catalog.
    """

    events = []

    for catalog in catalogs:
        catalog = read_events( catalog )
        for event in catalog:
            if event in events and remove_duplicates:
                continue
            events.append( event )

    catalog = Catalog(events=events)
    catalog = sort_catalog(catalog, chronologic=chronologic)
    catalog.write( output, format="QUAKEML")

    print(u'Merged and sorted catalog(s) to:')
    print(output)
def headercheck_random(mother_dir=None, pattern='*', sample_size=30, level='normal'):

    """
    In case you have many seismological files and would like to
    quickly peek into the headers, this script will help you.

    Either you pass a `mother_dir` (and respectifve a `pattern`) or those parameters
    are taken from the config file (`data_folder` matching `file_pattern).

    Then, take `sample_size` files (randomly chosen), read via Obspy (headonly=True) 
    and print the most important header information into terminal.

    Set `level` to "dict" if you want to the see the information related to the
    file's determined file format (MSEED OR SAC ..).

    NOTE: the traces within the stream are displayed in their order, i.e., 
          no sorting is done.

    NOTE: if 'sample_size' is > the number of files found, then
          information of all files will be printed (in random order).
    """

    

    ### GET FILES
    if not mother_dir:
        params      = read_config()
        mother_dir  = params['general']['waveform_data']['data_folder']
        pattern     = params['general']['waveform_data']['file_pattern']
    files = get_files(mother_dir, pattern=pattern)



    ### IF NO FILES FOUND
    if not files:
        print(u'Sorry, no files found for the given parameters.')



    ### IF FILES FOUND, LOOP OVER RANDOMLY
    else:
        sample_size  = min([sample_size,len(files)])
        indices      = list( np.random.choice(len(files), sample_size, replace=False) )

        for j in indices:
            print()
            print(u'File (%s/%s):   %s' % (indices.index(j)+1,sample_size,files[j]))
            try:
                st = read(files[j], headonly=True)
            except:
                print('  not a seismological file. SKipped.')
                continue

            # print trace information
            for tr in st:
                if level.lower()=='normal':
                    print(u"%s | %s - %s | (sr=%4.1f Hz, %s samples, format='%s')"     % (tr.id, tr.stats.starttime, tr.stats.endtime, tr.stats.sampling_rate, tr.stats.npts, tr.stats._format))
                else:
                    diction  = getattr(tr.stats, tr.stats._format.lower())
                    dict_str = ', '.join( ['%s=%s' % (key,diction[key]) for key in diction.keys()] )
                    print(u"%s | %s - %s | (sr=%4.1f Hz, %s samples, format='%s', %s)" % (tr.id, tr.stats.starttime, tr.stats.endtime, tr.stats.sampling_rate, tr.stats.npts, tr.stats._format, dict_str))

        # FINAL OUTPUT
        print('Done. You checked on %s / %s possible file(s).' % (sample_size, len(files)) )

# Mathematical
def covariance_matrix(*observables, demean_before=True, bias=False):
    
    """
    Calculate covariance matrix using numpy.
    Refer to:
        http://docs.scipy.org/doc/numpy/reference/generated/numpy.cov.html
    
    Basic:
        COVA_mat = Y'*Y/N (biased) OR Y'*Y/(N-1) (unbiased), where Y is centered data matrix with 
        len(observables) as columns and observations i .. N as rows
    """

    
    ### put passed data of observable into matrix (check of each observable has N datapoints is later)
    matrix = np.array( observables )
    
    
    ### check if observable objects have same length
    try:
        matrix.shape[1]
    except IndexError:      # can't index number of columns because they are different for the rows --> not same length of passed data
        sys.exit( "ERROR: Lengths of observables don't match." )
    

    ### de-meaning
    if demean_before:
        # centered data matrix with columns as observables (2 or 3) and rows as observations i .. N
        mean        = matrix.mean(axis=1)   # mean along rows
        matrix      = (matrix.T - mean).T   # remove mean from rows with tiny hack
    

    ### Calculate covariance matrix : Y'*Y/N (biased) OR Y'*Y/(N-1) (unbiased) 
    cova_matrix = np.cov( matrix, bias=bias )
    
    return cova_matrix
def rotate_2D(comp_1, comp_2, angle, clockwise=True):

    """
    This function rotates 2 data arrays (e.g., seismological component data) 
    into the desired coordinate system using `angle` (clockwise direction by default).

    The given algorithm works for 'comp_2' being oriented 90° clockwise to 'comp_1'.

    ^  
    | comp_1
    |
    |
    |
    0------> comp_2


    :type comp_1:  np.array
    :param comp_1: List with floats representing data.
                   Note 'comp_1' is oriented 90° counter-clockwise to 'comp_2'.

    :type comp_2:  np.array
    :param comp_2: List with floats representing data.
                   Note 'comp_2' is oriented 90° clockwise to 'comp_1'.

    :type angle:  float
    :param angle: Angle about which both data traces are rotated. Can be negative.

    :type clockwise:  bool
    :param clockwise: if True  :         clockwise rotation of both data traces 
                      if False : counter-clockwise rotation of both data traces 

    :type return:  np.array, np.array
    :param return: rotated data lists
    """

    if not clockwise:
        angle = 360-angle               # convert angle to as it would be clockwise rotation


    comp_1_new =  comp_1*np.cos(angle*np.pi/180) + comp_2*np.sin(angle*np.pi/180)
    comp_2_new = -comp_1*np.sin(angle*np.pi/180) + comp_2*np.cos(angle*np.pi/180)

    return comp_1_new, comp_2_new
def unit_vector(vec):

    """ 
    Returns the unit vector of the vector (=array).  
    """

    return vec / np.linalg.norm(vec)
def circ_stat(*angles, axis = None):

    """
    The arithmetic mean / median is not always appropriate for angles.
    For this, polar angles are converted to cartesian coordinates, the mean / median
    is then calculated, and the result finally converted back to polar coordinates.

    Check for example:
    https://en.wikipedia.org/wiki/Directional_statistics
    
    ---------

    INPUT: *angles: either angles to be transformed seperated by comma
                    or one list with all angles inside. 

                    All values must be floats, not strings.


    :param mean: circular mean of angles

    :param ang_deviation: corresponds to one standard deviation
                          This estimate is used for circular mean errors in the
                          Ppol package.
                          Paper:
                            Berens, P., 2009. CircStat: a MATLAB toolbox for circular 
                            statistics, J. Stat. Softw., 31(10), 1–21.

    :param circ_STD: circular standard deviation, according to common sources.
                     This estimate is NOT used for circular mean errors in the
                     Ppol package.

    :param median: circular median of angles. If len(list) = odd, median is 
                   value in the middle. If len(list) = even, left &
                   right values are interpolated.

    :param mad: median absolute deviation, according to common sources
                This estimate is NOT used for circular median errors in the
                Ppol package.

    :param smad: mad times 1.4826, is approx. standad deviation
                 (for normally, gaussian distributed data)
                 This estimate is used for circular mean errors in the
                 Ppol package.                 
                 Paper: 
                   Rousseeuw, P.J. & Croux, C., 1993. Alternatives to the median 
                   absolute deviation, J. Am. Stat. Assoc., 88(424), 1273–1283

    :return: mean, ang_deviation, circ_STD, median, mad, smad
    """



    ### CONVERT ANGLES FROM DEGREE INTO RADIANTS
    if isinstance( angles[0], (list, tuple, np.ndarray)):
        angles = angles[0]
    angles_rad = np.array( angles ) / 180*np.pi



    ### CIRCUCLAR MEAN
    mean_rad = np.arctan2( np.mean( np.sin(angles_rad),axis ), np.mean( np.cos(angles_rad),axis ) )
    mean     = (mean_rad * 180/np.pi) % 360

    # calc length of  mean resultant vector of  circular distribution
    if np.ma.isMaskedArray(angles_rad) and angles_rad.mask.shape!=():
        N = np.sum(~angles_rad.mask,axis)
    else:
        if axis is None:
            N = angles_rad.size
        else:
            N = angles_rad.shape[axis]
    R = np.sqrt( np.sum(np.sin(angles_rad),axis)**2 + np.sum(np.cos(angles_rad),axis)**2 ) / N

    # error estimates
    circ_Var      = 1-R                                         # circular variance
    circ_STD      = np.sqrt( -2*np.log(R) ) * 180/np.pi         # circular STD: values between 0 and infinity (without term: 180/np.pi)
    ang_deviation = np.sqrt(  2*(1-R)     ) * 180/np.pi         # values between 0 and sqrt(2)  (without term: 180/np.pi) check:  Berens, P. (2009). CircStat: A MATLAB toolbox for circular statistics
    #print('circ stat: ', mean, ang_deviation, circ_STD)


    ### CIRCULAR MEDIAN
    median_rad = np.arctan2( np.median( np.sin(angles_rad),axis ), np.median( np.cos(angles_rad),axis ) )
    median     = (median_rad * 180/np.pi) % 360

    mad_rad = np.arctan2( np.median( np.absolute(np.sin(angles_rad-median_rad)) ), np.median( np.absolute( np.cos(angles_rad-median_rad) )) )
    mad = mad_rad * 180/np.pi
    smad = 1.4826 * mad



    ### RETURN
    return mean, ang_deviation, circ_STD, median, mad, smad
def fit_function1(x, a, b, c, d, e):
    
    """
    `x` data should be in radiants.
    """
    
    return a + b * np.sin(x) + c * np.cos(x) + d * np.sin(2*x) + e * np.cos(2*x)    # 

# Illustrational
class _Arrow3D(FancyArrowPatch):
    """
    Needed for nice arrow heads in `ppol_plot`.
    Hack found online.
    """
    def __init__(self, xs, ys, zs, *args, **kwargs):
        FancyArrowPatch.__init__(self, (0,0), (0,0), *args, **kwargs)
        self._verts3d = xs, ys, zs

    def draw(self, renderer):
        xs3d, ys3d, zs3d = self._verts3d
        xs, ys, zs = proj3d.proj_transform(xs3d, ys3d, zs3d, renderer.M)
        self.set_positions((xs[0],ys[0]),(xs[1],ys[1]))
        FancyArrowPatch.draw(self, renderer)
def _station_orientation_plot(parameters, outfile=None, show=True):

    """
    Helper function to create the station orientation plots
    based on the applied selection criteria (section 
    conditions in config file).

    Do not use it directly, use instread `ppol_eval()`.
    """

    # Figure instance
    fig, axes = plt.subplots(figsize=(12,8), nrows=2, ncols=2)
    fig.suptitle('Ppol results', fontsize=15)

    # Helper function
    def _plot_axis_station_orientation(ax, x_data, y_data, y_sigmas, average, average_err, fits, fits_err, title, n, N_comp):
        def _split_into_connecting_parts(array, distance=1):
            i    = 0
            last = 0

            while True:
                try:
                    if array[i+1]-array[i] != distance:
                        yield array[last:i+1]
                        last = i+1
                
                    i += 1
                        
                except: # last index reached
                    yield array[last:]
                    break


        # variables
        x_linspace     = np.linspace(0, 360, 361)
        y_fit          = fit_function1(x_linspace*np.pi/180, *fits)
        index_correct  = np.where((y_fit>=0) & (y_fit< 360))[0]
        index_ncorrect = np.where((y_fit< 0) | (y_fit>=360))[0]


        # set-up
        ax.set_title(title, fontsize=12)
        ax.set_xlim( [0,360] )
        ax.grid(lw=0.25)
        ax.xaxis.set_ticks( np.arange(0,361,45) )


        # shadow average error regions - making sure that above 360° and below 0° plots are correct
        if fits[0]+fits_err[0]>=360:
            ax.fill_between(x_linspace, 0,                         (fits[0]+fits_err[0])%360, facecolor='orange', alpha=0.2)
            ax.fill_between(x_linspace, fits[0]-fits_err[0],       360,                       facecolor='orange', alpha=0.2)
        elif fits[0]-fits_err[0]<0:
            ax.fill_between(x_linspace, 0,                         fits[0]+fits_err[0],       facecolor='orange', alpha=0.2)        
            ax.fill_between(x_linspace, (fits[0]-fits_err[0])%360, 360,                       facecolor='orange', alpha=0.2)
        else:
            ax.fill_between(x_linspace, fits[0]-fits_err[0],       fits[0]+fits_err[0],       facecolor='orange', alpha=0.2)

        if average+average_err>=360:
            ax.fill_between(x_linspace, 0,                         (average+average_err)%360, facecolor='seagreen', alpha=0.2)
            ax.fill_between(x_linspace, average-average_err,       360,                       facecolor='seagreen', alpha=0.2)
        elif average-average_err<0:
            ax.fill_between(x_linspace, 0,                         average+average_err,       facecolor='seagreen', alpha=0.2)      
            ax.fill_between(x_linspace, (average-average_err)%360, 360,                       facecolor='seagreen', alpha=0.2)
        else:
            ax.fill_between(x_linspace, average-average_err,       average+average_err,       facecolor='seagreen', alpha=0.2)
        

        # plot average result
        ax.plot([0,360], [average, average], ls='-', c='seagreen', label=r'%s=(%5.1f$\pm$%4.1f)$^{\circ}$, n=%s' % (title, average, average_err, n))


        # plot Ppol results
        ax.plot([0,360], [fits[0], fits[0]], ls='-', c='orange',   label=r'%s=(%5.1f$\pm$%4.1f)$^{\circ}$, n=%s' % ('Ppol-fit: A1', fits[0], fits_err[0], n))


        # plot individual measurements + their errors 
        ax.errorbar(x_data, y_data, yerr=y_sigmas, fmt='ko', ls='', markersize=2, elinewidth=1, capsize=2, label='Individual Measurements')
        if np.any(y_data+y_sigmas>360):     # making sure error above 360° are continued at 0°
            ax.errorbar(x_data, y_data-360, yerr=y_sigmas, fmt='ko', ls='', markersize=2, elinewidth=1, capsize=2, label=None)
            ax.set_ylim(0,360)
        if np.any(y_data-y_sigmas<0):     # making sure error below 0° are from 360° downwards
            ax.errorbar(x_data, y_data+360, yerr=y_sigmas, fmt='ko', ls='', markersize=2, elinewidth=1, capsize=2, label=None)
            ax.set_ylim(0,360)


        # ppol fit function - making sure that above 360° and below 0° plots are correct
        for n, array in enumerate(_split_into_connecting_parts(index_correct)):
            if n==0:
                ax.plot(x_linspace[array], (fit_function1(x_linspace[array]*np.pi/180, *fits)), ls='--',  c='orange', label=r'orient($\Theta$)=A1+A2 sin($\Theta$)+A3 cos($\Theta$)+A4 sin(2$\Theta$)+A5 cos(2$\Theta$)')
            else:
                ax.plot(x_linspace[array], (fit_function1(x_linspace[array]*np.pi/180, *fits)), ls='--',  c='orange')
        for array in _split_into_connecting_parts(index_ncorrect):
            ax.plot(x_linspace[array], (fit_function1(x_linspace[array]*np.pi/180, *fits))%360, ls='--',  c='orange')


        # order legend
        handles, labels = ax.get_legend_handles_labels()
        labels, handles = zip(*sorted(zip(labels, handles), key=lambda t: t[0]))
        ax.legend(handles, labels, loc='upper right', prop={'size':6})
    
        return ax


    # Plot axes
    ylims = []
    for m, ax in enumerate(axes.flatten()):

        ax = _plot_axis_station_orientation(ax, *parameters[m])
        ylims.append( ax.get_ylim() )

        # make sure x- and y-labels are only plotted once
        if m==0:                # upper left
            ax.set_ylabel(r'%s orientation clock. from North ($^{\circ}$)' % (parameters[m][-1]), fontsize=10)
        if m==1:                # upper right
            pass
        if m==2:               # lower left
            ax.set_xlabel(r'Event backazimuth $\Theta$ ($^{\circ}$)', fontsize=10)          
            ax.set_ylabel(r'%s orientation clock. from North ($^{\circ}$)' % (parameters[m][-1]), fontsize=10)
        if m==3:                # lower right
            ax.set_xlabel(r'Event backazimuth $\Theta$ ($^{\circ}$)', fontsize=10)          


    # setting correct ylim for all 4 axes
    best_ylim = np.array( [np.min(np.array(ylims)), np.max(np.array(ylims))] )
    best_ylim = [ max(0,best_ylim[0]), min(360,best_ylim[1]) ]  # limit maximum ylim range to 0..360°
    for ax in axes.flatten():
        if best_ylim[1]-best_ylim[0]<1:         # case only nan as angles were originally given (ylim thus something like [0.04, -0.04])
            ax.set_ylim( -15,15 )
        elif best_ylim[1]-best_ylim[0]>=180:    # when large ylim, please use 45° multiplier because results are more intuitive to read
            ax.set_ylim( best_ylim )
            ax.yaxis.set_major_locator(plt.MultipleLocator(45))
        else:
            ax.set_ylim( best_ylim )


    # Closing
    plt.tight_layout(rect=[0, 0.03, 1, 0.95])
    if outfile:
        plt.savefig(outfile)

    if show:        
        plt.show()
    plt.close()
def quick_plot(*y, x=[], data_labels=[], lw=1.5, win_title='', title='', xlabel='x-axis', ylabel='y-axis', x_invert=False, y_invert=False, xlim=(), ylim=(), verts=(), legend_loc='best', axis=False, outfile=None, show=True):

    """
    This function allows for some convenient, quick 2-D plotting.
    
    It requires loaded classes `Trace`, `Stream`,
    `UTCDateTime`, and `datetime.datetime`.
    
    Otherwise, it should be very user friendly. Times will
    be displayed as '%d/%m %H:%M:%S', which is harcoded.


    PARAMETERS:
    -----------

    `y` : - y-data to be plotted, as many as you like
          - if your data are `Trace` object(s), it is plotted
            with date strings (if no `x` is given).
          - if your data are a `Stream` object, it is plotted
            with their internal plot functions and further parameters
            are not passed.
          - if none of above, then x-data are determined using np.arange
    `x` : - this overrides x-data (dates) when passing `Trace` objects as `y`,
            so you can assign anything as x-data and still conveniently use
            `Trace` objects.
          - `UTCDateTime`, `datetime.datetime`, and `str` objects will
             be converted to `UTCDateTime` and then matplotlib times,
             then plotted as date strings '%d/%m %H:%M:%S'
    `data_labels` : - will appear in legend
                    - should have as many elements as you pass in `y`,
                      otherwise it will not used but data simply numbered
    `lw`       : - linewidth of plots (lines are harcoded, no option to plot points only)
    `win_title`: - title of figures canvas (does not appear in plot)
    `title`    : - sup-title of figure instance (appears as title in plot)
    `xlabel    : - will appear beneath x-axis
    `ylabel    : - will appear next to y-axis
    `x_invert` : - will invert direction of x-axis, if True
    `y_invert` : - will invert direction of y-axis, if True
    `xlim`     : - list (or similar) with two elements. Choose same type as `y`. If 'xlim' is set, `ylim` is set automatically as to the y-range within these xlim
    `ylim`     : - list (or similar) with two elements.
    `verts`    : - either list or list of lists
                 - elements will be interpreted as x-data where vertical lines shall be plotted
                 - each list gets an own colour for all elements
                 - when elements are: - `UTCDateTime`, `datetime.datetime`, and `str` 
                                         --> conversion to matplotlib times (so x-data should be times, too)
                                      - `float` or `int`
                                         --> where you would expect it to happen (each sample on x-axis numbered).
                                             If x-data are times (e.g. matplotlib), you can pass here matplotlib times as well
                                      - `complex` (e.g. 3+0j)
                                         --> real part will be interpreted as relative position on x-axis,
                                             so (0.5+0j) will plot a vertical line in the middle of the x-axis.
                                             Imaginery part is neglected.
    `legend_loc`: - position of legend, by default automaically determined. Choose e.g. 'upper left' or 'lower right' or ...
    `axis`     : - if passed, all will be plotted into this axis and returned and next two options are ignored.                                            
    `outfile`  : - (absolut) path where plot shall be saved. Use endings like '.pdf' or '.png'
    `show`     : - if True (default), plot will be shown, otherwise not until the next show=True command ;)
                 - if False, matplotlib figure instance of is returned so it can be further used
                 - no matter the status of `show`, if an `outfile` is specified a plot will be saved

    NOTES:
    ------
      - Matplotlib internally uses matplotlib times, always.
        (example: 733643.01392361, type=numpy.float64)

        This holds true also when extracting times, for example via
        ax.get_ylim() or similar, no matter the original input format. Therefore,
        this script converts `str`, `UTCDateTime` and `datetime.datetime` objects all to matplotb times
        before the plot command (although matplotlib can plot datetime.datetime objects natively), so
        these converted times later can be used to adjust xlim and ylim (if specified).
      - natively, matplotlib plots `datetime.datetime` objects with labels
        hour, minute, and second. This is true for both ax.plot and ax.plot_date ..
      - as I wished a personal format including month, day, hour, minute and second, and
        as times are converted to matplotlib times regardless (which matplotlib then does not
        plot with a nice string but as simples numbers), the following two commands are used:
        
        myFmt = mdates.DateFormatter('%d/%m %H:%M:%S')
        ax.xaxis.set_major_formatter(myFmt)
    """



    ### Figure instance & settings
    if not axis:
        fig = plt.figure(figsize=(16,10), num=title)
        fig.canvas.set_window_title(win_title)
        ax = fig.add_subplot(111)
    else:
        ax = axis

    ax.ticklabel_format(axis='y', style='sci', scilimits=(-3, 3))
    ax.set_title(title, fontsize=13)
    ax.set_xlabel(xlabel, fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.grid(ls='-.', lw=0.5)
    if y_invert:
        ax.invert_yaxis()
    if x_invert:
        ax.invert_xaxis()



    ### Labels
    if len(data_labels)!=len(y):    # not same amount of entries (also true if none given)
        
        if all(isinstance(ele, Trace) for ele in y):
            labels = [trace.id if trace.data.any() else None for trace in y]    # empty data don't get a label

        else:
            labels = ['Data %s' % (i+1) for i in range(len(y))]

    else:
        labels = data_labels



    ### Data plotting (empty data are not plotted)
    for j, data in enumerate(y):

        if isinstance(data, Trace):
            if list(x):
                if all(isinstance(ele, (UTCDateTime, datetime.datetime, str)) for ele in x):
                    x     = [UTCDateTime(e).datetime for e in x]    # convert all to datetime.datetime objects
                    x     = mdates.date2num(x)                      # convert all to matplotlib times (wouldn't need to, but for later it is need as ax.get_xlim() retrieves matplotlib times!)
                    ax.plot_date(x, data.data, '-', lw=lw, label=labels[j])
                    #myFmt = mdates.DateFormatter()
                    #ax.xaxis.set_major_formatter(myFmt)                # because we want dates in customised way, not matplotlib times
                else:   # normal array, relative times, matlab times, or POSIX timestamps
                    ax.plot(x, data, lw=lw, label=labels[j])        
            else:
                xdata = data.times(type="matplotlib")
                ax.plot_date(xdata, data.data, '-', lw=lw, label=labels[j])
                #myFmt = mdates.DateFormatter('%Y-%m-%d %H:%M:%S')
                #ax.xaxis.set_major_formatter(myFmt)

        elif isinstance(data, (Stream)):
            print(u'Using plot function of %s object and then return.' % type(data))
            print(u'No further variables passed.')
            data.plot()     # use Stream, respectively, object's plot function
            return

        else:
            if list(x):
                if all(isinstance(ele, (UTCDateTime, datetime.datetime, str)) for ele in x):
                    xdata = [UTCDateTime(e).datetime for e in x]    # convert all to datetime.datetime objects
                    #xdata = mdates.date2num(xdata)                     # convert all to matplotlib times (wouldn't need to, but for later it is need as ax.get_xlim() retrieves matplotlib times!)
                    #myFmt = mdates.DateFormatter('%Y-%m-%d %H:%M:%S')
                    ax.plot(xdata, data, '-', lw=lw, label=labels[j])
                    #ax.xaxis.set_major_formatter(myFmt)                # because we want dates in customised way, not matplotlib times
                else:   # normal array, relative times, matlab times, or POSIX timestamps
                    ax.plot(x, data, lw=lw, label=labels[j])
            else:
                xdata = np.arange(len(data))
                ax.plot(xdata, data, lw=lw, label=labels[j])



    ### Limits of x- and y-axis
    if list(xlim):
        if all(isinstance(ele, (UTCDateTime, datetime.datetime, str)) for ele in x):
            xlim = [UTCDateTime(e).datetime for e in xlim]
            xlim = [mdates.date2num(e) for e in xlim]
        ax.set_xlim( xlim )
    else:
        xlim = ax.get_xlim()
    
    if list(ylim):
        ax.set_ylim( ylim )
    else:           # make sure ylim is according to newly set xlim
        y_mins = []
        y_maxs = []
        for line in ax.lines:
            x = line.get_xdata()
            y = line.get_ydata()
            i = np.where( (x >= xlim[0]) & (x <= xlim[1]) )[0]          # all indexes of y_data according to xlim
            try:                                                        # e.g. if one of the `y` is empty
                line_min = y[i].min()                                   # get minimum y within all data according to xlim
                line_max = y[i].max()                                   # get maximum y within all data according to xlim
                y_mins.append(line_min)
                y_maxs.append(line_max)
            except ValueError:
                continue

        y_min = min(y_mins)
        y_max = max(y_maxs)
        ylim  = [y_min-0.025*np.abs(y_max-y_min), y_max+0.025*np.abs(y_max-y_min)] # give 2.5% margin that works both for pos. & neg. values 
        ax.set_ylim( ylim )     


    
    ### Vertical lines for data indications
    xlim    = ax.get_xlim()
    ylim    = ax.get_ylim()
    colours = ['k', 'grey', 'lightgrey', 'red', 'green']
    if list(verts):

        try:
            if not all(isinstance(ele, (np.ndarray, tuple, list)) for ele in verts):    #empty list `()` or `[]` is True ..
                raise TypeError
        except TypeError:   # UTCDateTime object is not iterable (case when verts= list of UTCDateTimes only)
            verts = [verts]                                                             # make list of lists so fo-loops work

        for k, vert in enumerate(verts):
            colour_index = k % len(colours)
            for vline in vert:
                    
                if isinstance(vline, (UTCDateTime, datetime.datetime, str)):
                    vline = UTCDateTime( vline )
                    vline = mdates.date2num(vline.datetime)
                    
                elif isinstance(vline, (complex)):
                    vline = vline.real
                    vline = xlim[0] + (xlim[1]-xlim[0])*vline   # relative to beginning in %

                else:
                    pass

                if vline>=xlim[0] and vline<=xlim[1]:
                    ax.plot( [vline, vline], ylim, lw=1, color=colours[colour_index])



    ### Saving & showing ..
    ax.legend(loc=legend_loc)
    if axis:
        return ax

    plt.tight_layout()

    if outfile:
        plt.savefig(outfile)

    if show:        
        plt.show()
    else:
        return fig
    plt.close()

# P-wave polarization
def ppol_fit(func, BAZs, Orients, sigma=None, absolute_sigma=True, p0=None):

    """
    PERFORM PPOL FIT VIA FIT FUNCTION `func`.
    (a function itself returning y-values in radiants)

    `BAZs` and `Orients` in degrees, not radiants.

    Check:
    https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.curve_fit.html

    Return two lists: parameter fits and respective standard deviations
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
    comp_1 = np.array( comp_1 )
    comp_2 = np.array( comp_2 )
    if np.array( comp_Z ).any():
        comp_Z = np.array( comp_Z )



    ### IF NO Z-COMPONENT GIVEN
    if not np.array( comp_Z ).any():
 

        ### 2-D phi, horizontal plane
        covariance_matrix_2D_hori      = covariance_matrix(comp_1, comp_2, demean_before=True, bias=False)            # does demeaning internally!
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
        covariance_matrix_2D_hori      = covariance_matrix(comp_1, comp_2, demean_before=True, bias=False)            # does demeaning internally!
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


        ### 2-D phi, radial-vertical plane
        comp_R_2D, comp_T_2D             = rotate.rotate_ne_rt(comp_1, comp_2, PHI_2D)
        covariance_matrix_2D_radZ        = covariance_matrix(comp_Z, comp_R_2D, demean_before=True, bias=False)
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
        covariance_matrix_3D             = covariance_matrix(comp_1, comp_2, comp_Z, demean_before=True, bias=False)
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
        covariance_matrix_3D_radZ        = covariance_matrix(comp_Z, comp_R_3D, demean_before=True, bias=False)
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
                comp_R_2D, comp_T_2D = rotate_2D(comp_R_2D, comp_T_2D, 180)
            if INC_3D < 0:
                PHI_3D         = (PHI_3D+180)%360
                INC_3D         = abs(INC_3D)
                comp_R_3D, comp_T_3D = rotate_2D(comp_R_3D, comp_T_3D, 180)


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
        PLOT INDIVIDUAL PPOL-MEASUREMENT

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
        ax1 = quick_plot(*st, verts=verticals, ylabel='Amplitudes', xlabel='Time', legend_loc='upper right', axis=ax1)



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
                a = _Arrow3D(np.array( [mean_E,eigvec[1]] )*length,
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
def ppol_eval(input_file):


    """
    APPLY CONDITIONS AND ADD STATISTICS AT BOTTOM OF INPUT FILE. PRINT STATION ORIENTATION PLOT.
    """



    ### CONFIG VARIABLES
    params     = read_config()
    
    N_comp     = params['general']['components']['N_comp']

    conditions = params['statistics']['conditions']
    culling    = params['statistics']['culling']
    errors     = params['statistics']['sigmas']
    
    
    
    ### READ INPUT FILE (output txt-file of `ppol_main`)
    results_all = pd.read_fwf(input_file, header=0, comment='# ')
    results_all.dropna(axis=0, how='all', inplace=True)             # delete empty rows: hack to circumvent pandas bug (not minding `skip_blank_lines=True` command for read_fwf)
    station     = results_all['ID'][0]
    output_retained_file = input_file.replace('all.txt', 'retained.txt')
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
    mean2D, ang_deviation2D, circ_STD2D, median2D, mad2D, smad2D = circ_stat(orientations_2D)
    mean3D, ang_deviation3D, circ_STD3D, median3D, mad3D, smad3D = circ_stat(orientations_3D)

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
        mean2D, ang_deviation2D, _, _, _, _ = circ_stat( results_mean2D.loc[:,'ORI_2D'] )
        ang_deviation2D                    *= STD_factor
        ang_deviation2D                     = np.min([ang_deviation2D, 180])
        
        # circular median 2D
        lower_bound                         = (median2D - smad2D) % 360
        upper_bound                         = (median2D + smad2D) % 360
        if lower_bound<upper_bound:
            results_median2D                = results_new.loc[ (results_new['ORI_2D']>=lower_bound) & (results_new['ORI_2D']<=upper_bound)  ]
        else:    # case were upper bound went over 360° and is thus set to something >0 ..
            results_median2D                = results_new.loc[ (results_new['ORI_2D']>=lower_bound) | (results_new['ORI_2D']<=upper_bound)  ]
        _, _, _, median2D, _, smad2D        = circ_stat( results_median2D.loc[:,'ORI_2D'] )
        smad2D                             *= SMAD_factor
        smad2D                              = np.min([smad2D, 180])
        
        # circular mean 3D
        lower_bound                         = (mean3D - ang_deviation3D) % 360
        upper_bound                         = (mean3D + ang_deviation3D) % 360
        if lower_bound<upper_bound:
            results_mean3D                  = results_new.loc[ (results_new['ORI_3D']>=lower_bound) & (results_new['ORI_3D']<=upper_bound)  ]
        else:    # case were upper bound went over 360° and is thus set to something >0 ..
            results_mean3D                  = results_new.loc[ (results_new['ORI_3D']>=lower_bound) | (results_new['ORI_3D']<=upper_bound)  ]
        mean3D, ang_deviation3D, _, _, _, _ = circ_stat( results_mean3D.loc[:,'ORI_3D'] )
        ang_deviation3D                    *= STD_factor
        ang_deviation3D                     = np.min([ang_deviation3D, 180])
        
        # circular median 3D
        lower_bound                         = (median3D - smad3D) % 360
        upper_bound                         = (median3D + smad3D) % 360
        if lower_bound<upper_bound:
            results_median3D                = results_new.loc[ (results_new['ORI_3D']>=lower_bound) & (results_new['ORI_3D']<=upper_bound)  ]
        else:   # case were upper bound went over 360° and is thus set to something >0 ..
            results_median3D                = results_new.loc[ (results_new['ORI_3D']>=lower_bound) | (results_new['ORI_3D']<=upper_bound)  ]
        _, _, _, median3D, _, smad3D        = circ_stat( results_median3D.loc[:,'ORI_3D'] )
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
    fits_mean2D, fits_err_mean2D     = ppol_fit(fit_function1, x_mean2D, y_mean2D, sigma=y_sigma_mean2D, p0=initial_guesses)
    residual_mean2D                  = y_mean2D-fit_function1(x_mean2D, *fits_mean2D)
    dof_mean2D                       = len(x_mean2D) - 5
    Xsq_red_mean2D                   = np.sum( (residual_mean2D / y_sigma_mean2D) ** 2) / dof_mean2D
    
    x_median2D                       = results_median2D['EVE_BAZ']
    y_median2D                       = results_median2D['ORI_2D']
    y_sigma_median2D                 = results_median2D['BAZ_ERR_2D']
    initial_guesses                  = [median2D, 1, 1, 1, 1]
    fits_median2D, fits_err_median2D = ppol_fit(fit_function1, x_median2D, y_median2D, sigma=y_sigma_median2D, p0=initial_guesses)
    residual_median2D                = y_median2D-fit_function1(x_median2D, *fits_median2D)
    dof_median2D                     = len(x_median2D) - 5
    Xsq_red_median2D                 = np.sum( (residual_median2D / y_sigma_median2D) ** 2) / dof_median2D
    
    x_mean3D                         = results_mean3D['EVE_BAZ']
    y_mean3D                         = results_mean3D['ORI_3D']
    y_sigma_mean3D                   = results_mean3D['BAZ_ERR_3D']
    initial_guesses                  = [mean3D, 1, 1, 1, 1]
    fits_mean3D, fits_err_mean3D     = ppol_fit(fit_function1, x_mean3D, y_mean3D, sigma=y_sigma_mean3D, p0=initial_guesses)
    residual_mean3D                  = y_mean3D-fit_function1(x_mean3D, *fits_mean3D)
    dof_mean3D                       = len(x_mean3D) - 5
    Xsq_red_mean3D                   = np.sum( (residual_mean3D / y_sigma_mean3D) ** 2) / dof_mean3D
    
    x_median3D                       = results_median3D['EVE_BAZ']
    y_median3D                       = results_median3D['ORI_3D']
    y_sigma_median3D                 = results_median3D['BAZ_ERR_3D']
    initial_guesses                  = [median3D, 1, 1, 1, 1]
    fits_median3D, fits_err_median3D = ppol_fit(fit_function1, x_median3D, y_median3D, sigma=y_sigma_median3D, p0=initial_guesses)
    residual_median3D                = y_median3D-fit_function1(x_median3D, *fits_median3D)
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
    with open(input_file, 'r') as fp_in:
        lines = fp_in.readlines()

    with open(input_file, 'w') as fp_out:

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
    with open(input_file, 'r') as fp_in:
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



    ### PLOT STATION ORIENTATION
    results = [[x_mean2D,   y_mean2D,   y_sigma_mean2D,   mean2D,   ang_deviation2D, fits_mean2D,   fits_err_mean2D,   '%s Mean 2D '  % station, len(results_mean2D),   N_comp],
               [x_median2D, y_median2D, y_sigma_median2D, median2D, smad2D,          fits_median2D, fits_err_median2D, '%s Median 2D' % station, len(results_median2D), N_comp],
               [x_mean3D,   y_mean3D,   y_sigma_mean3D,   mean3D,   ang_deviation3D, fits_mean3D,   fits_err_mean3D,   '%s Mean 3D'   % station, len(results_mean3D),   N_comp],
               [x_median3D, y_median3D, y_sigma_median3D, median3D, smad3D,          fits_median3D, fits_err_median3D, '%s Median 3D' % station, len(results_median3D), N_comp]]

    _station_orientation_plot(results, outfile=output_retained_plot, show=False)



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
def ppol_main():

    """
    
    """

    now = time.time()



    ### CONFIG VARIABLES
    params                     = read_config()
    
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
    files           = get_files(data_folder, pattern=file_pattern)
    net_sta_cha_ID  = '%s.%s.%s' % (network_ID, station_ID, channel_ID)
    outfile_text    = os.path.join( output_dir, '%s_ppol_results_all.txt' % net_sta_cha_ID)
    if save_individual_ppol_plots:
        output_dir_plot = os.path.join(output_dir, 'individual_ppol_plots')
        if os.path.exists(output_dir_plot):
            shutil.rmtree(output_dir_plot)
        os.makedirs( output_dir_plot )


    measurements    = []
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



    ### ADD STATISTICS TO RESULTS & PLOT STATION ORIENTATION
    ppol_eval(outfile_text)



    ### FINAL OUTPUT SHELL  
    print(outfile_text)
    print()
    print(u'Done in:   %s (h:m:s).' % sec2hms( time.time()-now ))


####  _ _ N A M E _ _ = = " _ _ M A I N _ _ "  ####
if __name__ == "__main__":


    ## RUN THE MAIN SHOW
    #ppol_main()


    ## ONLY RUN EVALUATION OF PPOL-CALCULATIONS BASED ON STATISTICS SECTION IN CONFIG FILE AND SAVE STATION ORIENTATION PLOT
    ppol_eval( '/home/scholz/Desktop/ppol_test/results_ppol/YV.RR29.00_ppol_results_all.txt' )


    #st=read()
    #ppol_plot(st[1], st[2], st[0])