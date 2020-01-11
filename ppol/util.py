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
#import sys
#import time
#import glob
#import yaml
#import fnmatch
#import datetime
#import numpy as np
#
#
######  matplotlib modules import  #####
#import matplotlib as mpl
#import matplotlib.pyplot as plt
#import matplotlib.dates as mdates
#from matplotlib.patches import FancyArrowPatch
#from mpl_toolkits.mplot3d import proj3d
#
#
######  obspy modules import  #####
#from obspy import read, read_events, UTCDateTime
#from obspy.core.stream import Stream, Trace
#from obspy.signal import rotate
#from obspy.core.event import Catalog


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
def read_config(config_file):

    """
    Read yaml config file via `full_load`. See details in:
    https://github.com/yaml/pyyaml/wiki/PyYAML-yaml.load(input)-Deprecation

    Included is also a hack to read numbers like `1e-7` as floats and not
    as strings. Shouldn't be like this, but is: See details in:
    https://stackoverflow.com/questions/30458977/yaml-loads-5e-6-as-string-and-not-a-number
    """

    print()
    print(u'Reading config file:')
    print(config_file)





    try:
        with open(config_file, 'r') as yamlfile:

            loader = yaml.FullLoader
            loader.add_implicit_resolver(
                u'tag:yaml.org,2002:float',
                re.compile(u'''^(?:
                 [-+]?(?:[0-9][0-9_]*)\\.[0-9_]*(?:[eE][-+]?[0-9]+)?
                |[-+]?(?:[0-9][0-9_]*)(?:[eE][-+]?[0-9]+)
                |\\.[0-9_]+(?:[eE][-+][0-9]+)?
                |[-+]?[0-9][0-9_]*(?::[0-5]?[0-9])+\\.[0-9_]*
                |[-+]?\\.(?:inf|Inf|INF)
                |\\.(?:nan|NaN|NAN))$''', re.X),
                list(u'-+0123456789.'))

            params = yaml.load(yamlfile, Loader=loader)

    except FileNotFoundError:
        print(u'ERROR: read_config: Config file not found.')
        sys.exit()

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
    quickly peek into the headers only, this script will help you.
    It uses ObsPy's `read(headonly=true)` function to do so.


    Parameters:
        mother_dir  (str): Mother directory of of where your files are located.
                           If no mother_dir, then read config. ...
        pattern     (str): File name pattern. This will be used in conunction with `mother_dir` to find all files.
        sample_size (int): Number of files (not traces) you would like to check.
        level       (str): Either `normal` or `dict`...


    Returns:
        None


    Notes: 
        - Traces found in a file are displayed in their order, 
          i.e., no sorting is done.

        - If `sample_size` is > the number of files found, then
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


#####  _ _ N A M E _ _ = = " _ _ M A I N _ _ "  #####
if __name__ == "__main__":
    pass