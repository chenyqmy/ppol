#!/usr/bin/env python
# -*- coding: utf-8 -*-

#----------------------------------------------------------------------
#   Filename:  toolbox.py
""" Functions for seismological applications, using Python & ObsPy. """
#   Author:    John - Robert Scholz
#   Date:      Jan 2014 - present
#   Email:     john.robert.scholz@gmail.com
#   License:   TBD
#---------------------------------------------------------------------


#####  python modules import  #####
import os
import re
import sys
import time
import scipy
import datetime
import numpy as np

#####  matplotlib modules import  #####
import matplotlib as mpl
import matplotlib.pyplot as plt
plt.switch_backend('TKAgg')
import matplotlib.dates as mdates
import matplotlib.ticker as mticker
from matplotlib.widgets import TextBox
from matplotlib.patches import Arc, FancyArrowPatch
from mpl_toolkits.mplot3d import Axes3D, proj3d

#####  obspy modules import  #####
from obspy import read, read_inventory
from obspy.core.stream import Stream
from obspy.core.trace import Trace
from obspy.signal import rotate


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

# Mathematical
def covariance_matrix(*observables):
	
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
	except IndexError:		# can't index number of columns because they are different for the rows --> not same length of passed data
		sys.exit( "ERROR:     Lengths of arrays of observable don't match." )
	

	### meaning
	# calculate covariance matrix : Y'*Y/N (biased) OR Y'*Y/(N-1) (unbiased) 
	# centered data matrix with columns as observables (2 or 3) and rows as observations i .. N
	mean        = matrix.mean(axis=1)	# mean along rows
	matrix      = (matrix.T - mean).T 	# remove mean from rows with tiny hack
	cova_matrix = np.cov( matrix, bias=False )
	
	return cova_matrix

# P-wave polarization
def ppol_calc(comp_1, comp_2, comp_Z=[], fix_angles='EQ', Xoffset_in_samples_for_amplitude=None):

	"""
	Take data arrays and perform 2-D and 3-D principle component
	analysis (2-D and 3-D PCA).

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
               -->  3-D data  -->  BAZ unknown  -->  no 180° ambiguity (because P-wave must arrive from below (i.e. in RZ-plane INC must >0°) or because of known, expected first motion)
      R-waves  -->  3-D data  -->  BAZ unknown  -->  no 180° ambiguity (retrogradicity, however, this function does not treat surface / Rayleigh waves).

	Note: an unknown event BAZ is the same as an unknown station orientation
	      with a known event BAZ.
	"""


	### assign input arrays to numpy 
	# (do not demean here, this is important for option `EQ_like=False`, 
	# however you have to pass demeaned data that were demeand on a larger window beforehand!
	# Otherwise, amplitude polarities that option `EQ_like=False` needs may be wrong)
	comp_1 = np.array( comp_1 )
	comp_2 = np.array( comp_2 )
	if np.array( comp_Z ).any():
		comp_Z = np.array( comp_Z )


	### 2-D, horizontal plane
	covariance_matrix_2D_hori        = covariance_matrix(comp_1, comp_2)											# does demeaning internally!
	eig_val_2D_hori, eig_vec_2D_hori = np.linalg.eig(covariance_matrix_2D_hori)
	index_array_descending_eig_val   = eig_val_2D_hori.argsort()[::-1]
	eig_val_2D_hori                  = eig_val_2D_hori[index_array_descending_eig_val]								# E-values descending
	eig_vec_2D_hori                  = eig_vec_2D_hori[:,index_array_descending_eig_val]						    # E-vectors sorted acc. to E-values
	values                           = eig_val_2D_hori
	vectors                          = eig_vec_2D_hori
	eig_vec_2D_hori_1                = eig_vec_2D_hori[:,0]

	# derived
	phi_2D                           = (np.arctan2( eig_vec_2D_hori_1[1], eig_vec_2D_hori_1[0] ) * 180/np.pi )%360
	err_phi_2D                       = np.arctan( np.sqrt( eig_val_2D_hori[1]/eig_val_2D_hori[0] )) * 180/np.pi 	# ...
	SNR_hori                         = (eig_val_2D_hori[0] - eig_val_2D_hori[1]) / eig_val_2D_hori[1]				# De Meersman et al. (2006)
	Rect_H                           = 1 - eig_val_2D_hori[1]/eig_val_2D_hori[0]									# rectilinearity in horizontal plane (1 for linearised, 0 for circular polarisation). Jurkevics (1988)


	if not np.array( comp_Z ).any():
		if fix_angles=='EQ':
			pass


		elif fix_angles=='AMP':
			amp_1  = comp_1[Xoffset_in_samples_for_amplitude:][np.argmax(np.abs(comp_1[Xoffset_in_samples_for_amplitude:]))]
			amp_2  = comp_2[Xoffset_in_samples_for_amplitude:][np.argmax(np.abs(comp_2[Xoffset_in_samples_for_amplitude:]))]
			
			sign_1 = np.sign( amp_1 )
			sign_2 = np.sign( amp_2 )

			if abs(amp_1)>=abs(amp_2):
				if sign_1==1:
					if phi_2D>=90 and phi_2D<=270:
						phi_2D = (phi_2D+180)%360
				else:
					if phi_2D<=90 or phi_2D>=270:
						phi_2D = (phi_2D-180)%360
			else:
				if sign_2==1:
					phi_2D = phi_2D%180
				else:
					phi_2D = (phi_2D%180)+180


		else:
			pass

		comp_R, comp_T                   = rotate.rotate_ne_rt(comp_1, comp_2, phi_2D)
		phi_3D                           = None
		err_phi_3D                       = None
		INCapp_2D                        = None
		err_INCapp_2D                    = None
		INCapp_3D                        = None
		err_INCapp_3D                    = None
		SNR_2D_radZ                      = None
		Rect_3D                          = None
		Rect_RZ                          = None
		#ccon                             = None	



	elif np.array( comp_Z ).any():

		### 3-D
		covariance_matrix_3D             = covariance_matrix(comp_1, comp_2, comp_Z)
		eig_val_3D, eig_vec_3D           = np.linalg.eig(covariance_matrix_3D)
		index_array_descending_eig_val   = np.argsort( eig_val_3D )[::-1]
		eig_val_3D                       = eig_val_3D[index_array_descending_eig_val]								# E-values descending
		eig_vec_3D                       = eig_vec_3D[:,index_array_descending_eig_val]								# E-vectors sorted acc. to E-values
		values                           = eig_val_3D
		vectors                          = eig_vec_3D
		eig_vec_3D_1                     = eig_vec_3D[:,0]

		# derived
		phi_3D                           = (np.arctan2( eig_vec_3D_1[1], eig_vec_3D_1[0] ) * 180/np.pi) % 360
		err_phi_3D                       = np.arctan( np.sqrt( eig_val_3D[2]/(eig_val_3D[1]+eig_val_3D[0]) )) * 180/np.pi 		# ...
		Rect_3D                          = 1 - ( eig_val_3D[1]+eig_val_3D[2] )/( 2*eig_val_3D[0] )					# rectilinearity in 3-D. (1 for linearised, 0 for circular polarisation). Jurkevics (1988)
		#ccon                             = eig_val_3D[0] / ( eig_val_3D[1]+eig_val_3D[2] )


		### 3-D phi, radial & Z-comp plane
		comp_R, comp_T                   = rotate.rotate_ne_rt(comp_1, comp_2, phi_3D)
		covariance_matrix_2D_radZ        = covariance_matrix(comp_Z, comp_R)
		eig_val_2D_radZ, eig_vec_2D_radZ = np.linalg.eig(covariance_matrix_2D_radZ)
		index_array_descending_eig_val   = np.argsort( eig_val_2D_radZ )[::-1]
		eig_val_2D_radZ                  = eig_val_2D_radZ[index_array_descending_eig_val]							# E-values descending
		eig_vec_2D_radZ                  = eig_vec_2D_radZ[:,index_array_descending_eig_val]						# E-vectors sorted acc. to E-values
		eig_vec_2D_radZ_1                = eig_vec_2D_radZ[:,0]

		# derived
		INCapp_3D                        = np.arctan( eig_vec_2D_radZ_1[1] / eig_vec_2D_radZ_1[0] ) * 180/np.pi
		err_INCapp_3D                    = np.arctan( np.sqrt( eig_val_2D_radZ[1]/eig_val_2D_radZ[0] )) * 180/np.pi


		### 2-D phi, radial & Z-comp plane
		comp_R, comp_T                   = rotate.rotate_ne_rt(comp_1, comp_2, phi_2D)
		covariance_matrix_2D_radZ        = covariance_matrix(comp_Z, comp_R)
		eig_val_2D_radZ, eig_vec_2D_radZ = np.linalg.eig(covariance_matrix_2D_radZ)
		index_array_descending_eig_val   = np.argsort( eig_val_2D_radZ )[::-1]
		eig_val_2D_radZ                  = eig_val_2D_radZ[index_array_descending_eig_val]							# E-values descending
		eig_vec_2D_radZ                  = eig_vec_2D_radZ[:,index_array_descending_eig_val]						# E-vectors sorted acc. to E-values
		eig_vec_2D_radZ_1                = eig_vec_2D_radZ[:,0]

		# derived
		INCapp_2D                        = np.arctan( eig_vec_2D_radZ_1[1] / eig_vec_2D_radZ_1[0] ) * 180/np.pi
		err_INCapp_2D                    = np.arctan( np.sqrt( eig_val_2D_radZ[1]/eig_val_2D_radZ[0] )) * 180/np.pi
		SNR_2D_radZ                      = (eig_val_2D_radZ[0] - eig_val_2D_radZ[1]) / eig_val_2D_radZ[1]			# De Meersman et al. (2006)
		Rect_RZ                          = 1 - eig_val_2D_radZ[1]/eig_val_2D_radZ[0]								# rectilinearity in radial-vertical plane (1 for linearised, 0 for circular polarisation). Jurkevics (1988)


		### Determined baz is ambigious by +- 180 deg. But correct baz must deliver incidence angle>0, therefore can solve ambiguity
		if fix_angles=='EQ':
			if INCapp_2D < 0:
				phi_2D         = (phi_2D+180)%360
				comp_R, comp_T = rotate_2D(comp_R, comp_T, 180)
				INCapp_2D      = abs(INCapp_2D)
			if INCapp_3D < 0:
				phi_3D         = (phi_3D+180)%360
				INCapp_3D      = abs(INCapp_3D)


		elif fix_angles=='AMP':
			amp_Z  = comp_Z[Xoffset_in_samples_for_amplitude:][np.argmax(np.abs(comp_Z[Xoffset_in_samples_for_amplitude:]))]
			amp_1  = comp_1[Xoffset_in_samples_for_amplitude:][np.argmax(np.abs(comp_1[Xoffset_in_samples_for_amplitude:]))]
			amp_2  = comp_2[Xoffset_in_samples_for_amplitude:][np.argmax(np.abs(comp_2[Xoffset_in_samples_for_amplitude:]))]
			
			sign_Z = np.sign( amp_Z )
			sign_1 = np.sign( amp_1 )
			sign_2 = np.sign( amp_2 )

			if abs(amp_1)>=abs(amp_2):
				if sign_1==1:
					if phi_2D>=90 and phi_2D<=270:
						phi_2D = (phi_2D+180)%360
				else:
					if phi_2D<=90 or phi_2D>=270:
						phi_2D = (phi_2D-180)%360
			else:
				if sign_2==1:
					phi_2D = phi_2D%180
				else:
					phi_2D = (phi_2D%180)+180

			if abs(amp_1)>=abs(amp_2):
				if sign_1==1:
					if phi_3D>=90 and phi_3D<=270:
						phi_3D = (phi_3D+180)%360
				else:
					if phi_3D<=90 or phi_3D>=270:
						phi_3D = (phi_3D-180)%360
			else:
				if sign_2==1:
					phi_3D = phi_3D%180
				else:
					phi_3D = (phi_3D%180)+180

			INCapp_2D = (abs(INCapp_2D)*sign_Z)%180 # incidence angle 0..180°
			INCapp_3D = (abs(INCapp_3D)*sign_Z)%180 # incidence angle 0..180°
		

		else:
			pass
	
	return phi_2D, phi_3D, err_phi_2D, err_phi_3D, INCapp_2D, err_INCapp_2D, INCapp_3D, err_INCapp_3D, SNR_hori, SNR_2D_radZ, Rect_3D, Rect_H, Rect_RZ, comp_R, comp_T, vectors, values
def ppol_make(dir_EQ_data='/Users/jscholz/Drive/JOHNS_WORK/programming/python/obspyDMT/ppol_test/*.a/raw', pattern='*.BH?', zerophase=True, relative_arrival_time=80, freqmin=0.07, freqmax=0.10, preset=15, offset=25):

	"""
	NOT FINISHED, WAS'NT REALLY WORKING YET !!!
	___________________________________________


	...
	"""

	now            = time.time()



	event_file     = '/Users/jscholz/Drive/JOHNS_WORK/programming/python/obspyDMT/ppol_test/catalog.ml' #get_files(dir_EQ_data, pattern='*.ml')[0]
	inventory_file = '/Users/jscholz/Drive/JOHNS_WORK/programming/python/obspyDMT/ppol_test/RER_inventory.xml' #get_files(dir_EQ_data, pattern='*.xml')[0]
	outfile        = '/Users/jscholz/Drive/JOHNS_WORK/programming/python/obspyDMT/ppol_test/ppol_test.txt' #os.path.join( dir_EQ_data, 'ppol_results.txt' )
	#'*%s.%s.%s.???_????-eq%s*
	### VARIABLES
	networks, stations, locations, earthquakes, output_results = [], [], [], [], []
	files          = get_files(dir_EQ_data, pattern=pattern)


	### read Event file
	try:
		events_QML = read_events(event_file)
		print(u'\nRead EARTHQUAKES from catalog:\n%s' % event_file)
	except Exception as err:
		message    = u"ERROR:      Seems likes there is no (proper) event file given:\n" \
				     u'            %s' % err
		sys.exit( message )


	### read Station file
	try:
		inventory  = read_inventory(inventory_file)
		print(u'\nRead STATIONS from file:\n%s\n' % inventory_file)
	except Exception as err:
		message    = u"ERROR:       Seems likes there is no (proper) station file given:\n" \
				     u'             %s' % err
		sys.exit( message )


	### 
	for network in inventory:
		for station in network:
			
			#if station.code != 'KNR10':
			#	continue

			sta_lon             = '%-15.4f' % station.longitude
			sta_lat             = '%-15.4f' % station.latitude
			sta_ele             = '%-15.0f' % station.elevation
			print(u'- - - - - - - - - - - - - - - - - - - - - - -')

			for i in range(len(events_QML)):

				EQ_num      = '%03d' % (i+1)
				EQ_time_obj =              events_QML.events[i].origins[0].time                            or events_QML.events[i].preferred_origin().time
				EQ_time     = '%-15s'   % (events_QML.events[i].origins[0].time.strftime('%Y-%m-%dT%H:%M') or events_QML.events[i].preferred_origin().time.strftime('%Y-%m-%dT%H:%M'))
				EQ_lon      = '%-15.4f' % (events_QML.events[i].origins[0].longitude                       or events_QML.events[i].preferred_origin().longitude)
				EQ_lat      = '%-15.4f' % (events_QML.events[i].origins[0].latitude                        or events_QML.events[i].preferred_origin().latitude)
				EQ_dep      = '%-15.1f' % (events_QML.events[i].origins[0].depth/1000.                     or events_QML.events[i].preferred_origin().depth/1000.)				# in Km
				EQ_mag      = '%-15.1f' % (events_QML.events[i].preferred_magnitude().mag                  or events_QML.events[i].magnitudes[0].mag)

				# need three channels
				channels    = [file for file in files if EQ_time_obj.strftime('%Y%m%d_%H%M%S') in file]
				if not channels or len(channels) < 3:
					continue

				# assign channels to stream object
				stream      = Stream()
				for channel in channels:
					stream1 = read(channel)
					stream += stream1

				# test if all traces start at very same time, this is important due to relative_arrival_time, as otherwise preset/offset window will be extracted not for same times ...
				starttimes  = [trace.stats.starttime for trace in stream]
				if not all(starttime == starttimes[0] for starttime in starttimes):
					print(u'WARNING:     Starttimes of passed traces are not identic, meaning trimming could lead to flaws. Skip station: %s.%s  EQ: %s' % (network.code,station.code,EQ_num))
					continue

				# detrend, demean, taper, filter, trim
				stream.detrend('demean')
				stream.detrend('linear')
				stream.taper(type='hann', max_percentage=0.05, side='both')
				stream.filter('bandpass', freqmin=freqmin, freqmax=freqmax, corners=2, zerophase=zerophase)
				stream.trim(starttime=stream[0].stats.starttime+relative_arrival_time-preset, endtime=stream[0].stats.starttime+relative_arrival_time+offset, nearest_sample=True)

				try:
					comp_1         = [trace for trace in stream if re.search(r'\w{1}[HL][R1NX]',trace.stats.channel.upper())][0]
					comp_2         = [trace for trace in stream if re.search(r'\w{1}[HL][T2EY]',trace.stats.channel.upper())][0]
					comp_z         = [trace for trace in stream if re.search(r'\w{1}[HL][Z]',  trace.stats.channel.upper())][0]
				except IndexError:
					continue


				theta_2D, theta_3D, err_theta_2D, err_theta_3D, INCapp, err_INCapp, SNR_hori, SNR_2D_radZ, Cp_3D, CpH, CpZ, ccon = ppol_calc(comp_1.data, comp_2.data, comp_z.data)
				#if SNR_hori < 15 or CpH < 0.9 or CpZ < 0.9 or err_INCapp > 15 or err_theta_2D > 15:
				#	print(u'Ppol done but conditions not fulfilled. Skip station: %s.%ss  EQ: %s' % (network.code,station.code,EQ_num))
				#	continue

				baz_expected   = '%-15.1f' % (gps2dist_azimuth(float(sta_lat), float(sta_lon), float(EQ_lat), float(EQ_lon), a=6378137.0, f=0.0033528106647474805)[1])
				orientation_2D = '%-15.1f' % ((float(baz_expected) - theta_2D + 360) % 360)
				orientation_3D = '%-15.1f' % ((float(baz_expected) - theta_3D + 360) % 360)

				theta_2D       = '%-15.1f' % theta_2D
				theta_3D       = '%-15.1f' % theta_3D
				err_theta_2D   = '%-15.1f' % err_theta_2D
				err_theta_3D   = '%-15.1f' % err_theta_3D
				INCapp         = '%-15.1f' % INCapp
				err_INCapp     = '%-15.1f' % err_INCapp
				SNR_hori       = '%-15.1f' % SNR_hori
				SNR_2D_radZ    = '%-15.1f' % SNR_2D_radZ
				Cp_3D          = '%-15.2f' % Cp_3D
				CpH            = '%-15.2f' % CpH
				CpZ            = '%-15.2f' % CpZ
				ccon           = '%-15.2f' % ccon
				result_ppol    = [theta_2D, theta_3D, err_theta_2D, err_theta_3D, INCapp, err_INCapp, SNR_hori, SNR_2D_radZ, Cp_3D, CpH, CpZ, ccon]

				output_results.append( [station.code, sta_lon, sta_lat, sta_ele, EQ_num, EQ_time, EQ_lon, EQ_lat, EQ_dep, EQ_mag, orientation_2D, orientation_3D, baz_expected] + result_ppol )
				print(u'Ppol for station: %s.%s  EQ: %s' % (network.code, station.code, EQ_num))



	### OUTPUT FILE
	fmt                 = b'%-19s'
	header              = ('%-18s'+'%-20s'*24) % ('Station', 'Station_lon', 'Station_lat', 'Station_ele(m)', 'EQ_num', 'EQ_time', 'EQ_lon', 'EQ_lat', 'EQ_dep(km)', 'EQ_mag', 'Orient_cw_N_2D', 'Orient_cw_N_3D', 'Baz_expec', 'Baz_2D_meas', 'Baz_3D_meas', 'Baz_2D_meas_err', 'Baz_3D_meas_err', 'INCapp', 'err_INCapp', 'SNR_hori', 'SNR_2D_radZ', 'Cp_3D', 'CpH', 'CpZ', 'ccon')
	try:
		footer          = '\n%s'.join(stream[0].stats.processing)
	except AttributeError:
		footer          = 'No stream processing comments.'
	np.savetxt(outfile, output_results, fmt=fmt, header=header, footer=footer)



	### OUTPUT SHELL	
	print(u'')
	print(u'Timestamp: %s' % datetime.datetime.fromtimestamp(time.time()).strftime('%Y-%m-%d, %H:%M:%S'))
	print(u'Done in:   %s (h:m:s). Check:' % sec2hms( float( time.time()-now )) )
	print(u'%s' % outfile)

# Illustrational
class Arrow3D(FancyArrowPatch):
    def __init__(self, xs, ys, zs, *args, **kwargs):
        FancyArrowPatch.__init__(self, (0,0), (0,0), *args, **kwargs)
        self._verts3d = xs, ys, zs

    def draw(self, renderer):
        xs3d, ys3d, zs3d = self._verts3d
        xs, ys, zs = proj3d.proj_transform(xs3d, ys3d, zs3d, renderer.M)
        self.set_positions((xs[0],ys[0]),(xs[1],ys[1]))
        FancyArrowPatch.draw(self, renderer)
def quick_plot(*y, x=[], data_labels=[], lw=1.5, win_title='', title='', xlabel='x-axis', ylabel='y-axis', x_invert=False, y_invert=False, xlim=(), ylim=(), verts=(), outfile=None, show=True):

	"""
	This function allows for some convenient, quick 2-D plotting.
	
	It requires loaded classes `Trace`, `Stream`, `Stream2`,
	`UTCDateTime`, and `datetime.datetime`.
	
	Otherwise, it should be very user friendly. Times will
	be displayed as '%d/%m %H:%M:%S', which is harcoded.


	PARAMETERS:
	-----------

	`y` : - y-data to be plotted, as many as you like
	      - if your data are `Trace` object(s), it is plotted
	        with date strings (if no `x` is given).
	      - if your data are a `Stream` or `Stream2` object, it is plotted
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
	`outfile`  : - (absolut) path where plot shall be saved. Use endings like '.pdf' or '.png'
	`show`     : - if True (default), plot will be shown, otherwise not until the next show=True command ;)
	             - if False, figure instance of matplotlib will be returned so it can be further used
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
	fig = plt.figure(figsize=(16,10), num=title)
	fig.canvas.set_window_title(win_title)
	ax = fig.add_subplot(111)
	ax.set_title(title, fontsize=13)
	ax.set_xlabel(xlabel, fontsize=12)
	ax.set_ylabel(ylabel, fontsize=12)
	ax.grid(ls='-.', lw=0.5)
	if y_invert:
		ax.invert_yaxis()
	if x_invert:
		ax.invert_xaxis()


	### Labels
	if len(data_labels)!=len(y):	# not same amount of entries (also true if none given)
		
		if all(isinstance(ele, Trace) for ele in y):
			labels = [trace.id for trace in y]

		else:
			labels = ['Data %s' % (i+1) for i in range(len(y))]

	else:
		labels = data_labels


	### Data plotting
	for j, data in enumerate(y):

		if isinstance(data, Trace):
			if list(x):
				if all(isinstance(ele, (UTCDateTime, datetime.datetime, str)) for ele in x):
					x     = [UTCDateTime(e).datetime for e in x] 	# convert all to datetime.datetime objects
					x     = mdates.date2num(x)						# convert all to matplotlib times (wouldn't need to, but for later it is need as ax.get_xlim() retrieves matplotlib times!)
					ax.plot(x, data.data, '-', lw=lw, label=labels[j])
					myFmt = mdates.DateFormatter()
					ax.xaxis.set_major_formatter(myFmt)				# because we want dates in customised way, not matplotlib times
				else:	# normal array, relative times, matlab times, or POSIX timestamps
					ax.plot(x, data, lw=lw, label=labels[j])		
			else:
				myFmt = mdates.DateFormatter('%d/%m %H:%M:%S')
				xdata = data.times(type="matplotlib")
				ax.plot(xdata, data.data, '-', lw=lw, label=labels[j])
				ax.xaxis.set_major_formatter(myFmt)

		elif isinstance(data, (Stream, Stream2)):
			print(u'Using plot function of %s object and then return.' % type(data))
			print(u'No further variables passed.')
			data.plot()		# use Stream or Stream2, respectively, object's plot function
			return

		else:
			if list(x):
				if all(isinstance(ele, (UTCDateTime, datetime.datetime, str)) for ele in x):
					xdata = [UTCDateTime(e).datetime for e in x] 	# convert all to datetime.datetime objects
					xdata = mdates.date2num(xdata)						# convert all to matplotlib times (wouldn't need to, but for later it is need as ax.get_xlim() retrieves matplotlib times!)
					myFmt = mdates.DateFormatter('%d/%m %H:%M:%S')
					ax.plot(xdata, data, '-', lw=lw, label=labels[j])
					ax.xaxis.set_major_formatter(myFmt)				# because we want dates in customised way, not matplotlib times
				else:	# normal array, relative times, matlab times, or POSIX timestamps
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
	else:			# make sure ylim is according to newly set xlim
		y_mins = []
		y_maxs = []
		for line in ax.lines:
			x = line.get_xdata()
			y = line.get_ydata()
			i = np.where( (x >= xlim[0]) & (x <= xlim[1]) )[0]		 # all indexes of y_data according to xlim
			line_min = y[i].min()									 # get minimum y within all data according to xlim
			line_max = y[i].max()									 # get maximum y within all data according to xlim
			y_mins.append(line_min)
			y_maxs.append(line_max)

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
			if not all(isinstance(ele, (np.ndarray, tuple, list)) for ele in verts): 	#empty list `()` or `[]` is True ..
				raise TypeError
		except TypeError:	# UTCDateTime object is not iterable (case when verts= list of UTCDateTimes only)
			verts = [verts]																# make list of lists so fo-loops work

		for k, vert in enumerate(verts):
			colour_index = k % len(colours)
			for vline in vert:
					
				if isinstance(vline, (UTCDateTime, datetime.datetime, str)):
					vline = UTCDateTime( vline )
					vline = mdates.date2num(vline.datetime)
					
				elif isinstance(vline, (complex)):
					vline = vline.real
					vline = xlim[0] + (xlim[1]-xlim[0])*vline 	# relative to beginning in %

				else:
					pass

				if vline>=xlim[0] and vline<=xlim[1]:
					ax.plot( [vline, vline], ylim, lw=1, color=colours[colour_index])


	### Saving & showing ..
	ax.legend()
	plt.tight_layout()

	if outfile:
		plt.savefig(outfile, bbox_inches='tight', dpi=300)

	if show:		
		plt.show()
	else:
		return fig
def plot_polarization(self, title='', return_results=False, show=True):
	
		"""
		Plot polarization of data.	
		"""

		### get data ready
		stream_N = self.select(component='N') or self.select(component='Q') or self.select(component='U') or self.select(component='1') or self.select(component='T')
		stream_E = self.select(component='E') or self.select(component='T') or self.select(component='V') or self.select(component='2') or self.select(component='R')
		stream_Z = self.select(component='Z') or self.select(component='L') or self.select(component='W') or self.select(component='3')

		if not (stream_N and stream_E):
			print('')
			print('Return. No idea how to perform polarization on components: %s' % ', '.join([i.stats.channel for i in self]) )
			return

		# demeaning should be done
		trace_N  = stream_N[0].detrend('demean')
		trace_E  = stream_E[0].detrend('demean')
		if stream_Z:
			trace_Z = stream_Z[0].detrend('demean')
		else:
			trace_Z      = Trace()
			trace_Z.data = np.array([])

		# making sure for small numbers everything works out (precisely: arrow head of angle indicators)
		if max( [max(abs(trace_Z.data)), max(abs(trace_N.data)), max(abs(trace_E.data))] ) <= 1e-5:
			factor        = 1e9
			factor_str    = '%.0g' % (factor**-1)
			try:
				trace_Z.data *= factor
			except:
				pass
			trace_N.data *= factor
			trace_E.data *= factor

		else:
			factor        = 1
			factor_str    = ''

	
		### take care of labels
		label_R = '<--  %s  -->' % (trace_E.stats.channel[:-1] + 'R')
		label_N = '<--  %s  -->' % trace_N.stats.channel
		label_E = '<--  %s  -->' % trace_E.stats.channel


		### P-Pol 
		phi_2D, phi_3D, err_phi_2D, err_phi_3D, INCapp_2D, err_INCapp_2D, INCapp_3D, err_INCapp_3D, SNR_hori, SNR_2D_radZ, Rect_3D, Rect_H, Rect_RZ, comp_R, comp_T, eigvecs, eigvals = ppol_calc(trace_N.data, trace_E.data, trace_Z.data)


		### Printing to shell
		if trace_Z:
			print()
			print('P-POL CALCULATIONS (%s):' % title)
			print('   %11s : %-5.1f ± %3.1f' % ('baz 2D', phi_2D, err_phi_2D))
			print('   %11s : %-5.1f ± %3.1f' % ('baz 3D', phi_3D, err_phi_3D))
			print('   %11s : %-5.1f ± %3.1f' % ('incl. 2D', INCapp_2D, err_INCapp_2D))
			print('   %11s : %-5.1f ± %3.1f' % ('incl. 3D', INCapp_3D, err_INCapp_3D))
			print('   %11s : %-10.1f' % ('SNR hori', SNR_hori))
			print('   %11s : %-10.1f' % ('SNR radZ', SNR_2D_radZ))
			print('   %11s : %-10.2f' % ('Rect_hori', Rect_H))
			print('   %11s : %-10.2f' % ('Rect_radZ', Rect_RZ))
			print('   %11s : %-10.2f' % ('Rect_3D', Rect_3D))
	
			label_Z = '<--  %s  -->' % trace_Z.stats.channel
			ncols = 3
		else:
			print()
			print('P-POL CALCULATIONS (%s):' % title)
			print('   %11s : %-6.1f ± %3.1f' % ('baz 2D', phi_2D, err_phi_2D))
			print('   %11s : %-10.1f' % ('SNR hori', SNR_hori))
			print('   %11s : %-10.2f' % ('Rect_hori', Rect_H))
	
			ncols = 1


		### Return, if wished
		if return_results:
			return phi_2D, phi_3D, err_phi_2D, err_phi_3D, INCapp_2D, err_INCapp_2D, INCapp_3D, err_INCapp_3D, SNR_hori, SNR_2D_radZ, Rect_3D, Rect_H, Rect_RZ, comp_R, comp_T, eigvecs, eigvals


		### plot results
		if title in plt.get_figlabels():
			fig = plt.figure(title)
			fig.clf()
		fig     = plt.figure(figsize=plt.figaspect(1./ncols), num=title)
		colours = [[0, 0, 1-0.6*i/len(trace_E.data)] for i in range(len(trace_E.data))]
	
		maxi = max( list(np.abs(trace_N.data))+list(np.abs(trace_E.data)) ) * 1.05
		arr  = maxi/17
	
		ax   = fig.add_subplot(131)
		ax.grid(ls='-.', lw=0.5)
		ax.set(xlabel=label_E, ylabel=label_N)
		ax.set_ylim([-maxi, maxi])
		ax.set_xlim([-maxi, maxi])
		
		ax.spines['right'].set_color('none')
		ax.spines['top'].set_color('none')
		ax.spines['left'].set_color('none')
		ax.spines['bottom'].set_color('none')	
		
		xx      = np.linspace(-maxi, maxi, 100)
		yy      = 1/np.tan(phi_2D*np.pi/180) * xx
	
		# black lines
		ax.plot([-maxi, maxi], [0, 0], 'k', lw=1)
		ax.plot( [0, 0], [-maxi, maxi], 'k', lw=1)
		
		# data
		ax.scatter(trace_E.data, trace_N.data, s=7, c=colours)
		
		# arc for angle
		ax.plot( xx, yy, 'indianred', lw=1.5)
		ax.add_patch( Arc([0,0], maxi,  maxi, 90, -phi_2D, 0, color='indianred', lw=1.5, zorder=10 ))
		
		# arrows at end of arcs
		x  = maxi/2*np.sin( (phi_2D-7)*np.pi/180 )
		y  = maxi/2*np.cos( (phi_2D-7)*np.pi/180 )
		x2 = maxi/2*np.sin( (phi_2D+2)*np.pi/180 )
		y2 = maxi/2*np.cos( (phi_2D+2)*np.pi/180 )
		a  = FancyArrowPatch([x,y], [x2,y2], mutation_scale=20, lw=1.5, arrowstyle="-|>", color="indianred", zorder=15)
		ax.add_artist(a)		

		# others
		ax.set_aspect('equal', adjustable='box')
		ax.text(1, 0, title+' (%s points)' % len(trace_E.data), ha='right', color='red', transform=ax.transAxes, fontsize=6, bbox=dict(boxstyle='round,pad=0', fc='white', ec="white", lw=0))
		ax.text(0, 1, factor_str, ha='center', color='black', transform=ax.transAxes, fontsize=7, bbox=dict(boxstyle='round,pad=0', fc='white', ec="white", lw=0))
		
		# legend
		scatter_proxy = mpl.lines.Line2D([0],[0], c="indianred", marker='<')
		ax.legend([scatter_proxy], ['BAZ_2D=(%.1f\u00B1%.1f)\u00b0' % (phi_2D, err_phi_2D)], numpoints=1, loc='upper right', prop={'size': 8})
	
		
		if trace_Z:
			maxi2 = max( list(np.abs(comp_R))+list(np.abs(trace_Z.data)) ) * 1.05
			arr2  = maxi2/17
	
			ax = fig.add_subplot(132)
			ax.grid(ls='-.', lw=0.5)
			ax.set(xlabel=label_R, ylabel=label_Z)
			ax.set_ylim([-maxi2, maxi2])
			ax.set_xlim([-maxi2, maxi2])
		
			ax.spines['right'].set_color('none')
			ax.spines['top'].set_color('none')
			ax.spines['left'].set_color('none')
			ax.spines['bottom'].set_color('none')	
		
			xx2 = np.linspace(-maxi2/1.05*0.9, maxi2/1.05*0.9, 100)
			yy2 = 1/np.tan( INCapp_2D*np.pi/180) * xx2
		
			ax.plot([-maxi2, maxi2], [0, 0], 'k', lw=1)
			ax.plot( [0, 0], [-maxi2, maxi2], 'k', lw=1)
			ax.scatter(comp_R, trace_Z.data, s=5, c=colours)
			ax.plot( xx2, yy2, 'indianred', lw=1.5)
			ax.add_patch( Arc([0,0], maxi2,  maxi2, 90, -INCapp_2D, 0, color='indianred', lw=1.5, zorder=10 ))

			# arrows
			x  = maxi2/2*np.sin( (INCapp_2D-7)*np.pi/180 )
			y  = maxi2/2*np.cos( (INCapp_2D-7)*np.pi/180 )
			x2 = maxi2/2*np.sin( (INCapp_2D+2)*np.pi/180 )
			y2 = maxi2/2*np.cos( (INCapp_2D+2)*np.pi/180 )
			a  = FancyArrowPatch([x,y], [x2,y2], mutation_scale=20, lw=1.5, arrowstyle="-|>", color="indianred", zorder=15)
			ax.add_artist(a)

			# others
			ax.set_aspect('equal', adjustable='box')
			ax.text(1, 0, title+' (%s points)' % len(trace_E.data), horizontalalignment='right', color='red', transform=ax.transAxes, fontsize=6, bbox=dict(boxstyle='round,pad=0', fc='white', ec="white", lw=0))
			ax.text(0, 1, factor_str, ha='center', color='black', transform=ax.transAxes, fontsize=7, bbox=dict(boxstyle='round,pad=0', fc='white', ec="white", lw=0))
			
			#legend
			scatter_proxy = mpl.lines.Line2D([0],[0], c="indianred", marker='<')
			ax.legend([scatter_proxy], ['INCL_2D=(%.1f\u00B1%.1f)\u00b0' % (INCapp_2D, err_INCapp_2D)], loc='upper right', prop={'size': 8})
	

			## 3-D plot
			mean_E   = np.average(trace_E.data)
			mean_N   = np.average(trace_N.data)
			mean_Z   = np.average(trace_Z.data)
			maxi3    = max( list(np.abs(trace_E.data))+list(np.abs(trace_N.data))+list(np.abs(trace_Z.data)) ) * 1.05
			max_dist = np.sqrt(3*(maxi3*2)**2)

			ax = fig.add_subplot(133, projection='3d')
			ax.set_xlabel(trace_E.stats.channel[-1], labelpad=5, fontsize=11)
			ax.set_ylabel(trace_N.stats.channel[-1], labelpad=5, fontsize=11)
			ax.set_zlabel(trace_Z.stats.channel[-1], labelpad=5, fontsize=11)
			ax.scatter(trace_E.data, trace_N.data, trace_Z.data, c=colours, s=5, depthshade=False, zorder=-1)
			ax.scatter([mean_E], [mean_N], [mean_Z], s=20, c='white', edgecolors='k', depthshade=False, zorder=50)
			ax.set_xlim( [-maxi3,maxi3] )
			ax.set_ylim( [-maxi3,maxi3] )
			ax.set_zlim( [-maxi3,maxi3] )

			# eigenvectors
			eigvecs  = [ unit_vector(eigvecs[:,0]), unit_vector(eigvecs[:,1]), unit_vector(eigvecs[:,2]) ]
			for l, eigvec in enumerate( eigvecs ):
				length = (0.7-l*0.15) * max_dist/2
				a = Arrow3D(np.array( [mean_E,eigvec[1]] )*length,
							np.array( [mean_N,eigvec[0]] )*length,
					        np.array( [mean_Z,eigvec[2]] )*length,
							mutation_scale=20, lw=1.5, arrowstyle="-|>", color="indianred", zorder=20)
				ax.add_artist(a)

			# legend
			scatter_proxy = mpl.lines.Line2D([0],[0], c="indianred", marker='<')
			ax.legend([scatter_proxy], ['eigen vectors'], loc='upper right', prop={'size': 8})

		if show:
			plt.tight_layout()
			plt.show()


################  _ _ N A M E _ _ = = " _ _ M A I N _ _ "  ################
if __name__ == "__main__":
	argues = sys.argv
	eval(argues[1])
	#print('Define Testing')