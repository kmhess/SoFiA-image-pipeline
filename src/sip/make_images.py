import os
import subprocess

from astropy.nddata import Cutout2D
from astropy import constants as const
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy import units as u
from astropy.wcs import WCS
from matplotlib import colors
from matplotlib.patches import Ellipse
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
import numpy as np
from urllib.error import HTTPError

from sip.modules.functions import get_info, get_wcs_info
from sip.modules.functions import chan2freq, chan2vel, sbr2nhi
from sip.modules.functions import create_pv
from sip.modules.functions import plot_labels
from sip.modules.functions import make_header
from sip.modules.get_ancillary import *
from sip.modules.get_hst_cosmos import get_hst_cosmos
from sip.modules.logger import Logger

logger = Logger.get_logger()


###################################################################


# Overlay radio spectral line contours on user image
def make_overlay_usr(source, src_basename, cube_params, patch, opt, base_contour, swapx, perc, spec_line=None,
                     suffix='png', id_label='', Jykms=False, overwrite=False):
    """Overlay radio spectral line contours on top of a user provided image

    :param source: source object
    :type source: Astropy data object?
    :param src_basename: basename for the source for data files
    :type src_basename: str
    :param cube_params: parameters of the data cube
    :type cube_params: dict
    :param patch: observing patch parameters
    :type patch: dict
    :param opt: optical data
    :type opt: dict
    :param base_contour: base contour
    :type base_contour: float
    :param swapx: invert the x-axis if cdelt is negative
    :type swapx: bool
    :param perc: percentage range of data for plotting user image
    :type perc: list, float
    :param spec_line: spectral line properties
    :type spec_line: dict
    :param suffix: file type, defaults to 'png'
    :type suffix: str, optional
    :param id_label: title addition with source id number
    :type id_label: str, optional
    :param Jykms: unit flag for moment 0 map
    :type Jykms: bool
    :param overwrite: Flag to overwrite existing file
    :type overwrite: bool
    :return:
    """
    outfile = src_basename.replace('cubelets', 'figures') + '_mom0_{}.{}'.format('usr', suffix)

    if os.path.isfile(outfile) and overwrite == True:
        logger.warning('\tRemoving existing file: {}'.format(outfile))
        subprocess.run(['rm', '-rf', outfile])

    if not os.path.isfile(outfile):
        try:
            logger.info("\tMaking {} contour overlay on {} image.".format(spec_line['name'], 'usr'))
            hdulist_hi = fits.open(src_basename + '_mom0.fits')
        except FileNotFoundError:
            logger.error("\tNo mom0 fits file. Perhaps you ran SoFiA without generating moments?")
            return

        if Jykms == True:
            hdulist_hi[0].data = hdulist_hi[0].data / source['freq'] * const.c.to(u.km/u.s).value
            base_contour = base_contour / source['freq'] * const.c.to(u.km/u.s).value

        nhi, nhi_label, nhi_labels = sbr2nhi(base_contour, hdulist_hi[0].header['bunit'], cube_params['bmaj'].value,
                                             cube_params['bmin'].value, source, spec_line=spec_line, Jykms=Jykms)

        try:
            hiwcs, cubew = get_wcs_info(src_basename + '_cube.fits')
        except FileNotFoundError:
            try:
                hiwcs, cubew = get_wcs_info(src_basename + '_mom0.fits')
            except FileNotFoundError:
                logger.error("\tNo cubelet or mom0 to match source {}.\n".format(source['id']))
                exit()

        fig = plt.figure(figsize=(8, 8))
        ax1 = fig.add_subplot(111, projection=opt.wcs)
        plot_labels(source, ax1, cube_params['default_beam'], id_label=id_label)
        ax1.imshow(opt.data, origin='lower', cmap='viridis', vmin=np.percentile(opt.data[~np.isnan(opt.data)], perc[0]),
                   vmax=np.percentile(opt.data[~np.isnan(opt.data)], perc[1]))
        # Plot positive contours
        if np.nanmax(hdulist_hi[0].data) > base_contour and np.isfinite(base_contour):
            ax1.contour(hdulist_hi[0].data, cmap='Oranges', linewidths=1, levels=base_contour * 2 ** np.arange(10),
                    transform=ax1.get_transform(cubew))
        # Plot negative contours
        if np.nanmin(hdulist_hi[0].data) < -base_contour and np.isfinite(base_contour):
            levels_neg = -base_contour * 2 ** np.arange(10, -1, -1)
            levels_neg = levels_neg[levels_neg > np.nanmin(hdulist_hi[0].data)]
            ax1.contour(hdulist_hi[0].data, cmap='YlOrBr_r', linewidths=1.2, linestyles='dashed', levels=levels_neg, 
                        transform=ax1.get_transform(cubew))
        ax1.text(0.5, 0.05, nhi_labels, ha='center', va='center', transform=ax1.transAxes,
                 color='white', fontsize=22)
        ax1.add_patch(Ellipse((0.92, 0.9), height=patch['height'], width=patch['width'], angle=cube_params['bpa'],
                              transform=ax1.transAxes, edgecolor='white', linewidth=1))
        if swapx:
            ax1.set_xlim(ax1.get_xlim()[::-1])
        # Force any resizing of axes to go back to the original extent (ax.get_x/ylim() return larger values when stick edges break)
        ax1.set_xlim(ax1.images[0].get_extent()[:2])
        ax1.set_ylim(ax1.images[0].get_extent()[2:])

        fig.savefig(outfile, bbox_inches='tight')
        hdulist_hi.close()
        plt.close()

    else:
        logger.warning('\t{} already exists. Will not overwrite.'.format(outfile))

    return


# Overlay contours on another image
def make_overlay(source, src_basename, cube_params, patch, opt, base_contour, spec_line=None, suffix='png',
                 survey='DSS2 Blue', id_label='', Jykms=False, overwrite=False):
    """Overlay contours on top of an optical image

    :param source: source object
    :type source: Astropy data object?
    :param src_basename: basename for the source for data files
    :type src_basename: str
    :param cube_params: parameters of the data cube
    :type cube_params: dict
    :param patch: observing patch parameters
    :type patch: dict
    :param opt: optical data
    :type opt: dict
    :param base_contour: base contour
    :type base_contour: float
    :param spec_line: spectral line properties
    :type spec_line: dict
    :param suffix: file type, defaults to 'png'
    :type suffix: str, optional
    :param survey: survey from which to use data, defaults to 'DSS2 Blue'
    :type survey: str, optional
    :param id_label: title addition with source id number
    :type id_label: str, optional
    :param Jykms: unit flag for moment 0 map
    :type Jykms: bool
    :param overwrite: Flag to overwrite existing file
    :type overwrite: bool
    :return
    """
    survey_nospace = survey.replace(" ", "").lower()
    outfile = src_basename.replace('cubelets', 'figures') + '_mom0_{}.{}'.format(survey_nospace, suffix)

    if os.path.isfile(outfile) and overwrite == True:
        logger.warning('\tRemoving existing file: {}'.format(outfile))
        subprocess.run(['rm', '-rf', outfile])

    if not os.path.isfile(outfile):
        try:
            logger.info("\tMaking {} contour overlay on {} image.".format(spec_line['name'], survey))
            hdulist_hi = fits.open(src_basename + '_mom0.fits')
        except FileNotFoundError:
            logger.error("\tNo mom0 fits file. Perhaps you ran SoFiA without generating moments?")
            return

        if Jykms == True:
            hdulist_hi[0].data = hdulist_hi[0].data / source['freq'] * const.c.to(u.km/u.s).value
            base_contour = base_contour / source['freq'] * const.c.to(u.km/u.s).value

        nhi, nhi_label, nhi_labels = sbr2nhi(base_contour, hdulist_hi[0].header['bunit'], cube_params['bmaj'].value,
                                             cube_params['bmin'].value, source, spec_line=spec_line, Jykms=Jykms)
        try:
            hiwcs, cubew = get_wcs_info(src_basename + '_cube.fits')
        except FileNotFoundError:
            try:
                hiwcs, cubew = get_wcs_info(src_basename + '_mom0.fits')
            except FileNotFoundError:
                logger.error("\tNo cubelet or mom0 to match source {}.\n".format(source['id']))
                exit()

        owcs = WCS(opt[0].header)

        fig = plt.figure(figsize=(8, 8))
        ax1 = fig.add_subplot(111, projection=owcs)
        if survey == 'hst':
            plot_labels(source, ax1, cube_params['default_beam'], x_color='w', id_label=id_label)
            ax1.imshow(opt[0].data, origin='lower', cmap='Greys',
                       norm=PowerNorm(gamma=0.4, vmin=np.percentile(opt[0].data, 20),
                                      vmax=np.percentile(opt[0].data, 99.5)))
            # Plot positive contours
            ax1.contour(hdulist_hi[0].data, cmap='Blues_r', linewidths=1, levels=base_contour * 2 ** np.arange(10),
                    transform=ax1.get_transform(cubew))
            ax1.text(0.5, 0.05, nhi_labels, ha='center', va='center', transform=ax1.transAxes, color='black', fontsize=22)
        else:
            plot_labels(source, ax1, cube_params['default_beam'], id_label=id_label)
            ax1.imshow(opt[0].data, cmap='viridis', vmin=np.percentile(opt[0].data, 10),
                       vmax=np.percentile(opt[0].data, 99.8), origin='lower')
            # Plot positive contours
            if np.nanmax(hdulist_hi[0].data) > base_contour and np.isfinite(base_contour):
                ax1.contour(hdulist_hi[0].data, cmap='Oranges', linewidths=1, levels=base_contour * 2 ** np.arange(10),
                        transform=ax1.get_transform(cubew))
            # Plot negative contours
            if np.nanmin(hdulist_hi[0].data) < -base_contour and np.isfinite(base_contour):
                levels_neg = -base_contour * 2 ** np.arange(10, -1, -1)
                levels_neg = levels_neg[levels_neg > np.nanmin(hdulist_hi[0].data)]
                ax1.contour(hdulist_hi[0].data, cmap='BuPu_r', linewidths=1.2, linestyles='dashed', levels=levels_neg, 
                            transform=ax1.get_transform(cubew))
            ax1.text(0.5, 0.05, nhi_labels, ha='center', va='center', transform=ax1.transAxes, color='white', fontsize=22)
                
        ax1.add_patch(Ellipse((0.92, 0.9), height=patch['height'], width=patch['width'], angle=cube_params['bpa'],
                              transform=ax1.transAxes, edgecolor='white', linewidth=1))

        fig.savefig(outfile, bbox_inches='tight')
        hdulist_hi.close()
        plt.close()

    else:
        logger.warning('\t{} already exists. Will not overwrite.'.format(outfile))

    return


# Make moment 0 grey scale image
def make_mom0(source, src_basename, cube_params, patch, opt_head, base_contour, spec_line=None, suffix='png',
              id_label='', Jykms=False, overwrite=False):
    """Overlay radio spectral contours on the moment 0 gray scale image.

    :param source: source object
    :type source: Astropy table
    :param src_basename: directory name
    :type src_basename: str
    :param cube_params: The characteristics of the beam and coordinate system of the image.
    :type cube_params: dict
    :param patch: size of the beam ellipse for plotting
    :type patch: dict
    :param opt_head: Header for the color image
    :type opt_head: FITS header
    :param base_contour: lowest contour
    :type base_contour: float
    :param spec_line: spectral line properties
    :type spec_line: dict
    :param suffix: image file type
    :type suffix: str
    :param id_label: title addition with source id number
    :type id_label: str, optional
    :param Jykms: unit flag for moment 0 map
    :type Jykms: bool
    :param overwrite: Flag to overwrite existing file
    :type overwrite: bool
    :return:
    """
    outfile = src_basename.replace('cubelets', 'figures') + '_mom0.{}'.format(suffix)

    if os.path.isfile(outfile) and overwrite == True:
        logger.warning('\tRemoving existing file: {}'.format(outfile))
        subprocess.run(['rm', '-rf', outfile])

    if not os.path.isfile(outfile):
        try:
            logger.info("\tMaking {} contour overlay on grey-scale mom0 total intensity image.".format(spec_line['name']))
            hdulist_hi = fits.open(src_basename + '_mom0.fits')
        except FileNotFoundError:
            logger.error("\tNo mom0 fits file. Perhaps you ran SoFiA without generating moments?")
            return

        mom0 = hdulist_hi[0].data
        if Jykms == True:
            mom0 = mom0 / source['freq'] * const.c.to(u.km/u.s).value
            base_contour = base_contour / source['freq'] * const.c.to(u.km/u.s).value

        try:
            hiwcs, cubew = get_wcs_info(src_basename + '_cube.fits')
        except FileNotFoundError:
            try:
                hiwcs, cubew = get_wcs_info(src_basename + '_mom0.fits')
            except FileNotFoundError:
                logger.error("\tNo cubelet or mom0 to match source {}.\n".format(source['id']))
                exit()

        owcs = WCS(opt_head)

        nhi, nhi_label, nhi_labels = sbr2nhi(base_contour, hdulist_hi[0].header['bunit'], cube_params['bmaj'].value,
                                             cube_params['bmin'].value, source, spec_line=spec_line, Jykms=Jykms)
        fig = plt.figure(figsize=(8, 8))
        ax1 = fig.add_subplot(111, projection=owcs)
        plot_labels(source, ax1, cube_params['default_beam'], x_color='white', id_label=id_label)
        im = ax1.imshow(mom0, cmap='gray_r', origin='lower', transform=ax1.get_transform(cubew))
        ax1.set(facecolor="white")  # Doesn't work with the color im
        # Plot positive contours
        if np.nanmax(mom0) > base_contour and np.isfinite(base_contour):
            ax1.contour(mom0, cmap='Oranges_r', linewidths=1.2, levels=base_contour * 2 ** np.arange(10),
                    transform=ax1.get_transform(cubew))
        # Plot negative contours
        if np.nanmin(mom0) < -base_contour and np.isfinite(base_contour):
            levels_neg = -base_contour * 2 ** np.arange(10, -1, -1)
            levels_neg = levels_neg[levels_neg > np.nanmin(mom0)]
            ax1.contour(mom0, cmap='YlOrBr_r', linewidths=1.2, linestyles='dashed', levels=levels_neg, 
                        transform=ax1.get_transform(cubew))
        ax1.text(0.5, 0.05, nhi_labels, ha='center', va='center', transform=ax1.transAxes, fontsize=22)
        ax1.add_patch(Ellipse((0.92, 0.9), height=patch['height'], width=patch['width'], angle=cube_params['bpa'],
                              transform=ax1.transAxes, facecolor='darkorange', edgecolor='black', linewidth=1))
        cb_ax = fig.add_axes([0.915, 0.11, 0.02, 0.76])
        cbar = fig.colorbar(im, cax=cb_ax)
        if Jykms == False:
            cbar.set_label("Total Intensity [{}]".format(hdulist_hi[0].header['bunit']), fontsize=22)
        else:
            cbar.set_label("Total Intensity [Jy/beam km/s]", fontsize=22)
        cbar.ax.tick_params(labelsize=22, length=6, width=2)
        # Prevent cbar label from getting too wide e.g. when in Jy/beam Hz units
        cbar.formatter.set_powerlimits((0, 3))
        ot = cbar.ax.yaxis.get_offset_text()
        ot.set_fontsize(22)
        x, y = ot.get_position()
        ot.set_position((x+3, y+0.3))

        ax1.set_xlim(0, opt_head['NAXIS1'])
        ax1.set_ylim(0, opt_head['NAXIS2'])

        fig.savefig(outfile, bbox_inches='tight')
        hdulist_hi.close()
        plt.close()

    else:
        logger.warning('\t{} already exists. Will not overwrite.'.format(outfile))

    return


# Make radio spectral line significance image
def make_snr(source, src_basename, cube_params, patch, opt_head, base_contour, spec_line=None, suffix='png',
             id_label='', Jykms=False, overwrite=False):
    """Plot the pixel-by-pixel signal-to-noise ratio for the total intensity map of the source.

    :param source: source object
    :type source: Astropy table
    :param src_basename: directory name
    :type src_basename: str
    :param cube_params: The characteristics of the beam and coordinate system of the image.
    :type cube_params: dict
    :param patch: size of the beam ellipse for plotting
    :type patch: dict
    :param opt_head: Header for the color image
    :type opt_head: FITS header
    :param base_contour: lowest contour
    :type base_contour: float
    :param spec_line: name of spectral line
    :type spec_line: str
    :param suffix: image file type
    :type suffix: str
    :param id_label: title addition with source id number
    :type id_label: str, optional
    :param Jykms: unit flag for moment 0 map
    :type Jykms: bool
    :param overwrite: Flag to overwrite existing file
    :type overwrite: bool
    :return:
    """
    outfile = src_basename.replace('cubelets', 'figures') + '_snr.{}'.format(suffix)

    if os.path.isfile(outfile) and overwrite == True:
        logger.warning('\tRemoving existing file: {}'.format(outfile))
        subprocess.run(['rm', '-rf', outfile])

    if not os.path.isfile(outfile):
        try:
            logger.info("\tMaking SNR image.")
            hdulist_snr = fits.open(src_basename + '_snr.fits')
        except FileNotFoundError:
            logger.error("\tNo SNR fits file. Perhaps you ran SoFiA without generating moments?")
            return

        hdulist_hi = fits.open(src_basename + '_mom0.fits')

        try:
            hiwcs, cubew = get_wcs_info(src_basename + '_cube.fits')
        except FileNotFoundError:
            try:
                hiwcs, cubew = get_wcs_info(src_basename + '_mom0.fits')
            except FileNotFoundError:
                logger.error("\tNo cubelet or mom0 to match source {}.\n".format(source['id']))
                exit()

        mom0 = hdulist_hi[0].data
        snr = hdulist_snr[0].data
        owcs = WCS(opt_head)

        if Jykms == True:
            mom0 = mom0 / source['freq'] * const.c.to(u.km/u.s).value
            base_contour = base_contour / source['freq'] * const.c.to(u.km/u.s).value

        nhi, nhi_label, nhi_labels = sbr2nhi(base_contour, hdulist_hi[0].header['bunit'], cube_params['bmaj'].value,
                                             cube_params['bmin'].value, source, spec_line=spec_line, Jykms=Jykms)
        wa_cmap = colors.ListedColormap(['gainsboro', 'royalblue', 'limegreen', 'yellow', 'orange', 'r'])
        boundaries = [0, 1, 2, 3, 4, 5, 6]
        norm = colors.BoundaryNorm(boundaries, wa_cmap.N, clip=True)
        fig = plt.figure(figsize=(8, 8))
        ax1 = fig.add_subplot(111, projection=owcs)
        plot_labels(source, ax1, cube_params['default_beam'], id_label=id_label)
        ax1.set(facecolor="white")  # Doesn't work with the color im
        im = ax1.imshow(np.abs(snr), cmap=wa_cmap, origin='lower', norm=norm, transform=ax1.get_transform(cubew))
        # Plot positive contours
        if np.nanmax(mom0) > base_contour and np.isfinite(base_contour):
            ax1.contour(mom0, linewidths=2, levels=[base_contour, ], colors=['k', ], transform=ax1.get_transform(cubew))
        # Plot negative contours
        if np.nanmin(mom0) < -base_contour and np.isfinite(base_contour):
            ax1.contour(mom0, linewidths=2, levels=[-base_contour, ], colors=['k', ], linestyles='dashed',
                        transform=ax1.get_transform(cubew))
        ax1.text(0.5, 0.05, nhi_label, ha='center', va='center', transform=ax1.transAxes, fontsize=22)
        ax1.add_patch(Ellipse((0.92, 0.9), height=patch['height'], width=patch['width'], angle=cube_params['bpa'],
                              transform=ax1.transAxes, facecolor='gold', edgecolor='indigo', linewidth=1))
        cb_ax = fig.add_axes([0.915, 0.11, 0.02, 0.76])
        cbar = fig.colorbar(im, cax=cb_ax)
        cbar.set_label("Pixel SNR", fontsize=22)
        cbar.ax.tick_params(labelsize=22, length=6, width=2)

        ax1.set_xlim(0, opt_head['NAXIS1'])
        ax1.set_ylim(0, opt_head['NAXIS2'])

        fig.savefig(outfile, bbox_inches='tight')
        hdulist_hi.close()
        plt.close()

    else:
        logger.warning('\t{} already exists. Will not overwrite.'.format(outfile))

    return


# Make velocity map for object
def make_mom1(source, src_basename, original, cube_params, patch, opt_head, opt_view, base_contour, spec_line=None, 
              suffix='png', id_label='', overwrite=False):
    """

    :param source: source object
    :type source: Astropy table
    :param src_basename: directory name
    :type src_basename: str
    :param original: FITS file name
    :type original: str
    :param cube_params: The characteristics of the beam and coordinate system of the image.
    :type cube_params: dict
    :param patch: size of the beam ellipse for plotting
    :type patch: dict
    :param opt_head: Header for the color image
    :type opt_head: FITS header
    :param opt_view: requested size of the image for regriding
    :type opt_view: quantity
    :param base_contour: lowest contour
    :type base_contour: float
    :param spec_line: spectral line properties
    :type spec_line: dict
    :param suffix: image file type
    :type suffix: str
    :param id_label: title addition with source id number
    :type id_label: str, optional
    :param overwrite: Flag to overwrite existing file
    :type overwrite: bool
    :return:
    """
    outfile = src_basename.replace('cubelets', 'figures') + '_mom1.{}'.format(suffix)
    cube_end = '.fits'
    if source['id'] != 0:
        cube_end = '_cube.fits'

    if os.path.isfile(outfile) and overwrite == True:
        logger.warning('\tRemoving existing file: {}'.format(outfile))
        subprocess.run(['rm', '-rf', outfile])

    if not os.path.isfile(outfile):

        try:
            logger.info("\tMaking velocity field.")
            mom1 = fits.open(src_basename + '_mom1.fits')
        except FileNotFoundError:
            logger.error("\tNo mom1 fits file. Perhaps you ran SoFiA without generating moments?")
            return

        # Do some preparatory work depending on the units of the spectral axis on the input cube.
        if 'freq' in source.colnames:
            if spec_line['rad_opt'] == 'Radio':
                logger.warning("\tVelocity calculated in source rest frame because 'radio velocity' convention has no physical meaning.")
            # Calculate spectral quantities for plotting
            if spec_line['name'] != 'Unknown':
                v_sys = (source['freq'] * u.Hz).to(u.km/u.s, equivalencies=spec_line['convention']).value
            # Currently SoFiA-2 puts out frequency w20/w50 in Hz units (good)
            w50 = (const.c * source['w50'] / (source['freq'])).to(u.km/u.s).value
            w20 = (const.c * source['w20'] / (source['freq'])).to(u.km/u.s).value
            if (source['id'] == 0) and original and os.path.isfile(original):
                freqmin = chan2freq(source['z_min'], original).to(u.Hz).value
                freqmax = chan2freq(source['z_max'], original).to(u.Hz).value
            elif source['id'] != 0:
                freqmin = chan2freq(source['z_min'], src_basename + cube_end).to(u.Hz).value
                freqmax = chan2freq(source['z_max'], src_basename + cube_end).to(u.Hz).value
            else:
                logger.warning("\tUsing the min/max values of the data itself to set scale, rather than the spectral extent of the source masks.")
                freqmin = np.nanmin(mom1[0].data)
                freqmax = np.nanmax(mom1[0].data)
            velmax = (const.c * (source['freq'] - freqmin)/source['freq']).to(u.km / u.s).value
            velmin = (const.c * (source['freq'] - freqmax)/source['freq']).to(u.km / u.s).value
            cbar_label = "Rest Frame Velocity [km/s]"
            # Convert moment map from Hz into units of km/s in source restframe.
            mom1[0].data = (const.c * (source['freq'] - mom1[0].data)/source['freq']).to(u.km / u.s).value
        else:
            logger.info("\tInput cube is in velocity units--no correction to source rest frame velocity has been applied!")
            # Convert moment map from m/s into units of km/s.
            mom1[0].data = (mom1[0].data * u.m / u.s).to(u.km / u.s).value
            # Calculate spectral quantities for plotting
            if ('v_rad' in source.colnames) or (cube_params['spec_axis'] == 'VRAD'):
                spec_line['rad_opt'] = 'Radio'
                v_sys = (source['v_rad'] * u.m / u.s).to(u.km / u.s).value
            elif 'v_opt' in source.colnames:
                v_sys = (source['v_opt'] * u.m / u.s).to(u.km / u.s).value
            elif 'v_app' in source.colnames:
                v_sys = (source['v_app'] * u.m / u.s).to(u.km / u.s).value
            # SoFiA-2 puts out velocity w20/w50 in pixel units. https://github.com/SoFiA-Admin/SoFiA-2/issues/63
            w50 = (source['w50'] * u.m / u.s).to(u.km / u.s).value
            w20 = (source['w20'] * u.m / u.s).to(u.km / u.s).value
            if (source['id'] == 0) and original:
                velmin = chan2vel(source['z_min'], original).to(u.km / u.s).value
                velmax = chan2vel(source['z_max'], original).to(u.km / u.s).value
            elif original or source['id'] != 0:
                velmin = chan2vel(source['z_min'], src_basename + cube_end).to(u.km / u.s).value
                velmax = chan2vel(source['z_max'], src_basename + cube_end).to(u.km / u.s).value
            else:
                logger.warning("\tUsing the min/max values of the data itself to set scale, rather than the spectral extent of the source masks.")
                velmin = np.nanmin(mom1[0].data)
                velmax = np.nanmax(mom1[0].data)
            cbar_label = "{} {} Velocity [km/s]".format(cube_params['spec_sys'].capitalize(), spec_line['rad_opt'])

        if velmin == velmax:
            singlechansource = True
        else:
            singlechansource = False

        try:
            hiwcs, cubew = get_wcs_info(src_basename + '_cube.fits')
        except FileNotFoundError:
            try:
                hiwcs, cubew = get_wcs_info(src_basename + '_mom0.fits')
            except FileNotFoundError:
                logger.error("\tNo cubelet or mom0 to match source {}.\n".format(source['id']))
                exit()

        mom1_d = mom1[0].data
        # Only plot values above the lowest calculated contour value:
        hdulist_hi = fits.open(src_basename + '_mom0.fits')
        mom0 = hdulist_hi[0].data
        if np.nanmax(mom0) > base_contour and np.nanmin(mom0) < -base_contour and np.isfinite(base_contour):
            mom1_d[np.abs(mom0) < base_contour] = np.nan
        elif np.nanmax(mom0) > base_contour and np.isfinite(base_contour):
            mom1_d[mom0 < base_contour] = np.nan
        elif np.nanmin(mom0) < -base_contour and np.isfinite(base_contour):
            mom1_d[mom0 > -base_contour] = np.nan
        else:
            mom1_d *= np.nan
        owcs = WCS(opt_head)

        hi_pos = SkyCoord(source['pos_x'], source['pos_y'], unit='deg')
        kinpa = source['kin_pa'] * u.deg

        fig = plt.figure(figsize=(8, 8))
        ax1 = fig.add_subplot(111, projection=owcs)
        plot_labels(source, ax1, cube_params['default_beam'], id_label=id_label)
        if not singlechansource:
            im = ax1.imshow(mom1_d, cmap='RdBu_r', origin='lower', transform=ax1.get_transform(cubew))
        else:
            im = ax1.imshow(mom1_d, cmap='RdBu_r', origin='lower', transform=ax1.get_transform(cubew),
                            vmin=0.999*np.nanmin(mom1_d), vmax=1.001*np.nanmax(mom1_d))
        # Don't know how to deal with CRPIX that's different between original data and subcubes (sofia issue; chan2freq, chan2vel)
        # vel_maxhalf = np.max([np.abs(velmax-v_sys), np.abs(v_sys-velmin)])
        vel_maxhalf = np.abs(velmax - velmin) / 2.
        for vunit in [5, 10, 20, 25, 30, 40, 50, 60, 75, 100, 125, 150, 200, 250, 300, 400, 500]:
            n_contours = vel_maxhalf // vunit
            if n_contours <= 4:
                break
        if 'freq' in source.colnames:
                levels = [-3*vunit, -2*vunit, -1*vunit, 0, 1*vunit, 2*vunit, 3*vunit]
        else:
            levels = [v_sys-3*vunit, v_sys-2*vunit, v_sys-1*vunit, v_sys, v_sys+1*vunit, v_sys+2*vunit, v_sys+3*vunit]
        clevels = ['white', 'lightgray', 'dimgrey', 'black', 'dimgrey', 'lightgray', 'white']
        if not singlechansource:
            try:
                cf = ax1.contour(mom1_d, colors=clevels, levels=levels, linewidths=1.0, transform=ax1.get_transform(cubew))
            except:
                cf = None
                logger.warning("\tCouldn't plot velocity contours. Check mom0 if source is 'real'.")
        if (spec_line['name'] == 'Unknown') or (source['id'] != 0):
            v_sys_label = ""
        else:
            v_sys_label = "$v_{{center}}$ = {} km/s".format(int(v_sys))

        if source['id'] != 0:
            # Plot kin_pa from (HI) center of galaxy; calculate end points of line
            p1x, p1y = (hi_pos.ra + 0.42 * opt_view[0] * np.sin(kinpa) / np.cos(hi_pos.dec)).deg,\
                    (hi_pos.dec + 0.42 * opt_view[0] * np.cos(kinpa)).deg
            p2x, p2y = (hi_pos.ra - 0.42 * opt_view[0] * np.sin(kinpa) / np.cos(hi_pos.dec)).deg,\
                    (hi_pos.dec - 0.42 * opt_view[0] * np.cos(kinpa)).deg
            # My one test data set in Galactic coords fails on savefig because of something weird happening in annotate.
            if 'l' in source.colnames:
                ax1.plot([p1x, p2x], [p1y, p2y], linestyle='--', color='k', transform=ax1.get_transform('world'))
            else:
                ann_maj = ax1.annotate("", xy=(p1x, p1y), xycoords=ax1.get_transform('world'),
                                        xytext=(p2x, p2y), textcoords=ax1.get_transform('world'),
                                        arrowprops=dict(arrowstyle="->,head_length=0.8,head_width=0.4", 
                                                        connectionstyle="arc3", linestyle='--'))
            # Plot the minor axis if pv_min was created by SoFiA:
            if os.path.isfile(src_basename + '_pv_min.fits'):
                pa_min = kinpa + 90. * u.deg
                p1x, p1y = (hi_pos.ra + 0.33 * opt_view[0] * np.sin(pa_min) / np.cos(hi_pos.dec)).deg,\
                        (hi_pos.dec + 0.33 * opt_view[0] * np.cos(pa_min)).deg
                p2x, p2y = (hi_pos.ra - 0.33 * opt_view[0] * np.sin(pa_min) / np.   cos(hi_pos.dec)).deg,\
                        (hi_pos.dec - 0.33 * opt_view[0] * np.cos(pa_min)).deg
                # Assume same issues with Galactic coordinates with plotting min PA as kinpa above
                if 'l' in source.colnames:
                    ax1.plot([p1x, p2x], [p1y, p2y], linestyle=':', color='k', transform=ax1.get_transform('world'))
                else:
                    ann_min = ax1.annotate("", xy=(p1x, p1y), xycoords=ax1.get_transform('world'),
                                           xytext=(p2x, p2y), textcoords=ax1.get_transform('world'),
                                           arrowprops=dict(arrowstyle="->,head_length=0.8,head_width=0.4", 
                                                           connectionstyle="arc3", linestyle=':'))
            v_sys_label += "Kinematic PA = {:5.1f}$^\\circ$".format(source['kin_pa'])

        ax1.text(0.5, 0.05, v_sys_label, ha='center', va='center', transform=ax1.transAxes, color='black', fontsize=22)
        if not singlechansource:
            ax1.text(0.95, 0.5, r"$\Delta v_{{contours}}$ = {} km/s".format(int(vunit)), ha='center', va='center',
                     transform=ax1.transAxes, color='black', fontsize=22, rotation=90)
        ax1.add_patch(Ellipse((0.92, 0.9), height=patch['height'], width=patch['width'], angle=cube_params['bpa'],
                              transform=ax1.transAxes, edgecolor='darkred', linewidth=1))
        cb_ax = fig.add_axes([0.915, 0.11, 0.02, 0.76])
        cbar = fig.colorbar(im, cax=cb_ax)
        if cf and not singlechansource:
            cbar.add_lines(cf)
        cbar.set_label(cbar_label, fontsize=22)
        cbar.ax.tick_params(labelsize=22, length=6, width=2)

        ax1.set_xlim(0, opt_head['NAXIS1'])
        ax1.set_ylim(0, opt_head['NAXIS2'])

        try:
            fig.savefig(outfile, bbox_inches='tight')
        except:
            logger.error("\tCannot plot kinematic major/minor axis arrow(s).")
            logger.error("\tMatplotlib error apparently linked to plotting arrows on very small images. :/")
            ann_maj.remove()
            ann_min.remove()
            fig.savefig(outfile, bbox_inches='tight')
        mom1.close()
        hdulist_hi.close()
        plt.close()

    else:
        logger.warning('\t{} already exists. Will not overwrite.'.format(outfile))

    return


# Make velocity dispersion map for object
def make_mom2(source, src_basename, cube_params, patch, opt_head, base_contour, spec_line=None, suffix='png',
              id_label='', overwrite=False):
    """
    :param source: source object
    :type source: Astropy table
    :param src_basename: directory name
    :type src_basename: str
    :param cube_params: The characteristics of the beam and coordinate system of the image.
    :type cube_params: dict
    :param patch: size of the beam ellipse for plotting
    :type patch: dict
    :param opt_head: Header for the color image
    :type opt_head: FITS header
    :param base_contour: lowest contour
    :type base_contour: float
    :param spec_line: spectral line properties
    :type spec_line: dict
    :param suffix: image file type
    :type suffix: str
    :param id_label: title addition with source id number
    :type id_label: str, optional
    :param overwrite: Flag to overwrite existing file
    :type overwrite: bool
    :return:
    """
    outfile = src_basename.replace('cubelets', 'figures') + '_mom2.{}'.format(suffix)

    if os.path.isfile(outfile) and overwrite == True:
        logger.warning('\tRemoving existing file: {}'.format(outfile))
        subprocess.run(['rm', '-rf', outfile])

    if not os.path.isfile(outfile):

        try:
            logger.info("\tMaking velocity dispersion map.")
            mom2 = fits.open(src_basename + '_mom2.fits')
        except FileNotFoundError:
            logger.error("\tNo mom2 fits file. Perhaps you ran SoFiA without generating moments?")
            return

        # Do some preparatory work depending on the units of the spectral axis on the input cube.
        if 'freq' in source.colnames:
            # Convert moment map from Hz into units of km/s
            mom2[0].data = (const.c * mom2[0].data / (source['freq'])).to(u.km / u.s).value
            cbar_label = "Rest Frame Velocity Dispersion [km/s]"
        else:
            logger.warning("\tInput cube is in velocity units--no correction to source rest frame velocity " \
                  "dispersion has been applied!")
            # Convert moment map from m/s into units of km/s.
            mom2[0].data = (mom2[0].data * u.m / u.s).to(u.km / u.s).value
            # Calculate spectral quantities for plotting
            if ('v_rad' in source.colnames) or (cube_params['spec_axis'] == 'VRAD'):
                spec_line['rad_opt'] = 'Radio'
            cbar_label = "{} Velocity Dispersion [km/s]".format(spec_line['rad_opt'])

        if source['z_min'] == source['z_max']:
            singlechansource = True
        else:
            singlechansource = False

        try:
            hiwcs, cubew = get_wcs_info(src_basename + '_cube.fits')
        except FileNotFoundError:
            try:
                hiwcs, cubew = get_wcs_info(src_basename + '_mom0.fits')
            except FileNotFoundError:
                logger.error("\tNo cubelet or mom0 to match source {}.\n".format(source['id']))
                exit()

        mom2_d = mom2[0].data
        # Only plot values above the lowest calculated contour value:
        hdulist_hi = fits.open(src_basename + '_mom0.fits')
        mom0 = hdulist_hi[0].data
        if np.nanmax(mom0) > base_contour and np.nanmin(mom0) < -base_contour and np.isfinite(base_contour):
            mom2_d[np.abs(mom0) < base_contour] = np.nan
        elif np.nanmax(mom0) > base_contour and np.isfinite(base_contour):
            mom2_d[mom0 < base_contour] = np.nan
        elif np.nanmin(mom0) < -base_contour and np.isfinite(base_contour):
            mom2_d[mom0 > -base_contour] = np.nan
        else:
            mom2_d *= np.nan
        owcs = WCS(opt_head)

        hi_pos = SkyCoord(source['pos_x'], source['pos_y'], unit='deg')

        fig = plt.figure(figsize=(8, 8))
        ax1 = fig.add_subplot(111, projection=owcs)
        plot_labels(source, ax1, cube_params['default_beam'], id_label=id_label)
        if not singlechansource:
            im = ax1.imshow(mom2_d, cmap='Spectral_r', origin='lower', transform=ax1.get_transform(cubew))
        else:
            im = ax1.imshow(mom2_d, cmap='RdBu_r', origin='lower', transform=ax1.get_transform(cubew),
                            vmin=0.999*np.nanmin(mom2_d), vmax=1.001*np.nanmax(mom2_d))
        # Don't know how to deal with CRPIX that's different between original data and subcubes (sofia issue; chan2freq, chan2vel)
        # vel_maxhalf = np.max([np.abs(velmax-v_sys), np.abs(v_sys-velmin)])
        vel_max = np.nanmax(mom2_d)
        for vunit in [0.2, 0.5, 1, 3, 5, 10, 15, 20, 25, 30, 40, 50, 60, 75, 100, 125, 150]:
            n_contours = vel_max // vunit
            if n_contours <= 6:
                break
        levels = np.arange(vunit,vel_max,vunit)
        # clevels = ['white', 'lightgray', 'dimgrey', 'black', 'dimgrey', 'lightgray', 'white']
        if not singlechansource:
            try:
                cf = ax1.contour(mom2_d, levels=levels, colors=['k', ], linewidths=1.0, transform=ax1.get_transform(cubew))
            except ValueError:
                cf = None
                logger.warning("\tCouldn't velocity dispersion contours. Check mom0 if source is 'real'.")
        v_disp_label = r"$\Delta \sigma_{{contours}}$ = {} km/s".format(int(vunit))

        ax1.text(0.5, 0.05, v_disp_label, ha='center', va='center', transform=ax1.transAxes, color='black', fontsize=22)
        ax1.add_patch(Ellipse((0.92, 0.9), height=patch['height'], width=patch['width'], angle=cube_params['bpa'],
                              transform=ax1.transAxes, facecolor='#4199B5', edgecolor='#D8424D', linewidth=1))
        cb_ax = fig.add_axes([0.915, 0.11, 0.02, 0.76])
        cbar = fig.colorbar(im, cax=cb_ax)
        if cf and not singlechansource:
            cbar.add_lines(cf)
        cbar.set_label(cbar_label, fontsize=22)
        cbar.ax.tick_params(labelsize=22, length=6, width=2)

        ax1.set_xlim(0, opt_head['NAXIS1'])
        ax1.set_ylim(0, opt_head['NAXIS2'])

        fig.savefig(outfile, bbox_inches='tight')
        mom2.close()
        hdulist_hi.close()
        plt.close()

    else:
        logger.warning('\t{} already exists. Will not overwrite.'.format(outfile))

    return


# Overlay radio spectral line contours on false color optical image
def make_color_im(source, src_basename, cube_params, patch, color_im, opt_head, base_contour, spec_line=None,
                  suffix='png', survey='panstarrs', id_label='', Jykms=False, overwrite=False):
    """Overlay radio spectral line contours on a false color image.

    :param source: source object
    :type source: Astropy table
    :param src_basename: directory name
    :type src_basename: str
    :param cube_params: The characteristics of the beam and coordinate system of the image.
    :type cube_params: dict
    :param patch: size of the beam ellipse for plotting
    :type patch: dict
    :param color_im: color image
    :type color_im: NDarray?
    :param opt_head: Header for the color image
    :type opt_head: FITS header
    :param base_contour: lowest contour
    :type base_contour: float
    :param spec_line: spectral line properties
    :type spec_line: dict
    :param suffix: image file type
    :type suffix: str
    :param survey: survey name to retrieve color image
    :type survey: str
    :param id_label: title addition with source id number
    :type id_label: str, optional
    :param Jykms: unit flag for moment 0 map
    :type Jykms: bool
    :param overwrite: Flag to overwrite existing file
    :type overwrite: bool
    :return:
    """
    outfile = src_basename.replace('cubelets', 'figures') + '_mom0_{}.{}'.format(survey, suffix)

    if survey == 'panstarrs': survey = 'PanSTARRS'
    elif (survey == 'decals') or (survey == 'dr9') or (survey == 'dr10'): survey = 'DECaLS'
    elif survey == 'decaps': survey = 'DECaPS'
    elif survey == 'sdss': survey = 'SDSS'
    elif survey == 'hsc': survey = 'HSC'

    if os.path.isfile(outfile) and overwrite == True:
        logger.warning('\tRemoving existing file: {}'.format(outfile))
        subprocess.run(['rm', '-rf', outfile])

    if not os.path.isfile(outfile):
        logger.info("\tMaking {} contour overlay on {} false color image.".format(spec_line['name'], survey))
        hdulist_hi = fits.open(src_basename + '_mom0.fits')

        try:
            hiwcs, cubew = get_wcs_info(src_basename + '_cube.fits')
        except FileNotFoundError:
            try:
                hiwcs, cubew = get_wcs_info(src_basename + '_mom0.fits')
            except FileNotFoundError:
                logger.error("\tNo cubelet or mom0 to match source {}.\n".format(source['id']))
                exit()

        mom0 = hdulist_hi[0].data
        if Jykms == True:
            mom0 = mom0 / source['freq'] * const.c.to(u.km/u.s).value
            base_contour = base_contour / source['freq'] * const.c.to(u.km/u.s).value

        nhi, nhi_label, nhi_labels = sbr2nhi(base_contour, hdulist_hi[0].header['bunit'], cube_params['bmaj'].value,
                                             cube_params['bmin'].value, source, spec_line=spec_line, Jykms=Jykms)

        owcs = WCS(opt_head)
        fig = plt.figure(figsize=(8, 8))
        ax1 = fig.add_subplot(111, projection=owcs)
        # ax1.set_facecolor("darkgray")   # Doesn't work with the color im
        ax1.imshow(color_im, origin='lower')
        plot_labels(source, ax1, cube_params['default_beam'], x_color='white', id_label=id_label)
        # Plot positive contours
        if np.nanmax(mom0) > base_contour and np.isfinite(base_contour):
            ax1.contour(mom0, cmap='Oranges', linewidths=1.2, levels=base_contour * 2 ** np.arange(10),
                    transform=ax1.get_transform(cubew))
        # Plot negative contours
        if np.nanmin(mom0) < -base_contour and np.isfinite(base_contour):
            levels_neg = -base_contour * 2 ** np.arange(10, -1, -1)
            levels_neg = levels_neg[levels_neg > np.nanmin(mom0)]
            ax1.contour(mom0, cmap='BuPu_r', linewidths=1.2, linestyles='dashed', levels=levels_neg, 
                        transform=ax1.get_transform(cubew))
        ax1.text(0.5, 0.05, nhi_labels, ha='center', va='center', transform=ax1.transAxes,
                 color='white', fontsize=22)
        ax1.add_patch(Ellipse((0.92, 0.9), height=patch['height'], width=patch['width'], angle=cube_params['bpa'],
                              transform=ax1.transAxes, edgecolor='lightgray', linewidth=1))

        ax1.set_xlim(0, opt_head['NAXIS1'])
        ax1.set_ylim(0, opt_head['NAXIS2'])

        fig.savefig(outfile, bbox_inches='tight')
        hdulist_hi.close()
        plt.close()

    else:
        logger.warning('\t{} already exists. Will not overwrite.'.format(outfile))

    return


# Make pv plot for object
def make_pv(source, src_basename, cube_params, opt_view=6*u.arcmin, spec_line=None, min_axis=True, suffix='png',
            id_label='', overwrite=False):
    """Plot the position-velocity slice for the source.

    :param source: source object
    :type source: Astropy table
    :param src_basename: directory name
    :type src_basename: str
    :param cube_params: The characteristics of the beam and coordinate system of the image.
    :type cube_params: dict
    :param opt_view: requested size of the image for regriding
    :type opt_view: quantity
    :param spec_line: spectral line properties
    :type spec_line: dict
    :param min_axis: flag for extracting major or minor axis
    :type min_axis: boolean
    :param suffix: image file type
    :type suffix: str
    :param id_label: title addition with source id number
    :type id_label: str, optional
    :param overwrite: Flag to overwrite existing file
    :type overwrite: bool
    :return:
    """
    pv_axis = 'pv'
    if min_axis == True:
        pv_axis = 'pv_min'
    maskfile = src_basename + '_{}_mask.fits'.format(pv_axis)
    outfile = src_basename.replace('cubelets', 'figures') + '_{}.{}'.format(pv_axis, suffix)
    fits_file = src_basename + '_cube.fits'

    if os.path.isfile(outfile) and overwrite == True:
        logger.warning('\tRemoving existing file: {}'.format(outfile))
        subprocess.run(['rm', '-rf', outfile])

    if not os.path.isfile(outfile):
        try:
            logger.info("\tMaking {} diagram.".format(pv_axis))
            pv = fits.open(src_basename + '_{}.fits'.format(pv_axis))
        except FileNotFoundError:
            logger.warning("\tNo {} fits file. Perhaps you ran source finding with an old version of SoFiA-2?".format(pv_axis))
            return

        # For plotting mask, reproject needs to know unit explicitly, whereas WCS assumes it is degs (deprecated?)
        pv[0].header['CUNIT1'] = 'deg'

        wcs_pv = WCS(pv[0].header, fix=True, translate_units='shd')
        ang1, freq1 = wcs_pv.wcs_pix2world(0, 0, 0)
        ang2, freq2 = wcs_pv.wcs_pix2world(pv[0].header['NAXIS1'] - 1, pv[0].header['NAXIS2'] - 1, 0)
        fig = plt.figure(figsize=(8, 8))
        ax1 = fig.add_subplot(111, projection=WCS(pv[0].header, fix=True, translate_units='shd'))
        pvd = pv[0].data
        pvd_rms = 1.4826 * np.nanmedian(np.abs(pvd[pvd < 0]))  # Estimate rms as MAD of negative pix assuming median = 0

        # Append second color map for above the 3 sigma noise:
        # https://matplotlib.org/3.5.0/tutorials/colors/colormapnorms.html#twoslopenorm-different-mapping-on-either-side-of-a-center
        colors_noise = plt.cm.gray(np.linspace(0, 1, 256))
        colors_galaxy = plt.cm.afmhot(np.linspace(1, 0.4, 256))
        all_colors = np.vstack((colors_noise, colors_galaxy))
        pvd_map = colors.LinearSegmentedColormap.from_list('pvd_map', all_colors)
        divnorm = colors.TwoSlopeNorm(vmin=-3*pvd_rms, vcenter=+3*pvd_rms, vmax=15*pvd_rms)
        ax1.imshow(pvd, cmap=pvd_map, aspect='auto', norm=divnorm)

        if np.all(np.isnan(pv[0].data)):
            logger.warning("\tInput {} plot is all nan's. For SoFiA-2, may have failed to calculate kin_pa.".format(pv_axis))
            pv.close()
            return
        else:
            # Plot positive contours
            if np.nanmax(pvd) > 2*pvd_rms:
                ax1.contour(pvd, colors=['k', ], levels=2**np.arange(1, 10)*pvd_rms)
            # Plot negative contours
            if np.nanmin(pvd) < -2*pvd_rms:
                ax1.contour(pvd, colors=['w', ], levels=-pvd_rms * 2**np.arange(10, 0, -1), linestyles=['dashed', ])

            ax1.autoscale(False)
            if os.path.isfile(maskfile):
                logger.info("\tOverlaying SoFiA-generated pv mask boundaries on {} diagram ...".format(pv_axis))
                mask_pv = fits.open(maskfile)
                ax1.contour(mask_pv[0].data, colors='red', levels=[0.5], transform=ax1.get_transform(wcs_pv))
                mask_pv.close()
            elif os.path.isfile(src_basename + '_mask.fits'):
                logger.info("\tAttempting to overlay mask boundaries on {} diagram ...".format(pv_axis))
                mask_pv = create_pv(source, src_basename + '_mask.fits', opt_view=opt_view[0], min_axis=min_axis)
                if mask_pv:
                    # Extract_pv has a header bug, reset the reference pixel:
                    mask_pv.header['CRPIX1'] = mask_pv.header['NAXIS1'] / 2 + 1
                    ax1.contour(mask_pv.data, colors='red', levels=[0.5], transform=ax1.get_transform(WCS(mask_pv.header)))
                logger.info("\t... done.")
            else:
                logger.warning("\tNo mask cubelet found to overlay mask on {} diagram.".format(pv_axis))
            ax1.plot([0.0, 0.0], [freq1, freq2], c='orange', linestyle='--', linewidth=1.0,
                     transform=ax1.get_transform('world'))
            ax1.set_title(source['name'] + id_label, fontsize=24)
            ax1.tick_params(axis='both', which='major', labelsize=22, length=6, width=2)
            ax1.coords[0].set_format_unit(u.arcmin)
            ax1.coords[0].set_major_formatter('x.xx')   # Prevent crowding on x-axis
            ax1.set_xlabel('Angular Offset [arcmin]', fontsize=22)
            pos_angle = source['kin_pa']
            pa_label = 'Kinematic PA'
            if pv_axis == 'pv_min':
                pos_angle += 90.
                if (pos_angle >= 360.): pos_angle -= 360.
                pa_label = 'Minor Axis PA'
            txt = ax1.text(0.5, 0.05, '{} = {:5.1f} deg'.format(pa_label, pos_angle), ha='center', va='center',
                     transform=ax1.transAxes, color='red', fontsize=22)
            txt.set_bbox(dict(facecolor='white', alpha=0.5, edgecolor='white'))
            ax1.coords[1].set_ticks_position('l')

            if 'freq' in source.colnames:
                freq_sys = source['freq']
                ax1.plot([ang1, ang2], [freq_sys, freq_sys], c='orange', linestyle='--', linewidth=1.0, 
                         transform=ax1.get_transform('world'))
                if 'z_w20' in source.colnames:
                    z_w20 = chan2freq(source['z_w20'], fits_file)
                    w20_min = (z_w20 - source['w20'] * u.Hz / 2).value
                    w20_max = (z_w20 + source['w20'] * u.Hz / 2).value
                    ax1.plot([ang1, ang2], [w20_min, w20_min], c='red', linestyle='--', linewidth=1.0, 
                            transform=ax1.get_transform('world'))
                    ax1.plot([ang1, ang2], [w20_max, w20_max], c='red', linestyle='--', linewidth=1.0, 
                            transform=ax1.get_transform('world'))
                ax1.set_ylabel('Frequency [MHz]', fontsize=22)
                ax1.coords[1].set_format_unit(u.MHz)
                if freq_sys * u.Hz >= 2*u.GHz:
                    ax1.set_ylabel('Frequency [GHz]', fontsize=22)
                    ax1.coords[1].set_format_unit(u.GHz)
                    ax1.coords[1].set_major_formatter('x.x')
                ax2 = ax1.twinx()
                vel1 = (const.c * (source['freq'] - freq1)/source['freq']).to(u.km / u.s).value
                vel2 = (const.c * (source['freq'] - freq2)/source['freq']).to(u.km / u.s).value
                ax2.set_ylim(vel1, vel2)
                ax2.set_ylabel('Rest Frame Velocity [km/s]', fontsize=22)
                ax2.tick_params(labelsize=22, length=6, width=2)
            else:
                logger.warning("\tInput cube is in velocity units--no correction to source rest frame velocity has been applied!")
                if ('v_rad' in source.colnames) or (cube_params['spec_axis'] == 'VRAD'):
                    spec_line['rad_opt'] = 'Radio'
                    v_sys = source['v_rad']
                elif 'v_opt' in source.colnames:
                    v_sys = source['v_opt']
                elif 'v_app' in source.colnames:
                    v_sys = source['v_app']
                ax1.plot([ang1, ang2], [v_sys, v_sys], c='orange', linestyle='--', linewidth=1.0, 
                         transform=ax1.get_transform('world'))
                if 'z_w20' in source.colnames:
                    z_w20 = chan2vel(source['z_w20'], fits_file)
                    w20_min = (z_w20 - source['w20'] * u.m / u.s / 2).value
                    w20_max = (z_w20 + source['w20'] * u.m / u.s / 2).value
                    ax1.plot([ang1, ang2], [w20_min, w20_min], c='red', linestyle='--', linewidth=1.0, 
                            transform=ax1.get_transform('world'))
                    ax1.plot([ang1, ang2], [w20_max, w20_max], c='red', linestyle='--', linewidth=1.0, 
                            transform=ax1.get_transform('world'))
                ax1.coords[1].set_format_unit(u.km / u.s)
                if spec_line['rad_opt'] == 'Optical':
                    ax1.set_ylabel("{} cz [km/s]".format(cube_params['spec_sys'].capitalize()), fontsize=22)
                else:
                    ax1.set_ylabel('{} {} velocity [km/s]'.format(cube_params['spec_sys'].capitalize(), spec_line['rad_opt']), 
                                   fontsize=22)
            if pv[0].header['cdelt2'] < 0:
                ax1.set_ylim(ax1.get_ylim()[::-1])
                ax1.set_xlim(ax1.get_xlim()[::-1])

            fig.savefig(outfile, bbox_inches='tight')
            pv.close()
            plt.close()

    else:
        logger.warning('\t{} already exists. Will not overwrite.'.format(outfile))

    return


# Make labeled plot for overview summary
def make_overview_summary(source, src_basename, cube_params, patch, opt_head, catalog, suffix='png', overwrite=False):
    """Overlay source id numbers on the mask-2d image.

    :param source: source object
    :type source: Astropy table
    :param src_basename: directory name
    :type src_basename: str
    :param cube_params: The characteristics of the beam and coordinate system of the image.
    :type cube_params: dict
    :param patch: size of the beam ellipse for plotting
    :type patch: dict
    :param opt_head: Header for the color image
    :type opt_head: FITS header
    :param suffix: image file type
    :type suffix: str
    :param overwrite: Flag to overwrite existing file
    :type overwrite: bool
    :return:
    """
    outfile = src_basename.replace('cubelets', 'figures') + '_sources.{}'.format(suffix)

    if os.path.isfile(outfile) and overwrite == True:
        logger.warning('\tRemoving existing file: {}'.format(outfile))
        subprocess.run(['rm', '-rf', outfile])

    if not os.path.isfile(outfile):
        try:
            logger.info("\tMaking source overview image.")
            hdulist_hi = fits.open(src_basename + '_mask-2d.fits')
        except FileNotFoundError:
            logger.error("\tNo mom0 fits file. Perhaps you ran SoFiA without generating moments?")
            return

        mask2d = hdulist_hi[0].data
        mask2d = np.asarray(mask2d, dtype=float)
        mask2d[mask2d < 1] = np.nan
        try:
            hiwcs, cubew = get_wcs_info(src_basename + '_mom0.fits')
        except FileNotFoundError:
            logger.error("\tNo cubelet or mom0 to match source {}.\n".format(source['id']))
            exit()

        owcs = WCS(opt_head)

        fig = plt.figure(figsize=(8, 8))
        ax1 = fig.add_subplot(111, projection=owcs)
        plot_labels(source, ax1, cube_params['default_beam'], x_color='white')
        im = ax1.imshow(mask2d, cmap='Spectral_r', origin='lower', transform=ax1.get_transform(cubew))
        for s in range(len(catalog[:-1])):
            ax1.text(catalog['ra'][s], # + np.random.uniform(-40, 40), 
                     catalog['dec'][s], # + np.random.uniform(-40, 40),
                     catalog['id'][s], color='black', fontsize=22, transform=ax1.get_transform('world'))
        ax1.set(facecolor="white")  # Doesn't work with the color im
        ax1.add_patch(Ellipse((0.92, 0.9), height=patch['height'], width=patch['width'], angle=cube_params['bpa'],
                              transform=ax1.transAxes, facecolor='grey', edgecolor='dimgrey', linewidth=1))
        ax1.set_xlim(0, opt_head['NAXIS1'])
        ax1.set_ylim(0, opt_head['NAXIS2'])

        fig.savefig(outfile, bbox_inches='tight')
        hdulist_hi.close()
        plt.close()

    else:
        logger.warning('\t{} already exists. Will not overwrite.'.format(outfile))

    return


def main(source, src_basename, original, opt_view=6*u.arcmin, suffix='png', beam=None, chan_width=None, surveys=None,
         snr_range=[2, 3], user_image=None, user_range=[10., 99.], spec_line=None, catalog=None, noid=False, Jykms=False,
         overwrite=False):

    logger.info("\tStart making spatial images.")
    swapx = False
    cube_end = '.fits'
    id_label = ''
    if source['id'] != 0:
        src_basename = src_basename + '_{}'.format(source['id'])
        cube_end = '_cube.fits'
        if noid == False:
            id_label = ', #{}'.format(source['id'])
    elif original and os.path.isfile(original):
        chan_width = fits.getheader(original)['CDELT3']
    else:
        chan_width = None

    # This block of code may make the try/excepts around get_wcs_info() in functions above redundant.  See issue #145.
    # Get beam information from the source cubelet
    try:
        cube_params = get_info(src_basename + cube_end, beam, source['id'])
    except FileNotFoundError:
        # Exits, but need to see if one can proceed without this...say with only mom0.fits as min requirement?
        logger.warning("\tNo cubelet to match source {}."
                " Try retrieving coordinate info from moment 0 map.".format(source['id']))
        try:
            cube_params = get_info(src_basename + '_mom0.fits', beam, source['id'])
        except FileNotFoundError:
            logger.error("\tNo cubelet or mom0 to match source {}.\n".format(source['id']))
            exit()

    # Converstion to Jykms from JyHz only makes sense if the spectral axis is in frequency
    if cube_params['spec_axis'] != 'FREQ':
        Jykms = False

    opt_head = None

    # Calculate base contour from the SNR map and requested SNR range
    try:
        snr_contour = None
        with fits.open(src_basename + '_snr.fits') as hdulist_snr, \
                fits.open(src_basename + '_mom0.fits') as hdulist_hi:
            HIlowest = np.median(np.abs(hdulist_hi[0].data[(np.abs(hdulist_snr[0].data) > snr_range[0]) *
                                                           (np.abs(hdulist_snr[0].data) < snr_range[1])]))
            if np.isnan(HIlowest):
                index = np.where(np.nanmin(hdulist_snr[0].data[np.abs(hdulist_snr[0].data) > snr_range[1]]) == 
                                                                hdulist_snr[0].data)
                HIlowest = np.min(np.abs(hdulist_hi[0].data[index[0][0],index[1][0]]))
                snr_contour = hdulist_snr[0].data[index[0][0],index[1][0]]
        if snr_contour:
            logger.warning("\tNo pixels in SNR range chosen by user.  Using next lowest SNR available.")
            logger.info("\tThe first contour defined at SNR = {0:.3f} has level = {1:.3e} (mom0 data units).".format(snr_contour,
                                                                                                             HIlowest))
        else:
            logger.info("\tThe first contour defined at SNR = {0} has level = {1:.3e} (mom0 data units).".format(snr_range,
                                                                                                             HIlowest))
    # If no SNR map use the channel width of the original data (provided by user if necessary) for lowest contour.
    except FileNotFoundError:
        if os.path.isfile(src_basename + '_mom0.fits'):
            logger.info("\tNo SNR fits file found. Will determine lowest contour based on rms in catalog,"
                  " min(user provided SNR), and cubelet or user provided channel width.")
            if cube_params['chan_width'] != None:
                HIlowest = source['rms'] * np.nanmin(snr_range) * np.abs(cube_params['chan_width'].value)
            # Assumes user gives chan_width in correct units of original data but SIP knows units from mom0 header!
            elif chan_width:
                HIlowest = source['rms'] * np.nanmin(snr_range) * chan_width
            else:
                logger.error("\tNo user provided channel width. Check figures! Either provide channel width,"
                      " or rms in mom0 map units.")
                HIlowest = source['rms'] * np.nanmin(snr_range)
            logger.info("\tThe first contour defined at SNR = {0} has level = {1:.3e} (mom0 data units)."
                  " ".format(np.nanmin(snr_range), HIlowest))
        else:
            logger.error("\tNo mom0 to match source {}.\n".format(source['id']))
            return

    # Get the position of the source to retrieve a survey image
    # Temporarily replace source coords w/ ICRS ra,dec or Gal l,b for plotting in the rest (won't change catalog file).
    if 'ra' in source.colnames:
        hi_pos = SkyCoord(ra=source['ra'], dec=source['dec'], unit='deg', equinox=cube_params['equinox'],
                          frame=cube_params['frame'])
        hi_pos_common = hi_pos.transform_to('icrs')
        source['pos_x'] = hi_pos_common.ra.deg
        source['pos_y'] = hi_pos_common.dec.deg
    if 'l' in source.colnames:
        hi_pos_gal = SkyCoord(l=source['l'], b=source['b'], unit='deg', frame=cube_params['frame'])
        hi_pos_common = hi_pos_gal
        source['pos_x'] = [hi_pos_common.l.deg]
        source['pos_y'] = [hi_pos_common.b.deg]

    # Calculate the size of the survey image for the moment maps if source is bigger than requested image.
    Xc = source['x']
    Yc = source['y']
    Xmin = source['x_min']
    Ymin = source['y_min']
    Xmax = source['x_max']
    Ymax = source['y_max']
    Xsize = np.array([((Xmax - Xc) * cube_params['cellsize']).to(u.arcmin).value,
                      ((Xc - Xmin) * cube_params['cellsize']).to(u.arcmin).value])
    Ysize = np.array([((Ymax - Yc) * cube_params['cellsize']).to(u.arcmin).value,
                      ((Yc - Ymin) * cube_params['cellsize']).to(u.arcmin).value])
    opt_view_src = None
    if np.any(Xsize > opt_view.value * 1.1 / 2 ) | np.any(Ysize > opt_view.value * 1.1 / 2):
        opt_view = np.max([Xsize, Ysize]) * 2 * 1.1
        logger.info("\tImage size bigger than default. Now {:.2f} arcmin".format(opt_view))
        opt_view = np.array([opt_view,]) * u.arcmin
        opt_view_src = opt_view

    # Calculate the size of the beam (plotted as a fraction of the image size)
    patch_height = (cube_params['bmaj'] / opt_view).decompose()[0]
    patch_width = (cube_params['bmin'] / opt_view).decompose()[0]
    patch = {'width': patch_width, 'height': patch_height}

    # Extract cutout from user image
    # !!! Actually we do not need to read the entire image every single time. We want to read it just once.
    # I leave this for later.
    if user_image and os.path.isfile(user_image):
        logger.info("\tLoading user image {0:s}".format(user_image))
        with fits.open(user_image) as usrim:
            # Deal with images that have multiple extensions; guessing first ext with >2 axes is desired one:
            ext = 0
            while usrim[ext].header['NAXIS'] < 2:
                ext += 1
            logger.info("\tGuessing data is in extension {} of user image.".format(ext))
            usrim_d = usrim[ext].data
            usrim_h = usrim[ext].header
            # Deal with images that have extra axes:
            if len(usrim_d.shape) == 4:
                usrim_d = usrim_d[0,0,:,:]
            if len(usrim_d.shape) == 3:
                usrim_d = usrim_d[0,:,:]
            if ('cdelt1' in usrim_h) and ('cdelt2' in usrim_h) and ('cd1_1' in usrim_h) and ('cd2_2' in usrim_h):
                usrim_pix_x, usrim_pix_y = usrim_h['cd1_1'], np.abs(usrim_h['cd2_2'])
            elif ('cdelt1' in usrim_h) and ('cdelt2' in usrim_h):
                usrim_pix_x, usrim_pix_y = usrim_h['cdelt1'], np.abs(usrim_h['cdelt2'])
            elif ('cd1_1' in usrim_h) and ('cd2_2' in usrim_h):
                usrim_pix_x, usrim_pix_y = usrim_h['cd1_1'], np.abs(usrim_h['cd2_2'])
            else:
                logger.error("\tCould not determine pixel size of user image. Aborting.")
                exit()

            if usrim_pix_x > 0:
                swapx = True
            else:
                swapx = False
            usrim_pix_x = np.abs(usrim_pix_x)
            usrim_wcs = WCS(usrim_h).celestial
        logger.info('\tImage loaded.')
        logger.info('\tExtracting {0}-wide 2D cutout centred at RA = {1}, Dec = {2}.'.format(opt_view, hi_pos.ra, hi_pos.dec))
        try:
            usrim_cut = Cutout2D(usrim_d, hi_pos, [opt_view.to(u.deg).value[0]/usrim_pix_y, opt_view.to(u.deg).value[0]/usrim_pix_x],
                                 wcs=usrim_wcs, mode='partial')
            make_overlay_usr(source, src_basename, cube_params, patch, usrim_cut, HIlowest, swapx, user_range,
                             suffix='png', spec_line=spec_line, id_label=id_label, Jykms=Jykms, overwrite=overwrite)
            opt_head = usrim_cut.wcs.to_header()
            # wcs.to_header() seems to have a bug where it doesn't include the axis information.
            opt_head['NAXIS'] = 2
            opt_head['NAXIS1'] = usrim_cut.wcs.array_shape[0]
            opt_head['NAXIS2'] = usrim_cut.wcs.array_shape[1]
        except:
            logger.warning('\t2D cutout extraction failed. Source outside user image? Will try again with the next source.')
            if not surveys:
                logger.info("\tOffline mode requested. Making radio spectral line images.")
                opt_head = make_header(source, opt_view=opt_view)
    elif user_image:
        logger.error("\tRequested user image does not exist. Cannot make overlays on user requested image.")
    elif not surveys:
        logger.info("\tNo user image given and offline mode requested. Making radio spectral line images.")
        opt_head = make_header(source, opt_view=opt_view)
    else:
        logger.info("\tNo user image given. Proceeding with the download of any requested archive images.")

    # For CHILES: plot radio spectral line contours on HST image if desired.
    if ('hst' in surveys) | ('HST' in surveys):
        hst_opt_view = np.array([40,]) * u.arcsec
        if opt_view < hst_opt_view: hst_opt_view = opt_view.to(u.arcsec)
        if np.any(Xsize > hst_opt_view.to(u.arcmin).value / 2) | np.any(Ysize > hst_opt_view.to(u.arcmin).value / 2):
            hst_opt_view = (np.max([Xsize, Ysize]) * 2 * 1.05 * u.arcmin).to(u.arcsec)
        hst_opt = get_hst_cosmos(source, opt_view=hst_opt_view)
        if hst_opt:
            patch_height = (cube_params['bmaj'] / hst_opt_view).decompose()
            patch_width = (cube_params['bmin'] / hst_opt_view).decompose()
            patch_hst = {'width': patch_width, 'height': patch_height}
            make_overlay(source, src_basename, cube_params, patch_hst, hst_opt, HIlowest, suffix=suffix, survey='hst',
                         spec_line=spec_line, Jykms=Jykms, overwrite=overwrite)
            if surveys[0] == 'hst':
                opt_head = hst_opt[0].header
                opt_view = np.array([hst_opt_view.value,]) * u.arcsec
                patch = patch_hst
        elif surveys[0] == 'hst':
            opt_head = make_header(source, opt_view=opt_view)
        surveys.remove('hst')

    # Minimum allowable ancillary image (after user image to allow for ALMA stuff)
    # opt_view_src = None
    min_imsize = 0.02 * u.arcmin
    if np.any(opt_view.value < 0.02):
        logger.info("\tRequested ancillary data image too small for available surveys.  Increasing to {}".format(min_imsize))
        opt_view_src = opt_view * 1.3
        opt_view = np.array([0.02,]) * u.arcmin
        # Recalculate the size of the beam (plotted as a fraction of the image size) if necessary
        patch_height = (cube_params['bmaj'] / opt_view).decompose()[0]
        patch_width = (cube_params['bmin'] / opt_view).decompose()[0]
        patch = {'width': patch_width, 'height': patch_height}

    # # Create a false color optical panstarrs overlay, if requested:
    # if ('panstarrs' in surveys) and (hi_pos_common.frame.name != 'galactic'):
    #     pstar_im, pstar_head = get_panstarrs(hi_pos_common, opt_view=opt_view)
    #     if pstar_im:
    #         make_color_im(source, src_basename, cube_params, patch, pstar_im, pstar_head, HIlowest, suffix=suffix,
    #                       survey='panstarrs', spec_line=spec_line, id_label=id_label, Jykms=Jykms, overwrite=overwrite)
    #         if surveys[0] == 'panstarrs':
    #             opt_head = pstar_head
    #     elif surveys[0] == 'panstarrs':
    #         opt_head = make_header(source, opt_view=opt_view)
    #     surveys.remove('panstarrs')
    # elif ('panstarrs' in surveys) and (hi_pos_common.frame.name == 'galactic'):
    #     logger.info("\t'panstarrs' image retrieval not supported for catalog in Galactic coordinates.")
    #     surveys.remove('panstarrs')

    # If requested plot radio spectral line contours on DECaLS, DECaPS, SDSS, HSC, or PanSTARRS false color imaging
    decals_url = 'decals'
    if 'decals' in surveys and 'decals-dr9' in surveys:
        # Only decals and decals-dr9 have common overlap; decaps shouldn't be called at the same time.
        logger.error("\tOnly one between decals and decals-dr9 can be given.")
        exit()
    elif 'decals-dr9' in surveys:
        surveys[surveys.index('decals-dr9')] = 'decals'
        decals_url = 'dr9'
    elif 'decals-dr10' in surveys:
        surveys[surveys.index('decals-dr10')] = 'decals'
        decals_url = 'dr10'
    elif 'decaps' in surveys:
        surveys[surveys.index('decaps')] = 'decals'
        decals_url = 'decaps'
    elif 'sdss' in surveys:
        decals_url = 'sdss'
    elif 'panstarrs' in surveys:
        decals_url = 'panstarrs'
    elif 'hsc' in surveys:
        decals_url = 'hsc-dr3'
    if (('decals' in surveys) or ('decaps' in surveys) or ('sdss' in surveys) or ('hsc' in surveys) or ('panstarrs' in surveys)) and \
        (hi_pos_common.frame.name != 'galactic'):
        decals_im, decals_head = get_decals(hi_pos_common, opt_view=opt_view, decals=decals_url)
        if decals_url == 'dr9' : decals_url = 'decals'
        if decals_url == 'dr10' : decals_url = 'decals'
        if decals_url == 'decaps' : decals_url = 'decals'  # Temp for file naming for now, but need to change in future.
        if decals_url == 'hsc-dr3' : decals_url = 'hsc'  # Short name
        if decals_im:
            make_color_im(source, src_basename, cube_params, patch, decals_im, decals_head, HIlowest, suffix=suffix,
                        survey=decals_url, spec_line=spec_line, id_label=id_label, Jykms=Jykms, overwrite=overwrite)
            if (surveys[0] == 'decals') or (surveys[0] == 'dr9') or (surveys[0] == 'dr10') or (surveys[0] == 'decaps') or (surveys[0] == 'sdss') or \
                (surveys[0] == 'hsc') or (surveys[0] == 'panstarrs'):
                opt_head = decals_head
        elif (surveys[0] == 'decals') or (surveys[0] == 'dr9') or (surveys[0] == 'dr10') or (surveys[0] == 'decaps') or (surveys[0] == 'sdss') or \
              (surveys[0] == 'hsc') or (surveys[0] == 'panstarrs'):
            opt_head = make_header(source, opt_view=opt_view)
        try: 
            surveys.remove('decals')
        except:
            try:
                surveys.remove('sdss')
            except:
                try:
                    surveys.remove('hsc')
                except:
                    surveys.remove('panstarrs')
    elif (('decals' in surveys) or ('decaps' in surveys) or ('sdss' in surveys) or ('hsc' in surveys) or ('panstarrs' in surveys)) and \
          (hi_pos_common.frame.name == 'galactic'):
        logger.info("\t'decals', 'decaps', 'sdss', 'hsc', 'panstarrs' image retrieval not supported for catalog in Galactic coordinates.")
        try:
            surveys.remove('decals')
        except:
            try:
                surveys.remove('sdss')
            except:
                try:
                    surveys.remove('hsc')
                except:
                    surveys.remove('panstarrs')

    # If requested, plot the radio spectral line contours on any number of survey images available through SkyView.
    if len(surveys) > 0:
        for survey in surveys:
            if ('wise' in survey) or ('WISE' in survey):
                overlay_image = get_wise(hi_pos_common, opt_view=opt_view, survey=survey)
                if overlay_image:
                    make_overlay(source, src_basename, cube_params, patch, overlay_image, HIlowest, suffix=suffix, 
                                 survey=survey, spec_line=spec_line, id_label=id_label, Jykms=Jykms, overwrite=overwrite)
                    if surveys[0] == survey:
                        opt_head = overlay_image[0].header
                else:
                    if surveys[0] == survey:
                        opt_head = make_header(source, opt_view=opt_view)
            else:
                try:
                    overlay_image = get_skyview(hi_pos_common, opt_view=opt_view, survey=survey)
                    if overlay_image:
                        make_overlay(source, src_basename, cube_params, patch, overlay_image, HIlowest, suffix=suffix, 
                                     survey=survey, spec_line=spec_line, id_label=id_label, Jykms=Jykms, overwrite=overwrite)
                        if surveys[0] == survey:
                            opt_head = overlay_image[0].header
                    else:
                        if surveys[0] == survey:
                            opt_head = make_header(source, opt_view=opt_view)
                except ValueError:
                    logger.error("\t\"{}\" may not be among the survey hosted at skyview or survey names recognized by "
                          "astroquery. \n\t\tSee SkyView.list_surveys or SkyView.survey_dict from astroquery for valid "
                          "surveys.".format(survey))
                except HTTPError:
                    logger.error("\thttp error 404 returned from SkyView query for {} survey image. Trying with"
                          " cache=False.".format(survey))
                    try:
                        overlay_image = get_skyview(hi_pos_common, opt_view=opt_view, survey=survey, cache=False)
                        make_overlay(source, src_basename, cube_params, patch, overlay_image, HIlowest, suffix=suffix, 
                                     survey=survey, spec_line=spec_line, id_label=id_label, Jykms=Jykms, overwrite=overwrite)
                        if surveys[0] == survey:
                            opt_head = overlay_image[0].header
                    except:
                        logger.warning("\t\tSecond attempt failed. Either survey doesn't cover this area, or server failed."
                              " Try again later?")

    # Done with ancillary images; now change opt_head if necessary to match smaller spectral line images
    if opt_view_src != None:
        opt_head = make_header(source, opt_view=opt_view_src)
        # Recalculate patch size (size of the beam as a fraction of the image size):
        patch_height = (cube_params['bmaj'] / opt_view_src).decompose()[0]
        patch_width = (cube_params['bmin'] / opt_view_src).decompose()[0]
        patch = {'width': patch_width, 'height': patch_height}
    else:
        opt_view_src = opt_view

    # Make the rest of the images if there is a survey image to regrid to.
    if opt_head:
        make_mom0(source, src_basename, cube_params, patch, opt_head, HIlowest, spec_line=spec_line, suffix=suffix, 
                  id_label=id_label, Jykms=Jykms, overwrite=overwrite)
        make_snr(source, src_basename, cube_params, patch, opt_head, HIlowest, spec_line=spec_line, suffix=suffix, 
                 id_label=id_label, Jykms=Jykms, overwrite=overwrite)
        make_mom1(source, src_basename, original, cube_params, patch, opt_head, opt_view_src, HIlowest, spec_line=spec_line, 
                  suffix=suffix, id_label=id_label, overwrite=overwrite)
        make_mom2(source, src_basename, cube_params, patch, opt_head, HIlowest, spec_line=spec_line, suffix=suffix, 
                  id_label=id_label, overwrite=overwrite)

    # Make pv and/or pv_min if they were created; not dependent on having a survey image to regrid to.
    if source['id'] != 0:
        make_pv(source, src_basename, cube_params, opt_view=opt_view_src, spec_line=spec_line, min_axis=False,
                suffix=suffix, id_label=id_label, overwrite=overwrite)
        make_pv(source, src_basename, cube_params, opt_view=opt_view_src, spec_line=spec_line, min_axis=True,
                suffix=suffix, id_label=id_label, overwrite=overwrite)
    else:
        make_overview_summary(source, src_basename, cube_params, patch, opt_head, catalog, suffix=suffix, overwrite=overwrite)

    plt.close('all')

    logger.info("\tDone making spatial images.")

    return opt_head, patch


if __name__ == '__main__':

    main(source, src_basename, original, opt_view=6*u.arcmin, suffix='png', snr_range=[2, 3], user_image=None)
