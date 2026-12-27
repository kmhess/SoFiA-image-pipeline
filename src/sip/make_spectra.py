# from datetime import datetime
import os
import subprocess

from astropy import constants as const
from astropy.io import ascii, fits
from astropy import units as u
import matplotlib.pyplot as plt
import numpy as np
import importlib.metadata

from sip.modules.functions import chan2freq, chan2vel, get_info, get_subcube, felo2vel, make_hist_arr
from sip.modules.logger import Logger

logger = Logger.get_logger()

version = importlib.metadata.version('SoFiA-image-pipeline')

###################################################################


# Save full spectrum to a txt file:
def get_noise_spec(source, src_basename, cube_params, original=None, overwrite=False):

    outfile = src_basename.replace('cubelets', 'figures') + '_{}_specfull.txt'.format(source['id'])

    if os.path.isfile(outfile) and overwrite == True:
        logger.warning('\tRemoving existing file: {}'.format(outfile))
        subprocess.run(['rm', '-rf', '{}'.format(outfile)])

    # Set col_names based on most recent SoFiA spec.txt colums ('output' variable in line ~116 should match in number of entries):
    spec_template = None
    col_names = ['chan', 'col2', 'f_sum', 'n_pix', 'f_peak']
    units_ = ['-','-','-','-','-']
    f_sum_units = None

    if not os.path.isfile(outfile):
        # Make the output from this program as closely resemble the output from SoFiA as possible (units, etc)
        try:
            spec_template = ascii.read(src_basename + '_{}_spec.txt'.format(source['id']))
            ll = 0
            while not ('f_sum' in spec_template.meta['comments'][ll] and 'chan' in spec_template.meta['comments'][ll] and
                       'n_pix' in spec_template.meta['comments'][ll]):
                ll += 1
            col_names = spec_template.meta['comments'][ll].split()
            units_ = spec_template.meta['comments'][ll+1].split()
            f_sum_units = (spec_template.meta['comments'][ll+1].split()[spec_template.meta['comments'][ll].split().index('f_sum')])
            # Change 'col#' to actually column name:
            for old_col, new_col in zip(spec_template.colnames, col_names):
                spec_template.rename_column(old_col, new_col)
        except FileNotFoundError:
            pass

        # Populate the aperture spectrum "specfull.txt" text file
        try:
            logger.info('\tMaking an aperture spectrum text file.')
            if not original:
                logger.warning("\tOriginal data cube not provided: calculating aperture spectrum from subcube.")
                fits_file = src_basename + '_{}_cube.fits'.format(source['id'])
                cube = fits.getdata(fits_file)
                mask = fits.getdata(src_basename + '_{}_mask.fits'.format(source['id']))
                z1 = np.max([0, source['z_min'] - 10])
                z2 = z1 + cube.shape[0]
                channels = np.asarray(range(z1, z2))
            else:
                fits_file = original
                cube = get_subcube(source, original)
                if os.path.isfile(original) and os.path.isfile(original[:-5] + '_mask.fits'):
                    logger.info("\tOriginal data cube provided: calculating aperture spectrum over full spectral range.")
                    mask = get_subcube(source, original[:-5] + '_mask.fits')
                elif os.path.isfile(original) and os.path.isfile(src_basename.split('_cubelets')[0] + '_mask.fits'):
                    logger.info("\tOriginal data cube provided, original file name differs from catalog file: calculating aperture spectrum over full spectral range.")
                    mask = get_subcube(source, src_basename.split('_cubelets')[0] + '_mask.fits')
                else:
                    logger.error("\tNeither " + original[:-5] + "_mask.fits" + " nor " + src_basename.split("_cubelets")[0] + "_mask.fits" + 
                                 " exist: can't generate {}.".format(outfile))
                    return
                spec_template = None
                channels = np.asarray(range(cube.shape[0]))
        except:
            logger.warning("\tWrong name provided for original file, or original mask file doesn't exist, so can't generate a *_specfull.txt.")
            return

        mask[mask != source['id']] = 0
        mask2d = np.sum(mask, axis=0)
        flux_sum = np.nansum(cube[:, mask2d != 0], axis=1)
        n_pix = 0 * channels + np.sum(mask2d != 0)
        f_peak = np.zeros(len(channels))

        if f_sum_units == 'Jy' or f_sum_units == None:
            # Then must convert from Jy/beam to Jy using the beam information
            flux_sum = flux_sum / cube_params['pix_per_beam']
            if f_sum_units == None:
                units_[col_names.index('f_sum')] = 'Jy'
                units_[col_names.index('f_peak')] = 'Jy'

        # Calculate values for the spectral axis:
        if 'freq' in source.colnames:
            spectral_dim = spec_template[col_names[1]] if spec_template else chan2freq(channels, fits_file)
            if col_names[1] == 'col2': col_names[1],units_[1] = 'freq','Hz'
        elif 'FELO' in cube_params['spec_axis']:
            spectral_dim = spec_template[col_names[1]] if spec_template else felo2vel(channels, fits_file)
            # if col_names[1] == 'col2': col_names[1],units_[1] = 'v_opt','m/s'  # Not sure if correct
        elif 'VRAD' in cube_params['spec_axis']:
            spectral_dim = spec_template[col_names[1]] if spec_template else chan2vel(channels, fits_file)
            if col_names[1] == 'col2': col_names[1],units_[1] = 'v_rad','m/s'
        else:
            spectral_dim = spec_template[col_names[1]] if spec_template else chan2vel(channels, fits_file)
            # if col_names[1] == 'col2': col_names[1],units_[1] = 'v_app','m/s'  # Not sure if correct

        with open('temp.txt', 'w') as f:
            f.write("# Integrated source spectrum with noise\n")
            f.write("# Creator: SoFiA-image-pipeline (SIP) version {}\n".format(version))
            f.write("# \n")
            f.write("# The source spectrum, with noise, is calculated by integrating over\n")
            f.write("# the 2D mask of the source in every channel.  This means every row \n")
            f.write("# has the same number of contributing pixels and the noise is the same\n")
            f.write("# for every point. Units for each colum are as follows:\n")
            f.write("# "+"\t".join('{}'.format(c) for c in col_names)+"\n")
            f.write("# "+"\t".join('{}'.format(n) for n in units_)+"\n")
            f.write("# \n")

            output = [channels, spectral_dim, flux_sum, n_pix, f_peak]
            if len(col_names) == 4:
                output = [channels, spectral_dim, flux_sum, n_pix]
            ascii.write(output, 'temp2.txt', format='fixed_width_two_line', names=col_names)

        subprocess.run(['cat temp.txt temp2.txt > {}'.format(outfile)], shell=True)
        subprocess.run(['rm', 'temp.txt', 'temp2.txt'])

        return


# Make full spectrum plot:
def make_spec_aper(source, src_basename, cube_params, original, spec_line=None, suffix='png', both=False,
                  id_label='', overwrite=False):

    outfile2 = src_basename.replace('cubelets', 'figures') + '_{}_specfull.{}'.format(source['id'], suffix)
    specfile = src_basename + '_{}_spec_aperture.txt'.format(source['id'])

    # Possible SoFiA column names (new columns appended at the end; SoFiA 2.7 has 4 cols, SoFiA 2.8 has 5 cols)
    col_names = ['chan', 'col2', 'f_sum', 'n_pix', 'f_peak']

    if original or (not os.path.isfile(specfile)):
        specfile = src_basename.replace('cubelets', 'figures') + '_{}_specfull.txt'.format(source['id'])

    if both == True:
        outfile2 = src_basename.replace('cubelets', 'figures') + '_{}_specboth.{}'.format(source['id'], suffix)
        specfile2 = src_basename + '_{}_spec.txt'.format(source['id'])

    logger.info('\tUsing {} to make aperture spectrum plot.'.format(specfile))

    long_format = 200

    if os.path.isfile(outfile2) and overwrite == True:
        logger.warning('\tRemoving existing file: {}'.format(outfile2))
        subprocess.run(['rm', '-rf', outfile2])
        # If overwriting specfull, it's implied that an old specboth is also no longer valid.
        outfile_both = outfile2.replace('specfull', 'specboth')
        if outfile_both:
            logger.warning('\tRemoving existing file: {}'.format(outfile_both))
            subprocess.run(['rm', '-rf', outfile_both])

    if not os.path.isfile(outfile2):

        try:
            if both == True:
                logger.info("\tMaking masked + aperture spectrum plot.")
            else:
                logger.info("\tMaking aperture spectrum plot.")
            if 'freq' in source.colnames:
                col_names[col_names.index('col2')] = 'freq'
                # Calculate source quantities for labels
                # v_sys = (source['freq'] * u.Hz).to(u.km/u.s, equivalencies=line['convention']).value
                if spec_line['name'] == 'Unknown':
                    z_label = ''
                else:
                    spec_z = (spec_line['restfreq'].to(u.Hz) - source['freq'] * u.Hz) / (source['freq'] * u.Hz).decompose()
                    z_label = r"$z_\mathrm{{{0:s}}}$ = {1:.5f}".format(spec_line['name'], spec_z.value)
                    if spec_line['label']:
                        z_label = r"$z_\mathrm{{{0:s}}}$ = {1:.5f}".format(spec_line['label'], spec_z.value)
                # Calculate spectral axes quantities for plotting
                spec = ascii.read(specfile)
                for old_col, new_col in zip(spec.colnames, col_names[:len(spec.colnames)]):
                    spec.rename_column(old_col, new_col)
                optical_velocity = (source['freq'] - spec['freq'])/spec['freq'] * const.c.to(u.km/u.s).value
                if both == True:
                    spec2 = ascii.read(specfile2)
                    for old_col, new_col in zip(spec2.colnames, col_names[:len(spec2.colnames)]):
                        spec2.rename_column(old_col, new_col)
                    optical_velocity2 = (source['freq'] - spec2['freq'])/spec2['freq'] * const.c.to(u.km/u.s).value
                maskmin = (source['freq'] - spec['freq'][spec['chan'] == source['z_min']]) / source['freq'] * \
                                                                                            const.c.to(u.km / u.s).value
                maskmax = (source['freq'] - spec['freq'][spec['chan'] == source['z_max']]) / source['freq'] * \
                                                                                            const.c.to(u.km / u.s).value
                v_sys = 0
            else:
                col_names[col_names.index('col2')] = 'velo'
                # Calculate source quantities for labels
                if 'v_rad' in source.colnames:
                    spec_line['rad_opt'] = 'Radio'
                    v_sys = (source['v_rad'] * u.m / u.s).to(u.km / u.s).value
                    spec_z = ''
                    z_label = ''
                elif 'v_opt' in source.colnames:
                    v_sys = (source['v_opt'] * u.m / u.s).to(u.km / u.s).value
                    spec_z = (source['v_opt'] * u.m / u.s / const.c).decompose()
                    z_label = r"$z_\mathrm{{{0:s}}}$ = {1:.5f}".format(spec_line['name'], spec_z.value)
                    if spec_line['label']:
                        z_label = r"$z_\mathrm{{{0:s}}}$ = {1:.5f}".format(spec_line['label'], spec_z.value)
                else:
                    v_sys = (source['v_app'] * u.m / u.s).to(u.km / u.s).value
                    spec_z = (source['v_app'] * u.m / u.s / const.c).decompose()
                    z_label = r"$z_\mathrm{{app}}$ = {:.5f}".format(spec_z.value)
                    if spec_line['label']:
                        z_label = r"$z_\mathrm{{{0:s}}}$ = {1:.5f}".format(spec_line['label'], spec_z.value)
                # Calculate spectral axes quantities for plotting. Force velocity column to common name.
                spec = ascii.read(specfile)
                for old_col, new_col in zip(spec.colnames, col_names[:len(spec.colnames)]):
                    spec.rename_column(old_col, new_col)
                optical_velocity = (spec['velo'] * u.m / u.s).to(u.km / u.s).value
                if both == True:
                    spec2 = ascii.read(specfile2)
                    for old_col, new_col in zip(spec2.colnames, col_names[:len(spec2.colnames)]):
                        spec2.rename_column(old_col, new_col)
                    optical_velocity2 = (spec2['velo'] * u.m / u.s).to(u.km / u.s).value
                maskmin = (spec['velo'][spec['chan'] == source['z_min']] * u.m / u.s).to(u.km / u.s,
                                                                                         equivalencies=spec_line['convention']).value
                maskmax = (spec['velo'][spec['chan'] == source['z_max']] * u.m / u.s).to(u.km / u.s,
                                                                                         equivalencies=spec_line['convention']).value
        except FileNotFoundError:
            logger.warning("\tNo existing _specfull.txt file. Perhaps there is no cube or mask to generate one, or need to specify original.")
            fig2, ax2_spec, outfile2 = None, None, None
            return fig2, ax2_spec, outfile2

        # Get spec units (Jy or Jy/beam) to check whether the division by the beam area has been made
        ll = 0
        while not ('f_sum' in spec.meta['comments'][ll] and 'chan' in spec.meta['comments'][ll] and
                'n_pix' in spec.meta['comments'][ll]):
            ll += 1
        specunits = (spec.meta['comments'][ll+1].split()[spec.meta['comments'][ll].split().index('f_sum')])

        if specunits == 'Jy/beam':
            flux_dens = spec['f_sum'] / cube_params['pix_per_beam']
            if both == True: flux_dens2 = spec2['f_sum'] / cube_params['pix_per_beam']
        elif specunits == 'Jy':
            flux_dens = spec['f_sum']
            if both == True: flux_dens2 = spec2['f_sum'] 
        y_error = source['rms'] * np.sqrt(spec['n_pix'] / cube_params['pix_per_beam'])
        if both == True: y_error2 = source['rms'] * np.sqrt(spec2['n_pix'] / cube_params['pix_per_beam'])

        # Could be more clever about picking the size of the figure when there are a lot of channels. Leave for later.
        if original or len(spec) >= long_format:
            fig2 = plt.figure(figsize=(14, 4))
        else:
            fig2 = plt.figure(figsize=(9, 4))

        ax2_spec = fig2.add_subplot(111)
        ax2_spec.plot([np.min(optical_velocity) - 10, np.max(optical_velocity) + 10], [0, 0], '--', color='gray')
        # If there are lots of channels, don't plot errors (too crowded and can tell from noise.) Cut off currently arbitrary.
        if len(spec) <= 100:
            opt_vel, f_sum, y_err = make_hist_arr(xx=optical_velocity, yy=flux_dens, yy_err=y_error)
            ax2_spec.errorbar(opt_vel, f_sum, elinewidth=0.75, yerr=y_err, capsize=1, label='aperture')
            if both == True:
                opt_vel2, f_sum2, y_err2 = make_hist_arr(xx=optical_velocity2, yy=flux_dens2, yy_err=y_error2)
                ax2_spec.errorbar(opt_vel2, f_sum2, elinewidth=0.75, yerr=y_err2, capsize=1, ls='--', label='masked')
        elif len(spec) <= 200:
            opt_vel, f_sum, y_err = make_hist_arr(xx=optical_velocity, yy=flux_dens, yy_err=y_error * 0)
            ax2_spec.errorbar(opt_vel, f_sum, elinewidth=0.75, yerr=y_err, capsize=0)
            if both == True:
                opt_vel2, f_sum2, y_err2 = make_hist_arr(xx=optical_velocity2, yy=flux_dens2, yy_err=y_error2 * 0)
                ax2_spec.errorbar(opt_vel2, f_sum2, elinewidth=0.75, yerr=y_err2, capsize=0, ls='--')
        else:
            logger.info("\tInput *_specfull.txt is >=200 channels; expanding figure, not including error bars (noise should be indicative).")
            ax2_spec.plot(optical_velocity, flux_dens)
            if both == True: 
                ax2_spec.plot(optical_velocity2, flux_dens2)
        ax2_spec.text(0.05, 0.90, z_label, ha='left', va='center', transform=ax2_spec.transAxes, color='black', fontsize=17)
        # ax2_spec.text(0.5, 0.06, v_sys_label, ha='center', va='center', transform=ax2_spec.transAxes, color='black', fontsize=17)
        ax2_spec.set_title(source['name'] + id_label, fontsize=20)
        ax2_spec.set_xlim(np.min(optical_velocity) - 5, np.max(optical_velocity) + 5)
        ax2_spec.set_ylabel("Integrated Flux [Jy]", fontsize=17)
        if both == True: ax2_spec.legend(fontsize=15, loc='best', bbox_to_anchor=(0.72, 0.6, 0.27, 0.38), bbox_transform=ax2_spec.transAxes)
        if 'freq' in source.colnames:
            ax2_spec.set_xlabel("Rest frame velocity [km/s]", fontsize=17)
        elif spec_line['rad_opt'] == 'Optical':
            ax2_spec.set_xlabel("{} cz [km/s]".format(cube_params['spec_sys'].capitalize()), fontsize=17)
        else:
            ax2_spec.set_xlabel("{} {} Recessional Velocity [km/s]".format(cube_params['spec_sys'].capitalize(), 
                                                                           spec_line['rad_opt']), fontsize=17)
        ax2_spec.tick_params(axis='both', which='major', labelsize=16, length=5, width=1.8)
        ax2_spec.autoscale(False)
        if not original or len(spec) < long_format:
            ax2_spec.xaxis.set_major_locator(plt.MaxNLocator(7))
        if 'freq' in source.colnames:
            ax2b_spec = ax2_spec.twiny()
            freq1 = (spec['freq'][-1] * u.Hz).to(u.MHz)
            freq2 = (spec['freq'][0] * u.Hz).to(u.MHz)
            ax2b_spec.set_xlabel('{} Frequency [MHz]'.format(cube_params['spec_sys']), fontsize=17)
            if freq1 >= 2*u.GHz:
                freq1 = freq1.to(u.GHz)
                freq2 = freq2.to(u.GHz)
                ax2b_spec.set_xlabel('{} Frequency [GHz]'.format(cube_params['spec_sys']), fontsize=17)
            ax2b_spec.set_xlim(freq1.value, freq2.value)
            ax2b_spec.tick_params(labelsize=16, length=5, width=1.8)
            ax2b_spec.ticklabel_format(style='plain', useOffset=False)
            if not original or len(spec) < long_format:
                ax2b_spec.xaxis.set_major_locator(plt.MaxNLocator(7))
        spectrumJy = spec["f_sum"] / cube_params['pix_per_beam']
        galspec_max = np.nanmax(spectrumJy[np.where(spec['chan'] == source['z_min'])[0][0]:
                                           np.where(spec['chan'] == source['z_max'])[0][0]+1])
        # Minimum within mask could be positive or negative, but to consider values around 0.
        galspec_min = -1 * np.abs(np.nanmin(spectrumJy[np.where(spec['chan'] == source['z_min'])[0][0]:
                                                       np.where(spec['chan'] == source['z_max'])[0][0]+1])).value

        # Plot limit of SoFiA mask
        ymin, ymax = ax2_spec.get_ylim()
        ax2_spec.plot([maskmin, maskmin], [0.95*ymin, 0.95*ymax], ':', color='gray')
        ax2_spec.plot([maskmax, maskmax], [0.95*ymin, 0.95*ymax], ':', color='gray')

        ax2_spec.plot([v_sys, v_sys], np.array([-0.05, 0.05])*(ymax-ymin), color='gray')

    else:
        logger.warning('\t{} already exists. Will not overwrite.'.format(outfile2))
        fig2, ax2_spec, outfile2 = None, None, None

    return fig2, ax2_spec, outfile2


# Make SoFiA masked spectrum plot (no noise):
def make_spec(source, src_basename, cube_params, spec_line=None, suffix='png', id_label='', overwrite=False):

    outfile1 = src_basename.replace('cubelets', 'figures') + '_{}_spec.{}'.format(source['id'], suffix)
    # For estimating position of z_w20, z_w50, z_wm50 which are given in pixel space:
    fits_file = src_basename + '_{}_cube.fits'.format(source['id'])

    # Possible SoFiA column names (new columns appended at the end; SoFiA 2.7 has 4 cols, SoFiA 2.8 has 5 cols)
    col_names = ['chan', 'col2', 'f_sum', 'n_pix', 'f_peak']

    if os.path.isfile(outfile1) and overwrite == True:
        logger.warning('\tRemoving existing file: {}'.format(outfile1))
        subprocess.run(['rm', '-rf', '{}'.format(outfile1)])

    if not os.path.isfile(outfile1):

        try:
            logger.info("\tMaking SoFiA masked spectrum plot.")
            if 'freq' in source.colnames:
                col_names[col_names.index('col2')] = 'freq'
                # Calculate source redshift for labels if line is known/recognized
                if spec_line['name'] == 'Unknown':
                    z_label = ''
                else:
                    spec_z = (spec_line['restfreq'].to(u.Hz) - source['freq'] * u.Hz) / (source['freq'] * u.Hz).decompose()
                    z_label = r"$z_\mathrm{{{0:s}}}$ = {1:.5f}".format(spec_line['name'], spec_z.value)
                    if spec_line['label']:
                        z_label = r"$z_\mathrm{{{0:s}}}$ = {1:.5f}".format(spec_line['label'], spec_z.value)
                # SoFiA-2 puts out frequency w20/w50 in Hz units
                w50_vel = (const.c * source['w50'] / (source['freq'])).to(u.km/u.s).value
                w20_vel = (const.c * source['w20'] / (source['freq'])).to(u.km/u.s).value
                # Calculate spectral axes quantities for plotting
                spec = ascii.read(src_basename + '_{}_spec.txt'.format(source['id']))
                for old_col, new_col in zip(spec.colnames, col_names[:len(spec.colnames)]):
                    spec.rename_column(old_col, new_col)
                optical_velocity = (source['freq'] - spec['freq'])/spec['freq'] * const.c.to(u.km/u.s).value
                v_sys = 0
                if 'z_w20' in source.colnames:
                    z_w20 = chan2freq(source['z_w20'], fits_file)
                    z_w20_vel = ((source['freq'] * u.Hz - z_w20) / source['freq'] * const.c.to(u.km / u.s)).value
                    w20_min_vel = z_w20_vel - ((source['w20'] * u.Hz / 2) / (source['freq'] * u.Hz) * const.c.to(u.km / u.s)).value
                    w20_max_vel = z_w20_vel + ((source['w20'] * u.Hz / 2) / (source['freq'] * u.Hz) * const.c.to(u.km / u.s)).value
            else:
                col_names[col_names.index('col2')] = 'velo'
                # Calculate source quantities for labels
                if 'v_rad' in source.colnames:
                    spec_line['rad_opt'] = 'Radio'
                    v_sys = (source['v_rad'] * u.m / u.s).to(u.km / u.s).value
                    spec_z = ''
                    z_label = ''
                elif 'v_opt' in source.colnames:
                    v_sys = (source['v_opt'] * u.m / u.s).to(u.km / u.s).value
                    spec_z = (source['v_opt'] * u.m / u.s / const.c).decompose()
                    z_label = r"$z_\mathrm{{{0:s}}}$ = {1:.5f}".format(spec_line['name'], spec_z.value)
                    if spec_line['label']:
                        z_label = r"$z_\mathrm{{{0:s}}}$ = {1:.5f}".format(spec_line['label'], spec_z.value)
                else:
                    v_sys = (source['v_app'] * u.m / u.s).to(u.km / u.s).value
                    spec_z = (source['v_app'] * u.m / u.s / const.c).decompose()
                    z_label = r"$z_\mathrm{{{0:s}}}$ = {1:.5f}".format(spec_line['name'], spec_z.value)
                    if spec_line['label']:
                        z_label = r"$z_\mathrm{{{0:s}}}$ = {1:.5f}".format(spec_line['label'], spec_z.value)
                # SoFiA-2 puts out velocity w20/w50 in pixel units. https://github.com/SoFiA-Admin/SoFiA-2/issues/63
                w50_vel = (source['w50'] * u.m / u.s).to(u.km / u.s).value
                w20_vel = (source['w20'] * u.m / u.s).to(u.km / u.s).value
                # Calculate spectral axes quantities for plotting. Force velocity column to common name.
                spec = ascii.read(src_basename + '_{}_spec.txt'.format(source['id']))
                for old_col, new_col in zip(spec.colnames, col_names[:len(spec.colnames)]):
                    spec.rename_column(old_col, new_col)
                optical_velocity = (spec['velo'] * u.m / u.s).to(u.km / u.s).value
                if 'z_w20' in source.colnames:
                    z_w20 = chan2vel(source['z_w20'], fits_file)
                    w20_min_vel = (z_w20 - source['w20'] * u.m / u.s / 2).to(u.km / u.s).value
                    w20_max_vel = (z_w20 + source['w20'] * u.m / u.s / 2).to(u.km / u.s).value
            if 'snr' in source.colnames:
                v_sys_label = "$W_{{20}}$ = {} km/s,  SNR = {:.1f}".format(int(w20_vel), source['snr'])
            else:
                v_sys_label = "$W_{{20}}$ = {} km/s".format(int(w20_vel))

        except FileNotFoundError:
            logger.warning("\tNo *_spec.txt file.")
            fig1, ax1_spec, outfile1 = None, None, None
            return fig1, ax1_spec, outfile1

        # Get spec units (Jy or Jy/beam) to check whether the division by the beam area has been made
        ll = 0
        while not ('f_sum' in spec.meta['comments'][ll] and 'chan' in spec.meta['comments'][ll] and
                   'n_pix' in spec.meta['comments'][ll]):
            ll += 1
        specunits = (spec.meta['comments'][ll+1].split()[spec.meta['comments'][ll].split().index('f_sum')])

        fig1 = plt.figure(figsize=(8, 4))
        ax1_spec = fig1.add_subplot(111)
        ax1_spec.plot([np.min(optical_velocity) - 10, np.max(optical_velocity) + 10], [0, 0], '--', color='gray')
        y_error = source['rms'] * np.sqrt(spec['n_pix'] / cube_params['pix_per_beam'])
        if specunits == 'Jy/beam':
            opt_vel, f_sum, y_err = make_hist_arr(xx=optical_velocity, yy=spec['f_sum'] / cube_params['pix_per_beam'], 
                                                  yy_err=y_error)
            ax1_spec.errorbar(opt_vel, f_sum, elinewidth=0.75, yerr=y_err, capsize=1)
        elif specunits == 'Jy':
            opt_vel, f_sum, y_err = make_hist_arr(xx=optical_velocity, yy=spec['f_sum'], yy_err=y_error)
            ax1_spec.errorbar(opt_vel, f_sum, elinewidth=0.75, yerr=y_err, capsize=1)
        ax1_spec.text(0.05, 0.90, z_label, ha='left', va='center', transform=ax1_spec.transAxes, color='black', fontsize=17)
        ax1_spec.text(0.5, 0.06, v_sys_label, ha='center', va='center', transform=ax1_spec.transAxes, color='black', fontsize=17)
        ax1_spec.set_title(source['name'] + id_label, fontsize=20)
        ax1_spec.set_xlim(np.min(optical_velocity) - 5, np.max(optical_velocity) + 5)
        ax1_spec.set_ylabel("Integrated Flux [Jy]", fontsize=17)
        if 'freq' in source.colnames:
            ax1_spec.set_xlabel("Rest frame velocity [km/s]", fontsize=17)
        elif spec_line['rad_opt'] == 'Optical':
            ax1_spec.set_xlabel("{} cz [km/s]".format(cube_params['spec_sys'].capitalize()), fontsize=17)
        else:
            ax1_spec.set_xlabel("{} {} Recessional Velocity [km/s]".format(cube_params['spec_sys'].capitalize(), 
                                                                           spec_line['rad_opt']), fontsize=17)
        ax1_spec.tick_params(axis='both', which='major', labelsize=16, length=5, width=1.8)
        ax1_spec.autoscale(False)
        ax1_spec.xaxis.set_major_locator(plt.MaxNLocator(7))
        if 'freq' in source.colnames:
            ax1b_spec = ax1_spec.twiny()
            freq1 = (spec['freq'][-1] * u.Hz).to(u.MHz)
            freq2 = (spec['freq'][0] * u.Hz).to(u.MHz)
            ax1b_spec.set_xlabel('{} Frequency [MHz]'.format(cube_params['spec_sys']), fontsize=17)
            if freq1 >= 2*u.GHz:
                freq1 = freq1.to(u.GHz)
                freq2 = freq2.to(u.GHz)
                ax1b_spec.set_xlabel('{} Frequency [GHz]'.format(cube_params['spec_sys']), fontsize=17)
            ax1b_spec.set_xlim(freq1.value, freq2.value)
            ax1b_spec.ticklabel_format(style='plain', useOffset=False)
            ax1b_spec.tick_params(labelsize=16, length=5, width=1.8)
            ax1b_spec.xaxis.set_major_locator(plt.MaxNLocator(7))
        # Plot limit of w20 width
        ymin, ymax = ax1_spec.get_ylim()
        if 'z_w20' in source.colnames:
            ax1_spec.plot([w20_min_vel, w20_min_vel], [0.95*ymin, 0.95*ymax], ':', color='red')
            ax1_spec.plot([w20_max_vel, w20_max_vel], [0.95*ymin, 0.95*ymax], ':', color='red')
        ax1_spec.plot([v_sys, v_sys], np.array([-0.05, 0.05])*(ymax-ymin), color='gray')
    else:
        logger.warning('\t{} already exists. Will not overwrite.'.format(outfile1))
        fig1, ax1_spec, outfile1 = None, None, None

    return fig1, ax1_spec, outfile1


def main(source, src_basename, original=None, spec_line=None, suffix='png', beam=None, noid=False, overwrite=False):

    logger.info("\tStart making spectral profiles")
    id_label = ''
    if (source['id'] != 0) and (not noid):
        id_label = ', #{}'.format(source['id'])

    # Get beam information from the source cubelet
    try:
        cube_params = get_info(src_basename + '_{}_cube.fits'.format(source['id']), beam)
    except FileNotFoundError:
        try:
            cube_params = get_info(src_basename + '_{}_mom0.fits'.format(source['id']), beam)
        except FileNotFoundError:
            logger.error("\tNo cubelet or mom0 to match source {}."
                  " Can't determine coordinate system to plot spectrum.\n".format(source['id']))
            return

    # Make plot of SoFiA masked spectrum
    fig1, ax1_spec, outfile1 = make_spec(source, src_basename, cube_params, spec_line=spec_line, suffix=suffix,
                                         id_label=id_label, overwrite=overwrite)

    # Make text file of spectrum with noise; use full frequency range of original cube if provided:
    # Can be a bit more precise here in the output options/specification.
    sofia_aper_spec = src_basename + '_{}_spec_aperture.txt'.format(source['id'])
    specfull_file = src_basename.replace('cubelets', 'figures') + '_{}_specfull.txt'.format(source['id'])
    if original or (overwrite and (not os.path.isfile(sofia_aper_spec))) or \
                   ((not os.path.isfile(sofia_aper_spec)) and (not os.path.isfile(specfull_file))):
        get_noise_spec(source, src_basename, cube_params, original, overwrite=overwrite)

    # Make plot of spectrum with noise
    fig2, ax2_spec, outfile2 = make_spec_aper(source, src_basename, cube_params, original, spec_line=spec_line,
                                             suffix=suffix, both=False, id_label=id_label, overwrite=overwrite)
    if outfile1 and outfile2:
        fig3, ax3_spec, outfile3 = make_spec_aper(source, src_basename, cube_params, original, spec_line=spec_line,
                                                 suffix=suffix, both=True, id_label=id_label, overwrite=overwrite)
        ymin = min([ax1_spec.get_ylim()[0], ax2_spec.get_ylim()[0]])
        ymax = max([ax1_spec.get_ylim()[1], ax2_spec.get_ylim()[1]])
        ax1_spec.set_ylim([ymin, ymax])
        ax2_spec.set_ylim([ymin, ymax])
        if outfile3: ax3_spec.set_ylim([ymin, ymax])
    else:
        outfile3 = None
    if outfile1:
        fig1.savefig(outfile1, bbox_inches='tight')
    if outfile2:
        fig2.savefig(outfile2, bbox_inches='tight')
    if outfile3:
        fig3.savefig(outfile3, bbox_inches='tight')
    plt.close('all')

    logger.info("\tDone making spectral profiles.")

    return


if __name__ == '__main__':
    pass
    # main(source, src_basename, original=None, suffix='png')
