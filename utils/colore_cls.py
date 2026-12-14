from glob import glob
import os
import re

import numpy as np
import healpy as hp
from astropy.io import fits

from utils.binning import hybrid_bin_cls

# =============================================================================
# PRINTING / TERMINAL OUTPUT
# =============================================================================

def print_section(title):
    """Print a formatted section header."""
    print('\n' + '=' * 60)
    print(f'  {title}')
    print('=' * 60)


def print_step(message):
    """Print a progress step without a newline."""
    print(f'      {message:<45}', end='')


def print_step_step(message):
    """Print a progress step with a newline."""
    print(f'      - {message}')


def print_done():
    """Mark the current progress step as completed."""
    print('done')


def print_output(filename):
    """Print an output filename."""
    print(f'      -> {filename}')


################################################################################
#                                                                              #
#   COMMON FUNCTIONS SECTION                                                   #
#   ------------------------------------------------------------------------   #
#   The functions below handle common tasks such as merging source catalogs,   #
#   and saving results.                                                        #
#                                                                              #
################################################################################


def merge_sources_catalogs(sources_prefix, out_dir, filename, zmean, dz, sigma_z, seed=0):
    '''
    Merge and store all CoLoRe source catalogs sharing the same prefix into a single
    catalog of RA, DEC and Z.

    Example
    -------
    sources_prefix = 'sources_folder/out_srcs_s1'

    matches:
        out_srcs_s1_0.fits
        out_srcs_s1_1.fits
        ...
    '''

    print_step(f'Merging source catalogs ...')

    # Get all source catalogs matching the prefix
    files = sorted(glob(f'{sources_prefix}_*.fits'))

    if not files:
        raise FileNotFoundError(f'No source catalogs found matching {sources_prefix}_*.fits')

    ra_list, dec_list, z_list = [], [], []

    # Loop over the files and read the RA, DEC, and Z_COSMO columns
    for file in files:
        cat = fits.getdata(file, ext=1)
        ra_list.append(cat['RA'])
        dec_list.append(cat['DEC'])
        z_list.append(cat['Z_COSMO'])

    Z_true = np.concatenate(z_list)
    
    print_done()
    print_step_step(f'{len(files)} catalogs with {len(Z_true)} sources.')

    # Create the output directory if it doesn't exist
    os.makedirs(out_dir, exist_ok=True)
    # Store which n(z) files have been saved for later reference
    nz_saved = [] 

    # Store redshift distribution n(z) for the entire galaxy sample if it doesn't already exist
    full_filename = re.sub(r'_bin\d+$', '', filename)  # Remove a trailing _bin followed by digits, if present
    if not os.path.exists(f'{out_dir}/nz_{full_filename}.npz'):
        print_step_step('Storing n(z) for full galaxy sample.')
        Nz_all, z_edges_all = np.histogram(Z_true, bins='fd') # Binning the redshift distribution with optimal nbins
        z_bin_width_all = z_edges_all[1] - z_edges_all[0]  # Bin width
        z_hist_all = 0.5 * (z_edges_all[1:] + z_edges_all[:-1])  # Bin centers
        np.savez_compressed(f'{out_dir}/nz_{full_filename}.npz', z_nz=z_hist_all, nz=Nz_all/z_bin_width_all, z_max=Z_true.max(), z_min=Z_true.min(), z_mean=np.mean(Z_true))
        nz_saved.append(f'{out_dir}/nz_{full_filename}.npz')

    # Check if all tomographic parameters are provided
    run_tomography = (zmean is not None) and (sigma_z is not None) and (dz is not None)

    # Create the tomographic redshift bin by adding Gaussian noise to true redshifts and filtering out sources outside the bin
    if run_tomography:
        print_step_step(f'Running tomographic binning with z_mean={zmean}, sigma_z={sigma_z}, dz={dz}.')

        # Define the redshift bin edges for the photometric mask
        Z_min_bin = zmean - dz / 2
        Z_max_bin = zmean + dz / 2
        rng = np.random.default_rng(seed)  # Use a random number generator with a fixed seed for reproducibility
        Z_photo = rng.normal(loc=Z_true, scale=sigma_z, size=len(Z_true))  # add Gaussian noise to the redshifts
        mask = (Z_photo > Z_min_bin) & (Z_photo < Z_max_bin)  # filter out sources for the bin

        RA = np.concatenate(ra_list)[mask]
        DEC = np.concatenate(dec_list)[mask]
        Z = Z_true[mask]

        # Store redshift distribution n(z) for the tomographic bin if it doesn't already exist
        if not os.path.exists(f'{out_dir}/nz_{filename}.npz'):
            print_step_step("Storing n(z) for tomographic bin.")
            Nz, z_edges = np.histogram(Z, bins='fd')  # Binning the redshift distribution with optimal nbins
            z_bin_width = z_edges[1] - z_edges[0]  # Bin width
            z_hist = 0.5 * (z_edges[1:] + z_edges[:-1])  # Bin centers
            np.savez_compressed(f'{out_dir}/nz_{filename}.npz', z_nz=z_hist, nz=Nz/z_bin_width, z_max=Z.max(), z_min=Z.min(), z_mean=Z.mean(), z_std=Z.std(), dz=dz, sigma_z=sigma_z)
            nz_saved.append(f'{out_dir}/nz_{filename}.npz')
        
    else:
        # If parameters are missing, bypass noise addition and keep the entire distribution
        print_step_step('No tomographic binning. Using all sources.')

        RA = np.concatenate(ra_list)
        DEC = np.concatenate(dec_list)
        Z = Z_true

    return RA, DEC, Z, nz_saved


################################################################################
#                                                                              #
#   CMB LENSING AUTO-SPECTRUM SECTION                                          #
#   ------------------------------------------------------------------------   #
#   The functions below handle merging source catalogs, building HEALPix maps,   #
#   computing the CMB Lensing auto-power spectrum (shot-noise subtraction), and  #
#   saving rebinned Cls.                                                       #
#                                                                              #
################################################################################


def compute_cls_kk(kappa_map, noise_map, lmax, return_raw_cls=False, noise_seed=None):
    '''
    Compute the CMB lensing auto-spectrum

    noise_seed : seed for the Gaussian reconstruction-noise realization. Required when noise_map is given,
                 and it must differ between boxes (e.g. the box's CoLoRe seed) so that the noise realizations
                 are independent and average down when the Cls are averaged over the ensemble.
    '''
    # Read the kappa map
    m_k = hp.read_map(kappa_map, hdu=1)
    fsky = 1  # full sky for the moment

    # Get the map resolution
    nside = hp.get_nside(m_k)
    lmax_map = 3 * nside - 1

    effective_lmax = lmax_map if lmax is None else lmax

    if effective_lmax > lmax_map:
        raise ValueError(f"lmax ({effective_lmax}) exceeds maximum allowed: (3 * NSIDE) - 1 = {lmax_map}.")

    print(f"    Kappa map    : {kappa_map}")

    if noise_map is not None:
        lmax_nl, nl_kk = np.loadtxt(noise_map, unpack=True)
        if effective_lmax > lmax_nl.max():
            raise ValueError(f"Noise map lmax ({lmax_nl}) must be >= {effective_lmax}.")
        if noise_seed is None:
            raise ValueError("noise_seed is required when noise_map is given (use a different seed per box, e.g. the CoLoRe seed).")
        print(f"    Noise map    : {noise_map}")
        print(f"    Noise seed   : {noise_seed}")

    lmax_display = f"{lmax_map} (lmax_kappa_map)" if lmax is None else f"{lmax}"
    print(f"    NSIDE        : {nside}")
    print(f"    lmax         : {lmax_display}\n")


    # Add a realization of the reconstruction noise if provided
    if noise_map is not None:

        nl_kk_match = nl_kk[:effective_lmax + 1]

        # Generate a Gaussian noise realization and add it to the map
        np.random.seed(noise_seed)  # per-box seed: independent noise between boxes, reproducible for each box
        noise_map = hp.synfast(nl_kk_match, nside=nside, lmax=effective_lmax)
        m_k = m_k + noise_map

    else:
        nl_kk_match = np.zeros(effective_lmax + 1)

    # Compute the power spectrum of the kappa map
    print_step('Computing Cls ...')
    cl_kk = hp.anafast(m_k, lmax=effective_lmax)  # get the power spectrum Cls
    print_done()
    cl_kk_signal = cl_kk - nl_kk_match
    ell = np.arange(len(cl_kk))  # corresponding multipole moments
    var_kk = (2 / ((2*ell + 1)*fsky)) * (cl_kk_signal + nl_kk_match)**2   # variance on the Cls, assuming Gaussianity and no CMB lensing noise

    if return_raw_cls:
        return ell, cl_kk_signal, np.sqrt(var_kk), nside, cl_kk
    else:
        return ell, cl_kk_signal, np.sqrt(var_kk), nside


def save_rebinned_cls_kk(kappa_map, noise_map, lmin, lmax, nbins, out_dir, noise_seed=None):
    '''
    Read the kappa map from the specified CoLoRe box, compute the power spectrum, rebin it into logarithmic bins, and save the rebinned Cls and their errors to .npy files.
    '''

    print_section('CMB lensing auto-spectrum')

    # Read the kappa map and compute the power spectrum
    ell, cl_kk, err_kk, nside = compute_cls_kk(kappa_map, noise_map, lmax=lmax, noise_seed=noise_seed)

    print_step(f'Rebinning into {nbins} bins ...')
    ell_log, cl_kk_log, err_kk_log = hybrid_bin_cls(ell, cl_kk, err_kk, nbins=nbins, ell_min=lmin, ell_max=lmax)
    print_done()
    print_step_step(f"lmax: {lmax if lmax is not None else 'lmax_kappa_map'} / lmin: {lmin} / nbins: {nbins}")

    # Save the rebinned Cls and their errors to .npy files
    print_step('Saving results ...')
    os.makedirs(out_dir, exist_ok=True)
    cl_path = f'{out_dir}/cl_kk' if noise_map is None else f'{out_dir}/cl_kk_noise'
    if noise_map is None:
        np.savez(f'{cl_path}.npz', ells=ell, cls=cl_kk, err=err_kk, nside=nside)
        np.savez(f'{cl_path}_log.npz', ells=ell_log, cls=cl_kk_log, err=err_kk_log, nside=nside)
    else:
        # also store the seed of the noise realization for provenance
        np.savez(f'{cl_path}.npz', ells=ell, cls=cl_kk, err=err_kk, nside=nside, noise_seed=noise_seed)
        np.savez(f'{cl_path}_log.npz', ells=ell_log, cls=cl_kk_log, err=err_kk_log, nside=nside, noise_seed=noise_seed)
    print_done()

    print_output(f'{cl_path}.npz')
    print_output(f'{cl_path}_log.npz')


################################################################################
#                                                                              #
#   SOURCES AUTO-SPECTRUM SECTION                                              #
#   ------------------------------------------------------------------------   #
#   The functions below handle merging source catalogs, building HEALPix maps, #
#   computing the sources auto-power spectrum (shot-noise subtraction), and    #
#   saving rebinned Cls.                                                       #
#                                                                              #
################################################################################


def compute_cls_ss(sources_prefix, nside, lmax, zmean, dz, sigma_z, out_dir, filename):
    '''
    Computes the sources clustering auto-spectrum, substracting shot noise
    '''

    # Choose resolution
    lmax_nside = nside * 3 - 1  # maximum multipole for the map, set by the HEALPix resolution

    print(f"    Sources      : {sources_prefix}")
    print(f"    NSIDE        : {nside}")
    if lmax is not None:
        print(f"    lmax         : {lmax}\n")
        if lmax > lmax_nside:
            raise ValueError('lmax is too big to compute the Cls. Maximum multipole allowed: lmax = (3 * NSIDE) - 1')
    else:
        print(f"    lmax         : {lmax_nside} (lmax_nside)\n")

    # Merge sources catalogs
    ra, dec, _, nz_saved = merge_sources_catalogs(sources_prefix, out_dir, filename, zmean=zmean, dz=dz, sigma_z=sigma_z)

    # Convert coordinates
    theta = np.radians(90.0 - dec)   # colatitude
    phi   = np.radians(ra)  # longitude

    # Pixel indices
    pix = hp.ang2pix(nside, theta, phi)

    # Count sources per pixel
    npix = hp.nside2npix(nside)
    counts = np.bincount(pix, minlength=npix)
    
    # Mean counts per pixel for pixel
    mean_counts = np.mean(counts)
    print_step_step(f"Mean counts/pixel for nside: {mean_counts:.2f}")

    # Compute the overdensity map (delta) for pixels with counts > 0
    delta = counts / mean_counts - 1.0

    print_step('Computing Cls ...')
    cl_ss = hp.anafast(delta, lmax=lmax_nside if lmax is None else lmax)  # compute the auto power spectrum of the overdensity map
    print_done()

    # compute the effective sky fraction and number density for shot noise calculation
    fsky = 1.0  # full sky so far, otherwise 1.0 * np.sum(mask) / npix
    nbar_sr = np.sum(counts) / (4*np.pi*fsky)
    shot_noise = 1.0 / nbar_sr

    # subtract shot noise from the auto-spectrum to get an estimate of the signal
    ell = np.arange(len(cl_ss))  # corresponding multipole moments
    cl_ss_signal = cl_ss - shot_noise
    var_ss  = (2 / ((2*ell + 1)*fsky)) * (cl_ss)**2   # variance on the Cls, assuming Gaussianity

    return ell, cl_ss_signal, np.sqrt(var_ss), shot_noise, nz_saved


def save_rebinned_cls_ss(sources_prefix, nside, lmin, lmax, zmean, dz, sigma_z, nbins, out_dir, filename):
    '''
    Read the sources catalogs from the specified folder, compute the power spectrum, rebin it into logarithmic bins, and save the rebinned Cls and their errors to .npy files.
    '''

    print_section('Sources clustering auto-spectrum')

    # Read the sources power spectrum and compute the error bars assuming Gaussianity and no CMB lensing noise
    ell, cl_ss, err_ss, shot_noise, nz_saved = compute_cls_ss(sources_prefix, nside, lmax, zmean, dz, sigma_z, out_dir, filename)
    print_step(f'Rebinning into {nbins} bins ...')
    ell_log, cl_ss_log, err_ss_log = hybrid_bin_cls(ell, cl_ss, err_ss, nbins=nbins, ell_min=lmin, ell_max=lmax)
    print_done()
    print_step_step(f"lmax: {lmax if lmax is not None else 'lmax_nside'} / lmin: {lmin} / nbins: {nbins}")

    # Save the rebinned Cls and their errors to .npy files
    print_step('Saving results ...')
    np.savez(f'{out_dir}/cl_gg_{filename}', ells=ell, cls=cl_ss, err=err_ss, nside=nside, shot_noise=shot_noise)
    np.savez(f'{out_dir}/cl_gg_{filename}_log', ells=ell_log, cls=cl_ss_log, err=err_ss_log, nside=nside, shot_noise=shot_noise)
    print_done()

    print_output(f'{out_dir}/cl_gg_{filename}.npz')
    print_output(f'{out_dir}/cl_gg_{filename}_log.npz')
    for nz_file in nz_saved:
        print_output(nz_file)


################################################################################
#                                                                              #
#   CMB LENSING X SOURCES CROSS-SPECTRUM SECTION                               #
#   ------------------------------------------------------------------------   #
#   The functions below handle merging source catalogs, building HEALPix maps, #
#   computing the cmb lensing x sources cross-power spectrum (shot-noise subtraction), 
#   and saving rebinned Cls.                                                   #
#                                                                              #
################################################################################


def compute_cls_ks(kappa_map, sources_prefix, lmax, zmean, dz, sigma_z, out_dir, filename):
    '''
    Computes the cmb lensing x sources cross-spectrum, substracting shot noise
    '''

    # Read the kappa map (nside=512 by colore default) and upscale it to input nside
    m_k = hp.read_map(kappa_map, hdu=1)

    # Get the map resolution
    nside = hp.get_nside(m_k)
    lmax_map = 3 * nside - 1  # maximum multipole for the map, set by the HEALPix resolution

    print(f"    Kappa map    : {kappa_map}")
    print(f"    Sources      : {sources_prefix}")
    print(f"    NSIDE        : {nside}")
    if lmax is not None:
        print(f"    lmax         : {lmax}\n")
        if lmax > lmax_map:
            raise ValueError('lmax is too big to compute the Cls. Maximum multipole allowed: lmax = (3 * NSIDE) - 1')
    else:
        print(f"    lmax         : {lmax_map} (lmax_map)\n")

    # Merge sources catalogs
    ra, dec, _, nz_saved = merge_sources_catalogs(sources_prefix, out_dir, filename, zmean=zmean, dz=dz, sigma_z=sigma_z)

    # Convert coordinates
    theta = np.radians(90.0 - dec)   # colatitude
    phi   = np.radians(ra)  # longitude

    # Pixel indices
    pix = hp.ang2pix(nside, theta, phi)

    # Count sources per pixel
    npix = hp.nside2npix(nside)
    counts = np.bincount(pix, minlength=npix)
    
    # Mean counts per pixel for pixel
    mean_counts = np.mean(counts)
    print_step_step(f"Mean counts/pixel for nside: {mean_counts:.2f}")

    # Compute the overdensity map (delta) for pixels with counts > 0
    delta = counts / mean_counts - 1.0

    print_step('Computing Cls ...')
    cl_ks = hp.anafast(m_k, delta, lmax=lmax_map if lmax is None else lmax)  # compute the cross power spectrum
    cl_ss = hp.anafast(delta, lmax=lmax_map if lmax is None else lmax)  # compute the ss auto power spectrum
    cl_kk = hp.anafast(m_k, lmax=lmax_map if lmax is None else lmax)  # compute the kk auto power spectrum
    print_done()

    # compute the effective sky fraction and number density for shot noise calculation
    fsky = 1  # full sky for the moment
    nbar_sr = np.sum(counts) / (4*np.pi*fsky)
    shot_noise = 1.0 / nbar_sr
    nl_kk = 0  # no CMB lensing reconstruction noise here

    # subtract shot noise from the auto-spectrum to get an estimate of the signal
    ell = np.arange(len(cl_ks))  # corresponding multipole moments
    var_ks = (1 / ((2*ell + 1)*fsky)) * ((cl_ks)**2 + (cl_kk + nl_kk)*(cl_ss))

    return ell, cl_ks, np.sqrt(var_ks), nside, shot_noise, nz_saved


def save_rebinned_cls_ks(kappa_map, sources_prefix, lmin, lmax, zmean, dz, sigma_z, nbins, out_dir, filename):
    '''
    Read the sources catalogs from the specified folder, compute the power spectrum, rebin it into logarithmic bins, and save the rebinned Cls and their errors to .npy files.
    '''

    print_section('CMB lensing x sources cross-spectrum')

    # Read the sources power spectrum and compute the error bars assuming Gaussianity and no CMB lensing noise
    ell, cl_ks, err_ks, nside, shot_noise, nz_saved = compute_cls_ks(kappa_map, sources_prefix, lmax, zmean, dz, sigma_z, out_dir, filename)
    print_step(f'Rebinning into {nbins} bins ...')
    ell_log, cl_ks_log, err_ks_log = hybrid_bin_cls(ell, cl_ks, err_ks, nbins=nbins, ell_min=lmin, ell_max=lmax)
    print_done()
    print_step_step(f"lmax: {lmax if lmax is not None else 'lmax_nside'} / lmin: {lmin} / nbins: {nbins}")

    # Save the rebinned Cls and their errors to .npy files
    print_step('Saving results ...')
    np.savez(f'{out_dir}/cl_kg_{filename}', ells=ell, cls=cl_ks, err=err_ks, nside=nside, shot_noise=shot_noise)
    np.savez(f'{out_dir}/cl_kg_{filename}_log', ells=ell_log, cls=cl_ks_log, err=err_ks_log, nside=nside, shot_noise=shot_noise)
    print_done()

    print_output(f'{out_dir}/cl_kg_{filename}.npz')
    print_output(f'{out_dir}/cl_kg_{filename}_log.npz')
    for nz_file in nz_saved:
        print_output(nz_file)