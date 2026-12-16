"""Saving spectra, reading them back, and the instrument and noise models."""
import numpy as np
import pytest
import unyt

import specwizard
from conftest import HI, SI4, uniform_gas

FWHM_PER_SIGMA = 2 * np.sqrt(2 * np.log(2))


# ------------------------------------------------------------------ files
@pytest.mark.parametrize('sightlines', [(0, 1), (3, 12)], ids=['from 0', 'not from 0'])
def test_short_spectra_can_be_read_back(eagle_snapshot, make_wizard, tmp_path, sightlines):
    """Finding 20: the reader looked for a group that the writer does not create."""
    wizard = make_wizard(eagle_snapshot(*uniform_gas(5.)))
    wizard['Output'] = {'directory': str(tmp_path) + '/', 'fname': 'short.hdf5'}
    optical_depth, projection, data = specwizard.GenerateShortSpectra(wizard)
    wizard['Header'] = data['Header']
    output = specwizard.OpticalDepth_IO(wizard=wizard, create=True)
    for nsight in sightlines:
        output.write_shortspectra_to_file({'nsight': nsight, 'Projection': projection,
                                           'OpticaldepthWeighted': optical_depth})
    analysis = specwizard.Analyse_Opticaldepth(specdir=str(tmp_path) + '/', specfile='short.hdf5')
    read = np.asarray(analysis.read_optical_depths()['Value'])
    assert analysis.npix == projection['npix']
    assert read == pytest.approx(np.tile(optical_depth[HI]['Optical depths']['Value'].value, (2, 1)))


def test_full_spectrum_can_be_saved_and_read_back(tmp_path):
    """Finding 21: contaminants, text Info and ions without lines made the writer crash."""
    n = 50
    tau, contaminant = np.linspace(0, 1, n), np.linspace(1, 2, n)
    spectrum = {
        'velocities': np.arange(n) * unyt.km / unyt.s, 'wavelengths': (3500 + np.arange(n)) * unyt.Angstrom,
        'Ions': {HI: {'Optical depths': {'Value': tau * unyt.dimensionless, 'Info': 'plain text'},
                      'lambda0': 1215.6701 * unyt.Angstrom, 'f-value': 0.4164,
                      'Contaminants': {1025.7223: contaminant * unyt.dimensionless, 'Limit_system': np.zeros(n)}},
                 SI4: {'Optical depths': {'Value': np.zeros(n) * unyt.dimensionless, 'Info': ''}}}}
    output = specwizard.OpticalDepth_IO(
        wizard={'Output': {'directory': str(tmp_path) + '/', 'fname': 'full.hdf5'}}, create=False)
    output.write_fullspectrum_to_file(spectrum)
    ions = output.read_fullspectrum_from_file()['Data']
    assert np.asarray(ions['Hydrogen']['H I']['Optical_depths']['Value']) == pytest.approx(tau)
    assert np.asarray(ions['Hydrogen']['H I']['Contaminants']['1025.7223']['Value']) == pytest.approx(contaminant)
    assert 'Si IV' in ions['Silicon']


def test_full_spectrum_keeps_its_metadata(tmp_path):
    n = 5
    spectrum = {'velocities': np.arange(n) * unyt.km / unyt.s, 'wavelengths': np.arange(n) * unyt.Angstrom, 'Ions': {}}
    output = specwizard.OpticalDepth_IO(
        wizard={'Output': {'directory': str(tmp_path) + '/', 'fname': 'full.hdf5'}}, create=False)
    output.write_fullspectrum_to_file(spectrum, metadata={'z_qsr': 3.2, 'lambda_min': 945. * unyt.Angstrom})
    attributes = output.read_fullspectrum_from_file()['Data']['attributes']
    assert attributes['z_qsr'] == 3.2 and attributes['lambda_min'] == 945.


# ------------------------------------------------------------------ instrument
@pytest.fixture
def analysis():
    """Analysis object without a file, on a grid of 401 pixels of 1 km/s."""
    analysis = specwizard.Analyse_Opticaldepth.__new__(specwizard.Analyse_Opticaldepth)
    analysis.vHubble = np.arange(401) * 1.
    return analysis


def line_width(profile, v):
    mean = np.sum(profile * v) / profile.sum()
    return FWHM_PER_SIGMA * np.sqrt(np.sum(profile * (v - mean)**2) / profile.sum())


def test_convolve_has_the_requested_width(analysis):
    """Finding 9: the line-spread function was 1.7 times too wide, and used the removed np.int."""
    flux = np.zeros(401)
    flux[200] = 1.
    profile = analysis.Convolve(flux, 20.)['flux']
    assert profile.sum() == pytest.approx(1., rel=1e-3)
    assert line_width(profile, analysis.vHubble) == pytest.approx(20., rel=1e-2)


def test_add_instrument_gaussian(analysis):
    """Finding 18: it crashed by default and did not normalise the kernel."""
    flux = np.ones(401)
    flux[200] = 0.
    for result in (analysis.add_instrument_gaussian(flux, FWHM_kms=20.),
                   analysis.add_instrument_gaussian(flux, FWHM_kms=20., vx=analysis.vHubble)):
        assert result[[0, -1]] == pytest.approx(1.)                                 # continuum kept at the edges
        assert np.sum(1 - result) == pytest.approx(1., rel=1e-3)                    # equivalent width conserved
        assert line_width(1 - result, analysis.vHubble) == pytest.approx(20., rel=2e-2)


# ------------------------------------------------------------------ noise (finding 19: none of the models worked)
@pytest.mark.parametrize('flux, readout, expected', [(1., 0., 0.02), (0.25, 0., 0.01), (0., 0.03, 0.03)])
def test_gaussian_noise(analysis, flux, readout, expected):
    noisy = analysis.Noise(np.full(100000, flux), SNR=50, sigma_readout=readout, seed=1)
    assert noisy.std() == pytest.approx(expected, rel=0.02)
    assert noisy.mean() == pytest.approx(flux, abs=1e-3)


def test_readout_noise(analysis):
    noisy = analysis.read_out_noise(np.full(100000, 0.5), SNR=50, seed=1)
    assert noisy.mean() == pytest.approx(0.5, abs=1e-3) and noisy.std() == pytest.approx(0.02, rel=0.02)


def test_photon_noise(analysis):
    noisy = analysis.sh_noise(np.full(100000, 0.25), SNR=50, seed=1)
    assert noisy.mean() == pytest.approx(0.25, abs=1e-3) and noisy.std() == pytest.approx(0.01, rel=0.02)


def test_noise_is_reproducible_with_a_seed(analysis):
    flux = np.ones(100)
    for model in (analysis.Noise, analysis.read_out_noise, analysis.sh_noise):
        assert np.array_equal(model(flux, seed=7), model(flux, seed=7))
        assert not np.array_equal(model(flux, seed=7), model(flux, seed=8))
