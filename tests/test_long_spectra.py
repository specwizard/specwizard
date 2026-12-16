"""Building long spectra."""
import copy

import numpy as np
import pytest
import unyt

import specwizard
from conftest import HI, HUBBLE, SI3, SI4, uniform_gas

C_KMS = 299792.458
LYA = 1215.6701


@pytest.fixture
def make_long(eagle_los_dir, make_wizard):
    """Function returning a LongSpectra object for a directory with synthetic LOS files."""
    def build(redshifts=(3.,), ions=(HI,), box=5., **settings):
        directory = eagle_los_dir(redshifts, box)
        parameters = dict(lambda_min=945., lambda_max=6000., dlambda=0.5, z_qsr=3.2, delta_z=0.3, file_dir=directory)
        parameters.update(settings)
        wizard = make_wizard((directory, 'part_los_z{0:.3f}.hdf5'.format(redshifts[0])), snap_type='los', ions=ions,
                             nsight=1, long_spectra=parameters)
        return specwizard.LongSpectra(wizard=wizard)
    return build


def one_segment(long, z):
    """Long spectrum holding a single segment, placed at redshift z. Returns (long spectrum, segment's Wizard)."""
    wizard = copy.deepcopy(long.wizard)
    wizard['z_los'] = {'Value': z}
    return long.do_long_spectra([wizard]), wizard


def empty_spectrum(long, ions):
    """What do_long_spectra prepares before it inserts segments."""
    npix = int(np.log(long.lambda_max / long.lambda_min) * C_KMS)
    long.velocity_array = np.arange(npix) * 1.
    fields = ('Optical depths', 'Velocities', 'Densities', 'Temperatures', 'Metallicities', 'HydrogenDensities')
    return {'Ions': {ion: {**{field: np.zeros(npix) for field in fields}, 'lambda0': 0, 'f-value': 0} for ion in ions}}


def segment(npix, tau, temperature=1e4):
    units = {'Velocities': 'km/s', 'Densities': 'cm**-3', 'HydrogenDensities': 'cm**-3', 'Metallicities': ''}
    fields = {name: {'Value': unyt.unyt_array(np.zeros(npix), unit or 'dimensionless')} for name, unit in units.items()}
    return {**fields, 'Optical depths': {'Value': np.array(tau) * unyt.dimensionless},
            'Temperatures': {'Value': np.full(npix, temperature) * unyt.K}, 'lambda0': LYA, 'f-value': 0.4164}


def box_extent(z, box=5.):
    """Proper size of the box [cMpc/h] times H(z), in km/s."""
    return box / HUBBLE / (1 + z) * 100 * HUBBLE * np.sqrt(0.307 * (1 + z)**3 + 0.693)


def header_at(long, z):
    snapshot = specwizard.ReadData(wizard=copy.deepcopy(long.wizard))
    snapshot.header['Cosmo']['Redshift'] = z
    return snapshot, box_extent(z)


PIXEL = {'Value': unyt.unyt_quantity(1., 'km/s'), 'Info': {'aexp-scale-exponent': 0, 'h-scale-exponent': 0}}


# ------------------------------------------------------------------ choosing the sightlines
def test_only_the_users_files_are_used(make_long):
    """Finding 3: near z = 3.017 the user's sightline was replaced by a hard-coded EAGLE one."""
    long = make_long(redshifts=np.arange(0, 3.5, 0.5), box=50., z_qsr=3.1)
    coven, redshifts = long.create_coven()
    assert min(abs(np.array(redshifts, dtype=float) - 3.017)) < 0.045           # where it used to happen
    assert {wizard['snapshot_params']['directory'] for wizard in coven} == {long.file_dir}


def test_a_fixed_sightline_replaces_exactly_one_segment(make_long, eagle_snapshot):
    """Finding 3: the paper's sightline is now opt-in, through fixed_sightlines."""
    directory, fname = eagle_snapshot(*uniform_gas(5.))
    start = (0.25, 0.75, 0)
    fixed = {'z': 3.017, 'dz': 0.2, 'wizard': {
        'file_type': {'sim_type': 'eagle', 'snap_type': 'snapshot'},
        'snapshot_params': {'directory': directory, 'file': fname},
        'sightline': {'x-axis': 0, 'y-axis': 1, 'z-axis': 2, 'ProjectionStart': start, 'ProjectionLength': 1,
                      'x-position': start[0], 'y-position': start[1], 'z-position': start[2]}}}
    long = make_long(redshifts=np.arange(0, 3.5, 0.5), box=500., fixed_sightlines=[fixed])
    coven, redshifts = long.create_coven()
    replaced = [i for i, wizard in enumerate(coven) if wizard['snapshot_params']['file'] == fname]
    assert len(replaced) == 1
    assert abs(float(redshifts[replaced[0]]) - 3.017) < 0.2
    assert coven[replaced[0]]['sightline']['x-position'] == 0.25


def test_unknown_ion_fractions_option_is_refused(make_long):
    with pytest.raises(ValueError):
        make_long(ion_fractions='simulations')


# ------------------------------------------------------------------ placing the segments
def test_segment_is_rescaled_to_its_redshift(make_long):
    """Finding 22: a z = 3 file placed at z = 2.4 kept its velocity extent of z = 3."""
    _, wizard = one_segment(make_long(), 2.4)
    assert float(wizard['sightline']['Boxkms']['Value'].to('km/s').value) == pytest.approx(box_extent(2.4), rel=1e-3)


@pytest.mark.parametrize('position', [0.2, 0.5, 0.8])
@pytest.mark.parametrize('pixel_kms', [0.5, 1., 2.])
def test_line_is_inserted_at_the_right_wavelength(make_long, position, pixel_kms):
    """Finding 23: the segment was padded by a number of pixels instead of one box length, which stretched it."""
    long = make_long()
    snapshot, box_kms = header_at(long, 3.)
    npix = int(round(box_kms / pixel_kms))
    v = (np.arange(npix) + 0.5) * box_kms / npix
    tau = 2. * np.exp(-0.5 * ((v - position * box_kms) / 15.)**2)
    result = long.insert_in_long_spectra(empty_spectrum(long, [HI]), snapshot, {'pixel_kms': PIXEL, 'npix': npix},
                                         {HI: segment(npix, tau)}, [HI], roll=False)
    inserted = result['Ions'][HI]['Optical depths']
    expected_v = np.log(LYA * 4. / long.lambda_min) * C_KMS + position * box_kms
    centre = np.sum(inserted * (long.velocity_array + 0.5)) / inserted.sum()
    assert centre == pytest.approx(expected_v, abs=1.)
    assert inserted.sum() == pytest.approx(tau.sum() * box_kms / npix, rel=1e-2)


# ------------------------------------------------------------------ which ion fractions
@pytest.mark.parametrize('settings, tau, temperature', [
    ({}, 3., 1e5), ({'ion_fractions': 'simulation'}, 3., 1e5), ({'ion_fractions': 'tables'}, 1., 1e4),
], ids=['default', 'simulation', 'tables'])
def test_all_fields_come_from_the_same_ion_fractions(make_long, settings, tau, temperature):
    """Finding 7: the simulation's optical depth was combined with the tables' temperatures."""
    long = make_long(**settings)
    snapshot, box_kms = header_at(long, 3.)
    npix = int(round(box_kms))
    optical_depth = {HI: segment(npix, np.full(npix, 1.), 1e4), 'SimIons': {HI: segment(npix, np.full(npix, 3.), 1e5)}}
    result = long.insert_in_long_spectra(empty_spectrum(long, [HI]), snapshot, {'pixel_kms': PIXEL, 'npix': npix},
                                         optical_depth, [HI], roll=False)['Ions'][HI]
    middle = np.flatnonzero(result['Optical depths'])[npix // 2]
    assert result['Optical depths'][middle] == pytest.approx(tau, rel=1e-3)
    assert result['Temperatures'][middle] == pytest.approx(temperature, rel=1e-3)
    assert np.all(optical_depth[HI]['Optical depths']['Value'].value == 1.)         # input left alone


# ------------------------------------------------------------------ contaminants, rebinning, Lyman limit
def test_contaminants_are_kept_per_ion(make_long):
    """Finding 16: with Si III and Si IV, the lines of Si III were added to Si IV again."""
    long = make_long(ions=(HI, SI3, SI4))
    spectrum, _ = one_segment(long, 3.)
    spectrum = long.add_contaminants(spectrum)
    silicon4 = spectrum['Ions'][SI4]['Contaminants']
    assert 1206.5 not in silicon4
    strong = spectrum['Ions'][SI4]['Optical depths']['Value'].value.sum()
    expected = strong * (1 + 1402.77291 * 0.254 / (1393.76018 * 0.513))
    assert silicon4['total'].value.sum() == pytest.approx(expected, rel=1e-2)


@pytest.mark.parametrize('lambda_min', [945., 1300., 4000.])
def test_contaminant_position_does_not_depend_on_lambda_min(make_long, lambda_min):
    """The lines were misplaced or lost when the spectrum starts redward of their rest wavelength."""
    long = make_long(ions=(HI, SI4), lambda_min=lambda_min)
    spectrum = long.add_contaminants(one_segment(long, 3.)[0])
    wavelength = spectrum['wavelengths'].value
    for ion, line, weaker_line, strength in ((HI, LYA, 1025.7223, 0.0791 / 0.4164),
                                             (SI4, 1393.76018, 1402.77291, 0.254 / 0.513)):
        strong = spectrum['Ions'][ion]['Optical depths']['Value'].value
        weak = spectrum['Ions'][ion]['Contaminants'][weaker_line].value
        assert weak.sum() == pytest.approx(strong.sum() * strength * weaker_line / line, rel=1e-6)
        ratio = np.average(wavelength, weights=weak) / np.average(wavelength, weights=strong)
        assert ratio == pytest.approx(weaker_line / line, rel=1e-5)                          # 3 km/s


def test_contaminants_beyond_the_spectrum_are_cut_off(make_long):
    """Lyman-beta of a z = 3 segment lies at 4103 A, blueward of this spectrum."""
    long = make_long(lambda_min=4200.)
    contaminants = long.add_contaminants(one_segment(long, 3.)[0])['Ions'][HI]['Contaminants']
    assert contaminants[1025.7223].value.sum() == 0


def test_contaminants_of_an_ion_without_absorption(make_long):
    long = make_long(ions=(HI, SI4))
    spectrum, _ = one_segment(long, 3.)
    spectrum['Ions'][SI4]['Optical depths']['Value'] *= 0
    contaminants = long.add_contaminants(spectrum)['Ions'][SI4]['Contaminants']
    assert contaminants['total'].value.sum() == 0


def test_long_spectrum_starting_redward_of_the_lines(make_long):
    """create_coven crashed if no line was visible at z = 0, and dropped ions for good once they were out of range.
    Here Si IV becomes visible at z = 1.5 and H I at z = 1.9."""
    ions = (HI, SI4)
    long = make_long(redshifts=np.arange(0, 3.5, 0.5), box=50., ions=ions, lambda_min=3500.)
    coven, redshifts = long.create_coven()
    redshifts = np.array(redshifts, dtype=float)
    assert redshifts[0] == pytest.approx(3500. / 1402.77291 - 1, abs=0.06)
    assert redshifts[-1] > 3.1
    for wizard, z in zip(coven, redshifts):
        assert (SI4 in wizard['ionparams']['Ions']) and ((HI in wizard['ionparams']['Ions']) or LYA * (1 + z) < 3500)
    assert long.wizard['ionparams']['Ions'] == list(ions)                              # the user's setting is kept
    spectrum = long.do_long_spectra([coven[0], coven[-1]])
    assert set(spectrum['Ions']) == set(ions)
    assert all(fields['Optical depths']['Value'].max() > 0 for fields in spectrum['Ions'].values())


def test_rebin_to_spectrograph(make_long):
    """Finding 17: rebin_to_spectrograph looked for keys that no longer exist."""
    long = make_long()
    spectrum = long.add_contaminants(one_segment(long, 3.)[0])
    rebinned = long.rebin_to_spectrograph(spectrum)
    assert np.array_equal(rebinned['wavelength'], long.wavelength)
    fine, coarse = spectrum['Ions'][HI]['Optical depths']['Value'].value, rebinned[HI]['Optical depths']
    fine_width = spectrum['wavelengths'].value / C_KMS                                   # 1 km/s pixels
    assert np.sum(coarse) * long.dlambda == pytest.approx(np.sum(fine * fine_width), rel=1e-2)
    assert set(rebinned[HI]['Contaminants']) == set(spectrum['Ions'][HI]['Contaminants'])


def test_rebin_conserves_the_last_pixel(make_long):
    """Finding 17: the width of the last pixel was computed from the end of the spectrum, not from the grid."""
    long = make_long()
    grid = 3500. + 0.5 * np.arange(1000)
    assert long.Rebin(np.ones(1000), grid, grid)[-1] == pytest.approx(1., rel=1e-6)


def test_lyman_limit_edge_matches_the_ionisation_threshold(make_long):
    """Finding 26: the edge was placed at 912 A but the cross-section started at 13.6 eV, 116 km/s apart."""
    long = make_long(lambda_min=3500., lambda_max=5000.)
    spectrum = empty_spectrum(long, [HI])
    v_lya = np.log(LYA * 4. / long.lambda_min) * C_KMS
    tau = 1e5 * np.exp(-0.5 * ((long.velocity_array - v_lya) / 10.)**2)
    spectrum['Ions'][HI]['Optical depths'] = {'Value': tau * unyt.dimensionless}
    spectrum['Ions'][HI]['Contaminants'] = {}
    limit = long.add_limitsystem(spectrum)['Ions'][HI]['Contaminants']['Limit_system']
    v_edge = np.log(911.7535 * 4. / long.lambda_min) * C_KMS
    half_way = long.velocity_array[np.flatnonzero(limit > 0.5 * limit.max())[-1]]
    assert half_way == pytest.approx(v_edge, abs=10.)
