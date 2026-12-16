"""Projecting particles onto the sightline."""
import numpy as np
import pytest
import unyt

import specwizard
from conftest import HI, SI4, uniform_gas
from specwizard.SpecWizard_ProjectData import SightLineProjection

BOX = 10.                                                # [Mpc]
NO_SCALING = {'aexp-scale-exponent': 0, 'h-scale-exponent': 0, 'CGSConversionFactor': 1., 'VarDescription': ''}


def quantity(values, units):
    return {'Value': unyt.unyt_array(np.asarray(values, dtype=float), units), 'Info': dict(NO_SCALING)}


def m4_column(b):
    """Column of the M4 kernel with unit support radius at impact parameter b, integrated independently."""
    z = np.linspace(-1, 1, 20001)
    q = np.sqrt(b**2 + z**2)
    w = np.where(q < 0.5, 1 - 6 * q**2 + 6 * q**3, np.where(q < 1, 2 * (1 - q)**3, 0.)) * 8 / np.pi
    return np.sum(w) * (z[1] - z[0])


class TenPercentIonised:
    """Ionization balance with n_ion/n_element = 0.1 everywhere."""
    def IonAbundance(self, redshift, nH_density=None, temperature=None, metal_fraction=None, ion=None):
        return np.full(len(temperature), -1.)


def project(pos, hsml, box_kms=1000., ions=(HI,), length=1., sim_fractions=None, kernel='Bspline', x=5., y=5.):
    """Run the real ProjectData for particles of 1 g along a sightline at (x, y); returns (result, pixel in Mpc)."""
    n = len(pos)
    header = {'Cosmo': {'Redshift': 3., 'HubbleParam': 0.7}}
    particles = {
        'Masses': quantity(np.ones(n), 'g'), 'SmoothingLengths': quantity(hsml, 'Mpc'),
        'Positions': quantity(pos, 'Mpc'), 'Velocities': quantity(np.zeros((n, 3)), 'km/s'),
        'Densities': quantity(np.full(n, 1e-27), 'g/cm**3'), 'Temperatures': quantity(np.full(n, 1e4), 'K'),
        'Metallicities': quantity(np.zeros(n), 'dimensionless'),
        'Abundances': {'Hydrogen': quantity(np.full(n, 0.75), 'dimensionless'),
                       'Silicon': quantity(np.full(n, 1e-3), 'dimensionless')}}
    if sim_fractions:
        particles['SimulationIonFractions'] = {ion: quantity(np.full(n, value), 'dimensionless')
                                               for ion, value in sim_fractions.items()}
    wizard = {
        'extra_parameters': {'Kernel': kernel, 'pixkms': 1, 'periodic': True, 'ReadIonFrac': {'ReadIonFrac': False}},
        'snapshot_params': {'directory': '.', 'file': ''}, 'file_type': {'sim_type': 'eagle', 'snap_type': 'snapshot'},
        'sightline': {}, 'Header': header,
        'ionparams': {'Ions': list(ions), 'IonizationBalance': TenPercentIonised(),
                      'transitionparams': {ion: {'Mass': 1., 'lambda0': 1215.67, 'f-value': 0.4} for _, ion in ions},
                      'SFR_properties': {'modify_particle': False}},
        'elementparams': {'ElementNames': sorted({element for element, _ in ions}),
                          'Hydrogen': {'Mass': 1.}, 'Silicon': {'Mass': 28.}}}
    info = {'x-position': x / BOX, 'y-position': y / BOX, 'z-position': 0., 'ProjectionLength': length, 'z-axis': 2,
            'Boxkms': quantity(box_kms, 'km/s'), 'Box': quantity(BOX, 'Mpc'), 'short-LOS': length < 1}
    result = SightLineProjection(wizard).ProjectData({'SightInfo': info, 'Particles': particles, 'Header': header})
    return result, length * BOX / result['npix']


def mass_column(result, pixel):
    return result['Mass-weighted']['Densities']['Value'].value.sum() * pixel


@pytest.mark.parametrize('h_over_pixel', [0.05, 0.3, 0.7, 1., 1.5, 3., 10., 50.])
def test_particle_column_is_conserved(h_over_pixel):
    """Finding 4: kernels of a few pixels lost up to half their column."""
    box_kms = 400.
    h = h_over_pixel * BOX / box_kms
    rng = np.random.default_rng(3)
    n = 200
    b = rng.uniform(0, 0.8, n)
    pos = np.column_stack((5. + b * h, np.full(n, 5.), rng.uniform(0, BOX, n)))
    expected = sum(m4_column(bi) for bi in b) / h**2
    assert mass_column(*project(pos, np.full(n, h), box_kms)) == pytest.approx(expected, rel=3e-3)


def test_kernel_smaller_than_the_last_pixel():
    """Finding 14: the whole column was assigned to the nearest pixel edge, which is off the grid at the far end."""
    h = 1e-3
    result, pixel = project(np.array([[5., 5., BOX - 2 * h]]), np.array([h]))
    density = result['Mass-weighted']['Densities']['Value'].value
    assert density[-1] * pixel == pytest.approx(m4_column(0.) / h**2, rel=3e-3)
    assert np.count_nonzero(density) == 1


def test_column_is_conserved_across_the_box_face():
    """One of the particles is on the other side of the box from the sightline, at x = 0.01."""
    h = 0.5
    pos = np.array([[BOX - 0.1, 5., 3.], [0.1, 5., 9.9]])
    expected = (m4_column(0.11 / h) + m4_column(0.09 / h)) / h**2
    assert mass_column(*project(pos, np.full(2, h), x=0.01)) == pytest.approx(expected, rel=3e-3)


def test_short_sightline_does_not_wrap():
    """Finding 15: kernels sticking out of the far end were folded back onto the start."""
    pos = np.array([[5., 5., 2.95]] * 5)                                   # end of a sightline of 3 Mpc
    result, _ = project(pos, np.full(5, 0.3), length=0.3)
    density = result['Mass-weighted']['Densities']['Value'].value
    assert density[-20:].sum() > 0
    assert density[:len(density) // 2].sum() == 0


def test_two_simulation_ions_are_both_projected():
    """Finding 6: an undefined name in a try/except dropped all simulation ions but the first."""
    pos = np.column_stack((np.full(20, 5.), np.full(20, 5.), np.linspace(1, 9, 20)))
    result, _ = project(pos, np.full(20, 0.5), ions=(HI, SI4), sim_fractions={'H I': 0.5, 'Si IV': 0.2})
    simulation = result['SimIon-weighted']
    assert set(simulation) == {'H I', 'Si IV'}
    for ion, fraction in (('H I', 0.5), ('Si IV', 0.2)):
        ratio = simulation[ion]['Densities']['Value'].sum() / result['Ion-weighted'][ion]['Densities']['Value'].sum()
        assert float(ratio) == pytest.approx(fraction / 0.1)
        assert str(simulation[ion]['lambda0'].units) == 'Å'


def test_kernel_setting_is_used():
    """Finding 24: the Kernel setting was ignored."""
    pos, h = np.array([[5., 5., 5.]]), np.array([1.])
    profile = {kernel: project(pos, h, kernel=kernel)[0]['Mass-weighted']['Densities']['Value'].value
               for kernel in ('Bspline', 'TGauss')}
    assert not np.allclose(profile['Bspline'], profile['TGauss'], rtol=1e-3)


def test_unknown_kernel_is_refused():
    """Finding 24: a misspelled kernel silently gave the B-spline."""
    with pytest.raises(ValueError):
        project(np.array([[5., 5., 5.]]), np.array([1.]), kernel='Bsplin')


@pytest.mark.parametrize('settings, expected', [
    ({'modify_particle': False, 'ignore_particle': True, 'Temperature [K]': 1e4}, 1.),
    ({'modify_particle': True, 'ignore_particle': True, 'Temperature [K]': 1e4}, 0.5),
    ({'modify_particle': True, 'ignore_particle': False, 'Temperature [K]': 2e5}, 0.5 + 0.5 * 0.1**0.7),
], ids=['off', 'ignored', 'temperature reset'])
def test_star_forming_gas_settings(eagle_snapshot, make_wizard, settings, expected):
    """Finding 25: SFR_properties was read but never applied. Every particle has a star-forming twin, all at T = 2e4 K;
    in the test table the H I fraction scales as T^-0.7."""
    pos, h = uniform_gas(5.)
    twins = np.concatenate((pos, pos)), np.concatenate((h, h))
    snapshot = eagle_snapshot(*twins, sfr=np.repeat([0., 1.], len(pos)))

    def hydrogen_column(sfr):
        _, projection, _ = specwizard.GenerateShortSpectra(make_wizard(snapshot, sfr=sfr))
        return float(projection['Ion-weighted']['H I']['Densities']['Value'].sum())

    reference = hydrogen_column({'modify_particle': False})
    assert hydrogen_column(settings) / reference == pytest.approx(expected, rel=1e-3)


def test_star_forming_gas_is_left_alone_by_default():
    defaults = specwizard.Build_Input.SetIonTableParams.__defaults__
    assert [d for d in defaults if isinstance(d, dict)][0]['modify_particle'] is False
