"""Reading particles: SWIFT smoothing lengths, particle selection and COLIBRE ion fractions."""
import numpy as np
import pytest

import specwizard
from conftest import HI, HUBBLE, SI4, uniform_gas

GAMMA_M4 = 1.825742         # H/h of the cubic spline in SWIFT's convention


def particles_reaching(pos, support, box, x, y):
    """Indices of the particles whose kernel covers the sightline, by brute force over periodic images."""
    hit = np.zeros(len(pos), bool)
    for ix in (-box, 0, box):
        for iy in (-box, 0, box):
            hit |= np.hypot(pos[:, 0] + ix - x, pos[:, 1] + iy - y) < support
    return set(np.flatnonzero(hit))


def ids(pos):
    """Particle indices, stored as the temperature in the test files so that particles can be recognised."""
    return np.arange(len(pos)) + 1.


def read_ids(wizard):
    data = specwizard.ReadData(wizard=wizard).read_particles()
    return set(np.rint(data['Particles']['Temperatures']['Value'].value).astype(int) - 1)


def test_swift_smoothing_length_is_converted_to_the_kernel_support(swift_snapshot, make_wizard):
    """Finding 1: SWIFT's h is 2 sigma of the kernel, so H = 1.825742 h for the M4 kernel used to project."""
    pos, h = uniform_gas(10.)
    data = specwizard.ReadData(wizard=make_wizard(swift_snapshot(pos, h), 'swift_qlya')).read_particles()
    support = data['Particles']['SmoothingLengths']['Value'].to('Mpc').value
    assert support == pytest.approx(GAMMA_M4 * h[0], rel=1e-5)


def test_swift_selects_every_particle_that_reaches_the_sightline(swift_snapshot, make_wizard):
    """Finding 2: the selection used h, while the kernel extends to H > h."""
    box = 10.
    pos, h = uniform_gas(box)
    wizard = make_wizard(swift_snapshot(pos, h, box, temperature=ids(pos)), 'swift_qlya')
    missing = particles_reaching(pos, GAMMA_M4 * h, box, 5., 5.) - read_ids(wizard)
    assert not missing


@pytest.mark.parametrize('start', [(0.004, 0.5, 0), (0.5, 0.997, 0), (0.002, 0.003, 0), (0.5, 0.5, 0.4)],
                         ids=['x-face', 'y-face', 'corner', 'starts mid-box'])
def test_eagle_selection_wraps_around_the_box(eagle_snapshot, make_wizard, start):
    """Finding 13: a sightline near a box face also crosses the kernels of particles on the opposite side."""
    box = 5.
    pos, h = uniform_gas(box)
    wizard = make_wizard(eagle_snapshot(pos, h, box, temperature=ids(pos)), start=start)
    expected = particles_reaching(pos, h, box, start[0] * box, start[1] * box)
    assert not expected - read_ids(wizard)


def test_short_sightline_selects_only_its_own_segment(eagle_snapshot, make_wizard):
    box = 5.
    pos, h = uniform_gas(box)
    snapshot = eagle_snapshot(pos, h, box, temperature=ids(pos))
    z = pos[sorted(read_ids(make_wizard(snapshot, start=(0.5, 0.5, 0.2), length=0.3))), 2]
    assert z.min() >= 0.2 * box and z.max() <= 0.5 * box


def test_read_region_covers_particles_with_large_kernels(eagle_snapshot, make_wizard):
    """The region read from disk was fixed at 3 mean separations, less than H in low-density gas."""
    box = 5.
    pos, h = uniform_gas(box)
    h *= 3.                                             # H = 6 mean separations
    wizard = make_wizard(eagle_snapshot(pos, h, box, temperature=ids(pos)))
    assert not particles_reaching(pos, h, box, 0.5 * box, 0.5 * box) - read_ids(wizard)


def test_colibre_particle_without_the_element_gets_zero_fraction(swift_snapshot, make_wizard):
    """Finding 12: converting n_ion/n_H to n_ion/n_element divided by zero."""
    pos, h = uniform_gas(10.)
    silicon = np.full(len(pos), 1e-4)
    silicon[::2] = 0.
    species = {'HI': np.full(len(pos), 1e-5), 'SiIV': np.where(silicon > 0, 1e-7, 0.)}
    snapshot = swift_snapshot(pos, h, colibre=True, silicon=silicon, species=species)
    with np.errstate(all='ignore'):
        data = specwizard.ReadData(wizard=make_wizard(snapshot, 'colibre', ions=[HI, SI4])).read_particles()
    fraction = data['Particles']['SimulationIonFractions']['Si IV']['Value'].value
    has_silicon = data['Particles']['Abundances']['Silicon']['Value'].value > 0
    assert 0 < has_silicon.sum() < len(has_silicon)
    assert np.all(fraction[~has_silicon] == 0)
    n_hydrogen_over_silicon = (0.752 / 1.008) / (1e-4 / 28.085)
    assert fraction[has_silicon] == pytest.approx(1e-7 * n_hydrogen_over_silicon, rel=1e-2)


def test_hubble_does_not_change_the_header(eagle_snapshot, make_wizard):
    """Hubble() multiplied the header's H0 in place, so H(z) grew with every call."""
    snapshot = specwizard.ReadData(wizard=make_wizard(eagle_snapshot(*uniform_gas(5.))))
    first = float(snapshot.Hubble().to('km/s/Mpc').value)
    assert float(snapshot.Hubble().to('km/s/Mpc').value) == first
    assert first == pytest.approx(100 * HUBBLE * np.sqrt(0.307 * 4**3 + 0.693), rel=1e-3)
