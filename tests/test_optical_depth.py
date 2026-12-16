"""Optical depths of short spectra, end to end from a snapshot file."""
import numpy as np
import pytest

import specwizard
from conftest import HI, SI4, uniform_gas
from specwizard.SpecWizard_ComputeOpticaldepth import ComputeOpticaldepth


def test_short_spectrum_runs(eagle_snapshot, make_wizard):
    optical_depth, projection, _ = specwizard.GenerateShortSpectra(make_wizard(eagle_snapshot(*uniform_gas(5.))))
    tau = optical_depth[HI]['Optical depths']['Value']
    assert len(tau) == projection['npix'] and np.all(np.isfinite(tau)) and tau.max() > 0


def test_sightline_without_absorption(eagle_snapshot, make_wizard):
    """An ion that is absent from the whole sightline gives tau = 0; it crashed on a units error."""
    pos, h = uniform_gas(5.)
    snapshot = eagle_snapshot(pos, h, sfr=np.ones(len(pos)))
    normal, _, _ = specwizard.GenerateShortSpectra(make_wizard(snapshot))
    ignore_all = {'modify_particle': True, 'ignore_particle': True, 'Temperature [K]': 1e4}
    empty, _, _ = specwizard.GenerateShortSpectra(make_wizard(snapshot, sfr=ignore_all))
    assert np.all(empty[HI]['Optical depths']['Value'] == 0)
    for field in ('Optical depths', 'Velocities', 'Temperatures', 'Densities', 'HydrogenDensities', 'Metallicities'):
        assert np.all(np.isfinite(empty[HI][field]['Value']))
        assert empty[HI][field]['Value'].units == normal[HI][field]['Value'].units


def test_extended_sightline_has_the_length_of_its_pixels(eagle_snapshot, make_wizard, monkeypatch):
    """Finding 10: N pixels span N pixel widths; the length passed on was one pixel short."""
    seen = {}
    original = ComputeOpticaldepth.WrapSpectra

    def spy(self, ions, projection, sightparams, **kwargs):
        seen.update(sightparams)
        return original(self, ions, projection, sightparams, **kwargs)
    monkeypatch.setattr(ComputeOpticaldepth, 'WrapSpectra', spy)
    wizard = make_wizard(eagle_snapshot(*uniform_gas(5.)), extend={'extend': True, 'extendfactor': 3})
    _, projection, _ = specwizard.GenerateShortSpectra(wizard)
    assert len(seen['vel_kms']) == 3 * projection['npix']
    assert float(seen['sight_kms']) == pytest.approx(3 * projection['npix'] * float(seen['pixel_kms']), rel=1e-9)


def test_spectra_from_two_simulation_ions(swift_snapshot, make_wizard):
    """Finding 6, through to the optical depth: COLIBRE gives a spectrum for every requested ion."""
    pos, h = uniform_gas(10.)
    species = {'HI': np.full(len(pos), 1e-5), 'SiIV': np.full(len(pos), 1e-7)}
    snapshot = swift_snapshot(pos, h, colibre=True, species=species)
    optical_depth, _, _ = specwizard.GenerateShortSpectra(make_wizard(snapshot, 'colibre', ions=[HI, SI4]))
    assert set(optical_depth['SimIons']) == {HI, SI4}
    assert all(spectrum['Optical depths']['Value'].max() > 0 for spectrum in optical_depth['SimIons'].values())
