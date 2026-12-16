"""Settings read from a YAML file."""
import pytest
import yaml

import specwizard
from conftest import uniform_gas


@pytest.fixture
def read_yaml(eagle_snapshot, iondir, atomfile, tmp_path):
    directory, fname = eagle_snapshot(*uniform_gas(5., n=50))

    def read(**sections):
        settings = {
            'file_type': {'sim_type': 'eagle', 'snap_type': 'snapshot'},
            'snapshot_params': {'directory': directory, 'file': fname},
            'ionparams': {'table_type': 'specwizard_cloudy', 'iondir': iondir, 'fname': '', 'atomfile': atomfile,
                          'ions': [['Hydrogen', 'H I']], 'SFR_properties': {'modify_particle': False}},
            'ODParams': {'VelOffset_kms': 0., 'PecVelEffectsOff': False, 'ThermalEffectsOff': False, 'VoigtOff': True},
            'sightline': {'ProjectionAxes': ['simx', 'simy', 'simz'], 'ProjectionStart': [0.5, 0.5, 0],
                          'ProjectionLength': 1, 'SightLength': 1, 'nsight': 0,
                          'ProjectionExtend': {'extend': False, 'extendfactor': 3}},
            **sections}
        path = tmp_path / 'wizard.yml'
        path.write_text(yaml.safe_dump(settings))
        return specwizard.Build_Input().read_from_yml(str(path))
    return read


def test_periodic_setting_is_respected(read_yaml):
    """Finding 8: periodic: false was replaced by True."""
    wizard = read_yaml(extraparams={'periodic': False, 'pixkms': 2, 'ReadIonFrac': {'ReadIonFrac': False}})
    assert wizard['extra_parameters']['periodic'] is False
    assert wizard['extra_parameters']['pixkms'] == 2


def test_each_extra_parameter_is_optional(read_yaml):
    """Finding 8: if one key was missing, the whole section was dropped without a message."""
    extra = read_yaml(extraparams={'pixkms': 3, 'Kernel': 'TGauss'})['extra_parameters']
    assert (extra['pixkms'], extra['Kernel'], extra['periodic']) == (3, 'TGauss', True)
    assert extra['ReadIonFrac']['ReadIonFrac'] is False


def test_long_spectra_options(read_yaml):
    """Findings 3 and 7: the new options can be set in the YAML file."""
    section = {'lambda_min': 3500., 'lambda_max': 6000., 'dlambda': 0.5, 'z_qsr': 3., 'delta_z': 0.1, 'file_dir': '.',
               'all_contaminants': False}
    fixed = [{'z': 3.017, 'dz': 0.045, 'wizard': {}}]
    options = read_yaml(LongSpectra={**section, 'ion_fractions': 'tables', 'fixed_sightlines': fixed})['longspectra']
    assert options['ion_fractions'] == 'tables' and options['fixed_sightlines'] == fixed
    defaults = read_yaml(LongSpectra=section)['longspectra']
    assert defaults['ion_fractions'] == 'simulation' and defaults['fixed_sightlines'] == []
