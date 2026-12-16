"""Ion fractions from the ionization tables."""
import h5py
import numpy as np
import pytest

from conftest import table_log_fraction
from specwizard.SpecWizard_IonTables import CHIMES_DICT, IonTables


@pytest.fixture
def tables(iondir):
    return IonTables({'ionparams': {'table_type': 'specwizard_cloudy', 'iondir': iondir,
                                    'ions-available': [('Hydrogen', 'H I')]}})


def test_chimes_abundances_become_fractions_of_the_element(tmp_path):
    """Finding 5: CHIMES stores n_species/n_H, SpecWizard needs n_ion/n_element."""
    abundances = np.full((2, 3, 2, len(CHIMES_DICT)), 1e-40)
    # 1e-3 oxygen atoms per hydrogen: 40% in O VI, 40% in O VII, 10% in CO and 10% in O2 (two atoms each)
    for species, value in {'OVI': 4e-4, 'OVII': 4e-4, 'CO': 1e-4, 'O2': 0.5e-4}.items():
        abundances[..., CHIMES_DICT[species]] = value
    for z in ('0.000', '3.000'):
        with h5py.File(tmp_path / 'z{0}_eqm.hdf5'.format(z), 'w') as f:
            f['TableBins/Temperatures'] = [4., 6.]
            f['TableBins/Densities'] = [-6., -4., -2.]
            f['TableBins/Metallicities'] = [-2., 0.]
            f['Abundances'] = np.log10(abundances)
    tables = IonTables({'ionparams': {'table_type': 'chimes', 'iondir': str(tmp_path)}})
    _, log_fraction = tables.ReadIonizationTable('O VI')
    assert 10**log_fraction == pytest.approx(0.4, rel=1e-3)


def test_values_inside_the_table_are_interpolated(tables):
    z, t, nh = np.array([2.5, 3.]), np.array([2e4, 3e5]), np.array([1e-5, 3e-3])
    result = tables.IonAbundance(redshift=z, nH_density=nh, temperature=t, ion='H I')
    assert result == pytest.approx(table_log_fraction(z, np.log10(t), np.log10(nh)))


def test_redshift_is_clamped_to_the_table(tables):
    """Finding 11: redshifts beyond the table (0 < z < 6) were extrapolated."""
    result = tables.IonAbundance(redshift=np.array([6., 8.]), nH_density=np.full(2, 1e-4),
                                 temperature=np.full(2, 1e4), ion='H I')
    assert result[1] == pytest.approx(result[0])


def test_temperature_is_clamped_to_the_table(tables):
    result = tables.IonAbundance(redshift=np.full(4, 3.), nH_density=np.full(4, 1e-4),
                                 temperature=np.array([1e1, 1e3, 1e7, 1e9]), ion='H I')
    assert result[0] == pytest.approx(result[1]) and result[3] == pytest.approx(result[2])


def test_fraction_never_exceeds_one(tmp_path):
    z, log_t, log_nh = np.array([0., 6.]), np.array([3., 7.]), np.array([-8., 0.])
    with h5py.File(tmp_path / 'H I.hdf5', 'w') as f:
        f['z'], f['LogT'], f['LognH'] = z, log_t, log_nh
        f['LogAbundance'] = np.full((2, 2, 2), 1e-3)                        # rounding error in the table
    tables = IonTables({'ionparams': {'table_type': 'specwizard_cloudy', 'iondir': str(tmp_path),
                                      'ions-available': [('Hydrogen', 'H I')]}})
    result = tables.IonAbundance(redshift=np.array([3.]), nH_density=np.array([1e-4]),
                                 temperature=np.array([1e4]), ion='H I')
    assert result[0] == 0
