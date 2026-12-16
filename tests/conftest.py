"""
Small synthetic inputs for the SpecWizard tests.

No simulation data is needed: the fixtures write tiny EAGLE-like and SWIFT-like HDF5 files, ionization tables
and an atomic data file to a temporary directory. The readers, the projection and the optical depth code are the
real ones. Only the two libraries that select a region of a snapshot (pyread_eagle and swiftsimio) are replaced, by
stand-ins that return exactly the particles inside the requested region and never wrap around the box.
"""
import os
import re
from types import SimpleNamespace

# swiftsimio imports its GPU code when a CUDA driver is present; the tests do not need it, and it can fail to import
os.environ.setdefault('NUMBA_DISABLE_CUDA', '1')

import h5py
import matplotlib
matplotlib.use('Agg')
import numpy as np
import pytest
import unyt

import specwizard
import specwizard.reading_simulations as reading

HI, SI3, SI4 = ('Hydrogen', 'H I'), ('Silicon', 'Si III'), ('Silicon', 'Si IV')
HUBBLE, OMEGA_M, OMEGA_B, OMEGA_L = 0.6777, 0.307, 0.04825, 0.693

ATOMIC_DATA = {
    'Hydrogen': ('H', {'H I': ([1215.6701, 1025.7223, 972.5368], [0.4164, 0.0791, 0.0290])}),
    'Silicon': ('Si', {'Si III': ([1206.500], [1.67]),
                       'Si IV': ([1393.76018, 1402.77291], [0.513, 0.254])}),
}


# ---------------------------------------------------------------- tables
@pytest.fixture(scope='session')
def atomfile(tmp_path_factory):
    path = tmp_path_factory.mktemp('atoms') / 'atom_info.hdf5'
    with h5py.File(path, 'w') as f:
        for element, (symbol, ions) in ATOMIC_DATA.items():
            group = f.create_group(element)
            group.attrs['Symbol'] = symbol
            for ion, (lambda0, fvalue) in ions.items():
                group[ion + '/lambda0'] = np.array(lambda0)
                group[ion + '/f-value'] = np.array(fvalue)
    return str(path)


def table_log_fraction(z, log_t, log_nh):
    """Ion fraction stored in the synthetic table: linear, so interpolation on the grid is exact."""
    return -4. + 0.2 * (z - 3.) - 0.7 * (log_t - 4.) + 0.5 * (log_nh + 4.)


@pytest.fixture(scope='session')
def iondir(tmp_path_factory):
    """Ionization tables in the 'specwizard_cloudy' format, for 0 < z < 6, 3 < log T < 7, -8 < log nH < 0."""
    path = tmp_path_factory.mktemp('iontables')
    z, log_t, log_nh = np.linspace(0, 6, 7), np.linspace(3, 7, 9), np.linspace(-8, 0, 17)
    grid = np.meshgrid(z, log_t, log_nh, indexing='ij')
    for ion in ('H I', 'Si III', 'Si IV'):
        with h5py.File(path / (ion + '.hdf5'), 'w') as f:
            f['z'], f['LogT'], f['LognH'] = z, log_t, log_nh
            f['LogAbundance'] = table_log_fraction(*grid)
    return str(path)


# ---------------------------------------------------------------- EAGLE files
def _write(group, name, values, cgs=1., a=0., h=0.):
    dset = group.create_dataset(name, data=values)
    dset.attrs.update({'CGSConversionFactor': cgs, 'aexp-scale-exponent': a, 'h-scale-exponent': h,
                       'VarDescription': name})


def write_eagle_particles(group, names, box, pos, hsml, temperature=None, sfr=None, fractions=None):
    n = len(pos)
    mean_density = OMEGA_B * 27.7536627                                  # 1e10 Msun/h / (cMpc/h)^3
    mpc, msun10 = 3.085678e24, 1.989e43
    _write(group, names['pos'], pos, mpc, 1, -1)
    _write(group, 'SmoothingLength', hsml, mpc, 1, -1)
    _write(group, 'Mass', np.full(n, mean_density * box**3 / n), msun10, 0, -1)
    _write(group, 'Density', np.full(n, mean_density), msun10 / mpc**3, -3, 2)
    _write(group, 'Velocity', np.zeros((n, 3)), 1e5, 0, 0)
    _write(group, 'Temperature', np.full(n, 2e4) if temperature is None else temperature)
    _write(group, 'Metallicity', np.full(n, 1e-3))
    _write(group, 'StarFormationRate', np.zeros(n) if sfr is None else sfr, 6.3e25)
    for element, value in {'Hydrogen': 0.752, 'Silicon': 1e-4}.items():
        _write(group, 'ElementAbundance/' + element, np.full(n, value))
    for name, values in (fractions or {}).items():
        _write(group, name, values)


def eagle_header(f, box, redshift, n):
    header = f.create_group('Header')
    header.attrs.update({'BoxSize': box, 'Redshift': redshift, 'HubbleParam': HUBBLE, 'Omega0': OMEGA_M,
                         'OmegaBaryon': OMEGA_B, 'OmegaLambda': OMEGA_L,
                         'NumPart_Total': np.array([n, 0, 0, 0, 0, 0]),
                         'MassTable': np.array([0., 1e-3, 0., 0., 0., 0.])})


def uniform_gas(box, n=4000, seed=1):
    """Random uniform particles with a constant support radius of 2 mean separations."""
    pos = np.random.default_rng(seed).uniform(0, box, (n, 3))
    return pos, np.full(n, 2. * box / n**(1 / 3))


class FakeEagleSnapshot:
    """Stand-in for pyread_eagle.EagleSnapshot that selects exactly the region asked for."""
    def __init__(self, fname):
        self.file = h5py.File(fname, 'r')
        self.mask = None

    def select_region(self, xmin, xmax, ymin, ymax, zmin, zmax):
        pos = self.file['PartType0/Coordinates'][...]
        self.mask = np.ones(len(pos), bool)
        for axis, (lo, hi) in enumerate(((xmin, xmax), (ymin, ymax), (zmin, zmax))):
            lo, hi = float(getattr(lo, 'value', lo)), float(getattr(hi, 'value', hi))
            self.mask &= (pos[:, axis] >= lo) & (pos[:, axis] <= hi)

    def read_dataset(self, itype, name):
        return self.file['PartType{0}/{1}'.format(itype, name)][...][self.mask]


@pytest.fixture
def eagle_snapshot(tmp_path, monkeypatch):
    """Function that writes an EAGLE-like snapshot and returns (directory, file name)."""
    monkeypatch.setattr(reading.read_eagle, 'EagleSnapshot', FakeEagleSnapshot)

    def write(pos, hsml, box=5., redshift=3., name='snap.hdf5', **kwargs):
        with h5py.File(tmp_path / name, 'w') as f:
            eagle_header(f, box, redshift, len(pos))
            write_eagle_particles(f.create_group('PartType0'), {'pos': 'Coordinates'}, box, pos, hsml, **kwargs)
        return str(tmp_path), name
    return write


@pytest.fixture
def eagle_los_dir(tmp_path):
    """Function that writes a directory with one EAGLE-like LOS file (90 identical sightlines) per redshift."""
    def write(redshifts=(3.,), box=5., n=300):
        directory = tmp_path / 'los'
        directory.mkdir()
        rng = np.random.default_rng(2)
        hsml = np.full(n, 0.05 * box)
        pos = np.column_stack((0.5 * box + rng.uniform(-0.04, 0.04, (n, 2)) * box, rng.uniform(0, box, n)))
        for z in redshifts:
            with h5py.File(directory / 'part_los_z{0:.3f}.hdf5'.format(z), 'w') as f:
                eagle_header(f, box, z, n)
                group = f.create_group('LOS1')
                group.attrs.update({'x-axis': 0, 'y-axis': 1, 'z-axis': 2, 'x-position': 0.5 * box,
                                    'y-position': 0.5 * box, 'Number_of_part_this_los': n})
                write_eagle_particles(group, {'pos': 'Positions'}, box, pos, hsml)
                for i in range(2, 91):
                    f['LOS{0}'.format(i)] = group
        return str(directory) + '/'
    return write


# ---------------------------------------------------------------- SWIFT files
class FakeSwiftMask:
    def __init__(self, fname):
        with h5py.File(fname, 'r') as f:
            self.metadata = SimpleNamespace(boxsize=unyt.unyt_array(f['Header'].attrs['BoxSize'], 'Mpc'))
        self.region = None

    def constrain_spatial(self, region):
        self.region = [[float(lo.to('Mpc').value), float(hi.to('Mpc').value)] for lo, hi in region]


class FakeSwiftGas:
    """Gives PartType0 datasets their swiftsimio names, e.g. SmoothingLengths -> smoothing_lengths."""
    def __init__(self, fname, region):
        units = {'Coordinates': 'Mpc', 'SmoothingLengths': 'Mpc'}
        with h5py.File(fname, 'r') as f:
            pos = f['PartType0/Coordinates'][...]
            keep = np.all([(pos[:, i] >= lo) & (pos[:, i] <= hi) for i, (lo, hi) in enumerate(region)], axis=0)
            for name, dset in f['PartType0'].items():
                attribute = re.sub(r'(?<!^)([A-Z])', r'_\1', name).lower()
                values = dset[...][keep]
                columns = 'SubgridScheme/NamedColumns/' + name
                if columns in f:
                    fields = {}
                    for i, column in enumerate(f[columns].asstr()[...]):
                        key = column if name == 'SpeciesFractions' else column.lower()
                        fields[key] = unyt.unyt_array(values[:, i], 'dimensionless')
                    setattr(self, attribute, SimpleNamespace(**fields))
                else:
                    setattr(self, attribute, unyt.unyt_array(values, units.get(name, 'dimensionless')))


@pytest.fixture
def swift_snapshot(tmp_path, monkeypatch):
    """Function that writes a SWIFT/COLIBRE-like snapshot and returns (directory, file name)."""
    monkeypatch.setattr(reading.sw, 'mask', FakeSwiftMask)
    monkeypatch.setattr(reading.sw, 'load', lambda fname, mask: SimpleNamespace(gas=FakeSwiftGas(fname, mask.region)))

    def write(pos, hsml, box=10., redshift=3., colibre=False, temperature=None, silicon=None, species=None):
        n = len(pos)
        mpc, msun10 = 3.08567758e24, 1.98841e43
        unit_time = mpc / 1e5                                            # velocities in km/s
        fname = 'swift.hdf5'
        with h5py.File(tmp_path / fname, 'w') as f:
            f.create_group('Header').attrs.update({'BoxSize': np.full(3, box), 'NumPart_Total': np.array([n, 0]),
                                                   'InitialMassTable': np.array([1e-3, 5e-3])})
            f.create_group('Units').attrs.update({'Unit length in cgs (U_L)': mpc,
                                                  'Unit time in cgs (U_t)': np.array([unit_time])})
            f.create_group('Cosmology').attrs.update({
                'H0 [internal units]': np.array([100 * HUBBLE]), 'Redshift': np.array([redshift]),
                'Omega_m': np.array([OMEGA_M]), 'Omega_b': np.array([OMEGA_B]), 'Omega_lambda': np.array([OMEGA_L])})

            def dataset(name, values, cgs=1., a=0.):
                dset = f.create_dataset('PartType0/' + name, data=values)
                dset.attrs.update({'Description': name, 'Expression for physical CGS units': '',
                                   'Conversion factor to CGS (not including cosmological corrections)': np.array([cgs]),
                                   'h-scale exponent': np.array([0.]), 'a-scale exponent': np.array([a])})

            def columns(name, data):
                dataset(name, np.column_stack(list(data.values())))
                f['SubgridScheme/NamedColumns/' + name] = np.array(list(data), dtype='S')

            rho = OMEGA_B * 27.7536627 * HUBBLE**2                       # 1e10 Msun / cMpc^3
            dataset('Coordinates', pos, mpc, 1)
            dataset('SmoothingLengths', hsml, mpc, 1)
            dataset('Masses', np.full(n, rho * box**3 / n), msun10)
            dataset('Densities', np.full(n, rho), msun10 / mpc**3, -3)
            dataset('Velocities', np.zeros((n, 3)), 1e5)
            dataset('Temperatures', np.full(n, 2e4) if temperature is None else temperature)
            dataset('MetalMassFractions', np.full(n, 1e-3))
            dataset('StarFormationRates', np.zeros(n))
            elements = {'Hydrogen': np.full(n, 0.752), 'Silicon': np.full(n, 1e-4) if silicon is None else silicon}
            columns('ReducedElementMassFractions' if colibre else 'ElementMassFractions', elements)
            if species:
                columns('SpeciesFractions', species)
        return str(tmp_path), fname
    return write


# ---------------------------------------------------------------- Wizards
@pytest.fixture
def make_wizard(iondir, atomfile):
    """Function that builds a Wizard with the real Build_Input."""
    def build(snapshot, sim_type='eagle', snap_type='snapshot', ions=(HI,), start=(0.5, 0.5, 0), length=1,
              extend=None, read_ion_frac=None, sfr=None, nsight=0, kernel='Bspline', long_spectra=None):
        directory, fname = snapshot
        build_input = specwizard.Build_Input()
        build_input.FileType(sim_type=sim_type, snap_type=snap_type)
        build_input.SnapshotParams(path=directory, file=fname)
        build_input.SetIonTableParams(
            table_type='specwizard_cloudy', iondir=iondir, ions=list(ions), atomfile=atomfile,
            SFR_properties=sfr or {'modify_particle': False, 'ignore_particle': True, 'Temperature [K]': 1e4})
        build_input.SetODParams(VoigtOff=True)
        build_input.ExtraParams(periodic=True, kernel=kernel, pixkms=1,
                                ReadIonFrac=read_ion_frac or {'ReadIonFrac': False})
        if long_spectra is not None:
            build_input.SetLongSpectraParams(**long_spectra)
        if snap_type == 'los':
            return build_input.Sightline(nsight=nsight)
        return build_input.Sightline(ProjectionAxes=('simx', 'simy', 'simz'), ProjectionStart=start,
                                     ProjectionLength=length, ProjectionExtend=extend)
    return build
