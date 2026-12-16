"""Many sightlines from one read of the snapshot, checked against computing them one at a time."""
import copy

import numpy as np
import pytest

import specwizard
import specwizard.reading_simulations as reading
from conftest import HI, SI4, uniform_gas

# direction, start (x, y, z) and length: all axes, box faces, a corner, and short ones that do and don't cross a face
LINES = [('z', 0.5, 0.5, 0., 1.), ('x', 0., 0.31, 0.72, 1.), ('y', 0.2, 0., 0.99, 1.), ('z', 0.01, 0.995, 0., 1.),
         ('x', 0.3, 0.4, 0.6, 0.25), ('y', 0.45, 0.9, 0.15, 0.4), ('z', 0.5, 0.5, 0., 1.)]


def simulation(kind, eagle_snapshot, swift_snapshot, box=5.):
    pos, h = uniform_gas(box)
    if kind == 'eagle':
        return eagle_snapshot(pos, h, box=box), 'eagle'
    n = len(pos)
    species = {'HI': np.linspace(1e-6, 1e-4, n), 'SiIV': np.full(n, 1e-7)}
    return swift_snapshot(pos, h / 1.8, box, colibre=True, species=species), 'colibre'


def one_at_a_time(wizard, line):
    """The same sightline with the existing interface, with the projection axes written out by hand."""
    direction, x, y, z, length = line
    axes, start = {'x': (('simy', 'simz', 'simx'), (y, z, x)), 'y': (('simx', 'simz', 'simy'), (x, z, y)),
                   'z': (('simx', 'simy', 'simz'), (x, y, z))}[direction]
    index = {'simx': 0, 'simy': 1, 'simz': 2}
    wizard = dict(wizard)
    wizard['sightline'] = dict(copy.deepcopy(wizard['sightline']), ProjectionAxes=axes, ProjectionStart=start,
                               ProjectionLength=length)
    for name, axis, position in zip('xyz', axes, start):
        wizard['sightline'][name + '-axis'] = index[axis]
        wizard['sightline'][name + '-position'] = position
    return specwizard.GenerateShortSpectra(wizard)


def assert_same(a, b, path=''):
    """Every number in two nested dictionaries is the same."""
    if isinstance(a, dict):
        assert set(a) == set(b), path
        for key in a:
            if key not in ('Methods', 'nsight', 'ProjectionAxes', 'ProjectionStart', 'SightLength'):
                assert_same(a[key], b[key], path + '/' + str(key))
    elif isinstance(a, (float, int, np.ndarray, np.number)):
        assert np.shape(a) == np.shape(b), path
        assert getattr(a, 'units', None) == getattr(b, 'units', None), path
        np.testing.assert_allclose(np.asarray(a), np.asarray(b), rtol=1e-12, err_msg=path)


@pytest.mark.parametrize('kind', ['eagle', 'colibre'])
def test_same_spectra_as_one_at_a_time(eagle_snapshot, swift_snapshot, make_wizard, kind):
    snapshot, sim_type = simulation(kind, eagle_snapshot, swift_snapshot)
    wizard = make_wizard(snapshot, sim_type, ions=(HI, SI4))
    many = list(specwizard.GenerateManyShortSpectra(wizard, LINES))             # all are kept, so none may be changed
    assert len(many) == len(LINES)
    for i, (line, (optical_depth, projection, data)) in enumerate(zip(LINES, many)):
        single_depth, single_projection, single_data = one_at_a_time(wizard, line)
        assert data['SightInfo']['nsight'] == i
        assert single_depth[HI]['Optical depths']['Value'].sum() > 0
        assert_same(single_depth, optical_depth)
        assert_same(single_projection, projection)
        assert_same(single_data, data)


@pytest.mark.parametrize('kind', ['eagle', 'colibre'])
def test_the_snapshot_is_read_once(eagle_snapshot, swift_snapshot, make_wizard, monkeypatch, kind):
    snapshot, sim_type = simulation(kind, eagle_snapshot, swift_snapshot)
    reader = reading.ReadEagle if kind == 'eagle' else reading.ReadSwift
    reads, load_region = [], reader.load_region
    monkeypatch.setattr(reader, 'load_region', lambda self, bounds: reads.append(bounds) or load_region(self, bounds))
    wizard = make_wizard(snapshot, sim_type)
    reading_started = specwizard.GenerateManyShortSpectra(wizard, LINES[:1] * 10)
    assert len(reads) == 1
    list(reading_started)
    assert len(reads) == 1


def test_only_the_region_around_the_sightlines_is_read(eagle_snapshot, make_wizard, monkeypatch):
    pos, _ = uniform_gas(5., n=20000)
    reads, load_region = [], reading.ReadEagle.load_region
    monkeypatch.setattr(reading.ReadEagle, 'load_region',
                        lambda self, bounds: reads.append(bounds) or load_region(self, bounds))
    wizard = make_wizard(eagle_snapshot(pos, np.full(len(pos), 0.1)))
    list(specwizard.GenerateManyShortSpectra(wizard, [('z', 0.5, 0.5, 0), ('z', 0.55, 0.45, 0)]))
    (x0, x1), (y0, y1), (z0, z1) = reads[-1]
    assert 1.5 < x0 < 2.5 and 2.75 < x1 < 3.5 and 1.5 < y0 < 2.25 and 2.5 < y1 < 3.5 and (z0, z1) == pytest.approx((0, 5))


def test_large_kernels_make_the_region_grow(eagle_snapshot, make_wizard):
    pos, h = uniform_gas(5., n=3000)
    h = np.where(np.arange(len(h)) % 10 == 0, 1.5, 0.3)                 # far larger than 3 mean separations
    wizard = make_wizard(eagle_snapshot(pos, h))
    many = list(specwizard.GenerateManyShortSpectra(wizard, LINES[:5]))
    for line, (optical_depth, _, _) in zip(LINES, many):
        assert_same(one_at_a_time(wizard, line)[0], optical_depth)


def test_segment_across_a_box_face(eagle_snapshot, make_wizard):
    """A sightline from 0.8 to 1.2 box sizes, against the same one in gas shifted by half a box."""
    pos, h = uniform_gas(5.)
    crossing = make_wizard(eagle_snapshot(pos, h, name='a.hdf5'))
    shifted = make_wizard(eagle_snapshot((pos + 2.5) % 5., h, name='b.hdf5'))
    (a, projection, _), = specwizard.GenerateManyShortSpectra(crossing, [('z', 0.5, 0.5, 0.8, 0.4)])
    (b, _, _), = specwizard.GenerateManyShortSpectra(shifted, [('z', 0., 0., 0.3, 0.4)])
    tau = a[HI]['Optical depths']['Value'].value
    assert tau[len(tau) // 2 + 20:].max() > 0
    assert tau == pytest.approx(b[HI]['Optical depths']['Value'].value, rel=1e-4)


def test_wizard_is_not_changed(eagle_snapshot, make_wizard):
    wizard = make_wizard(eagle_snapshot(*uniform_gas(5.)))
    before, keys = copy.deepcopy(wizard['sightline']), set(wizard)
    list(specwizard.GenerateManyShortSpectra(wizard, LINES))
    assert wizard['sightline'] == before and set(wizard) == keys


@pytest.mark.parametrize('kind', ['eagle', 'colibre'])
def test_spectra_are_saved_and_read_back(eagle_snapshot, swift_snapshot, make_wizard, tmp_path, kind):
    snapshot, sim_type = simulation(kind, eagle_snapshot, swift_snapshot)
    wizard = make_wizard(snapshot, sim_type, ions=(HI, SI4))
    wizard['Output'] = {'directory': str(tmp_path) + '/', 'fname': 'many.hdf5'}
    assert specwizard.SaveManyShortSpectra(wizard, LINES) == str(tmp_path / 'many.hdf5')
    saved = specwizard.OpticalDepth_IO(wizard, create=False).read_shortspectra_from_file()
    assert saved['Header']['attributes']['number_of_sightlines'] == len(LINES)
    assert set(saved['Data']) == {'LOS_{0}'.format(i) for i in range(len(LINES))}
    for i, (optical_depth, _, _) in enumerate(specwizard.GenerateManyShortSpectra(wizard, LINES)):
        los = saved['Data']['LOS_{0}'.format(i)]
        assert los['attributes']['z-axis'] == 'xyz'.index(LINES[i][0])
        assert tuple(los['attributes']['ProjectionAxes'])[2] == 'sim' + LINES[i][0]
        for element, ion in (HI, SI4):
            tau = los[element][ion]['Ion optical depth-weighted']['Optical depths']['Value']
            assert np.asarray(tau) == pytest.approx(optical_depth[(element, ion)]['Optical depths']['Value'].value)


# ------------------------------------------------------------------ the list itself
def test_list_formats_are_equivalent(tmp_path):
    path = tmp_path / 'sightlines.txt'
    path.write_text('# direction x y z length\n\nz 0.1 0.2 0.3 0.5   # a comment\nX, 0.4, 0.5, 0.6\n')
    from_file = specwizard.read_sightlines(str(path))
    assert from_file == specwizard.read_sightlines([('z', .1, .2, .3, .5), ('x', .4, .5, .6)])
    assert from_file == specwizard.read_sightlines([{'direction': 'z', 'position': (.1, .2, .3), 'length': .5},
                                                    {'direction': 'x', 'position': [.4, .5, .6]}])
    assert from_file[1]['ProjectionStart'] == (0.5, 0.6, 0.4) and from_file[1]['ProjectionLength'] == 1


def test_snapshot_units():
    a, = specwizard.read_sightlines([('y', 5, 10, 24.9, 12.5)], units='snapshot', boxsize=25.)
    b, = specwizard.read_sightlines([('y', 0.2, 0.4, 0.996, 0.5)])
    for key in ('x-position', 'y-position', 'z-position', 'ProjectionLength'):
        assert a[key] == pytest.approx(b[key])


@pytest.mark.parametrize('line, message', [
    ('q 0.1 0.2 0.3', 'not x, y or z'), ('z 12 0.2 0.3', 'fraction of the box'), ('z 0.1 0.2', 'expected'),
    ('z 0.1 0.2 abc', 'abc'), ('z 0.1 0.2 0.3 0', 'length'), ('z 0.1 0.2 0.3 25', 'length'),
    ('z nan 0.2 0.3', 'outside')])
def test_mistakes_name_the_line(tmp_path, line, message):
    path = tmp_path / 'sightlines.txt'
    path.write_text('z 0.5 0.5 0\n' + line + '\n')
    with pytest.raises(ValueError, match='line 2.*' + message):
        specwizard.read_sightlines(str(path))


def test_empty_list_is_refused():
    with pytest.raises(ValueError, match='empty'):
        specwizard.read_sightlines([])


def test_los_files_are_refused(eagle_los_dir, make_wizard):
    wizard = make_wizard((eagle_los_dir(), 'part_los_z3.000.hdf5'), snap_type='los')
    with pytest.raises(ValueError, match='full snapshot'):
        specwizard.GenerateManyShortSpectra(wizard, LINES)
