"""
Lists of sightlines, to compute many spectra from a single read of a snapshot.
See GenerateManyShortSpectra and SaveManyShortSpectra.
"""
import os
import numpy as np

DIRECTIONS = {'x': 0, 'y': 1, 'z': 2, 'simx': 0, 'simy': 1, 'simz': 2, '0': 0, '1': 1, '2': 2}
AXES       = ('simx', 'simy', 'simz')


def _parse(entry):
    """(direction, x, y, z[, length]) or {'direction', 'position'[, 'length']} -> axis, position, length or None"""
    if isinstance(entry, dict):
        unknown = set(entry) - {'direction', 'position', 'length'}
        if unknown:
            raise ValueError("unknown key(s) {0}; use 'direction', 'position' and 'length'".format(sorted(unknown)))
        if 'direction' not in entry or 'position' not in entry:
            raise ValueError("'direction' and 'position' are required")
        direction, position, length = entry['direction'], entry['position'], entry.get('length')
    else:
        entry = list(entry)
        if len(entry) not in (4, 5):
            raise ValueError("expected: direction x y z [length]")
        direction, position, length = entry[0], entry[1:4], entry[4] if len(entry) == 5 else None
    axis = DIRECTIONS.get(str(direction).lower())
    if axis is None:
        raise ValueError("direction {0!r} is not x, y or z; sightlines must be parallel to an axis of the box"
                         .format(direction))
    position = np.array(position, dtype=float)
    if position.shape != (3,):
        raise ValueError("the position needs three coordinates: x, y and z")
    return axis, position, None if length is None else float(length)


def read_sightlines(sightlines, units='box', boxsize=None):
    """
    Read a list of sightlines.

    Args:
        sightlines (str or list): The name of a text file with one sightline per line, or a list with one entry per
            sightline. The columns of the file are ::

                direction  x  y  z  [length]

            direction is the axis of the simulation that the sightline is parallel to: x, y or z. (x, y, z) is the
            point where it starts, always in the order of the simulation's axes. length is optional; the default is
            the size of the box. Columns are separated by spaces or commas, and everything after a # is ignored.
            The entries of a list are either tuples with the same columns, or dictionaries with the keys
            'direction', 'position' and, optionally, 'length'.
        units (str): 'box' if positions and lengths are fractions of the box size (the default), or 'snapshot' if
            they have the units of the coordinates in the snapshot (cMpc/h for EAGLE, cMpc for SWIFT and COLIBRE).
        boxsize (float): Size of the box in the units of the snapshot. Only needed for units='snapshot'.

    Returns:
        list: One dictionary per sightline, with the same settings that Build_Input.Sightline uses.
    """
    if units not in ('box', 'snapshot'):
        raise ValueError("units must be 'box' or 'snapshot', not {0!r}".format(units))
    if units == 'snapshot' and boxsize is None:
        raise ValueError("units='snapshot' needs the size of the box")
    scale = 1. if units == 'box' else 1. / float(boxsize)

    if isinstance(sightlines, (str, os.PathLike)):
        entries = []
        with open(sightlines) as file:
            for number, line in enumerate(file, 1):
                columns = line.split('#')[0].replace(',', ' ').split()
                if columns:
                    entries.append(('{0}, line {1}'.format(sightlines, number), columns))
    else:
        entries = [('sightline {0}'.format(i), entry) for i, entry in enumerate(sightlines)]
    if not entries:
        raise ValueError("The list of sightlines is empty.")

    result = []
    for nsight, (where, entry) in enumerate(entries):
        try:
            axis, position, length = _parse(entry)
            position = position * scale
            length   = 1. if length is None else length * scale
            # a little room for rounding when converting to fractions of the box
            if not np.all((position >= -1e-9) & (position <= 1 + 1e-9)):
                raise ValueError("the position is outside the box" + (
                    "; it should be a fraction of the box size, unless units='snapshot'" if units == 'box' else ""))
            if not 0 < length <= 1 + 1e-9:
                raise ValueError("the length must be larger than 0 and at most the size of the box" + (
                    "; it should be a fraction of the box size, unless units='snapshot'" if units == 'box' else ""))
        except (ValueError, TypeError) as error:
            raise ValueError("{0}: {1}".format(where, error)) from None
        position = [float(p) for p in np.mod(np.clip(position, 0., 1.), 1.)]
        length   = min(length, 1.)
        xaxis, yaxis = [i for i in range(3) if i != axis]
        start = (position[xaxis], position[yaxis], position[axis])
        result.append({'ProjectionAxes': (AXES[xaxis], AXES[yaxis], AXES[axis]),
                       'x-axis': xaxis, 'y-axis': yaxis, 'z-axis': axis,
                       'ProjectionStart': start,
                       'x-position': start[0], 'y-position': start[1], 'z-position': start[2],
                       'ProjectionLength': length, 'SightLength': length,
                       'ProjectionExtend': {'extend': False, 'extendfactor': 3},
                       'nsight': nsight})
    return result
