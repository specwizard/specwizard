from .SpecWizard_BuildInput import Build_Input
from .SpecWizard_Input import ReadData
from .SpecWizard_Sightlines import read_sightlines
from .SpecWizard_ProjectData import SightLineProjection
from .SpecWizard_ComputeOpticaldepth import ComputeOpticaldepth
from .SpecWizard_Longspectra import LongSpectra
from .SpecWizard_SaveOpticaldepth import OpticalDepth_IO
from .SpecWizard_AnalyseOpticaldepth import Analyse_Opticaldepth
from .SpecWizard_Atomfile import Atomfile
from .SpecWizard_read_obs_data import read_obs_data
from .Phys import ReadPhys
from .SpecWizard_Run_Cloudy import Run_cloudy
from .SpecWizard_IonTables import IonTables
from .SpecWizard_Elements import Elements

#constants = Phys.ReadPhys()

def GenerateShortSpectra(Wizard=[]):

    snapshot  = ReadData(wizard = Wizard)
    data      = snapshot.read_particles()
    return _short_spectrum(Wizard, snapshot, data)


def _short_spectrum(Wizard, snapshot, data):
    """Project the particles of a sightline and compute the optical depths."""
    projected_LOS  = SightLineProjection(Wizard).ProjectData(data)
    opticaldepth   = ComputeOpticaldepth(Wizard).MakeAllOpticaldepth(projected_LOS)
    method         = {'to_physical': snapshot.to_physical}

    opticaldepth['Methods'] = method
    projected_LOS['Methods'] = method
    data['Methods'] = method
    return opticaldepth,projected_LOS,data


def GenerateManyShortSpectra(Wizard, sightlines, units='box'):
    """
    Compute the spectra of many sightlines through a snapshot, reading the snapshot only once.

    The snapshot is read when this function is called. The spectra are then computed one by one while looping over the
    result, so that only one needs to be in memory at a time::

        for optical_depth, projected_data, snap_data in specwizard.GenerateManyShortSpectra(Wizard, 'sightlines.txt'):
            ...

    Args:
        Wizard (dict): Output of Build_Input, for a full snapshot. The list replaces the position, direction and length
            in its 'sightline' section; ProjectionExtend is used for all sightlines. The Wizard itself is not changed.
        sightlines (str or list): Text file with the columns ``direction x y z [length]``, or a list of sightlines. See
            read_sightlines.
        units (str): 'box' if positions and lengths are fractions of the box size, or 'snapshot' if they have the units
            of the coordinates in the snapshot.

    Returns:
        iterator: For each sightline, in order, the same three dictionaries as GenerateShortSpectra. The position and
        number of the sightline are in snap_data['SightInfo'].
    """
    Wizard     = dict(Wizard)
    snapshot   = ReadData(wizard=Wizard)
    boxsize    = snapshot.header['BoxSize']['Value'][0]
    sightlines = read_sightlines(sightlines, units=units, boxsize=float(getattr(boxsize, 'value', boxsize)))
    extend     = Wizard['sightline']['ProjectionExtend']
    for sightline in sightlines:
        if extend:
            sightline['ProjectionExtend'] = dict(extend)
    particles  = snapshot.read_particles_many(sightlines)
    return (_short_spectrum(Wizard, snapshot, data) for data in particles)


def SaveManyShortSpectra(Wizard, sightlines, units='box'):
    """
    Compute the spectra of many sightlines, as GenerateManyShortSpectra does, and write them all to the file set with
    Build_Input.output (or in the Output section of the configuration file). An existing file is replaced.

    Sightline i of the list is stored as LOS_i. Read the file with OpticalDepth_IO(Wizard, create=False).

    Returns:
        str: Name of the file.
    """
    if 'Output' not in Wizard:
        raise ValueError("Set the output file first, with Build_Input.output or the Output section of the "
                         "configuration file.")
    output = None
    for opticaldepth, projected_LOS, data in GenerateManyShortSpectra(Wizard, sightlines, units=units):
        if output is None:
            output = OpticalDepth_IO({**Wizard, 'Header': data['Header']}, create=True)
        output.write_shortspectra_to_file({'nsight': data['SightInfo']['nsight'], 'SightInfo': data['SightInfo'],
                                           'Projection': projected_LOS, 'OpticaldepthWeighted': opticaldepth})
    return output.dirname + output.fname
