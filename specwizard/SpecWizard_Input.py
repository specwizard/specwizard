import numpy as np
import glob
import h5py
from .Phys import ReadPhys
from .SpecWizard_Elements import Elements
from .reading_simulations import *
from .SimulationInputKeys import get_simkeys

# Physical constants in CGS units
constants = ReadPhys()

wizard = {}

class ReadData:
    """
    This class reads SPH particle data from simulation outputs such as Eagle (Gadget),
    Hydrangea (C-Eagle), or Swift. It requires `Wizard` dictionary, generated from running
    `SpecWizard_BuildInput`, to configure its input parameters.

    Args:
        wizard (dict): A dictionary containing all required simulation and file 
            parameters for data reading, snapshot configurations, and additional settings. 

    Attributes:
        wizard (dict): Configuration parameters for the simulation.
        fdir (str): Directory of the snapshot files.
        fname (str): Full path to the snapshot file.
        simtype (str): Type of simulation (e.g., "eagle", "swift").
        snaptype (str): Snapshot type as specified in wizard.
        readIonFrac (bool): Whether to read ion fraction information.
        groupdic (dict): Dictionary of group configurations for the snapshot type.
        groupname (str): Group name for accessing data in the simulation file.
        header (dict): Header information from the simulation snapshot.
        ToCGS (function): Conversion function for CGS units.
        Hubble (function): Hubble parameter based on input configuration.
    """
    
    def __init__(self, wizard=wizard, verbose=False):
        """
        Initialize the ReadData class with a specified `wizard` dictionary.

        Args:
            wizard (dict): Dictionary of simulation parameters for reading data. 
        """
        self.verbose = verbose
        self.wizard = wizard
        self.fdir = wizard["snapshot_params"]["directory"]
        self.fname = self.fdir + '/' + wizard["snapshot_params"]["file"]
        self.simtype = wizard["file_type"]["sim_type"]
        self.snaptype = wizard["file_type"]["snap_type"]
        self.readIonFrac = wizard['extra_parameters']['ReadIonFrac']['ReadIonFrac']
        sim_keys = get_simkeys(self.simtype)
        groupdic = sim_keys[self.snaptype]
        self.groupdic = groupdic
        groupname = groupdic['groupname']
        self.groupname = groupname    
        self.wizard['short-LOS'] = False
        self.header = self.read_header()
        inputfunc = InputFunctions(fileparams=self.wizard, header=self.header, verbose=self.verbose)
        self.ToCGS = inputfunc.ToCGS
        self.Hubble = inputfunc.Hubble
        self.to_unyt = inputfunc.set_particle_data_to_unyt
        self.to_physical = inputfunc.to_physical


    def read_header(self):
        """
        Read and return header information from the simulation snapshot based on its type.

        Returns:
            dict: A dictionary containing header information of the simulation snapshot.

        Raises:
            ValueError: If the simulation type is not supported.
        """
        return self._reader().read_header()

    def read_particles(self):
        """
        Read particle data from the simulation snapshot and return sightline, particle, 
        and header information.

        Returns:
            dict: A dictionary with keys:
                - 'SightInfo' (dict): Information about the sightline.
                - 'Particles' (dict): Particle data from the simulation.
                - 'Header' (dict): Header information from the simulation snapshot.

        Raises:
            ValueError: If the simulation type is not supported.
        """
        return self._format(*self._reader().read_particles())

    def read_particles_many(self, sightlines):
        """
        Read the particles of many sightlines, reading the snapshot only once.

        The smallest region that contains all the sightlines is read, and only the particles that contribute to at
        least one of them are kept.

        Args:
            sightlines (list): Sightline dictionaries, as returned by read_sightlines.

        Returns:
            iterator: For each sightline, the same dictionary that read_particles returns.
        """
        if self.snaptype != 'snapshot':
            raise ValueError("A list of sightlines needs a full snapshot (snap_type: snapshot); "
                             "the sightlines of a LOS file are chosen with nsight.")
        reader = self._reader()
        reader.share_read(sightlines)

        def read_each():
            for i, sightline in enumerate(sightlines):
                self.wizard['sightline'] = dict(sightline)
                reader.use_sightline(i)
                yield self._format(*reader.read_particles())
        return read_each()

    def _reader(self):
        """The reader for this type of simulation."""
        readers = {'eagle': ReadEagle, 'swift': ReadSwift, 'swift_qlya': ReadSwift, 'colibre': ReadSwift,
                   'hydrangea': ReadHydrangea}
        if self.simtype not in readers:
            raise ValueError("Simulation not supported!")
        return readers[self.simtype](self.wizard, verbose=self.verbose)

    def _format(self, particles, sightline):
        self.wizard['sightline'] = sightline
        self.wizard['Header'] = self.header
        particles = self.to_unyt(part_data=particles)

        return {'SightInfo': sightline, 'Particles': particles, 'Header': self.header}
