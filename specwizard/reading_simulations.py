import h5py 
import glob
from .Phys import ReadPhys
import re
import unyt
import numpy as np
import swiftsimio as sw
import pyread_eagle as read_eagle
import hydrangea as hy
from .SimulationInputKeys import get_simkeys
import copy
from .SpecWizard_Elements import Elements

# physical constants in cgs units
constants = ReadPhys()

# Ratio gamma = H/h between the radius of compact support H and SWIFT's smoothing
# length h, for 3D kernels. SWIFT follows Dehnen & Aly (2012): h is twice the kernel's
# 1D standard deviation, so H = gamma*h (values from SWIFT's src/kernel_hydro.h).
# SpecWizard projects with the M4 kernel and expects H, so multiplying h by gamma of
# the cubic spline gives an M4 kernel with the same width (2 sigma = h) as the kernel
# the run used. (Before this, h was divided by 0.362, the half-width at half-maximum
# of the M4 kernel, which matches no SWIFT kernel.)
SWIFT_KERNEL_GAMMA = {
    'cubic'  : 1.825742,   # Cubic spline (M4)
    'quartic': 2.018932,   # Quartic spline (M5)
    'quintic': 2.195775,   # Quintic spline (M6)
    'c2'     : 1.936492,   # Wendland C2
    'c4'     : 2.207940,   # Wendland C4
    'c6'     : 2.449490,   # Wendland C6
}
# SpecWizard always projects with M4; matching the width (2 sigma) of the run's kernel
# means H_M4 = gamma_M4 * h for every SWIFT kernel.
SWIFT_H_TO_M4_SUPPORT = SWIFT_KERNEL_GAMMA['cubic']


def swift_kernel_name(fname):
    """Return SWIFT's 'Kernel function' attribute from the HydroScheme group, or None."""
    try:
        with h5py.File(fname, 'r') as f:
            name = f['HydroScheme'].attrs['Kernel function']
    except (OSError, KeyError):
        return None
    if isinstance(name, (bytes, np.bytes_)):
        name = name.decode()
    if isinstance(name, np.ndarray):
        name = name.flatten()[0]
        name = name.decode() if isinstance(name, (bytes, np.bytes_)) else str(name)
    return str(name)


def _plain(x, units=None):
    """Strip unyt units (converting to `units` first when both carry units)."""
    if hasattr(x, 'units'):
        if units is not None and str(units) != 'dimensionless' and str(x.units) != 'dimensionless':
            x = x.to(units)
        return np.asarray(x.value)
    return np.asarray(x)


def sightline_particle_mask(positions, support, sightline, xpos, ypos, zpos, los_length, box, periodic=True):
    """
    Select the particles whose kernel can reach the sightline.

    positions : (N,3) particle coordinates
    support   : (N,) radius of compact support H of each particle (same length units)
    xpos, ypos, zpos, los_length, box : sightline position, length and box size

    A particle is kept when |dx| < H and |dy| < H, and when its z-coordinate lies in
    [zpos, zpos+los_length). With periodic=True, dx, dy and dz are wrapped into the box,
    so sightlines near a box face keep the particles on the other side.
    """
    units = box.units if hasattr(box, 'units') else None
    pos   = _plain(positions, units)
    H     = _plain(support, units)
    L     = float(_plain(box, units))
    x0, y0, z0 = (float(_plain(v, units)) for v in (xpos, ypos, zpos))
    length     = float(_plain(los_length, units))

    dx = pos[:, sightline['x-axis']] - x0
    dy = pos[:, sightline['y-axis']] - y0
    dz = pos[:, sightline['z-axis']] - z0
    if periodic:
        dx = dx - L * np.round(dx / L)
        dy = dy - L * np.round(dy / L)
        dz = np.mod(dz, L)

    return np.where((np.abs(dx) < H) & (np.abs(dy) < H) & (dz >= 0) & (dz < length))[0]


def _periodic_interval(lo, hi, L):
    """An interval to read from disk: [lo, hi] when it lies inside [0, L], else the whole axis."""
    if lo < 0 or hi > L or hi - lo >= L:
        return 0., L
    return lo, hi


class ParticleSelection:
    """
    Selects the particles of a snapshot that contribute to a sightline. Shared by the snapshot readers, which provide
      load_region(bounds) : read the region bounds = [(lo, hi), (lo, hi), (lo, hi)] (simulation axes, in the file's
                            length units) and return (positions, smoothing lengths);
      support_factor      : radius of compact support / smoothing length.

    By default the particles are read for one sightline at a time. After share_read(sightlines), the snapshot has been
    read once for all of them: only the particles that contribute to at least one sightline are kept in memory, and
    read_particles() takes those of the sightline chosen with use_sightline(i).
    """
    support_factor = 1.0
    _union         = None       # indices, in the region read, of the particles kept for all sightlines

    def share_read(self, sightlines):
        """Read the snapshot once for a list of sightline dictionaries (as made by Build_Input.Sightline)."""
        header     = self.read_header()
        lines      = [self.inputfunc.BuildLOS(dict(sightline), header) for sightline in sightlines]
        masks      = self._select(sightlines, lines, header)
        self._union = np.unique(np.concatenate(masks))
        self._masks = [np.searchsorted(self._union, mask) for mask in masks]
        self._kept  = {}
        self.inputfunc.keep_attributes = {}         # the attributes of each field are also read only once
        self.use_sightline(0)
        if self.verbose:
            print("Keeping {0} particles for {1} sightlines.".format(len(self._union), len(masks)))

    def use_sightline(self, i):
        """Choose the sightline that the next read_particles() is for (after share_read)."""
        self.los_mask = self._masks[i]

    def select_particles(self, sightline, header):
        """Set los_mask, the particles that contribute to this sightline."""
        if self._union is None:
            self.los_mask = self._select([sightline], [self.inputfunc.BuildLOS(sightline, header)], header)[0]

    def take(self, name, read):
        """The values of a field for the selected particles. read() returns the field for the whole region read."""
        if self._union is None:
            return read()[self.los_mask]
        if name not in self._kept:
            self._kept[name] = read()[self._union]
        return self._kept[name][self.los_mask]

    def _select(self, sightlines, lines, header):
        """
        Read the region around the sightlines and return the indices of the particles that contribute to each.

        Transverse to a sightline the region extends pad on either side; with several sightlines it is the box that
        encloses all of their regions. An interval that would cross a box face is replaced by the whole axis, so the
        read never depends on the reading library wrapping periodic regions. If a particle within pad of a sightline
        has a support radius larger than pad, its neighbours just outside the region may also reach the sightline:
        pad is then increased to that radius and the region is read again.
        """
        box   = header['BoxSize']['Value'][0]
        units = box.units if hasattr(box, 'units') else None
        L     = float(_plain(box, units))
        lines = [[float(_plain(v, units)) for v in line[1:]] for line in lines]        # x, y, z, length, 3 x separation
        pad   = lines[0][4]
        max_iter = 5
        for iteration in range(max_iter):
            bounds = [(L, 0.)] * 3
            for sightline, (x0, y0, z0, length, _) in zip(sightlines, lines):
                for axis, (lo, hi) in (('x-axis', (x0 - pad, x0 + pad)), ('y-axis', (y0 - pad, y0 + pad)),
                                       ('z-axis', (z0, z0 + length))):
                    lo, hi = _periodic_interval(lo, hi, L)
                    axis   = sightline[axis]
                    bounds[axis] = (min(lo, bounds[axis][0]), max(hi, bounds[axis][1]))
            self.load_bounds = bounds
            positions, smoothing = self.load_region(bounds)
            pos    = _plain(positions, units)
            H      = self.support_factor * _plain(smoothing, units)
            reach  = max(pad, H.max()) if len(H) else pad
            finder = _SlabFinder(pos, L, sort=len(lines) > 4)

            masks, H_near = [], 0.
            for sightline, (x0, y0, z0, length, _) in zip(sightlines, lines):
                near = finder.within(sightline['x-axis'], x0, reach)
                p, h = pos[near], H[near]
                dx = p[:, sightline['x-axis']] - x0
                dy = p[:, sightline['y-axis']] - y0
                dx -= L * np.round(dx / L)
                dy -= L * np.round(dy / L)
                H_near = max(H_near, h[(np.abs(dx) < pad) & (np.abs(dy) < pad)].max(initial=0.))
                mask = sightline_particle_mask(p, h, sightline, x0, y0, z0, length, L)
                masks.append(mask if isinstance(near, slice) else np.sort(near[mask]))
            if H_near <= pad or pad >= 0.5 * L:
                break
            if self.verbose:
                print("Particles near the sightline have support radius up to {0:.4g} > read margin {1:.4g}; "
                      "reading a larger region.".format(H_near, pad))
            pad = min(1.05 * H_near, 0.5 * L)
        else:
            print("Warning: the region read around the sightline may miss particles with very large "
                  "smoothing lengths (support radius {0:.4g} > margin {1:.4g}).".format(H_near, pad))
        return masks


class _SlabFinder:
    """Finds the particles within a distance of a plane. Sorting once per axis pays off for many sightlines."""
    def __init__(self, pos, L, sort):
        self.pos, self.L, self.sort = pos, L, sort
        self.sorted = {}

    def within(self, axis, x0, reach):
        """Particles with |x - x0| <= reach (periodic) along axis, as indices; or all of them, as a slice."""
        if not self.sort or 2 * reach >= self.L:
            return slice(None)
        if axis not in self.sorted:
            order = np.argsort(self.pos[:, axis])
            self.sorted[axis] = (order, self.pos[order, axis])
        order, x = self.sorted[axis]
        pieces = []
        for shift in (-self.L, 0., self.L):
            lo = np.searchsorted(x, x0 + shift - reach, side='left')
            hi = np.searchsorted(x, x0 + shift + reach, side='right')
            pieces.append(order[lo:hi])
        return np.concatenate(pieces)


class InputFunctions:
    
    def __init__(self,fileparams={},header=None, verbose=False):
        """"
        This class containes a set of functions that are commonly shared among the different classes that read the data from simulations.
        
        Parameters
        ----------
        
        fileparams: dictionary
        The Wizard dictionary created by SpecWizard_BuildInput
        """ 
        
        self.keep_attributes = None      # set to a dictionary to read the attributes of each group only once
        self.verbose    = verbose
        self.fileparams = fileparams
        self.fdir       = fileparams["snapshot_params"]["directory"]
        self.fname      = self.fdir + '/' + fileparams["snapshot_params"]["file"]
        self.simtype    = fileparams["file_type"]["sim_type"]
        self.snaptype   = fileparams["file_type"]["snap_type"]
        self.readIonFrac = fileparams['extra_parameters']['ReadIonFrac']['ReadIonFrac'] 
        sim_keys  = get_simkeys(self.simtype)
        groupdic  = sim_keys[self.snaptype]
        self.groupdic = groupdic
        self.sightline = self.fileparams['sightline']
        groupname = groupdic['groupname']
        self.groupname = groupname
        
        if header != None:
            self.header = header
        
    def read_group(self, groupname ='Header',alt_fname=None):
        """
        Read the attributes of a specific hdf5 data group
        
        Parameters
        ----------
        
        groupname : str
        Name of the data group to read attributes.
        
        
        Returns
        -------
        
        out : dictionary 
        Dictionary with the name (key) and value of the attribute. 
        """
    # read all entries for this particular hdf5 group
        if alt_fname == None:
            fname = self.fname
        else:
            fname = alt_fname
        if self.keep_attributes is not None and (fname, groupname) in self.keep_attributes:
            return dict(self.keep_attributes[(fname, groupname)])
        hfile = h5py.File(fname, "r")
        group    = hfile[groupname]
        grp_dict = {}
        for k in group.attrs.keys():
            grp_dict[k]= group.attrs[k]

        hfile.close()
        if self.keep_attributes is not None:
            self.keep_attributes[(fname, groupname)] = dict(grp_dict)
        
        return dict(grp_dict)

    def set_unit(self, vardescription = 'text describing variable', Lunit=constants['Mpc'], aFact=1.0, hFact=1.0):
        """
        Formats into a dictionary the information for converting to CGS units. Using the toCGS function.  
        
        Parameters
        ----------
        
        vardescription : str
        Description of the variable e.g Mass of the gas particle
        
        Lunit  : float 
        Conversion factor to CGS.
        
        aFact : float
        Exponent of the scale factor $a$ for conversion to physical units. 
        
        hFact : float
        Exponent of the Hubble parameter $h=H/100$, some quantities in some simulations are divided by h. 
        
        Returns
        -------
        
        out : dictionary
        Formated dictionary with the necesary informations to conver to physical CGS units. 
        """
        return {'VarDescription': vardescription, 'CGSConversionFactor':Lunit, 'aexp-scale-exponent' :aFact, 'h-scale-exponent': hFact}

    
    def Hubble(self):
        """
         Hubble constant at redshift z, in units 1/s
        """
        H0  = self.header["Cosmo"]["H0"]
        z   = self.header["Cosmo"]["Redshift"]
        # not "H0 *= ...": H0 is a unyt quantity, and an in-place product would overwrite the header's H0
        Hz  = H0 * np.sqrt(self.header["Cosmo"]["OmegaMatter"] * (1.+z)**3 + self.header["Cosmo"]["OmegaLambda"])
        return Hz
    
    def FormatTxt(self,text):
        """
        Format text into lower case and eliminate spaces
        
        Parameters
        ----------
        
        text : str
        
        Returns
        -------
        
        out : str
        
        Text formated with lower case and no white spaces
        """
        return text.lower().replace(" ","")
    
    def set_sightlineparams(self,sightline,header):
        """
        Adds to the Wizard['sightline'] dictionary extra information about of the sightline, This is use specifically if a LOS file is used.
        
        Parameters
        ----------
        
        sightline : dictionary 
        sightline dictionary from the Wizard dictionary
        
        header    : dictionary 
        Header read from the simulation data. 
        
        Returns
        -------
        
        out : dictionary
        Returns the updated sightline dictionary/
        """
        
        self.header = header
        if self.snaptype == 'los':
            # We read extra information about the sightline located in the data file. Such position of the sightline, orientation, boxsize ...
            groupdic     = self.groupdic
            groupname    = groupdic['groupname'].format(sightline['nsight'])
            sightline_s  = self.read_group(groupname = groupname)
            try:
                num_particles = sightline_s[groupdic['Number_of_part_this_los']]
            except: 
                num_particles = 0
            box_size = header["BoxSize"]['Value'][0]
            xaxis  = sightline_s[groupdic['x-axis']]
            yaxis  = sightline_s[groupdic['y-axis']]
            zaxis  = sightline_s[groupdic['z-axis']]
            xpos   = sightline_s[groupdic['x-position']] / box_size.value
            ypos   = sightline_s[groupdic['y-position']] / box_size.value
            zpos   = 0 

            sightline    = { 'nsight': sightline['nsight'], 
                            'Number_of_part_this_los': num_particles,
                             'x-axis': xaxis,
                             'x-position': xpos,
                             'y-axis': yaxis,
                             'y-position': ypos,
                             'z-axis': zaxis,
                             'z-position': zpos}
            if (self.simtype == 'swift') or (self.simtype == 'colibre'):
                sightline['z-position'] = 0.
                sightline['x-axis']     = xaxis[0]
                sightline['y-axis']     = yaxis[0]
                sightline['z-axis']     = zaxis[0]  
            sightline['short-LOS'] = False
            sightline['ProjectionLength'] = 1 
            sightline['ProjectionExtend'] = {"extend":False,"extendfactor":1}

        # compute the velocity extent of the simulation volume in the sightline direction
        z_axis  = sightline["z-axis"]        
        box_cgs = self.to_physical(header["BoxSize"])[z_axis].in_cgs()       # in proper cm
        box_kms = box_cgs.to('km') * self.Hubble()# in km/s
        unit    = self.set_unit(vardescription='Extent of simulation volume in direction of projection in terms of Hubble velocity',
                        Lunit  = 1,
                        aFact  = 0.,
                        hFact  = 0.)
        
        sightline["Boxkms"] = {'Value': box_kms, 'Info': unit}
        sightline["Boxkms"]['Info'].pop('CGSConversionFactor','None')
        #
        box      = header["BoxSize"]["Value"][z_axis]
        box      = {'Value':box, 'Info': header["BoxSize"]['Info']}
        sightline["Box"] = box
        
        sightline['short-LOS'] = False
        if sightline['ProjectionLength'] < 1:
            sightline['short-LOS'] = True

        return sightline
        
    def BuildLOS(self,sightline,header):
        """
        Build LOS from full simulation box. Takes the spatial information provided by the user during BuildInput, and shape it so it can be used by     ReadEagle, swiftsim io. This to build the desire sightline.  
        
        Parameters
        ---------- 
        
        sightline : dictionary
        sightline dictionary from Wizard['sightline'] 
        
        header    : dictionary 
        Header read from the simulation data. 
        
        Returns
        -------
        (tuple): tuple containing:
        
            axis_dic (dictionary) Maps the user specified sightline axes to the simulation axes. 
            xpos (float) x-position of the sightline in the same units of length from the simulation
            ypos (float) y-position of the sightline in the same units of length from the simulation
            zpos (float) z-position of the sightline in the same units of length from the simulation
            los_length-(float) sightline length in the same units of length from the simulation.
            msl_x3 (float) three times the mean separation length between the particles. 
        
        """
        
        def MeanSeparationLenght(N,V):
            
            """
            We calculate the mean separation length to define the region that will be masked by the simulation reading function.

            Parameters
            ----------

            V : float
                Volume of the simulation
            N : int
                Total number of particles

            Returns
            -------

            out : float 
                Mean separation length. 
            """
            ninv = V/N
            return pow(ninv,1/3)
                    
        # We calculate the mean separation length to define the region that will be masked by the simulation reading function. 
        N = header['NumPartTot']['Value']
        V = np.prod(header['BoxSize']['Value'])
        msl_x3 = 3*MeanSeparationLenght(N,V)
        # We get the los_lenght as a fraction and multiply by the box size so we can extract particles from 
        # z-position to z-position+los_length 
        
        if sightline['ProjectionLength'] < 1:
            sightline['short-LOS'] = True

        los_length  = sightline['ProjectionLength']        
        xpos        = sightline['x-position']
        ypos        = sightline['y-position']
        zpos        = sightline['z-position']
        
        box         = header['BoxSize']['Value'][0]
    
        los_length  *= box
        xpos        *= box
        ypos        *= box
        zpos        *= box
        
        xmin,xmax = [xpos-msl_x3,xpos+msl_x3]
        ymin,ymax = [ypos-msl_x3,ypos+msl_x3]
        zmin,zmax = [zpos,zpos+los_length]
        axis_dic = {sightline['x-axis']:[xmin,xmax],
                    sightline['y-axis']:[ymin,ymax],
                    sightline['z-axis']:[zmin,zmax]}

        #Since the simulation reading functions use the simulation convention of axis we adjust them.
        sim_xmin,sim_xmax = axis_dic[0]
        sim_ymin,sim_ymax = axis_dic[1]
        sim_zmin,sim_zmax = axis_dic[2]
        
        
        return axis_dic,xpos,ypos,zpos,los_length,msl_x3
    
    
    
    def ReadAndShapeIonFrac(self,read_variable,particles,groupname):
        """
        
         Reads and formats the ion fraction information from simulations that have that information. Currently only supported by Colibre
         
         Parameters
         ----------
         
         read_variable : function
         Function that reads the particle data for the simulation. This is function is defined in SpecWizard_ReadData
         
         particles : dictionary
         Particle dictionary containg all the other particle properties. This is for proper conversion of the ion fractions.
         
         groupname : str
         Name of the hdf5 group in which the ion fractions are located. 
         
         Returns
         -------
         
         out : dictionary
         Formated dictionary with the ion fractions.
         
        """
        
        groupdic         = self.groupdic
        userions         = self.fileparams['ionparams']['Ions']

#        if self.simtype == 'eagle':
            #In this case we use the output from urchin the ion fractions are in different files from the snapshot but they can be read using readeagle
#                IonFracs = {}

#                IonFracs[ion] = {'Value': IonFrac['Value'],'Info': IonFrac['Info']}

        if self.simtype == 'colibre':

            # In the case of colibre the ion fraction is saved as a fraction of hydrogen content, while specwizard uses ion as a fraction of the element of the ion. 
            atomfile = self.fileparams['ionparams']['atomfile']
            elements = Elements(atomfile)
            elementnames = [name[0] for name in userions] 
            elements_info = elements.ElementParameters(ElementNames=elementnames)

            IonFracs = {}
            colfile    = h5py.File(self.fname,'r')
            col_ions   = colfile['SubgridScheme']['NamedColumns']['SpeciesFractions'][...].astype('str')

#            print((1./(1+self.header["Cosmo"]["Redshift"]))**particles['Densities']['Info']["aexp-scale-exponent"])
            handy_dens = copy.deepcopy(particles['Densities'])
            handy_dens['Value'] = self.assing_unit_unyt(particles['Densities'],'Densities')
            Abundances = particles['Abundances']
            dens_cgs   = self.to_physical(handy_dens).in_cgs()
            nH         = dens_cgs * Abundances['Hydrogen']['Value'] / constants['mH']

            col_ions_formated = np.array([self.FormatTxt(col_ion) for col_ion in col_ions])
            req_ions_formated = np.array([self.FormatTxt(ion) for _, ion in userions])
            mask_req_in_col = np.isin(req_ions_formated, col_ions_formated)
            ions_we_have = np.where(mask_req_in_col)[0]
            for elements, ion in np.array(userions)[ions_we_have]:
                mass_e   =  elements_info[elements]['Weight'] * constants['amu']
                ne       = dens_cgs * Abundances[elements]['Value'] / mass_e
                ion_formated = self.FormatTxt(ion)
                ions_indx = np.where(col_ions_formated==ion_formated)[0]
                ionname   = str(col_ions[ions_indx][0])
                IonFrac =  read_variable(varname = groupname + '/' + groupdic['IonFractions'] + '/'+ ionname)
                # COLIBRE stores n_ion/n_H; convert to n_ion/n_element. Particles without the element
                # (ne = 0) get a zero fraction instead of 0*inf = NaN.
                ratio = np.zeros(len(ne))
                # nH and ne are both mass density / mass in g, so they carry the same units
                ne_value, nH_value = np.asarray(getattr(ne, 'value', ne)), np.asarray(getattr(nH, 'value', nH))
                has_element = ne_value > 0
                ratio[has_element] = nH_value[has_element] / ne_value[has_element]
                IonFrac['Value'] = IonFrac['Value'] * ratio
                
                IonFracs[ion] = {'Value': IonFrac['Value'],'Info': IonFrac['Info']}
        return IonFracs    
    
    def set_fractions_metallicity(self,read_variable,particles):
        """
        Reads the element fraction and metallicities of particles. The metallicity is used in some ionization tables (e.g Ploeckinger)
        
        Since simulations do not contain metallicity or element fraction. This fuction attempts to read the simulation data, if it fails it set some default values
        Sets metallicities to zero 
        Sets elemen fraction of hydrogen and helium to primordial values.
        
        Parameters
        ----------
        
        read_variable : function
        Function that reads the particle data for the simulation. This is function is defined in SpecWizard_ReadData

        particles : dictionary
        Particle dictionary containg all the other particle properties. 
        
        
        Returns
        -------
        
        out : tuple containing:
            element2do (list) : list of strings of the intersection between the user input elements and the elements available in the ionization table. 
            abundances (dictionary) : formated dictionary with the available element abundances.
            metallicity (dictionary) : formated dictionary with the particle metallicities. 
            
        
        
        """
        groupdic         = self.groupdic 
        groupname        = self.groupname
        elementnames     = groupdic['elementnames']
        userions         = self.fileparams['ionparams']['Ions']
        elements_we_want = np.array([userions[i][0] for i in range(len(userions))])
        elements2do      = np.intersect1d(elements_we_want,elementnames)
        abundances = {}
        unit       = self.set_unit(vardescription = 'mass fraction of element',Lunit=1.0, aFact=0.0, hFact=0.0) 

        if self.snaptype == 'los':
            groupname    = groupdic['groupname'].format(self.sightline['nsight'])
            
        try:    
            

            if len(elements2do) == 0:
                print("ERROR! No valid element or element name!")


            for elementname in elements2do:
                #now ElementAbundace can also be switched to ElementAbundanceDiffuse 
                values  = read_variable(varname = groupname +'/'+ groupdic['ElementAbundance']+'/'+ elementname)['Value']
                info    = unit
                abundances[elementname] = {'Value':values, 'Info': unit}
        except:
            if self.verbose:
                print("Variable 'Element fraction' not found. I will be using primordial quantities, setting X = {0:1.3f}".format(1-constants['Y']))
            hydrogen    = np.zeros_like(particles['Densities']['Value']) + 1. - constants['Y']
            abundances['Hydrogen'] = {'Value':hydrogen, 'Info':unit}
            helium      = np.zeros_like(particles['Densities']['Value']) + constants['Y']
            abundances['Helium']  = {'Value':helium, 'Info':unit}

        #Check if metallicities are available. 
        try: 
            metallicity  = read_variable(varname = groupname + '/' + groupdic['Metallicities'])
        except:
            if self.verbose:
                print("Variable 'Metallicities' not found. Setting metallicities to zero.")
            metallicity = np.zeros_like(particles['Densities']['Value'])
            unit        = self.set_unit(vardescription = 'mass fraction of metals', 
                                       Lunit=1.0, aFact=0, hFact=0)
            metallicity = {'Value':metallicity, 'Info':unit} 
            

        
        return elements2do,abundances,metallicity

    
    def flip_los(self,data,sightinfo):
        """
        This function will put the long projected axis as the third column in the output. So the longest part of the sightline will always be at [:,2]
        
        Parameters
        ----------
        
        data : array 
        Data array contaning 3D data (e,g positions, velocities)
        
        sightinfo : dictionary
        Dictionary with the sightline info this should be part of the Wizard dictionary from BuildInput
        
        Returns
        -------
        
        out : array
        Formated data array. With the modified axis. 
        
        """
        
        temp = data.copy()
        temp[:,0] = data[:,sightinfo['x-axis']]
        temp[:,1] = data[:,sightinfo['y-axis']]
        temp[:,2] = data[:,sightinfo['z-axis']]

        return temp
    
    
    def ToCGS(self, variable):
        """ 
        Return simulations values for this variable in proper cgs units (no h)
        
        Parameters
        ----------
        
        variable : dictionary 
        Dictionary of attribute to be converted to CGS.
        
        Returns
        -------
        
        out : array 
        array of the CGS converted quantity. 
        
        """
        return variable["Value"] * self.CGSunit(variable)
    
    
    
    def CGSunit(self, variable):
        """ 
        Use the information in the variable to compute the factor needed to convert
        simulation values to proper, h-free cgs units.
        This is of the form:
        proper value = simulation value * CGSunit, where
        CGSunit = CGSConversionFactor * h**hexpo * a**aexpo
        This is used by the ToCGS function. 
        
        Parameters
        ----------
        
        variable : dictonary
        Formated dictionary of the attribute we wish to covert to CGS.
        
        Returns
        ------- 
        
        out : float
        Conversion factor for physical CGS. 
        
        """
        #header     = self.read_group()
        #dependence on expansion factor
        #ascale     = (1./(1+self.header["Cosmo"]["Redshift"]))**variable["Info"]["aexp-scale-exponent"]

        # dependence on hubble parameter
        #hscale     = (self.header["Cosmo"]["HubbleParam"])**variable["Info"]["h-scale-exponent"]
        
        #
        return variable["Info"]["CGSConversionFactor"] #* ascale * hscale
    

    def set_SFR(self,read_variable,groupname,particles):
        """
        Attempts to read star formation rates, if not creates a zero array. For some users dealing with star forming particles in important and how to deal with them is part of BuildInput. 
        
        Parameters
        ----------
        
        read_variable : function
        Function that reads the particle data for the simulation. This is function is defined in SpecWizard_ReadData

        particles : dictionary
        Particle dictionary containg all the other particle properties. 

        groupname : str
        Name of the hdf5 group in which the SFR is located. 
        
        
        """
        groupdic     = self.groupdic 
        particlesSFR = {}
        try:

            SFR    = read_variable(varname = groupname + '/' + groupdic['StarFormationRate'])
            particlesSFR['StarFormationRate'] = SFR
        except:
            if self.verbose:
                print("'Variable 'Star formation Rate' not found. Setting the SFR to zero.")
            SFR         = np.zeros_like(particles['Masses']['Value']) 
            unit        = self.set_unit(vardescription = 'Star Formation Rate', 
                           Lunit=1.0, aFact=0, hFact=0)
            particlesSFR['StarFormationRate'] = {'Value':SFR, 'Info':unit} 
            
        return particlesSFR['StarFormationRate']
    def unyt_dict(self,):
        '''
        returns unyt dictionary 
        '''
        unyt_dict = {}

        unyt_dict["In"] = {"Positions": unyt.cm,
                    "Masses":unyt.g,
                    "Velocities":unyt.cm/unyt.s,
                    "Densities":unyt.g/unyt.cm**3,
                    "Temperatures":unyt.K,
                    "SmoothingLengths":unyt.cm,
                    "Abundances":unyt.dimensionless,
                    "SimulationIonFractions":unyt.dimensionless,
                    "Metallicities":unyt.dimensionless,
                    "StarFormationRate":unyt.g/unyt.s,
                    "BoxSize":unyt.cm}


        unyt_dict["Out"] = {"Positions": unyt.Mpc,
                    "Masses":1e10*unyt.Msun,
                    "Velocities":unyt.km/unyt.s,
                    "Densities":1e10*unyt.Msun/unyt.Mpc**3,
                    "Temperatures":unyt.K,
                    "SmoothingLengths":unyt.Mpc,
                    "Abundances":unyt.dimensionless,
                    "SimulationIonFractions":unyt.dimensionless,
                    "Metallicities":unyt.dimensionless,
                    "StarFormationRate":unyt.Msun/unyt.s,
                    "BoxSize":unyt.Mpc}

        return unyt_dict 

    def assing_unit_unyt(self,quantity,item_name):

        '''
        Converts the quantity into a unyt array. 
        '''

        unyt_dictionary = self.unyt_dict()
        item_value = unyt.unyt_array(self.ToCGS(quantity),unyt_dictionary["In"][item_name])
        return item_value.to(unyt_dictionary["Out"][item_name])



    def set_particle_data_to_unyt(self,part_data):
        
        test_unyt = {}


        for item in part_data.keys():
            if item == "Elements":
                continue
            if item == "Abundances" or item == "SimulationIonFractions":
                test_unyt[item] = {}

                for abun in part_data[item]:

                    test_unyt[item][abun] = {}
                    test_unyt[item][abun]['Value'] = self.assing_unit_unyt(part_data[item][abun],item)
                    test_unyt[item][abun]['Info']  =  {}
                    test_unyt[item][abun]['Info']['VarDescription'] = item+" from the simulation particle data. The units are in co-moving and units are descrived in the unyt array."             
                    test_unyt[item][abun]['Info']['aexp-scale-exponent'] = part_data[item][abun]['Info']['aexp-scale-exponent']
                    test_unyt[item][abun]['Info']['h-scale-exponent'] = part_data[item][abun]['Info']['h-scale-exponent']
                continue

            else:
                test_unyt[item] = {}
                test_unyt[item]['Value'] = self.assing_unit_unyt(part_data[item],item)
                test_unyt[item]['Info']  =  {}
                test_unyt[item]['Info']['VarDescription'] = item+" from the simulation particle data. The units are in co-moving and units are descrived in the unyt array."             
                test_unyt[item]['Info']['aexp-scale-exponent'] = part_data[item]['Info']['aexp-scale-exponent']
                test_unyt[item]['Info']['h-scale-exponent'] = part_data[item]['Info']['h-scale-exponent']

        return test_unyt

    def to_physical(self,variable):
        '''
        Convert unyt arrya from comoving to physical
        '''

        ascale     = (1./(1+self.header["Cosmo"]["Redshift"]))**variable["Info"]["aexp-scale-exponent"]

        # dependence on hubble parameter
        hscale     = (self.header["Cosmo"]["HubbleParam"])**variable["Info"]["h-scale-exponent"]


        return variable['Value']*ascale*hscale

        


    
    
    
class ReadEagle(ParticleSelection):

    
    def __init__(self,fileparams={}, verbose=False):
        
        """
        Class that contains functions to read particle data from the eagle simulation. It uses the python port of ReadEagle:
        https://github.com/kyleaoman/pyread_eagle
        
        Parameters
        ----------
        
        
        fileparams : dictionary
        The Wizard dictionary, output from SpecWizard_BuildInput
        """
        self.verbose    = verbose
        self.fileparams = fileparams
        self.fdir       = fileparams["snapshot_params"]["directory"]
        self.fname      = self.fdir + '/' + fileparams["snapshot_params"]["file"]
        self.simtype    = fileparams["file_type"]["sim_type"]
        self.snaptype   = fileparams["file_type"]["snap_type"]
        self.readIonFrac = fileparams['extra_parameters']['ReadIonFrac']['ReadIonFrac'] 
        sim_keys        = get_simkeys(self.simtype)
        groupdic        =  sim_keys[self.snaptype]
        self.groupdic = groupdic
        
        groupname = groupdic['groupname']
        self.groupname = groupname        
        self.inputfunc = InputFunctions(fileparams)
    
    
    
    def read_header(self):
        """
        Reads header from the eagle simulation. 
        
        
        """

        header = self.inputfunc.read_group()
 
        # the unit and h-dependence of Eagle is not stated; We assume it is in cMpc/h
        boxsize  = np.array([1.0, 1.0, 1.0 ]) * header['BoxSize']
        boxunit  = self.inputfunc.set_unit(vardescription="Extent of simulation volume", 
                                Lunit=constants['Mpc'], 
                                aFact=1.0, 
                                hFact=-1.0)
        box      = {'Value':boxsize, 'Info':boxunit}
        boxsize  = self.inputfunc.assing_unit_unyt(box,'BoxSize')
        box      = {'Value':boxsize, 'Info':boxunit}
        box['Info'].pop('CGSConversionFactor',None)

        
        h        = header['HubbleParam']
        #
        cosmo    = {'Redshift'    : header['Redshift'], 
                    'HubbleParam' : h,
                    'OmegaMatter' : header['Omega0'],
                    'OmegaBaryon' : header['OmegaBaryon'],
                    'OmegaLambda' : header['OmegaLambda']}

        numpartval   = header['NumPart_Total'][0]
        numpartunit  = self.inputfunc.set_unit(vardescription="Total number of gas particles in the simulation", 
                                Lunit=1, 
                                aFact=0, 
                                hFact=0)
        numpart      = {'Value':numpartval,'Info':numpartunit}
        numpart['Info'].pop('CGSConversionFactor',None)

        initMassTable = header['MassTable']

        DMmass        = initMassTable[1]
        OmegaDM       = (cosmo['OmegaMatter']-cosmo['OmegaBaryon'])
        Gasmass       = DMmass * (cosmo['OmegaBaryon']/OmegaDM)

        Dmunit        = self.inputfunc.set_unit(vardescription="Initial Dark Matter mass", 
                                Lunit=1.989e43,                                     
                                aFact=0, 
                                hFact=-1)
        Gmunit        = self.inputfunc.set_unit(vardescription="Initial Gass particle mass", 
                                Lunit=1.989e43,                                     
                                aFact=0, 
                                hFact=-1)
        DMmass        = {'Value':DMmass,'Info':Dmunit}
        DMmass  = self.inputfunc.assing_unit_unyt(DMmass,'Masses')
        DMmass        = {'Value':DMmass,'Info':Dmunit}
        DMmass['Info'].pop('CGSConversionFactor',None)

        Gasmass       = {'Value':Gasmass,'Info':Gmunit}
        Gasmass  = self.inputfunc.assing_unit_unyt(Gasmass,'Masses')
        Gasmass       = {'Value':Gasmass,'Info':Gmunit}
        Gasmass['Info'].pop('CGSConversionFactor',None)
        MassTable     = {'DarkMatterMass':DMmass,'GasMass':Gasmass}
        
        # compute some extra variables
        H0            = h * 100 * 1e5 * unyt.cm / unyt.s / constants["Mpc"]      # H0 in 1/s
        rhoc          = 3*H0**2 / (8*np.pi*constants["Grav"]) # critical density in g/cm^3
        cosmo["H0"]   = H0
        cosmo["rhoc"] = rhoc
        cosmo["rhob"] = rhoc * cosmo["OmegaBaryon"]

        Header = {'BoxSize':box, 'Cosmo' : cosmo, 'NumPartTot':numpart, 'MassTable':MassTable}

        if self.verbose:
            print(" -- ReadEagle: Simulation parameters: box = {0:2.4f}, z = {1:1.2f}, particle masses are: gas = {2:1.3e}, dm = {3:1.2e}".format((box['Value'][0]).to('Mpc'), header['Redshift'], Gasmass['Value'].to('Msun'), DMmass['Value'].to('Msun')))
        
        return Header

    def load_region(self, bounds):
        (x0, x1), (y0, y1), (z0, z1) = bounds
        self.RE_snap = read_eagle.EagleSnapshot(self.fname)
        self.RE_snap.select_region(x0, x1, y0, y1, z0, z1)
        # Gadget-style smoothing length is already the radius of compact support
        return (self.RE_snap.read_dataset(0,'Coordinates') * unyt.Mpc,
                self.RE_snap.read_dataset(0,'SmoothingLength') * unyt.Mpc)

    def read_particles(self):
        """
        Read the all the needed particle properties for the calculation of the spectra. Both for snapshots and line of sight files. 
        """
        
        groupname = self.groupname
        groupdic  = self.groupdic
        header    = self.read_header() 
        sightline = self.fileparams['sightline']
        
        sightline = self.inputfunc.set_sightlineparams(sightline,header)
        
        if self.snaptype == 'los':
            groupname    = groupdic['groupname'].format(sightline['nsight'])

        if self.snaptype == 'snapshot':
            self.select_particles(sightline, header)

        particles = {'Densities'        : self.read_variable(varname = groupname + '/' + groupdic['Densities']),
                     'SmoothingLengths' : self.read_variable(varname = groupname + '/' + groupdic['SmoothingLengths']),
                     'Masses'           : self.read_variable(varname = groupname + '/' + groupdic['Masses']),
                     'Positions'        : self.read_variable(varname = groupname + '/' + groupdic['Positions']),
                     'Velocities'       : self.read_variable(varname = groupname + '/' + groupdic['Velocities']),
                     'Temperatures'     : self.read_variable(varname = groupname + '/' + groupdic['Temperatures']),
                     'Elements'         : None, 
                     'Abundances'       : None  }
            
        elements,abundances,metallicities    = self.inputfunc.set_fractions_metallicity(self.read_variable,particles)    
        
        particles['Elements']   = elements
        particles['Abundances'] = abundances
        particles['Metallicities'] = metallicities
        
        if self.fileparams['ionparams']['SFR_properties']['modify_particle']:            
            particles['StarFormationRate']   = self.inputfunc.set_SFR(self.read_variable,groupname,particles)

        if self.readIonFrac:
            IonFracs = {}
            fname_urchin = self.fileparams['extra_parameters']['ReadIonFrac']['fname_urchin']
            h1_name    = self.fileparams['extra_parameters']['ReadIonFrac']['HI']
            self.inputfunc = InputFunctions(self.fileparams)
            snapshot     = self.RE_snap
            self.RE_snap = read_eagle.EagleSnapshot(fname_urchin)
            (x0, x1), (y0, y1), (z0, z1) = self.load_bounds     # same region as the snapshot, so los_mask applies
            self.RE_snap.select_region(x0, x1, y0, y1, z0, z1)
            IonFrac = self.read_variable(varname = groupname + '/' + h1_name,alt_fname=fname_urchin)        
            self.RE_snap = snapshot
            IonFracs["H I"] = {'Value': IonFrac['Value'],'Info': IonFrac['Info']}
            particles['SimulationIonFractions'] = IonFracs

        particles['Positions']['Value'] = self.inputfunc.flip_los(particles['Positions']['Value'],sightline)
        particles['Velocities']['Value'] = self.inputfunc.flip_los(particles['Velocities']['Value'],sightline)        
        
        return particles,sightline
        
        
    def read_variable(self,varname='PartType0/Density',alt_fname=None):
        """
        Reads a particular hdf5 group and formats it's attributes
        
        Parameters
        ----------
        
        varname : str
        name of the hdf5 group with full hdf5 path
        """
        
        if self.snaptype == 'los':
            info   = self.inputfunc.read_group(groupname = varname)
            # The meta data of the velocities is incorrect in gadget los files
            # The output in the file is the internal velocity unit, a^2 dx/dt.
            # To correct this to proper peculiar velocity, we need to divide by the expansion factor
            if self.snaptype == 'los':
                if self.IsVelocity(varname):
                    info["VarDescription"]      = 'Co-moving velocities. Physical v_p = a dx/dt  = Velocities a^(-1) U_V [cm/s]'
                    info['aexp-scale-exponent'] = -1

                hfile  = h5py.File(self.fname, "r")
                values = np.array(hfile[varname][...])
                hfile.close()
        
        if self.snaptype =='snapshot':
            varname_frmtd = varname.replace("PartType0/","")
            values = self.take((alt_fname, varname), lambda: self.RE_snap.read_dataset(0,varname_frmtd))
            if alt_fname == None:
                info   = self.inputfunc.read_group(groupname = varname)
            else:
                info   = self.inputfunc.read_group(groupname = varname,alt_fname=alt_fname)
        return {'Value': values, 'Info': info}
        
    def IsVelocity(self, name):
        """
        Check whether we are reading the velocity variable. This check is needed since line of sight files from eagle uses a wrong conversion factors for velocities. 
        """
        words    = name.split('/')
        Velocity = False
        for word in words:
                if (word == 'Velocity') or (word == 'Velocities'):
                    Velocity = True
        return Velocity


    
class ReadSwift(ParticleSelection):
    
    """
    Class that contains functions to read particle data produced by the SWIFT code. it uses the python library swiftsim.io 
    https://github.com/SWIFTSIM/swiftsimio

    Parameters
    ----------


    fileparams : dictionary
        The Wizard dictionary, output from SpecWizard_BuildInput
    """
    
    
    def __init__(self,fileparams={}, verbose=False):
        self.verbose    = verbose
        self.fileparams = fileparams
        self.fdir       = fileparams["snapshot_params"]["directory"]
        self.fname      = self.fdir + '/' + fileparams["snapshot_params"]["file"]
        self.simtype    = fileparams["file_type"]["sim_type"]
        self.snaptype   = fileparams["file_type"]["snap_type"]
        self.readIonFrac = fileparams['extra_parameters']['ReadIonFrac']['ReadIonFrac'] 
        sim_keys        = get_simkeys(self.simtype)
        groupdic        =  sim_keys[self.snaptype]
        self.groupdic = groupdic
        
        groupname = groupdic['groupname']
        self.groupname = groupname        
        self.inputfunc = InputFunctions(fileparams)
    
    
    
    def read_header(self):
        
        """
        Reads header as produced by SWIFT. This includes the COLIBRE simulation.  
        
        
        """
        
        header    = self.inputfunc.read_group()
        cosmology = self.inputfunc.read_group('Cosmology')
        units     = self.inputfunc.read_group('Units')
        boxsize   = np.array(header['BoxSize'])
        boxunit   = self.inputfunc.set_unit(vardescription="Extent of simulation volume", Lunit=units['Unit length in cgs (U_L)'], aFact=1.0, hFact=0.0) # co-moving, no-h
        box       = {'Value':boxsize, 'Info':boxunit}
        boxsize  = self.inputfunc.assing_unit_unyt(box,'BoxSize')
        box      = {'Value':boxsize, 'Info':boxunit}
        box['Info'].pop('CGSConversionFactor',None)
        
        #
        H0        = cosmology['H0 [internal units]'][0] / units['Unit time in cgs (U_t)'][0] # in 1/s
        H0        = H0 * constants['Mpc'] / 1e5     # in km/s/Mpc
        h         = (H0 / 100).value                       # in units 100km/s/Mpc

        cosmo     = {'Redshift'   : cosmology['Redshift'][0], 
                    'HubbleParam' : h,
                    'OmegaMatter' : cosmology['Omega_m'][0],
                    'OmegaBaryon' : cosmology['Omega_b'][0],
                    'OmegaLambda' : cosmology['Omega_lambda'][0]}

        numpartval   = header['NumPart_Total'][0]
        numpartunit  = self.inputfunc.set_unit(vardescription="Total number of gas particles in the simulation", 
                                Lunit=1, 
                                aFact=0, 
                                hFact=0)
        numpart      = {'Value':numpartval,'Info':numpartunit}  
        numpart['Info'].pop('CGSConversionFactor',None)


        initMassTable = header['InitialMassTable']

        DMmass        = initMassTable[1]
        Gasmass       = initMassTable[0]

        Dmunit        = self.inputfunc.set_unit(vardescription="Initial Dark Matter mass", 
                                Lunit=1.98841e43,                                     
                                aFact=0, 
                                hFact=0)
        Gmunit        = self.inputfunc.set_unit(vardescription="Initial Gass particle mass", 
                                Lunit=1.98841e43,                                     
                                aFact=0, 
                                hFact=0)
        DMmass        = {'Value':DMmass,'Info':Dmunit}
        DMmass  = self.inputfunc.assing_unit_unyt(DMmass,'Masses')
        DMmass        = {'Value':DMmass,'Info':Dmunit}

        Gasmass       = {'Value':Gasmass,'Info':Gmunit}

        Gasmass  = self.inputfunc.assing_unit_unyt(Gasmass,'Masses')
        Gasmass       = {'Value':Gasmass,'Info':Gmunit}
        Gasmass['Info'].pop('CGSConversionFactor',None)

        MassTable     = {'DarkMatterMass':DMmass,'GasMass':Gasmass}
        
        
        # compute some extra variables
        H0            = h * 100 * 1e5 * unyt.cm / unyt.s / constants["Mpc"]      # H0 in 1/s
        rhoc          = 3*H0**2 / (8*np.pi*constants["Grav"]) # critical density in g/cm^3
        cosmo["H0"]   = H0
        cosmo["rhoc"] = rhoc
        cosmo["rhob"] = rhoc * cosmo["OmegaBaryon"]
            
        Header = {'BoxSize':box, 'Cosmo' : cosmo, 'NumPartTot':numpart, 'MassTable':MassTable}
        
        return Header
    
    
    
    support_factor = SWIFT_H_TO_M4_SUPPORT      # select with the same support radius that the projection uses

    def load_region(self, bounds):
        swif_mask = sw.mask(self.fname)
        Sboxsize  = swif_mask.metadata.boxsize[0]
        oneMpc    = Sboxsize/Sboxsize.value                   # swiftsimio needs the region with its own units
        swif_mask.constrain_spatial([[lo*oneMpc, hi*oneMpc] for (lo, hi) in bounds])
        self.SW_snap = sw.load(self.fname, mask=swif_mask)
        return self.SW_snap.gas.coordinates, self.SW_snap.gas.smoothing_lengths

    def read_and_release(self, *names):
        """Values of a swiftsimio field, e.g. ('densities',) or ('species_fractions', 'HI'). With a shared read only
        the particles kept are needed afterwards, so swiftsimio's copy of the whole field is released."""
        parent = self.SW_snap.gas
        for name in names[:-1]:
            parent = getattr(parent, name)
        values = getattr(parent, names[-1]).value
        if self._union is not None:
            try:
                delattr(parent, names[-1])
            except AttributeError:
                pass
        return values

    def read_particles(self):
        """
        Read the all the needed particle properties for the calculation of the spectra. Both for snapshots and line of sight files. 
        """        
        
        groupname = self.groupname
        groupdic  = self.groupdic
        header    = self.read_header() 
        sightline = self.fileparams['sightline']
        
        sightline = self.inputfunc.set_sightlineparams(sightline,header)
        
        if self.snaptype == 'los':
            groupname    = groupdic['groupname'].format(sightline['nsight'])

        if self.snaptype == 'snapshot':
            self.select_particles(sightline, header)

        particles = {'Densities'        : self.read_variable(varname = groupname + '/' + groupdic['Densities']),
                     'SmoothingLengths' : self.read_variable(varname = groupname + '/' + groupdic['SmoothingLengths']),
                     'Masses'           : self.read_variable(varname = groupname + '/' + groupdic['Masses']),
                     'Positions'        : self.read_variable(varname = groupname + '/' + groupdic['Positions']),
                     'Velocities'       : self.read_variable(varname = groupname + '/' + groupdic['Velocities']),
                     'Temperatures'     : self.read_variable(varname = groupname + '/' + groupdic['Temperatures']),
                     'Elements'         : None, 
                     'Abundances'       : None  }

 
        elements,abundances,metallicity    = self.inputfunc.set_fractions_metallicity(self.read_variable,particles)

        #
        particles['Elements']   = elements
        particles['Abundances'] = abundances
        particles['Metallicities'] = metallicity
        
        
        # SWIFT's h is twice the kernel's 1D standard deviation (Dehnen & Aly 2012).
        # Convert it to the radius of compact support of an M4 kernel of the same width.
        particles['SmoothingLengths']["Value"] *= SWIFT_H_TO_M4_SUPPORT
        if self.verbose:
            kernel_name = swift_kernel_name(self.fname)
            print("SWIFT kernel: {0}. Smoothing lengths multiplied by {1:1.6f} to give the "
                  "M4 radius of compact support with the same width (2 sigma = h)."
                  .format(kernel_name if kernel_name else 'unknown', SWIFT_H_TO_M4_SUPPORT))
        if (self.simtype == 'swift' and self.readIonFrac):
            field_name= self.fileparams['extra_parameters']['ReadIonFrac']['HI']
            ionfrac = self.read_variable(varname = groupname + '/' + field_name)
            particles['SimulationIonFractions'] = {}
            particles['SimulationIonFractions']["H I"] = ionfrac
        #Read ion fractions for colibre if they are not already read from the file.
        if (self.simtype == 'colibre'):
            particles['SimulationIonFractions'] = self.inputfunc.ReadAndShapeIonFrac(self.read_variable,particles,groupname)
        
        if self.fileparams['ionparams']['SFR_properties']['modify_particle']:
            
            particles['StarFormationRate']   = self.inputfunc.set_SFR(self.read_variable,groupname,particles)

        particles['Positions']['Value'] = self.inputfunc.flip_los(particles['Positions']['Value'],sightline)
        particles['Velocities']['Value'] = self.inputfunc.flip_los(particles['Velocities']['Value'],sightline)        
        
        return particles,sightline
    
    
    def read_variable(self,varname='PartType0/Density'):
        """
        Reads a particular hdf5 group and formats it's attributes
        
        Parameters
        ----------
        
        varname : str
        name of the hdf5 group with full hdf5 path
        """
        
        if self.snaptype == 'los':
            hfile  = h5py.File(self.fname, "r")
            varname_frmtd = varname.split("/")
            groupname = varname_frmtd[0] + '/' + varname_frmtd[1]
            

            if varname_frmtd[1] == self.groupdic['ElementAbundance'] or varname_frmtd[1] == self.groupdic['ElementAbundanceDiffuse']:
                element_list_raw = hfile["SubgridScheme/NamedColumns/" + varname_frmtd[1]][...]
                #bit decoding
                element_list = np.array([
                    one.decode("utf-8") if isinstance(one, (bytes, np.bytes_)) else str(one)
                    for one in element_list_raw
                ])
                matched = np.where(element_list == varname_frmtd[2])[0]
                if len(matched) == 0:
                    raise KeyError(
                        "Element '{}' not found in {} columns: {}".format(
                            varname_frmtd[2], varname_frmtd[1], list(element_list)
                        )
                    )
                element_index = int(matched[0])
                
                values = hfile[groupname][:,element_index]
                
                info_s   = self.inputfunc.read_group(groupname = groupname)
            
            elif varname_frmtd[1] == self.groupdic['IonFractions'] or varname_frmtd[1] == 'ReducedSpeciesFractions':
                species_list_raw = hfile["SubgridScheme/NamedColumns/" + varname_frmtd[1]][...]
                #bit decoding
                species_list = np.array([
                    one.decode("utf-8") if isinstance(one, (bytes, np.bytes_)) else str(one)
                    for one in species_list_raw
                ])
                matched = np.where(species_list == varname_frmtd[2])[0]
                if len(matched) == 0:
                    raise KeyError(
                        "Species '{}' not found in {} columns: {}".format(
                            varname_frmtd[2], varname_frmtd[1], list(species_list)
                        )
                    )
                element_index = int(matched[0])
                
                values = hfile[groupname][:,element_index]
                
                info_s   = self.inputfunc.read_group(groupname = groupname)
            else:
                values = np.array(hfile[varname][...])
            hfile.close()
            
            info_s  = self.inputfunc.read_group(groupname = groupname)

        success = False
        if self.snaptype =='snapshot':
            
            varname_frmtd = varname.split("/")
            
            swiftsimio_format = self.swiftswimio_format(varname = varname_frmtd[1]) 

            try:
                if varname_frmtd[1] == self.groupdic['ElementAbundance']:
                    success   = True
                    element_format = self.swiftswimio_format(varname = varname_frmtd[2])
                    values = self.take(varname, lambda: self.read_and_release(swiftsimio_format, element_format))
                    info_s   = self.inputfunc.read_group(groupname = varname_frmtd[0]+'/'+varname_frmtd[1])
                    
            except:
                pass
                
            try:
                if varname_frmtd[1] == self.groupdic['IonFractions']:
                    success   = True
                    ion_format = varname_frmtd[2]
                    try:
                        values = self.take(varname, lambda: self.read_and_release(swiftsimio_format, ion_format))
                        info_s   = self.inputfunc.read_group(groupname = varname_frmtd[0]+'/'+varname_frmtd[1])            
                    except: 
                        values = self.take(varname, lambda: self.read_and_release('reduced_species_fractions', ion_format))
                        info_s   = self.inputfunc.read_group(groupname = varname_frmtd[0]+'/ReducedSpeciesFractions')
            except:
                pass
                

            if not success:
                values = self.take(varname, lambda: self.read_and_release(swiftsimio_format))
                info_s   = self.inputfunc.read_group(groupname = varname)
                
        info    = {'VarDescription': info_s['Description'] + info_s['Expression for physical CGS units'],
                           'CGSConversionFactor': info_s['Conversion factor to CGS (not including cosmological corrections)'][0],
                           'h-scale-exponent': info_s['h-scale exponent'][0],
                           'aexp-scale-exponent': info_s['a-scale exponent'][0]}
        return {'Value': values, 'Info': info}
    
  

    def swiftswimio_format(self,varname="Coordinates"):
        
        """
        Formats the string so it can be used for swiftsimio 
        
        Parameters
        ----------
        
        varname : str
        Name of the particle property to read from swift using swiftsim.io
        
        Returns
        -------
        
        out : str
        Formated string 
        """

        #changed so element abundances and ion fractions can be read with swiftsimio without cutting of first letter because of capitalization
        varname_formated = re.sub(r"(?<!^)([A-Z])", r"_\1", varname)
        return varname_formated.lower()

    
class ReadHydrangea(ParticleSelection):
    """
    Class that contains functions to read particle data produced by the hydrangea simulation. it uses the python library to read hydrangea
    https://github.com/SWIFTSIM/swiftsimio

    """
    
    def __init__(self,fileparams={}, verbose=False):
        self.verbose    = verbose
        self.fileparams = fileparams
        self.fdir       = fileparams["snapshot_params"]["directory"]
        self.fname      = self.fdir + '/' + fileparams["snapshot_params"]["file"]
        self.simtype    = fileparams["file_type"]["sim_type"]
        self.snaptype   = fileparams["file_type"]["snap_type"]
        self.readIonFrac = fileparams['extra_parameters']['ReadIonFrac']['ReadIonFrac'] 
        sim_keys        = get_simkeys(self.simtype)
        groupdic        =  sim_keys[self.snaptype]
        self.groupdic = groupdic
        
        groupname = groupdic['groupname']
        self.groupname = groupname        
        self.inputfunc = InputFunctions(fileparams)
    
    
    
    def read_header(self):

             # read header information and store in default format
        header = self.inputfunc.read_group()

        # the unit and h-dependence of Eagle is not stated; We assume it is in cMpc/h
        boxsize  = np.array([1., 1.0, 1.0 ]) * header['BoxSize']
        boxunit  = self.inputfunc.set_unit(vardescription="Extent of simulation volume", 
                                Lunit=constants['Mpc'], 
                                aFact=1.0, 
                                hFact=-1.0)
        box      = {'Value':boxsize, 'Info':boxunit}
        boxsize  = self.inputfunc.assing_unit_unyt(box,'BoxSize')
        box      = {'Value':boxsize, 'Info':boxunit}
        box['Info'].pop('CGSConversionFactor',None)

        h        = header['HubbleParam']
        #
        cosmo    = {'Redshift'    : header['Redshift'], 
                    'HubbleParam' : h,
                    'OmegaMatter' : header['Omega0'],
                    'OmegaBaryon' : header['OmegaBaryon'],
                    'OmegaLambda' : header['OmegaLambda']}            

        numpartval   = header['NumPart_Total'][0]
        numpartunit  = self.inputfunc.set_unit(vardescription="Total number of gas particles in the simulation", 
                                Lunit=1, 
                                aFact=0, 
                                hFact=0)
        numpart      = {'Value':numpartval,'Info':numpartunit}
        numpart['Info'].pop('CGSConversionFactor',None)

        initMassTable = header['MassTable']

        DMmass        = initMassTable[1]
        OmegaDM       = (cosmo['OmegaMatter']-cosmo['OmegaBaryon'])
        Gasmass       = DMmass * (cosmo['OmegaBaryon']/OmegaDM)

        Dmunit        = self.inputfunc.set_unit(vardescription="Initial Dark Matter mass", 
                                Lunit=1.989e43,                                     
                                aFact=0, 
                                hFact=-1)
        Gmunit        = self.inputfunc.set_unit(vardescription="Initial Gass particle mass", 
                                Lunit=1.989e43,                                     
                                aFact=0, 
                                hFact=-1)
        DMmass        = {'Value':DMmass,'Info':Dmunit}
        DMmass  = self.inputfunc.assing_unit_unyt(DMmass,'Masses')
        DMmass       = {'Value':DMmass,'Info':Dmunit}
        DMmass['Info'].pop('CGSConversionFactor',None)


        Gasmass       = {'Value':Gasmass,'Info':Gmunit}
        Gasmass  = self.inputfunc.assing_unit_unyt(Gasmass,'Masses')
        Gasmass       = {'Value':Gasmass,'Info':Gmunit}
        Gasmass['Info'].pop('CGSConversionFactor',None)

        MassTable     = {'DarkMatterMass':DMmass,'GasMass':Gasmass}
                            
        # compute some extra variables
        H0            = h * 100 * 1e5 * unyt.cm / unyt.s / constants["Mpc"]       # H0 in 1/s
        rhoc          = 3*H0**2 / (8*np.pi*constants["Grav"]) # critical density in g/cm^3
        cosmo["H0"]   = H0
        cosmo["rhoc"] = rhoc
        cosmo["rhob"] = rhoc * cosmo["OmegaBaryon"]
            
        Header = {'BoxSize':box, 'Cosmo' : cosmo, 'NumPartTot':numpart, 'MassTable':MassTable}

        return Header

    def load_region(self, bounds):
        # Hydrangea reads a box given by its centre (anchor) and half side lengths (size).
        bounds = np.array(bounds, dtype=float)
        centre = 0.5 * (bounds[:, 0] + bounds[:, 1])
        half   = 0.5 * (bounds[:, 1] - bounds[:, 0])
        self.HY_snap = hy.ReadRegion(self.fname, part_type=0, anchor=centre, size=half, shape='box', units='data')
        # Gadget-style smoothing length is already the radius of compact support
        return self.HY_snap.read_data("Coordinates"), self.HY_snap.read_data('SmoothingLength')

    def read_particles(self):
        
        groupname = self.groupname
        groupdic  = self.groupdic
        header    = self.read_header() 
        sightline = self.fileparams['sightline']
        
        sightline = self.inputfunc.set_sightlineparams(sightline,header)
        
        if self.snaptype == 'los':
            
            print("Not supported!")
        if self.snaptype == 'snapshot':
            self.select_particles(sightline, header)

        particles = {'Densities'        : self.read_variable(varname = groupname + '/' + groupdic['Densities']),
                     'SmoothingLengths' : self.read_variable(varname = groupname + '/' + groupdic['SmoothingLengths']),
                     'Masses'           : self.read_variable(varname = groupname + '/' + groupdic['Masses']),
                     'Positions'        : self.read_variable(varname = groupname + '/' + groupdic['Positions']),
                     'Velocities'       : self.read_variable(varname = groupname + '/' + groupdic['Velocities']),
                     'Temperatures'     : self.read_variable(varname = groupname + '/' + groupdic['Temperatures']),
                     'Elements'         : None, 
                     'Abundances'       : None  }
            
        elements,abundances,metallicity    = self.inputfunc.set_fractions_metallicity(self.read_variable,particles)    
        
        particles['Elements']   = elements
        particles['Abundances'] = abundances
        particles['Metallicities'] = metallicity
        
        if self.fileparams['ionparams']['SFR_properties']['modify_particle']:            
            particles['StarFormationRate']   = self.inputfunc.set_SFR(self.read_variable,groupname,particles)

        
        particles['Positions']['Value'] = self.inputfunc.flip_los(particles['Positions']['Value'],sightline)
        particles['Velocities']['Value'] = self.inputfunc.flip_los(particles['Velocities']['Value'],sightline)        
        
        return particles,sightline
        
        
    def read_variable(self,varname='PartType0/Density'):
        """
            Reads a particular hdf5 group and formats it's attributes

            Parameters
            ----------

            varname : str
            name of the hdf5 group with full hdf5 path
        """

        
        
        info   = self.inputfunc.read_group(groupname = varname)
        
        if self.snaptype == 'los':
            print("Not supported")
        
        elif self.snaptype == 'snapshot':
            varname_frmtd = varname.replace("PartType0/","")
            values = self.take(varname, lambda: self.HY_snap.read_data(varname_frmtd))

        return {'Value': values, 'Info': info}

    
    
    

    
    
    
        
    
