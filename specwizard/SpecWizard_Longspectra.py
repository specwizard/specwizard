
import numpy as np
import h5py
import os
import random as rd
import copy
import unyt 
import glob
from scipy.interpolate import interp1d
from scipy.signal import convolve

from .SpecWizard_BuildInput import Build_Input
from .SimulationInputKeys import get_simkeys

from .SpecWizard_Elements import Elements
from .SpecWizard_Input import ReadData
from .SpecWizard_ProjectData import SightLineProjection
from .Phys import ReadPhys
constants = ReadPhys()
from .SpecWizard_ComputeOpticaldepth import ComputeOpticaldepth
from .SpecWizard_Lines import Lines, LYMAN_LIMIT_AA
from .reading_simulations import InputFunctions
from .h1damping import HIDamping


class LongSpectra:
    
    def __init__(self,wizard={}):
        
        self.wizard     = wizard
        self.lambda_min = wizard['longspectra']['lambda_min']
        self.lambda_max = wizard['longspectra']['lambda_max']
        self.dlambda    = wizard['longspectra']['dlambda']
        self.z_qsr      = wizard['longspectra']['z_qsr']
        self.delta_z    = wizard['longspectra']['delta_z']
        self.file_dir   = wizard['longspectra']['file_dir']
        self.file_type  = wizard['file_type']['snap_type']
        self.sim_type   = wizard['file_type']['sim_type']
        self.all_contaminants = wizard['longspectra']['all_contaminants']
        # 'simulation': use ion fractions read from the simulation when a segment has them (falling back to
        # the ionization tables otherwise); 'tables': always use the ionization tables.
        self.ion_fractions = wizard['longspectra'].get('ion_fractions', 'simulation')
        if self.ion_fractions not in ('simulation', 'tables'):
            raise ValueError("longspectra 'ion_fractions' must be 'simulation' or 'tables', not '{0}'".format(self.ion_fractions))

        self.pixkms     = 1
        self.npix       = int((self.lambda_max-self.lambda_min)/self.dlambda)
        self.wavelength =  self.lambda_min + (np.arange(self.npix) * self.dlambda) 
        self.random_los = False
        # Optional sightlines that replace the automatically chosen one at a given redshift
        # (see Build_Input.SetLongSpectraParams). Each is used at most once.
        self.fixed_sightlines = [dict(fs) for fs in wizard['longspectra'].get('fixed_sightlines', []) or []]
        self._fixed_used      = [False] * len(self.fixed_sightlines)

    @staticmethod
    def _deep_update(target, overrides):
        '''Recursively update the nested dictionary target with overrides (in place).'''
        for key, value in overrides.items():
            if isinstance(value, dict) and isinstance(target.get(key), dict):
                LongSpectra._deep_update(target[key], value)
            else:
                target[key] = copy.deepcopy(value)
        return target

    def apply_fixed_sightline(self, wizard, z):
        '''
        If a fixed sightline was requested within its tolerance of redshift z, and not used yet,
        override the Wizard entries of this segment with it. Returns the (possibly updated) wizard.
        '''
        for i, fixed in enumerate(self.fixed_sightlines):
            if self._fixed_used[i]:
                continue
            if abs(z - fixed['z']) < fixed.get('dz', self.delta_z):
                self._fixed_used[i] = True
                print("Inserting fixed sightline {0} (z = {1}) at z = {2:.4f}".format(i, fixed['z'], z))
                return self._deep_update(wizard, fixed.get('wizard', {}))
        return wizard

    def rescale_to_redshift(self, snapshot, particles, z):
        '''
        Rescale a segment read at the snapshot redshift to redshift z: set z in the header (shared by the
        projection, to_physical and Hubble) and recompute the box extent in km/s, Boxkms = L_proper(z) H(z).
        '''
        snapshot.header['Cosmo']['Redshift'] = z
        particles['Header'] = snapshot.header
        sightinfo = particles['SightInfo']
        z_axis    = sightinfo['z-axis']
        box_cgs   = snapshot.to_physical(snapshot.header['BoxSize'])[z_axis].in_cgs()
        sightinfo['Boxkms']['Value'] = box_cgs.to('km') * snapshot.Hubble()
        return particles

    def vel_from_wv(self,lambda_f,lambda_min,c_kms=1):
        '''
        Calculates velocity [km/s] from wavelength range
        '''
        return np.log(lambda_f/lambda_min) * c_kms

    def find_index(self,array2find,value):
        return int(np.argmin(abs(array2find-value)))

    def get_hdf5_files(self,los_dir):
        '''
        This function returns a list with all the hdf5 files in the directory assuming this are the files that will be use for building the longspectrum 
        '''
        los_files = []
        if self.file_type == 'snapshot':
            all_directories = [d for d in os.listdir(los_dir) if os.path.isdir(os.path.join(los_dir, d))]
            for directory in all_directories:
                files = os.listdir(los_dir+directory)
                if self.sim_type == 'colibre':
                    file  = files[0].split('.')[0] + ".hdf5"
                    los_files.append(directory+'/'+file)
        else:
            for file in os.listdir(los_dir):
                if file.endswith("hdf5"):
                    los_files.append(file)
        return los_files
    
    def contaminant_lambda0(self):

        atomfile_name = self.wizard['ionparams']['atomfile']
        atomfile = h5py.File(atomfile_name,'r')
        zqsr = self.z_qsr
        l_min = self.lambda_min
        l_max = self.lambda_max
        lambda0z = {}
        # we load all the available line information that we have and we link their f-value,ion and element name. 
        for element in atomfile.keys():

            for ion in atomfile[element].keys():
                lambda0s = atomfile[element][ion]['lambda0'][...]
                fvalues  = atomfile[element][ion]['f-value'][...]
                for lambda0,fvalue in zip(lambda0s,fvalues):
                    lambda0z[lambda0] = {}
                    lambda0z[lambda0]['fvalue'] = fvalue
                    lambda0z[lambda0]['ion']    = ion
                    lambda0z[lambda0]['element'] = element


        all_lambda0 = np.array(list(lambda0z.keys()))
        # We want all the lines that at z_quasar lambda_0> lambda_min and lambda_0 < lambda_max and that at z=0 lambda_0<lambda_max

        self.lambda0_dic = lambda0z 
        mask1  = ((np.array(all_lambda0) * (1+zqsr)) > l_min)
        mask2  = ((np.array(all_lambda0) < l_max))
        total_mask = mask1 & mask2 

        contaminant_lambda0 = all_lambda0[total_mask]    
    
        self.contaminant_lambda0s = contaminant_lambda0
    
    def check_if_ion_contaminates(self,ions_we_want,z=None):
        ions2do = []
        cont_lambdas = self.contaminant_lambda0s.copy()
        if z is not None:
            lambda_mask = np.where( (self.lambda_max >= (cont_lambdas * (1+z))) & (self.lambda_min <= (cont_lambdas * (1+z))))[0]
            cont_lambdas = cont_lambdas[lambda_mask]

        cont_contrib_ions = np.unique([self.lambda0_dic[key]['ion'] for key in cont_lambdas])

        for element,ion in ions_we_want:
            sim_name = self.wizard['file_type']['sim_type']
            elements_in_sim = get_simkeys(sim_name=sim_name)['snapshot']['elementnames']
            if element in elements_in_sim:
                if ion in cont_contrib_ions:
                    ions2do.append((element,ion))
                else:
                    if not self.all_contaminants:
                        print(ion, "Does  not contribute in this wavelength range.")

        return ions2do
    def get_z_from_files(self,los_files):
        '''
        This function returns a dictionary containing the file name, and to what redshift this file corresponds
        '''
        aux_wizard = self.wizard.copy()
        sim_type = aux_wizard['file_type']['sim_type']
        sim_dics  = get_simkeys((sim_type))
        los_dir   = aux_wizard['longspectra']['file_dir']
        file_los = {}
        for i,lfile in enumerate(los_files):

            file_los[i] = {}

            whereisZ = sim_dics['Header']['Redshift']
            lodfile = h5py.File(los_dir+lfile,'r')
            aux_wizard = copy.deepcopy(self.wizard)
            aux_wizard['file_type']['snap_type'] = self.file_type
            aux_wizard['snapshot_params']['directory'] = los_dir
            aux_wizard['snapshot_params']['file'] = lfile
            #
            file_los[i]['file'] = lfile
            file_los[i]['snap_type'] = self.file_type
            file_los[i]['los_dir']   = los_dir 
            file_los[i]['Redshift'] = lodfile[whereisZ[0]].attrs.get(whereisZ[1])    

        return file_los
    
    
    def Rebin(self,spectrum, wavelong,waveshort):
        '''Rebin the function y(x) to the new bins xnew.

        Interpolation is performed such that the mean of the function is conserved.

        Args:
            spectrum: dictionary containing ``L`` (linear extent of the wavelength
                range), ``wave`` (wavelength or Hubble velocity) and ``flux``.
            wavelong: new wavelength or Hubble velocity to rebin to.
            waveshort: original wavelength or Hubble velocity grid.
        '''
        # pixel sizes of the original grid (the last pixel has the width of the one before it)
        vHubble = np.asarray(waveshort, dtype=float)
        dx = vHubble[1:] -vHubble[0:-1]
        dx = np.concatenate([dx, [dx[-1]]])
        #
        xR = np.copy(vHubble) + dx  # right side of pixel

        # cumulative sum of the function y0(x0)
        f = np.cumsum(spectrum * dx)

        # new pixels
        dxnew = wavelong[1:] - wavelong[0:-1]  # size of pixels
        dxnew = np.concatenate([dxnew, [dxnew[-1]]])
        xnewR = np.copy(wavelong) + dxnew  # right side of pixels

        # interpolation function
        finterp = interp1d(xR,
                           f,
                           kind='linear',
                           bounds_error=False,
                           fill_value=(0, f[-1]))
        fnew = finterp(xnewR)

        # rebinned value
        fbinned = np.concatenate([[0], fnew])
        ynew = (fbinned[1:] - fbinned[0:-1]) / dxnew
        #
        newspectrum         = spectrum.copy()
        #newspectrum["wave"] = np.copy(wave)
        #newspectrum["flux"] = ynew
        return ynew
    
    
    
    def get_file_and_los(self,z=0,random=True):
        '''
        Choose randomly a file and a sightline within the z threshold 
        '''
        # From the directory in the Wizard dictionary we get all the files. 
        hdf5files = self.get_hdf5_files(self.file_dir)
        # creates a dictionary that contains the file name and the correspondent redshift
        los_dict  = self.get_z_from_files(hdf5files)
        # get all the redshifts from the los files 

        los_z      = np.array([los_dict[i]['Redshift'] for  i in range(len(los_dict))])

        #We get all the files that are within our delta_z of our current z
        mask = np.where(np.abs(los_z-z) < self.delta_z)[0]

        # We pick a random file and a random sightline from it, check what to do if we are using snapshot

        if len(mask)==0:

            return None

        #dont know why the previous code but colibre has sightlines ranging from 0 to 104    
        if self.sim_type == 'colibre':
            min_sight = 0
            max_sight = 104
        elif random:
            min_sight = 0
            max_sight = 99
        else:
            min_sight = 1
            max_sight = 90

        if random:
            random_file  = rd.choice(mask) 
            random_sight = rd.randint(min_sight, max_sight)

        else:
            random_file  = mask[0]
            random_sight = rd.randint(min_sight, max_sight)
        los_dict[random_file]['nsight'] = random_sight
        return los_dict[random_file]
    
    def adjust_wizard(self,los_dic):
        '''
        We adjust the original wizard dictionary to the specifics of the sightline and z
        '''
        BuildInput = Build_Input()

        snap_type = los_dic['snap_type']
        snapdir   = los_dic['los_dir']
        snapfile  = los_dic['file']
        nsight    = los_dic['nsight']
        BuildInput.FileType(sim_type=self.sim_type,snap_type=snap_type)
        BuildInput.SnapshotParams(path=snapdir,file=snapfile)

        table_type     = self.wizard['ionparams']['table_type']
        iondir         = self.wizard['ionparams']['iondir']
        fname          = self.wizard['ionparams']['fname']
        SFR_properties = self.wizard['ionparams']['SFR_properties']
        ElementIons    = self.wizard['ionparams']['Ions']
        ElementNames   = np.array(ElementIons)[:,0]
        atomdat        = self.wizard['ionparams']['atomfile']
        transitions = Elements(atomdat)
        BuildInput.SetIonTableParams(table_type=table_type,iondir=iondir,ions=ElementIons,fname=fname,SFR_properties=SFR_properties,atomfile=atomdat)
        extra_params = self.wizard.get('extra_parameters', {})
        BuildInput.ExtraParams(
            periodic=extra_params.get('periodic', True),
            kernel=extra_params.get('Kernel', 'Bspline'),
            pixkms=extra_params.get('pixkms', 1),
            veloff=extra_params.get('Veloffset', 0),
            ReadIonFrac=extra_params.get('ReadIonFrac', {
                'ReadIonFrac': False,
                'ReadHydrogen': True,
                'HI': 'NeutralHydrogenAbundance',
                'ReadHelium': False,
                'He': '',
                'fname_urchin': '',
            }),
        )
        if self.file_type == 'los':
            wizard    = BuildInput.Sightline(nsight=nsight)
        else:
            xstart = rd.random()
            ystart = rd.random()
            zstart = 0
            wizard = BuildInput.Sightline(nsight=nsight,ProjectionStart=(xstart,ystart,zstart))
        return wizard

    def insert_in_long_spectra(self,long_spectra,snapshot,projected_LOS,opticaldepth,ions2do,roll=True):
        

        def extend_array(arr):
            extended_arr = np.concatenate((arr,arr))
            extended_arr = np.concatenate((arr,extended_arr))

            return extended_arr
            
        pixel_kms = snapshot.to_physical(projected_LOS["pixel_kms"])
        npix      = projected_LOS["npix"]
        vel_kms   = np.arange(npix) * pixel_kms 
        box_cgs   = snapshot.to_physical(snapshot.header["BoxSize"])[0].in_cgs()       # in proper cm
        box_kms   = (box_cgs * snapshot.Hubble()).to('km/s')
        z_sim     = snapshot.header['Cosmo']['Redshift']

        lambda_min = self.lambda_min
        c_kms      = constants['c'].to('km/s')
        amount_rolled  = 0
        for ion in ions2do:

            if ion not in long_spectra['Ions']:
                continue

            # Take every field (tau and the tau-weighted v, T, Z, densities) from the same projection:
            # the simulation ion fractions when requested and available, else the ionization tables.
            has_sim = 'SimIons' in opticaldepth and ion in opticaldepth['SimIons']
            if self.ion_fractions == 'simulation' and has_sim:
                od_ion = opticaldepth['SimIons'][ion]
                print("Long spectrum: using simulation ion fractions for {0} in this segment".format(ion))
            elif ion in opticaldepth:
                od_ion = opticaldepth[ion]
            else:
                continue

            tau         = od_ion['Optical depths']['Value']
            vel         = od_ion['Velocities']['Value']
            temp        = od_ion['Temperatures']['Value']
            metal       = od_ion['Metallicities']['Value']
            Hdens       = od_ion['HydrogenDensities']['Value']
            dens        = od_ion['Densities']['Value']
            lambda0     = od_ion['lambda0']
            fvalue      = od_ion['f-value']
            #We use the periodic boundaries so we can extend 3 times the spectra, this to avoid problems with sharp edges
            extended_tau = extend_array(tau)
            extended_temp = extend_array(temp)
            extended_vel = extend_array(vel)
            extended_dens = extend_array(dens)
            extended_metal = extend_array(metal)
            extended_Hdens = extend_array(Hdens)
            if roll:
                if amount_rolled ==0:
                    nindx = len(extended_tau)-1
                    amount_rolled = nindx-np.where(extended_tau==extended_tau.min())[0].max()
                #roll all the arrays so the minimum is at the end of the array, this to avoid problems with sharp edges when rebinning
                extended_tau = np.roll(extended_tau, amount_rolled)
                extended_temp = np.roll(extended_temp, amount_rolled)
                extended_vel = np.roll(extended_vel, amount_rolled)
                extended_dens = np.roll(extended_dens, amount_rolled)
                extended_metal = np.roll(extended_metal, amount_rolled)
                extended_Hdens = np.roll(extended_Hdens, amount_rolled)
            
            
            llinelambda_start = lambda0 * (1 +z_sim) 
            llinelambda_end   =  llinelambda_start * np.exp(box_kms/c_kms)

            line_velstart =   self.vel_from_wv(llinelambda_start,lambda_min,c_kms).value
            line_velend   =   self.vel_from_wv(llinelambda_end,lambda_min,c_kms).value
            # three copies of the sightline: one box before, the box itself, one box after (npix pixels each)
            dv_pix          = (line_velend - line_velstart) / npix
            velarr_extended = line_velstart + (np.arange(3*npix) - npix) * dv_pix

            rebinned_tau   = self.Rebin(extended_tau,self.velocity_array,velarr_extended)
            rebinned_temp  = self.Rebin(extended_temp,self.velocity_array,velarr_extended)
            rebinned_vel   = self.Rebin(extended_vel,self.velocity_array,velarr_extended)
            rebinned_dens  = self.Rebin(extended_dens,self.velocity_array,velarr_extended)
            rebinned_metal = self.Rebin(extended_metal,self.velocity_array,velarr_extended)
            rebinned_Hdens = self.Rebin(extended_Hdens,self.velocity_array,velarr_extended)

            indx_in    = self.find_index(self.velocity_array,line_velstart)
            indx_fn    = self.find_index(self.velocity_array,line_velend)
            
            if len(rebinned_tau[indx_in:indx_fn]) == 0:
                #continue
                long_spectra['Ions'][ion]["Optical depths"] += 0 # np.zeros_like(long_spectra['Ions'][ion]["OD"])
                long_spectra['Ions'][ion]["Velocities"] += 0
                long_spectra['Ions'][ion]["Densities"] += 0
                long_spectra['Ions'][ion]["Temperatures"] += 0
                long_spectra['Ions'][ion]["Metallicities"] += 0
                long_spectra['Ions'][ion]["HydrogenDensities"] += 0
            else:
                long_spectra['Ions'][ion]["Optical depths"][indx_in:indx_fn] += rebinned_tau[indx_in:indx_fn]
                long_spectra['Ions'][ion]["Velocities"][indx_in:indx_fn] += rebinned_vel[indx_in:indx_fn] + line_velstart          
                long_spectra['Ions'][ion]["Temperatures"][indx_in:indx_fn] += rebinned_temp[indx_in:indx_fn]
                long_spectra['Ions'][ion]["Densities"][indx_in:indx_fn] += rebinned_dens[indx_in:indx_fn]
                long_spectra['Ions'][ion]["Metallicities"][indx_in:indx_fn] += rebinned_metal[indx_in:indx_fn]
                long_spectra['Ions'][ion]["HydrogenDensities"][indx_in:indx_fn] += rebinned_Hdens[indx_in:indx_fn]

            if long_spectra['Ions'][ion]["lambda0"] == 0:
                long_spectra['Ions'][ion]["lambda0"] = lambda0 
                long_spectra['Ions'][ion]["f-value"] = fvalue 
        return long_spectra


    def create_coven(self):
        '''
        A coven is a list of dictionaries, each dictionary contains the information of a sightline that will be used to create the long spectrum, 
        this includes the redshift of the sightline, the file name, and the specific parameters of the sightline that are needed to read it and project it. 
        We call it coven because it is a collection of sightlines that will be used together to create the long spectrum.
        '''


        wizard = self.wizard
        delta_z = self.delta_z
        z_qsr   = self.z_qsr
        z       = 0
        c_kms      = constants['c'].to('km/s')

        #We define the long spectra array in velocity space
        velocity_start = 0
        velocity_end   = self.vel_from_wv(self.lambda_max,self.lambda_min,c_kms)
        #we create the optical depth array for the long spectra
        
        coven   = []
        redshifts = []

        if not self.random_los:
            print("not using random los") 
            rd.seed(42)
        self.contaminant_lambda0()

        # The ions the user asked for. Which of them are visible depends on z, so this list is kept as it is.
        requested_ions = list(wizard['ionparams']['Ions'])
        ions_we_want   = list(wizard['ionparams']['ions-available']) if self.all_contaminants else requested_ions

        while z<z_qsr:
            print('Doing z: ',z)
            # We get choose randomly or not, a file and a los that is within dz
            ions2do = self.check_if_ion_contaminates(ions_we_want,z)
            # Without visible ions the sightline is still set up, to find the redshift of the next one
            self.wizard['ionparams']['Ions'] = list(ions2do) if ions2do else list(ions_we_want)
 
            los_dict = self.get_file_and_los(z,random=False)

            #This means it did not found a file for the current z 
            if los_dict == None:
                print("No more files found within dz")
                z = z_qsr
                continue
        # we adjust the wizard dictionary to have the specifics of the choosen los
            wizard = self.adjust_wizard(los_dict)
            # Replace this segment by a user-requested sightline, if one was set for this redshift
            wizard = self.apply_fixed_sightline(wizard, z)
            snapshot  = ReadData(wizard = wizard)
                
            # We re-scale relevant parameters for the redshift we want, from where on z_sim = z

            self.inputfunc          = InputFunctions(fileparams=wizard, header=snapshot.header)


            snapshot.header['Cosmo']['Redshift'] = z 
            z_sim     = snapshot.header['Cosmo']['Redshift']
            box_sim   = snapshot.to_physical(snapshot.header['BoxSize'])[0].in_cgs()
            #We calculate the extend in redshfit of the sightline
            dz_sim    = (1+z_sim) *  (np.exp(snapshot.Hubble() * box_sim  / constants['c'])-1)
            wizard['z_los']  = {}
            wizard['z_los']['Info'] = 'Scaled redshift to match its correspondant place in the long spectra'
            wizard['z_los']['Value'] = z_sim 
            if ions2do:
                coven.append(wizard)
                redshifts.append(z_sim)
            z += dz_sim

        self.wizard['ionparams']['Ions'] = requested_ions
        return coven,redshifts

    def do_long_spectra(self,coven=[]):

        c_kms      = constants['c'].to('km/s')
        self.contaminant_lambda0()

        #We define the long spectra array in velocity space
        velocity_start = 0
        velocity_end   = self.vel_from_wv(self.lambda_max,self.lambda_min,c_kms)
        velocity_npix  = int((velocity_end-velocity_start) / self.pixkms)
        velocity_array = velocity_start + (np.arange(velocity_npix) * self.pixkms)
        #we create the optical depth array for the long spectra
        long_tau       = np.zeros_like(velocity_array,dtype=float)
        self.velocity_array = velocity_array

        if len(coven) == 0:
            raise ValueError("No sightlines to build a long spectrum from: check that the requested ions have lines "
                             "between lambda_min and lambda_max, and that file_dir has files within delta_z.")
        # all ions that appear in any of the segments, each once and in order
        ions_we_want     = list(dict.fromkeys(tuple(ion) for wizard in coven for ion in wizard['ionparams']['Ions']))
        if self.all_contaminants:
            ions_we_want = coven[0]['ionparams']['ions-available']

        ions2do = self.check_if_ion_contaminates(ions_we_want)
        long_spectra   = {}
        ion_field_meta = {}
        field_names = ["Optical depths", "Velocities", "Densities", "Temperatures", "Metallicities", "HydrogenDensities" ]
        
        long_spectra['velocities'] = velocity_array
        long_spectra['wavelengths'] = self.lambda_min * np.exp(velocity_array/c_kms)
        long_spectra['Ions']       = {}


        for ions in ions2do:
            long_spectra['Ions'][ions] = {}
            long_spectra['Ions'][ions]["Optical depths"] = long_tau.copy()
            long_spectra['Ions'][ions]['Velocities'] = long_tau.copy()
            long_spectra['Ions'][ions]['Densities'] = long_tau.copy()
            long_spectra['Ions'][ions]['Temperatures'] = long_tau.copy()
            long_spectra['Ions'][ions]['Metallicities'] = long_tau.copy()
            long_spectra['Ions'][ions]['HydrogenDensities'] = long_tau.copy()
            long_spectra['Ions'][ions]["lambda0"] = 0
            long_spectra['Ions'][ions]["f-value"]= 0

        for wizard in coven:
            wizard['ionparams']['Ions']=wizard['ionparams']['Ions']
            print("reading file: ", wizard['snapshot_params']['file'])
            
            snapshot  = ReadData(wizard = wizard)
            particles = snapshot.read_particles()

            # Place this segment at its redshift in the long spectrum: the header (used for the proper
            # densities, H(z) and the placement) and the Hubble-velocity extent of the box are rescaled.
            self.rescale_to_redshift(snapshot, particles, wizard['z_los']['Value'])

            sightlineprojection  = SightLineProjection(wizard)
            projected_LOS        = sightlineprojection.ProjectData(particles)

            wizard['ODParams']['VoigtOff'] = True
            cspec                = ComputeOpticaldepth(wizard)
            opticaldepth         = cspec.MakeAllOpticaldepth(projected_LOS)
            for ion in ions2do:
                if ion not in opticaldepth:
                    continue
                if ion not in ion_field_meta:
                    ion_field_meta[ion] = {}
                for key in field_names:
                    if key in opticaldepth[ion] and 'Value' in opticaldepth[ion][key]:
                        ion_field_meta[ion][key] = {
                            'units': opticaldepth[ion][key]['Value'].units,
                            'Info': opticaldepth[ion][key].get('Info', ''),
                        }
            long_spectra = self.insert_in_long_spectra(long_spectra,snapshot,projected_LOS,opticaldepth,wizard['ionparams']['Ions'],roll=True)        
        
        default_units = {
            "Optical depths": unyt.dimensionless,
            "Velocities": unyt.km / unyt.s,
            "Densities": unyt.cm**-3,
            "Temperatures": unyt.K,
            "Metallicities": unyt.dimensionless,
            "HydrogenDensities": unyt.cm**-3,
        }
        for ions in ions2do:
            if ions not in long_spectra['Ions']:
                continue
            for keys in field_names:
                value = long_spectra['Ions'][ions][keys]
                meta = ion_field_meta.get(ions, {}).get(keys, {})
                units = meta.get('units', default_units[keys])
                info = meta.get('Info', f'Long spectra accumulated field: {keys}. This is a default info string, no specific info found for this field.')
                long_spectra['Ions'][ions][keys] = {}
                long_spectra['Ions'][ions][keys]['Value'] = value * units
                long_spectra['Ions'][ions][keys]['Info']  = info

        long_spectra['velocities'] *= unyt.km/unyt.s
        long_spectra['wavelengths'] *= unyt.Angstrom

        return long_spectra
    
    def add_contaminants(self,longspectra):
        c_kms   = constants['c'].to('km/s')
        wizard  = self.wizard
        atomdat = wizard['ionparams']['atomfile']
        transitions = Elements(atomdat)
        
        ions2do = (longspectra['Ions']).keys()
        velocity_array = longspectra['velocities'].value
        lambda0_dic = self.lambda0_dic
        contlambda = self.contaminant_lambda0s
        all_lines =  {}

        for (element,ion) in ions2do:
            # lines are collected per ion: two ions of one element (e.g. Si III and Si IV) are kept apart
            all_lines[(element,ion)] = {}

            linevals = [[lambda0,lambda0_dic[lambda0]['fvalue']]  for lambda0 in contlambda if lambda0_dic[lambda0]['ion']==ion]
            strongest_l0 = longspectra['Ions'][(element,ion)]["lambda0"]
            strongest_fv = longspectra['Ions'][(element,ion)]["f-value"]

            tau_strong   = longspectra['Ions'][(element,ion)]['Optical depths']['Value'].value

            for (lambda0,fvalue) in linevals:
                # Every line of the ion follows the strongest one, shifted by a fixed velocity c ln(lambda0/strongest)
                # and scaled by f lambda0. The part shifted beyond the edges of the spectrum is cut off.
                temp_tau = np.zeros_like(tau_strong)
                if strongest_fv > 0:                                # 0 if no segment contained this ion
                    ratio = float(lambda0 / strongest_l0)
                    scale = ratio * float(fvalue / strongest_fv)
                    shift = int(np.round(np.log(ratio) * c_kms.value / self.pixkms))
                    if 0 <= shift < len(tau_strong):
                        temp_tau[shift:] = tau_strong[:len(tau_strong)-shift] * scale
                    elif -len(tau_strong) < shift < 0:
                        temp_tau[:shift] = tau_strong[-shift:] * scale

                all_lines[(element,ion)][lambda0] = temp_tau
            
 #           if (element,ion) ==('Hydrogen','H I'):
 #              all_lines = self.add_dw_and_lls(all_lines,velocity_array,len_arr)
            total_tau = np.zeros_like(longspectra['Ions'][(element,ion)]["Optical depths"]['Value'].value)

            for line in all_lines[(element,ion)].keys():
                total_tau += all_lines[(element,ion)][line]

            all_lines[(element,ion)]['total'] = total_tau
            longspectra['Ions'][ (element,ion)]['Contaminants'] = {}
            cont_ls = list(all_lines[(element,ion)].keys())
            for cont in cont_ls[1:]:
                longspectra['Ions'][(element,ion)]['Contaminants'][cont] = all_lines[(element,ion)][cont] * unyt.Dimensionless
        return_dic = {}
        return_dic["Ions"] = {}
        return_dic["Ions"] = all_lines
        return longspectra
        
    def velocity_index_check(self,scale_tau,velocity_start,velocity_array,len_arr):
        if velocity_start < 0:
            velstart_indx = 0 
            offindx       = int(round(abs(velocity_start) / self.pixkms))   # km/s -> pixels
            scale_tau     = scale_tau[offindx:]
            end_indx      = int(len(scale_tau))
            
        else:
            velstart_indx   = self.find_index(velocity_array,velocity_start)
            end_indx        = velstart_indx + len_arr
            
            if end_indx > len(velocity_array):
                end_indx = len(velocity_array)-1
                contr_indx = int(end_indx-velstart_indx)
                scale_tau = scale_tau[:contr_indx]
        return scale_tau,velstart_indx,end_indx


    def add_HI_damping_wings(self,outputs,n=2):
        
        velocities  = self.velocity_array

        if n>2 and "Contaminants" not in outputs['Ions'][('Hydrogen', 'H I')].keys():
            print("Extra transition lines not found you have to run longspectra.add_contaminants")
            return
        h1_damp = HIDamping(nmax=30)
        naturalwidth_kms = h1_damp.DampingVelocity(n).to('km/s').value

        if n==2:
            tau_h1  = outputs['Ions'][('Hydrogen', 'H I')]['Optical depths']['Value']
        else:
            h1_trans = list(outputs['Ions'][('Hydrogen', 'H I')]['Contaminants'].keys())
            line_indx = n-3
            tau_h1 =  outputs['Ions'][('Hydrogen', 'H I')]['Contaminants'][h1_trans[line_indx]]

        dv         = 1e-3         # pixel size in km/s
        vmin       = np.min(velocities)
        vmax       = np.max(velocities)
        nbins      = np.array((vmax-vmin)/dv,dtype=int)
        dv         = (vmax-vmin)/float(nbins)
        v_convolve = vmin + np.arange(nbins) * dv 

        

        # Create lorentz profile
        phi_fine    = np.interp(v_convolve, velocities, tau_h1)
        width       = naturalwidth_kms
        v_bins      = v_convolve - np.mean(v_convolve)              # centre Lorenz at the centre of the velocity interval
        lorentz     = (1./np.pi) * width / (v_bins**2 + width**2)   
        lorentz     = lorentz  / 1e5                               # convert to units of [s/cm]

        # The integral over the Lorentzian is normalized to unity, so that
        # sum(lorentz) dpix = 1, or the pixel size = 1/np.sum(lorentz)
        phi_fine    = convolve(phi_fine, lorentz, mode='same') / np.sum(lorentz)

        #
        result      = np.interp(velocities, v_convolve, phi_fine) 
        if n==2:
            outputs['Ions'][('Hydrogen', 'H I')]['Optical depths']['Value'] = result * unyt.dimensionless
        else:
            outputs['Ions'][('Hydrogen', 'H I')]['Contaminants'][h1_trans[line_indx]] = result * unyt.dimensionless

        return outputs

    def add_dw_and_lls(self,all_lines,velocity_array,len_arr):
        hi_phi = all_lines['Hydrogen'][1215.6701]
        temp_phi = np.zeros_like(hi_phi).copy()
        lines = Lines( v_kms =velocity_array ,box_kms=velocity_array.max())

        print("Calculating H I damping wings:...")
        dw      =  lines.convolvelorentz(hi_phi)
        print("Done!")

        ll_lambda0 = LYMAN_LIMIT_AA   # same edge as the photo-ionisation threshold in Lines.sigmaHI
        hi_lls  =  lines.convolveLymanLimit(hi_phi)
        c_kms = constants['c'].to('km/s')
        velocity_start  = self.vel_from_wv(ll_lambda0,1215.6701,c_kms)

        hi_lls,velstart_indx,end_indx = self.velocity_index_check(hi_lls,velocity_start,velocity_array,len_arr)

        temp_phi[velstart_indx:end_indx] = hi_lls

        all_lines['Hydrogen'][1215.6701] = dw
        all_lines['Hydrogen']["Ly_limit_system"] = temp_phi

        return all_lines

    def add_limitsystem(self,outputs):
        velocity_array = self.velocity_array
        c_kms = constants['c'].to('km/s')
        velocity_start  = self.vel_from_wv(1215.6701,self.lambda_min,c_kms).value
        velstart_indx   = self.find_index(velocity_array,velocity_start)
        tau_h1  = outputs['Ions'][('Hydrogen', 'H I')]['Optical depths']['Value'].value

        last_indx      = np.where(tau_h1>0)[0][-1]
        len_arr        = last_indx-velstart_indx+1
        

        temp_phi = np.zeros_like(tau_h1).copy()
        lines = Lines( v_kms =velocity_array ,box_kms=velocity_array.max())
        ll_lambda0 = LYMAN_LIMIT_AA   # same edge as the photo-ionisation threshold in Lines.sigmaHI
        hi_lls  =  lines.convolveLymanLimit(tau_h1)
        velocity_start  = self.vel_from_wv(ll_lambda0,1215.6701,c_kms)

        hi_lls,velstart_indx,end_indx = self.velocity_index_check(hi_lls,velocity_start,velocity_array,len_arr)

        temp_phi[velstart_indx:end_indx] = hi_lls

        outputs['Ions'][('Hydrogen', 'H I')]['Contaminants']['Limit_system'] = temp_phi

        return outputs

    def rebin_to_spectrograph(self,long_spectra):
        '''
        Rebin the optical depths of the long spectrum (from do_long_spectra, optionally with contaminants)
        to the wavelength grid of the spectrograph, self.wavelength (lambda_min, lambda_max, dlambda).

        Returns {'wavelength': self.wavelength,
                 (element, ion): {'Optical depths': tau, 'Contaminants': {name: tau, ...}}}
        '''
        c_kms = constants['c'].to('km/s').value
        velocity_array = self.velocity_array
        wavelength_fine_array = self.lambda_min * np.exp(velocity_array/c_kms)

        def plain(x):
            return np.asarray(getattr(x, 'value', x), dtype=float)

        wavelength_tau = {}
        for ion, fields in long_spectra["Ions"].items():
            wavelength_tau[ion] = {'Optical depths': self.Rebin(plain(fields['Optical depths']['Value']),
                                                                self.wavelength, wavelength_fine_array)}
            if 'Contaminants' in fields:
                wavelength_tau[ion]['Contaminants'] = {
                    name: self.Rebin(plain(tau), self.wavelength, wavelength_fine_array)
                    for name, tau in fields['Contaminants'].items()}

        wavelength_tau['wavelength'] = self.wavelength

        return wavelength_tau