import numpy as np
from os.path import exists
from os import remove
import copy
import h5py
import unyt
#
#from SpecWizard_Elements import Elements
#from SpecWizard_Input import ReadSnap
#from SpecWizard_SplineInterpolation import ColumnTable
#from SpecWizard_IonizationBalance import IonizationBalance
#from SpecWizard_ProjectData import SightLineProjection

# Names of the hdf5 groups holding the optical depth-weighted properties of an ion.
# Short spectra are written to OD_GROUP; OD_GROUP_LEGACY is used by older files and
# by write_longspectra_to_file. Readers should accept both (OD_GROUP preferred).
OD_GROUP        = 'Ion optical depth-weighted'
OD_GROUP_LEGACY = 'optical depth-weighted'
SIMION_OD_GROUP = 'SimIon optical depth-weighted'

    
class OpticalDepth_IO:
    ''' Methods to write and read files containing spectra and optical depth '''
    def __init__(self, wizard=None, create=True):
        self.dirname    = wizard["Output"]["directory"]
        self.fname      = wizard["Output"]["fname"]
        self.wizard = wizard
        self.nspec      = 0
        try:
            self.header     = wizard["Header"]
        except:
            if create:
                print("Warning: No header information found in wizard. Output file will be missing header information.")
            self.header = None
        
       
        
        # if create: create file and add header. This is the write mode
        if create:
            file = self.dirname + self.fname
            self.ions       = wizard["ionparams"]["Ions"]
            element_names   = np.array([ self.ions[i][0] for i in range(len(self.ions))])
            self.elements   = element_names
            if exists(file):
                print("Removing file ", file)
                remove(file)
            # write header only if it exists
            if self.header is not None:
                self.WriteHeader()
        #if not create: this is the read mode
        
            
    def ReadGroup(self, groupname='Header'):
        # read all entries for this particular hdf5 group
        hfile = h5py.File(self.dirname + self.fname, "r")
        group = hfile[groupname]
        grp_dict = {}
        for k in group.attrs.keys():
            grp_dict[k] = group.attrs[k]

        hfile.close()
        return dict(grp_dict)

    def ReadVariable(self, varname='LOS1/Density'):
        # read one dataset and all of its attributes
        hfile = h5py.File(self.dirname + self.fname, "r")
        dset = hfile[varname]

        values = dset[...]
        info = {}
        for k in dset.attrs.keys():
            info[k] = dset.attrs[k]

        hfile.close()
        return {'Value': values, 'Info': dict(info)}

    def WriteGroup(self, dictionary, groupname='Header'):
        ''' write all entries of this dictionary to groupname '''
        hfile = h5py.File(self.dirname + self.fname, "a")
        group = hfile.create_group(groupname)
        #
        for key, value in dictionary:
            group.attrs[key] = value

        hfile.close()

    def WriteVariable(self, variable = 1, varname='LOS1/Density'):
        # save all the attributes of a variable and its value
        # the input variable is a dicttionary of format
        # {"Value":values, "Info": info}
        # where - values is an np array
        #       - info is the dictionary 
        #          info = {'Vardescription':'string', 'CGSConvertsionFactor':1, 'h-scale-exponent':1, 'aexp-scale-exponent':1}

        # open file
        
        # create and write dataset
        Values = variable["Value"]
        # Unyt does not like to read unyt_quantities
        if isinstance(Values, unyt.unyt_quantity):
            Values = unyt.unyt_array(Values)
        # plain numbers / numpy arrays: wrap as (dimensionless) unyt arrays so write_hdf5 works
        if not isinstance(Values, unyt.unyt_array):
            Values = unyt.unyt_array(np.atleast_1d(np.asarray(Values)))

        #hfile.create_dataset(varname, data=Values)
        just_varname = varname.split('/')[-1]
        dir_to_group = varname[:len(varname)-len(just_varname)]
        Values.write_hdf5(self.dirname + self.fname,dataset_name=just_varname, group_name=dir_to_group)
        hfile  = h5py.File(self.dirname + self.fname, "a")
        dset   = hfile[varname]

        # add attributes
        Info   = variable.get('Info', {})
        if Info is None:
            Info = {}
        elif isinstance(Info, str):
            Info = {'VarDescription': Info}
        for (key, value) in Info.items():
            dset.attrs[key] = value
    
        hfile.close()

    def WriteHeader(self):
        ''' Write header and cosmology information '''
        # create file and store Header data
        file   = self.dirname + self.fname
        header = self.header
        #
        hfile = h5py.File(file, "a")
        group = hfile.create_group('Header')
        hfile.close()
        self.WriteVariable(varname = 'Header/Box', variable = header["BoxSize"])
        
        #
        hfile = h5py.File(self.dirname + self.fname, "a")
        for key, value in header["Cosmo"].items():
            hfile["Header"].attrs[key] = value
            
        # add link to original snapshot
        hfile["Header"].attrs["snapshot_directory"]   = self.wizard["snapshot_params"]["directory"]
        hfile["Header"].attrs["snapshot_file"]        = self.wizard["snapshot_params"]["file"]
        
        # table for computing ionization balance
        hfile["Header"].attrs["ionization_directory"] = self.wizard["ionparams"]["iondir"]
        
        # number of sightlines
        hfile["Header"].attrs["number_of_sightlines"] = 0

        hfile.close()

    def ReadHeader(self):
        """
        Read header attributes and fields
        """
        header = {}

        try:
            header['attributes'] = self.ReadGroup("Header")
        except:
            header['attributes'] = {}

        header['datasets'] = {}

        # discover datasets inside Header
        with h5py.File(self.dirname + self.fname, "r") as f:
            if "Header" in f:
                for field in f["Header"]:
                    try:
                        header['datasets'][field] = self.ReadVariable(f"Header/{field}")
                    except:
                        continue

        return header


    def write_shortspectra_to_file(self, projections):
        ''' Add contents of this optical depth data to file     '''

        
        #
        nsight       = projections["nsight"]
        info         = projections.get('SightInfo', self.wizard['sightline'])
        projection   = projections["Projection"]
        opticaldepth = projections["OpticaldepthWeighted"]
        
        # update the number of sightlines done
        self.nspec += 1
        
        # open hdf5 file
        hfile = h5py.File(self.dirname + self.fname, "a")
        hfile['Header'].attrs.modify('number_of_sightlines',self.nspec)


        # create group for this line of sight
        groupname = 'LOS_{}'.format(nsight)
        try:
            hfile.require_group(groupname)
        except:
            print("error: group already exists")
            hfile.close()
            return

        # add attributes
        for key, value in info.items():
            try:
                hfile[groupname].attrs[key] = value
            except:
                continue
        Box = groupname + '/Box_kms'
        self.WriteVariable(info["Boxkms"], varname = Box)
        
        #
        variables    = ['Velocities', 'Densities', 'Temperatures']
        od_variables = variables + ['TotalIonColumnDensity', 'HydrogenDensities', 'Metallicities']
        # create group for each element
        for element in self.elements:
            elementgroup = groupname + '/' + element
            hfile.require_group(elementgroup)
            
            # create group for element weighted properties
            group = elementgroup + '/Element-weighted'
            
            if not group in hfile:
                hfile.require_group(group)

                # add attributes
                for(key, value) in projection.items():
                    try:
                        hfile[group].attrs[key] = value
                    except:
                        continue
                    pix_kms = group + '/' + 'pixel_kms'
                    self.WriteVariable(projection["pixel_kms"], varname = pix_kms)

                # add element-weighted variables
                for variable in variables:
                    self.WriteVariable(projection["Element-weighted"][element][variable], 
                                       group+'/' + variable)
                
        # create ion group for each ion
        for transition in self.ions:
            (element, ion) = transition
            group = groupname + '/' + element + '/' + ion
            hfile.require_group(group)
            
           # ion-weighted properties
            group = groupname + '/' + element + '/' + ion + '/Ion-weighted'
            hfile.require_group(group)
            
           # add attributes
            for(key, value) in projection.items():
                try:
                    hfile[group].attrs[key] = value
                except:
                    continue
                pix_kms = group + '/' + 'pixel_kms'
                self.WriteVariable(projection["pixel_kms"], varname = pix_kms)
            
            # add ion-weighted variables
            for variable in variables:
                self.WriteVariable(projection["Ion-weighted"][ion][variable], 
                                   group+'/' + variable)
            # check for simIon 
            if 'SimIon-weighted' in projection.keys():
                if ion in projection['SimIon-weighted'].keys():
                    group = groupname + '/' + element + '/' + ion + '/SimIon-weighted'
                    hfile.require_group(group)
                    
                # add attributes
                    for(key, value) in projection.items():
                        try:
                            hfile[group].attrs[key] = value
                        except:
                            continue
                        pix_kms = group + '/' + 'pixel_kms'
                        self.WriteVariable(projection["pixel_kms"], varname = pix_kms)
                    
                    # add ion-weighted variables
                    for variable in variables:
                        self.WriteVariable(projection["SimIon-weighted"][ion][variable], 
                                        group+'/' + variable)
                

            
            # optical depth-weighted properties
            group = groupname + '/' + element + '/' + ion + '/' + OD_GROUP
            hfile.require_group(group)
            
           # add attributes
            for(key, value) in projection.items():
                try:
                    hfile[group].attrs[key] = value
                except:
                    continue
                pix_kms = group + '/' + 'pixel_kms'
                self.WriteVariable(projection["pixel_kms"], varname = pix_kms)

            # add transition properties for each transition
            lambda0 = unyt.unyt_array(projections["Projection"]["Ion-weighted"][ion]["lambda0"])
            fvalue  = unyt.unyt_array(projections["Projection"]["Ion-weighted"][ion]["f-value"])
            #
            info     = {'Vardescription':'Laboratory wavelength', 'h-scale-exponent':0, 'aexp-scale-exponent':0}
            variable = {'Value': lambda0, 'Info':info}
            self.WriteVariable(variable, varname = group + '/lambda0')
            info     = {'Vardescription':'transition strength', 'h-scale-exponent':0, 'aexp-scale-exponent':0}
            variable = {'Value': fvalue, 'Info':info}    
            self.WriteVariable(variable, varname = group + '/f-value') 

            # add optical dept-weighted variables
            for variable in od_variables:
                if variable in opticaldepth[transition].keys():
                    self.WriteVariable(opticaldepth[transition][variable], 
                                       group+'/' + variable)
            self.WriteVariable(opticaldepth[transition]['Optical depths'], 
                                   group+'/Optical depths')  

            # check for simions, if so please add simion optical depth-weighted variables as well
            if 'SimIons' in opticaldepth.keys():
                
                if transition in opticaldepth['SimIons'].keys():
                    group = groupname + '/' + element + '/' + ion + '/' + SIMION_OD_GROUP
                    hfile.require_group(group)
                    for variable in od_variables:
                        if variable in opticaldepth['SimIons'][transition].keys():
                            self.WriteVariable(opticaldepth['SimIons'][transition][variable], 
                                    group + '/' + variable)
                    self.WriteVariable(opticaldepth['SimIons'][transition]['Optical depths'], 
                            group+'/Optical depths')
                    # add transition properties for each transition, copy from the ion weighted properties
                    lambda0 = unyt.unyt_array(projections["Projection"]["Ion-weighted"][ion]["lambda0"])
                    fvalue  = unyt.unyt_array(projections["Projection"]["Ion-weighted"][ion]["f-value"])
                    #
                    info     = {'Vardescription':'Laboratory wavelength', 'h-scale-exponent':0, 'aexp-scale-exponent':0}
                    variable = {'Value': lambda0, 'Info':info}
                    self.WriteVariable(variable, varname = group + '/lambda0')
                    info     = {'Vardescription':'transition strength', 'h-scale-exponent':0, 'aexp-scale-exponent':0}
                    variable = {'Value': fvalue, 'Info':info}    
                    self.WriteVariable(variable, varname = group + '/f-value')

                    # add attributes, also copy from the ion weighted properties
                    for(key, value) in projection.items():
                        try:
                            hfile[group].attrs[key] = value
                        except:
                            continue
                        pix_kms = group + '/' + 'pixel_kms'
                        self.WriteVariable(projection["pixel_kms"], varname = pix_kms)
                

            
            
             
            
        
        hfile.close()
    
    def read_shortspectra_from_file(self):
        """
        Clean short spectra reader with structure:

        result["Header"]
        result["Data"]["LOS_<nsight>"][element][ion][subgroup][field]
        """

        import h5py

        file = self.dirname + self.fname

        result = {
            "Header": self.ReadHeader(),
            "Data": {}
        }

        with h5py.File(file, "r") as f:

            for los in f.keys():

                if not los.startswith("LOS_"):
                    continue

                data_dict = {}

                # -------------------------
                # optional: store LOS attributes at top level
                # -------------------------
                data_dict["attributes"] = self.ReadGroup(los)

                if f"{los}/Box_kms" in f:
                    data_dict["Box_kms"] = self.ReadVariable(f"{los}/Box_kms")

                # -------------------------
                # element loop
                # -------------------------
                for element in f[los].keys():

                    if element == "Box_kms":
                        continue

                    element_path = f"{los}/{element}"
                    element_dict = {}

                    # -------------------------
                    # loop over element content
                    # -------------------------
                    for item in f[element_path].keys():

                        item_path = f"{element_path}/{item}"

                        #element weighted properties
                        if item == "Element-weighted":

                            ew_dict = {}
                            for field in f[item_path].keys():
                                full_path = f"{item_path}/{field}"
                                ew_dict[field] = self.ReadVariable(full_path)

                            element_dict["Element-weighted"] = ew_dict
                            continue

                        # ion properties
                        ion = item
                        ion_path = item_path
                        ion_dict = {}

                        for subgroup in f[ion_path].keys():

                            subgroup_path = f"{ion_path}/{subgroup}"
                            subgroup_obj = f[subgroup_path]

                            sub_dict = {}

                            for field in subgroup_obj.keys():

                                full_path = f"{subgroup_path}/{field}"
                                obj = f[full_path]
                                sub_dict[field] = self.ReadVariable(full_path)


                            ion_dict[subgroup] = sub_dict

                        element_dict[ion] = ion_dict

                    data_dict[element] = element_dict

                
                result["Data"][los] = data_dict

        return result



    def write_longspectra_to_file(self, projections):
        ''' Add contents of this optical depth data to file     '''

        
        #
        nsight       = projections["nsight"]
        info         = self.wizard['sightline']
        projection   = projections["Projection"]
        opticaldepth = projections["OpticaldepthWeighted"]
        
        # update the number of sightlines done
        self.nspec += 1
        
        # open hdf5 file
        hfile = h5py.File(self.dirname + self.fname, "a")
        hfile['Header'].attrs.modify('number_of_sightlines',self.nspec)


        # create group for this line of sight
        groupname = 'LOS_{}'.format(nsight)
        try:
            hfile.require_group(groupname)
        except:
            print("error: group already exists")
            hfile.close()
            return

        # add attributes
        for key, value in info.items():
            try:
                hfile[groupname].attrs[key] = value
            except:
                continue
        Box = groupname + '/Box_kms'
        self.WriteVariable(info["Boxkms"], varname = Box)
        
        #
        variables    = ['Velocities', 'Densities', 'Temperatures']
        od_variables = variables + ['TotalIonColumnDensity', 'HydrogenDensities', 'Metallicities']
        # create group for each element
        for element in self.elements:
            elementgroup = groupname + '/' + element
            hfile.require_group(elementgroup)
            
            # create group for element weighted properties
            group = elementgroup + '/Element-weighted'
            
            if not group in hfile:
                hfile.require_group(group)

                # add attributes
                for(key, value) in projection.items():
                    try:
                        hfile[group].attrs[key] = value
                    except:
                        continue
                    pix_kms = group + '/' + 'pixel_kms'
                    self.WriteVariable(projection["pixel_kms"], varname = pix_kms)

                # add element-weighted variables
                for variable in variables:
                    self.WriteVariable(projection["Element-weighted"][element][variable], 
                                       group+'/' + variable)
                
        # create ion group for each ion
        for transition in self.ions:
            (element, ion) = transition
            group = groupname + '/' + element + '/' + ion
            hfile.require_group(group)
            
           # ion-weighted properties
            group = groupname + '/' + element + '/' + ion + '/Ion-weighted'
            hfile.require_group(group)
            
           # add attributes
            for(key, value) in projection.items():
                try:
                    hfile[group].attrs[key] = value
                except:
                    continue
                pix_kms = group + '/' + 'pixel_kms'
                self.WriteVariable(projection["pixel_kms"], varname = pix_kms)
            
            # add ion-weighted variables
            for variable in variables:
                self.WriteVariable(projection["Ion-weighted"][ion][variable], 
                                   group+'/' + variable)
            # check for simIon 
            if 'SimIon-weighted' in projection.keys():
                if ion in projection['SimIon-weighted'].keys():
                    group = groupname + '/' + element + '/' + ion + '/SimIon-weighted'
                    hfile.require_group(group)
                    
                # add attributes
                    for(key, value) in projection.items():
                        try:
                            hfile[group].attrs[key] = value
                        except:
                            continue
                        pix_kms = group + '/' + 'pixel_kms'
                        self.WriteVariable(projection["pixel_kms"], varname = pix_kms)
                    
                    # add ion-weighted variables
                    for variable in variables:
                        self.WriteVariable(projection["SimIon-weighted"][ion][variable], 
                                        group+'/' + variable)
                

            
            # optical depth-weighted properties
            group = groupname + '/' + element + '/' + ion + '/' + OD_GROUP_LEGACY
            hfile.require_group(group)
            
           # add attributes
            for(key, value) in projection.items():
                try:
                    hfile[group].attrs[key] = value
                except:
                    continue
                pix_kms = group + '/' + 'pixel_kms'
                self.WriteVariable(projection["pixel_kms"], varname = pix_kms)

            # add transition properties for each transition
            lambda0 = projections["Projection"]["Ion-weighted"][ion]["lambda0"] 
            fvalue  = projections["Projection"]["Ion-weighted"][ion]["f-value"]
            #
            info     = {'Vardescription':'Laboratory wavelength', 'CGSConvertsionFactor':1e-8, 'h-scale-exponent':0, 'aexp-scale-exponent':0}
            variable = {'Value': lambda0, 'Info':info}
            self.WriteVariable(variable, varname = group + '/lambda0')
            info     = {'Vardescription':'transition strength', 'CGSConvertsionFactor':1, 'h-scale-exponent':0, 'aexp-scale-exponent':0}
            variable = {'Value': fvalue, 'Info':info}    
            self.WriteVariable(variable, varname = group + '/f-value')            
            # check for simions
            if 'SimIons' in opticaldepth.keys():
                if transition in opticaldepth['SimIons'].keys():
                    for variable in od_variables:
                        if variable in opticaldepth['SimIons'][transition].keys():
                            self.WriteVariable(opticaldepth['SimIons'][transition][variable], 
                                    group+'/SimIons/' + variable)
                    self.WriteVariable(opticaldepth['SimIons'][transition]['Optical depths'], 
                            group+'/SimIons'+'/Optical depths')

            # add optical dept-weighted variables
            for variable in od_variables:
                if variable in opticaldepth[transition].keys():
                    self.WriteVariable(opticaldepth[transition][variable], 
                                       group+'/' + variable)
            self.WriteVariable(opticaldepth[transition]['Optical depths'], 
                                   group+'/Optical depths')
            
             
            
        
        hfile.close()

    @staticmethod
    def _attr_value(value):
        ''' convert a value to something h5py can store as an attribute; returns (value, units or None) '''
        units = None
        if isinstance(value, unyt.unyt_array):
            units = str(value.units)
            value = value.value
        if isinstance(value, np.ndarray) and value.ndim == 0:
            value = value.item()
        return value, units

    def _write_fullspectrum_field(self, data, full_path, description):
        ''' write one field of the full spectrum: a {'Value','Info'} dict, a dict of
            sub-fields (written as a sub-group, e.g. Contaminants), or a bare array/scalar '''
        if isinstance(data, dict) and 'Value' in data:
            info = data.get('Info', {})
            if isinstance(info, str) or info is None:
                info = {'VarDescription': info if info is not None else description}
            self.WriteVariable({'Value': data['Value'], 'Info': info}, full_path)
        elif isinstance(data, dict):
            # e.g. 'Contaminants': {lambda0: tau, ..., 'Limit_system': array}
            for name, subdata in data.items():
                subname = str(name).replace(" ", "_").replace("/", "_")
                self._write_fullspectrum_field(subdata, f"{full_path}/{subname}",
                                               f"{description}: {name}")
        else:
            self.WriteVariable({'Value': data,
                                'Info': {'VarDescription': description}},
                               full_path)

    def write_fullspectrum_to_file(self, long_spectra, header_dict=None, metadata=None):
        """
        Save the full long spectrum (from do_long_spectra / add_contaminants) to a HDF5 file.

        Args:
            long_spectra (dict): long spectrum dictionary with entries 'velocities', 'wavelengths'
                and 'Ions'. Ion fields may be {'Value','Info'} dictionaries, bare arrays/scalars,
                or dictionaries of such fields (e.g. 'Contaminants'), which are written to a sub-group.
            header_dict (dict, optional): attributes written to the group FullSpectrum/Header.
            metadata (dict, optional): spectrum metadata (e.g. lambda_min, lambda_max, z_qsr, pixkms)
                written as attributes of the FullSpectrum group. Entries with these names found in
                long_spectra itself are written as well; values in metadata take precedence.
        """

        hfile = h5py.File(self.dirname + self.fname, "a")

        base_group = "FullSpectrum"
        hfile.require_group(base_group)

        # --- metadata attributes ---
        meta = {}
        for key in ['lambda_min', 'lambda_max', 'z_qsr', 'pixkms']:
            if key in long_spectra:
                meta[key] = long_spectra[key]
        if metadata is not None:
            meta.update(metadata)
        for key, value in meta.items():
            if value is None:
                continue
            value, units = self._attr_value(value)
            hfile[base_group].attrs[key] = value
            if units is not None:
                hfile[base_group].attrs[key + '_units'] = units

        # --- Write global grids ---
        self.WriteVariable(
            {'Value': long_spectra['velocities'],
            'Info': {'VarDescription': 'velocity grid'}},
            f'{base_group}/Velocities'
        )

        self.WriteVariable(
            {'Value': long_spectra['wavelengths'],
            'Info': {'VarDescription': 'wavelength grid'}},
            f'{base_group}/Wavelengths'
        )

        # optional header information for the full spectrum
        if header_dict is not None:
            header_group = f"{base_group}/Header"
            hfile.require_group(header_group)
            for key, value in header_dict.items():
                value, units = self._attr_value(value)
                hfile[header_group].attrs[key] = value
                if units is not None:
                    hfile[header_group].attrs[key + '_units'] = units

        
        ions_group = f"{base_group}"
        hfile.require_group(ions_group)

        for transition in long_spectra['Ions']:
            element, ion = transition

            element_group = f"{ions_group}/{element}"
            hfile.require_group(element_group)

            ion_group = f"{element_group}/{ion}"
            hfile.require_group(ion_group)

            ion_data = long_spectra['Ions'][transition]

            # --- transition properties (0 if this ion was never filled) ---
            self.WriteVariable(
                {'Value': ion_data.get('lambda0', 0),
                'Info': {'VarDescription': 'Laboratory wavelength',
                        'h-scale-exponent': 0,
                        'aexp-scale-exponent': 0}},
                f"{ion_group}/lambda0"
            )

            self.WriteVariable(
                {'Value': ion_data.get('f-value', 0),
                'Info': {'VarDescription': 'transition strength',
                        'h-scale-exponent': 0,
                        'aexp-scale-exponent': 0}},
                f"{ion_group}/f-value"
            )

            # --- other fields ---
            for field, data in ion_data.items():

                if field in ['lambda0', 'f-value']:
                    continue

                dataset_name = field.replace(" ", "_")
                full_path = f"{ion_group}/{dataset_name}"
                self._write_fullspectrum_field(data, full_path, field)

        hfile.close()

    def read_fullspectrum_from_file(self):

        result = {
            "Header": self.ReadHeader(),
            "Data": {}
        }

        file = self.dirname + self.fname
        base = "FullSpectrum"

        with h5py.File(file, "r") as f:

            # global values
            result["Data"]["attributes"] = dict(f[base].attrs)
            result["Data"]["Velocities"] = self.ReadVariable(f"{base}/Velocities")
            result["Data"]["Wavelengths"] = self.ReadVariable(f"{base}/Wavelengths")

            # element loop
            for element in f[base].keys():

                if element in ["Velocities", "Wavelengths", "Header"]:
                    continue

                result["Data"][element] = {}
                element_path = f"{base}/{element}"

                # Ion loop
                for ion in f[element_path].keys():

                    ion_path = f"{element_path}/{ion}"
                    ion_dict = {}

                    
                    for field in f[ion_path].keys():

                        try:
                            if isinstance(f[f"{ion_path}/{field}"], h5py.Group):
                                # e.g. Contaminants
                                ion_dict[field] = {sub: self.ReadVariable(f"{ion_path}/{field}/{sub}")
                                                   for sub in f[f"{ion_path}/{field}"].keys()}
                            else:
                                ion_dict[field] = self.ReadVariable(f"{ion_path}/{field}")
                        except:
                            continue

                    result["Data"][element][ion] = ion_dict

        return result