from functools import lru_cache

import numpy as np
import scipy.interpolate as interpolate
import unyt
#
from .SpecWizard_Input import ReadData
from .SpecWizard_Elements import Elements
from .SpecWizard_IonizationBalance import IonizationBalance
from .SpecWizard_SplineInterpolation import ColumnTable
from .SpecWizard_SplineInterpolation import Bspline, TGauss
from .SpecWizard_IonTables import IonTables
from .reading_simulations import InputFunctions

#
from .Phys import ReadPhys
constants = ReadPhys()

@lru_cache(maxsize=None)
def column_table(kernelfunction):
    """Table of the column through a kernel. It is always the same, so it is computed only once."""
    return ColumnTable(kernelfunction()).Column()


class SightLineProjection:
    
    ''' Interpolate particle properties to a sight line, using SPH kernel interpolation '''
    def __init__(self, specparams, kernelprojection="Bspline",pixkms=1, verbose=False):
        self.verbose           = verbose
        self.specparams        = specparams
        self.pixkms           = specparams["extra_parameters"]['pixkms']
        # set kernel: the Wizard's 'Kernel' setting takes precedence over the constructor argument
        kernel = specparams["extra_parameters"].get('Kernel', kernelprojection)
        if kernel in (None, "Gauss"):
            # "Gauss" was the old Build_Input default, which was never applied: the B-spline was
            # always used. Keep that behaviour; ask for "TGauss" to use the truncated Gaussian.
            if kernel == "Gauss" and self.verbose:
                print("Kernel 'Gauss' is not a valid kernel name; using 'Bspline'. Use 'TGauss' for the truncated Gaussian.")
            kernel = "Bspline"
        if kernel == "Bspline":
            kernelfunction   = Bspline
        elif kernel == "TGauss":
            kernelfunction   = TGauss
        else:
            raise ValueError("'{0}' is not a valid kernel. The valid kernels are: Bspline, TGauss".format(kernel))
        self.kernelname       = kernel
        self.kernelprojection = column_table(kernelfunction)
        
        
        #set periodic
        self.periodic          = self.specparams['extra_parameters']['periodic']
        
        #set pixel size
        self.specparams["pixkms"] = self.pixkms 

        self.inputfunc          = InputFunctions(fileparams=specparams, header=specparams['Header'], verbose=self.verbose)
    def Info(self):
        #
        print("This class interpolates particle data to a sightline")
    
    def PeriodicDist(self, dx, period, periodic=True):
        # impose peridic boundary conditions, with period = 1
        if periodic:
            dx[dx < -0.5 * period] += period
            dx[dx >  0.5 * period] -= period
        return dx
    
    def PixelSizeCheck(self,pixel_size,hmin):
        '''This compares the smoothing length and the pixel size to check if 
           you are under/over shoothing with the resolution
           Input: Pixel Size, Minimum smoothing length
           Output: A Warning.        
        '''
        ratio = pixel_size  / hmin
        
        if ratio >= 2.0:
            print("Warning! the pixel size is {:0.1f} times larger than the smallest smoothing lenght. Probably you are not resolving nicely high density peaks".format(1/ratio))
        elif 1/ratio <= 2.0:
            print("Warning! the pixel size is {:0.1f} times smaller than the smallest smoothing lenght.Probably you are overshooting with the pixel size".format(ratio))

    def CalculateHDI(self, header, Mgas):
        ''' 
        We use the procedure of https://ui.adsabs.harvard.edu/abs/2018MNRAS.477...80V/abstract (their eq 2) for the calculation of deuterium abundance by mass
        '''
        
        Minitial      = (self.to_physical(header['MassTable']['GasMass']).in_cgs()).value # initial particle mass
        Mgas          = (self.to_physical(Mgas).in_cgs()).value                           # current particle mass
        Primordial_D  = constants['X_D']                                                  # Planck (Primordial) Deuterium mass fraction (ie rho_deuterium / rho_baryon)
        
        DAbund        = (Minitial/Mgas) * Primordial_D # mass fraction of Deuterium in this particle
        
        return DAbund
    
    def ProjectData(self, sightlinedata,ReadIonfrac=False):
        ''' Interpolate particle properties to a sight line'''
        sightinfo          = sightlinedata["SightInfo"]
        particles          = sightlinedata["Particles"]
        ions               = self.specparams["ionparams"]["Ions"]
        ionizationbalance  = self.specparams["ionparams"]["IonizationBalance"]
        elementnames       = self.specparams["elementparams"]["ElementNames"]
        header             = sightlinedata["Header"] 
        los_length         = sightinfo['ProjectionLength']
        self.to_physical   = self.inputfunc.to_physical
        
        
        boxkms = sightinfo["Boxkms"]["Value"].value  # in km/s
        box    = sightinfo["Box"]["Value"].value    # in programme units
        self.specparams['short-LOS']     = sightinfo['short-LOS']
        
        # compute extra properties for sightline
        
        # ensure that an integer number of pixels fit into a sight line
        sightkms = boxkms * los_length
        npix    = np.array((sightkms / self.specparams["pixkms"]),dtype=int) + 1
        pixkms  = sightkms / npix
        sight   = box * los_length
        pix     = sight / npix
        
        # Sight line properties
        # number of pixels of sight line and z-values of pixels
        zpix  = np.arange(-npix, 2*npix) / (3*npix.astype(float))  # extend the sightline for easy periodic boundary implementation
        
        # (x,y) positions of sight line as a fraction of the box 
        proj0 = xproj = sightinfo['x-position'] * sightinfo["Box"]["Value"].value
        proj1 = yproj = sightinfo['y-position'] * sightinfo["Box"]["Value"].value
        proj2 = zproj = sightinfo['z-position'] * sightinfo["Box"]["Value"].value

        
        # +++++ Particle properties
        # mass
        mass  = particles['Masses']['Value'].value
        
        # smoothing length and its inverse
        h     = particles['SmoothingLengths']['Value'].value
        hinv  = 1./h
        
        # Check smoothing length vs pix size 
        #self.PixelSizeCheck(pix,h.min())
        

        # impact parameter in units of smoothing length. Note: we impose periodic boundary conditions if periodic=True.
        dx  = self.PeriodicDist(particles['Positions']['Value'][:,0].value - proj0, box,self.periodic)*hinv  # off-set from sightline in x
        dy  = self.PeriodicDist(particles['Positions']['Value'][:,1].value - proj1, box,self.periodic)*hinv  # off-set from sightline in x
        b   = np.sqrt(dx**2+dy**2)                                                         # impact parameter
        vz  = particles['Velocities']['Value'][:,2].value# peculiar velocity along sightline
            
       # mask particles that contribute
        mask  = b < 1.1

        #shift_in_z is 
        shift_in_z   = zproj 
        zcents       = particles['Positions']['Value'][:,2].value - shift_in_z
        if self.periodic:
            # nearest image to the middle of the sightline, so that it may cross a box face
            zcents   = self.PeriodicDist(zcents - 0.5*sight, box) + 0.5*sight
        int_zmins    = ((zcents - h) / pix).astype(int) - 1
        int_zmaxs    = ((zcents + h) / pix).astype(int) + 1


        dens_unyts  = particles['Densities']["Value"].units
        vel_unyts   = particles['Velocities']["Value"].units
        temp_unyts  = particles['Temperatures']["Value"].units
        # interpolated values along the sight line
        
        # total density
        rho_tot          = {}
        rho_tot['Densities']     = {'Value': np.zeros(npix), 'Info': particles['Densities']['Info'].copy()}      # density
        rho_tot['Velocities']    = {'Value': np.zeros(npix), 'Info': particles['Velocities']['Info'].copy()}     # density-weighted peculiar velocity
        rho_tot['Temperatures']  = {'Value': np.zeros(npix), 'Info': particles['Temperatures']['Info'].copy()}   # density-weigthed temperatue
        rho_tot['Metallicities'] = {'Value': np.zeros(npix), 'Info': particles['Metallicities']['Info'].copy()}  # density-weighted metallicity

        # element densities
        rho_element             = {}
        nunit                   = particles['Densities']['Info'].copy()
        nunit['VarDescription'] = 'Element mass densities'
        vunit                   = particles['Velocities']['Info'].copy()
        vunit["VarDescription"] = 'Element-weighted velocities'
        tunit                   = particles['Temperatures']['Info'].copy()
        tunit["VarDesciption"]  = 'Element-weighted temperatures '
        zunit                   = particles['Metallicities']['Info'].copy()
        zunit['VarDescription'] = 'Element-weighted metallicity'

        # properties per element
        for element in elementnames:
            rho_element[element]                 = {}
            rho_element[element]['Densities']    = {'Value': np.zeros(npix), 'Info': nunit}   # element mass density                          # ion particle density
            rho_element[element]['Velocities']   = {'Value': np.zeros(npix), 'Info': vunit}   # element-weighted peculiar velocity
            rho_element[element]['Temperatures'] = {'Value': np.zeros(npix), 'Info': tunit}   # element-weighted temperature
            rho_element[element]['Metallicities']= {'Value': np.zeros(npix), 'Info': zunit}   # element-weighted metallicity
            rho_element[element]['Mass']         = self.specparams["elementparams"][element]["Mass"]
        
        # ion densities
        rho_ion                 = {}
        nunit                   = particles['Densities']['Info'].copy()
        nunit['VarDescription'] = 'Ion mass-densities'
        vunit                   = particles['Velocities']['Info'].copy()
        vunit["VarDescription"] = 'Ion-weighted velocities'
        tunit                   = particles['Temperatures']['Info'].copy()
        tunit["VarDesciption"]  = 'Ion-weighted temperatures'
        zunit                   = particles['Metallicities']['Info'].copy()
        zunit['VarDescription'] = 'Ion-weighted metallicity'
        runit                   = self.SetUnit(vardescription="Ion-weighted total gas density", aFact=0.0, hFact=0.0)
        

        # variables per ion
        for (element, ion) in ions:
            rho_ion[ion]                  = {}
            rho_ion[ion]['Densities']     = {'Value': np.zeros(npix), 'Info': nunit}  # ion mass density
            rho_ion[ion]['Velocities']    = {'Value': np.zeros(npix), 'Info': vunit}  # ion-weighted peculiar velocity
            rho_ion[ion]['Temperatures']  = {'Value': np.zeros(npix), 'Info': tunit}  # ion-weigthed temperature
            rho_ion[ion]['Metallicities'] = {'Value': np.zeros(npix), 'Info': zunit}  # ion-weighted metallicity
            rho_ion[ion]['MassDensities'] = {'Value': np.zeros(npix), 'Info': runit}  # ion-weigthed mass density
            rho_ion[ion]['Mass']          = self.specparams["ionparams"]["transitionparams"][ion]["Mass"]
            rho_ion[ion]['lambda0']       = self.specparams["ionparams"]["transitionparams"][ion]["lambda0"] * unyt.Angstrom
            rho_ion[ion]['f-value']       = self.specparams["ionparams"]["transitionparams"][ion]["f-value"] * unyt.dimensionless

            
        # determine element fractions
#        if ReadIonfrac==False:
        ParticleAbundances = {}
        hydrogenfraction = (self.to_physical(particles["Abundances"]["Hydrogen"]).in_cgs()).value                                                             
        nH_cgs           = (self.to_physical(particles['Densities']).in_cgs() * hydrogenfraction / constants["mH"]).value
        temperature      = (self.to_physical(particles['Temperatures']).in_cgs()).value
        density, density_unit  = (self.to_physical(particles['Densities']).in_cgs()).value, (self.to_physical(particles['Densities']).in_cgs()).units
        #Redshift has no units so no .in_cgs() conversion               
        Z                = (self.to_physical(particles['Metallicities'])).value
        redshift         = header["Cosmo"]["Redshift"] + np.zeros_like(temperature)

        # Star-forming particles (SFR_properties): either ignore them (zero ion fractions, applied below)
        # or reset their temperature before the ionization balance is computed.
        sfr_properties = self.specparams['ionparams'].get('SFR_properties', {})
        sf_mask        = np.zeros(len(temperature), dtype=bool)
        if sfr_properties.get('modify_particle', False) and 'StarFormationRate' in particles:
            sfr_values = particles['StarFormationRate']['Value']
            sf_mask    = np.asarray(getattr(sfr_values, 'value', sfr_values)) > 0
            if not sfr_properties.get('ignore_particle', False):
                temperature = temperature.copy()
                temperature[sf_mask] = sfr_properties['Temperature [K]']
        for element in elementnames: # compute the abundance (by mass) of each element
            if element == 'Deuterium':
                massfraction   =  self.CalculateHDI(header, particles["Masses"])
            else:    
                massfraction   = (self.to_physical(particles["Abundances"][element]).in_cgs()).value
            ParticleAbundances[element] = {}
            ParticleAbundances[element]["massfraction"] = massfraction  # fraction of this element by mass
            ParticleAbundances[element]["element mass"] = \
                self.specparams["elementparams"][element]["Mass"] * constants["amu"] # mass of element [g]

        # determine ion fractions
        ComputedIonFractions = {}
        for (element, ion) in ions:
            
            if ion != 'D I':
                LogIonfraction = ionizationbalance.IonAbundance(redshift, 
                                    nH_density=nH_cgs, temperature=temperature,metal_fraction=Z, ion=ion)
                ComputedIonFractions[ion] = 10.**LogIonfraction # n_ion/n_element
                
        # DI/D equals HI/H, ie, neutral deuterium / total deuterium exactly equals neutral hydrogen / hydrogen
        for (element, ion) in ions:
            if ion == 'D I':
                ComputedIonFractions[ion] = ComputedIonFractions['H I']

        ignore_sf = sfr_properties.get('modify_particle', False) and sfr_properties.get('ignore_particle', False)
        if ignore_sf and sf_mask.any():
            for ion in ComputedIonFractions:
                ComputedIonFractions[ion] = np.where(sf_mask, 0.0, ComputedIonFractions[ion])
        
        # Ion fractions read from the simulation (only for ions that were also requested)
        SimulationIonFraction = {}
        rho_ion_sim           = {}
        requested_ions        = [ion for (_, ion) in ions]
        SimIons = [SimIon for SimIon in particles.get('SimulationIonFractions', {}) if SimIon in requested_ions]
        for SimIon in SimIons:
            SimulationIonFraction[SimIon] = self.to_physical(particles['SimulationIonFractions'][SimIon]).in_cgs().value
            if ignore_sf and sf_mask.any():
                SimulationIonFraction[SimIon] = np.where(sf_mask, 0.0, SimulationIonFraction[SimIon])

            rho_ion_sim[SimIon]                  = {}
            rho_ion_sim[SimIon]['Densities']     = {'Value': np.zeros(npix), 'Info': nunit}  # ion mass density
            rho_ion_sim[SimIon]['Velocities']    = {'Value': np.zeros(npix), 'Info': vunit}  # ion-weighted peculiar velocity
            rho_ion_sim[SimIon]['MassDensities'] = {'Value': np.zeros(npix), 'Info': runit}  # ion-weighted mass density
            rho_ion_sim[SimIon]['Temperatures']  = {'Value': np.zeros(npix), 'Info': tunit}  # ion-weigthed temperature
            rho_ion_sim[SimIon]['Metallicities'] = {'Value': np.zeros(npix), 'Info': zunit}  # ion-weighted metallicity
            rho_ion_sim[SimIon]['Mass']          = self.specparams["ionparams"]["transitionparams"][SimIon]["Mass"]
            rho_ion_sim[SimIon]['lambda0']       = self.specparams["ionparams"]["transitionparams"][SimIon]["lambda0"] * unyt.Angstrom
            rho_ion_sim[SimIon]['f-value']       = self.specparams["ionparams"]["transitionparams"][SimIon]["f-value"] * unyt.dimensionless
        SimElementIons = [(element, ion) for (element, ion) in ions if ion in SimIons]

        # interpolation table for projected kernel
        (btable, ztable), table = self.kernelprojection  

       # particle loop
        npart = len(h)
        for i in np.arange(npart):
            if b[i] > 1: # require particle contributes to sightline
                continue
            
            zcent   = zcents[i]                                                 # z-location of particle
            izmin   = int_zmins[i]                                               # z-coordinate of first pixel that particle contributes to (maybe negative)
            izmax   = int_zmaxs[i]                                               # z-coordinate of first pixel that particle contributes to (maybe larger than sight line)

            # Pixel edges from the first edge below z-h to the first edge above z+h (inclusive), so that
            # the differenced cumulative column covers the whole kernel.
            intz     = np.arange(izmin, izmax + 1)                                # pixel coordinates (left edges)
            zvals    = intz.astype(float) * pix                                   # z-values of the pixel edges
            zvals   -= zcent                                                      # z-distance between pixel edge and particle
            zvals   *= hinv[i]                                                    # in units of smoothing length

            # Edges outside the kernel are clipped to the table range (where the cumulative column is 0 or
            # complete) rather than discarded, so that the column density is conserved for any h/pixel ratio.
            zvals    = np.clip(zvals, ztable.min(), ztable.max())
            bvals    = np.zeros_like(zvals) + b[i]                                # impact parameter in units of smoothing length
            pts      = np.column_stack((bvals, zvals))                            # points (b,z) that particle contributes to
            column   = interpolate.interpn((btable, ztable), table, pts, bounds_error=True, fill_value=None)
            column  *= hinv[i]**2 # scale integral for h=1, to the actual value of h

            # difference the cumulative column to get the contribution to each pixel [intz[k], intz[k]+1)
            diff     = np.diff(column) / pix
            intz     = intz[:-1]

            # account for periodic boundary conditions. A sightline shorter than the box is not periodic:
            # contributions outside it are discarded instead of being folded back onto it.
            if self.periodic and not self.specparams['short-LOS']:
                intz = np.mod(intz, npix)
            else:
                mask = (intz >= 0) & (intz < npix)
                intz = intz[mask]
                diff = diff[mask]

            diff  *= mass[i]       # multiply with mass of particle

            mdiff  = np.copy(diff) # save mass-weighted kernel contribution
            # density-weighted quantities
            rho_tot['Densities']['Value'][intz]     += diff
            rho_tot['Velocities']['Value'][intz]    += diff * vz[i]
            rho_tot['Temperatures']['Value'][intz]  += diff * temperature[i]
            rho_tot['Metallicities']['Value'][intz] += diff * Z[i]

            # Densities of elements
            for element in elementnames:
                diff = mdiff * ParticleAbundances[element]["massfraction"][i]
                rho_element[element]['Densities']['Value'][intz]    += diff
                rho_element[element]['Velocities']['Value'][intz]   += diff * vz[i]
                rho_element[element]['Temperatures']['Value'][intz] += diff * temperature[i]
                rho_element[element]['Metallicities']['Value'][intz] += diff * Z[i]
        
            # Ion densities
            for (element, ion) in ions:
                diff = mdiff * ParticleAbundances[element]["massfraction"][i] * ComputedIonFractions[ion][i]
                #
                rho_ion[ion]['Densities']['Value'][intz]     += diff
                rho_ion[ion]['Velocities']['Value'][intz]    += diff * vz[i]
                rho_ion[ion]['Temperatures']['Value'][intz]  += diff * temperature[i]
                rho_ion[ion]['MassDensities']['Value'][intz] += diff * density[i]
                rho_ion[ion]['Metallicities']['Value'][intz] += diff * Z[i]
            for (element, ion) in SimElementIons:
                diff = mdiff * ParticleAbundances[element]["massfraction"][i] * SimulationIonFraction[ion][i]
                rho_ion_sim[ion]['Densities']['Value'][intz]     += diff
                rho_ion_sim[ion]['Velocities']['Value'][intz]    += diff * vz[i]
                rho_ion_sim[ion]['Temperatures']['Value'][intz]  += diff * temperature[i]
                rho_ion_sim[ion]['MassDensities']['Value'][intz] += diff * density[i]
                rho_ion_sim[ion]['Metallicities']['Value'][intz] += diff * Z[i]
        
        # normalize peculiar velocity,temperature and metallicity by density
        mask = rho_tot['Densities']['Value'] > 0

        rho_tot['Velocities']['Value'][mask]   /= rho_tot['Densities']['Value'][mask]
        rho_tot['Temperatures']['Value'][mask] /= rho_tot['Densities']['Value'][mask]
        rho_tot['Metallicities']['Value'][mask]/= rho_tot['Densities']['Value'][mask]

        rho_tot['Densities']['Value']    *= dens_unyts  
        rho_tot['Velocities']['Value']   *= vel_unyts
        rho_tot['Temperatures']['Value'] *= temp_unyts      
        

        for element in elementnames:

            mask = rho_element[element]['Densities']['Value'] > 0
            rho_element[element]['Velocities']['Value'][mask]   /=  rho_element[element]['Densities']['Value'][mask]
            rho_element[element]['Temperatures']['Value'][mask] /=  rho_element[element]['Densities']['Value'][mask]
            rho_element[element]['Metallicities']['Value'][mask] /=  rho_element[element]['Densities']['Value'][mask]

            rho_element[element]['Densities']['Value']    *= dens_unyts
            rho_element[element]['Velocities']['Value']   *= vel_unyts
            rho_element[element]['Temperatures']['Value'] *= temp_unyts      


        #We save the hydrogen number density and copy it into both the simion and ion weighted dictionaries
        #This will be used to compute pure optical depth weighted hydrogen number density      
        hydrogen_number_density = rho_element["Hydrogen"]['Densities']['Value']
        hydrogen_unit = particles['Densities']['Info'].copy()
        hydrogen_unit['VarDescription'] = 'hydrogen number density'
        hydrogen_number_density = {
            'Value': rho_element['Hydrogen']['Densities']['Value'] / constants['mH'],
            'Info': hydrogen_unit,
        }

        for (element, ion) in ions:            

            mask = rho_ion[ion]['Densities']['Value'] > 0
            rho_ion[ion]['Velocities']['Value'][mask]     /= rho_ion[ion]['Densities']['Value'][mask]
            rho_ion[ion]['MassDensities']['Value'][mask]  /= rho_ion[ion]['Densities']['Value'][mask]
            rho_ion[ion]['Temperatures']['Value'][mask]   /= rho_ion[ion]['Densities']['Value'][mask]
            rho_ion[ion]['Metallicities']['Value'][mask]  /= rho_ion[ion]['Densities']['Value'][mask]
            rho_ion[ion]['Densities']['Value']     *= dens_unyts  
            rho_ion[ion]['Velocities']['Value']    *= vel_unyts
            rho_ion[ion]['MassDensities']['Value'] *= density_unit 
            rho_ion[ion]['Temperatures']['Value']  *= temp_unyts
            rho_ion[ion]['HydrogenDensities']       = {
                                                'Value': hydrogen_number_density['Value'].copy(),
                                                'Info': hydrogen_number_density['Info'].copy(),}

    
        # prepare output
        unit                   = particles["Positions"]['Info'].copy()
        unit["VarDescription"] = 'pixel size'
        pixelsize              = {'Value': pix*unyt.Mpc, 'Info': unit}
        pixelsize_dv           = self.SetUnit(vardescription='Hubble velocity accross pixel', 
                                              aFact=0.0,
                                              hFact=0.0)
        pixelsize_kms          = {'Value': pixkms*unyt.km/unyt.s, 'Info': pixelsize_dv}
    
        boxkms_info            = sightinfo["Boxkms"]['Info']
        sightkms               = {'Value':sightkms*unyt.km/unyt.s,'Info':boxkms_info}

        self.specparams['sightline']['sightkms'] = sightkms
        
        result = {'pixel': pixelsize, 'pixel_kms': pixelsize_kms,
                  'npix': npix,
                  'Header': header, 
                  'Element-weighted': rho_element,
                  'Ion-weighted': rho_ion,
                  'Mass-weighted': rho_tot}
                  

        if SimIons:
            for SimIon in SimIons:
                mask = rho_ion_sim[SimIon]['Densities']['Value'] > 0
                rho_ion_sim[SimIon]['Velocities']['Value'][mask]     /= rho_ion_sim[SimIon]['Densities']['Value'][mask]
                rho_ion_sim[SimIon]['Temperatures']['Value'][mask]   /= rho_ion_sim[SimIon]['Densities']['Value'][mask]
                rho_ion_sim[SimIon]['Metallicities']['Value'][mask]  /= rho_ion_sim[SimIon]['Densities']['Value'][mask]
                rho_ion_sim[SimIon]['MassDensities']['Value'][mask]  /= rho_ion_sim[SimIon]['Densities']['Value'][mask]

                rho_ion_sim[SimIon]['Densities']['Value']        *= dens_unyts
                rho_ion_sim[SimIon]['MassDensities']['Value']    *= density_unit                
                rho_ion_sim[SimIon]['Velocities']['Value']       *= vel_unyts
                rho_ion_sim[SimIon]['Temperatures']['Value']     *= temp_unyts
                rho_ion_sim[SimIon]['HydrogenDensities']          = {
                                                                    'Value': hydrogen_number_density['Value'].copy(),
                                                                    'Info': hydrogen_number_density['Info'].copy(),
                                                                }
                                                            



            result['SimIon-weighted'] = rho_ion_sim

        
        return result
    
    def CGSunit(self, header, variable):
        ''' 
        Use the information in the variable to compute the factor needed to convert
        simulation values to proper, h-free cgs units.
        This is of the form
        proper value = simulation value * CGSunit, where
        CGSunit = CGSConversionFactor * h**hexpo * a**aexpo
        '''
        #dependence on expansion factor
        ascale     = (1./(1+header["Cosmo"]["Redshift"]))**variable["Info"]["aexp-scale-exponent"]

        # dependence on hubble parameter
        hscale     = (header["Cosmo"]["HubbleParam"])**variable["Info"]["h-scale-exponent"]
        
        #
        return variable["Info"]["CGSConversionFactor"] * ascale * hscale
        
    
    def ToCGS(self, header, variable):
        ''' 
        return simulations values for this variable in proper cgs units (no h)
        '''
        return variable["Value"] * self.CGSunit(header, variable)

    def SetUnit(self, vardescription = 'text describing variable', aFact=1.0, hFact=1.0):
        return {'VarDescription': vardescription, 'aexp-scale-exponent' :aFact, 'h-scale-exponent': hFact}