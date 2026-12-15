import h5py
import numpy as np
import random
from scipy.interpolate import interp1d
from scipy.signal import convolve
from .Phys import ReadPhys
from .SpecWizard_SaveOpticaldepth import OD_GROUP, OD_GROUP_LEGACY
import unyt 

constants = ReadPhys()

specfile = 'spectra_part_los_z3.027.hdf5'
specdir  = 'path/for/specwizard/output.hdf5'

class Analyse_Opticaldepth:
    ''' Methods to analyse optical depth as a function of velocity '''
    def __init__(self,
                 specdir="./" ,
                 specfile=" ",
                 element='Hydrogen',
                 ion='H I',
                 wizard=None):
        
        self.dirname = specdir
        self.fname = specfile
        self.element = element
        self.ion = ion
        if wizard != None:
            self.nsight = wizard['sightline']['nsight']
            self.z = wizard['Header']['Cosmo']['Redshift']

            # determine number of pixels for each sight line
            #self.variable = 'LOS_0/' + self.element + '/' + self.ion + '/' + 'optical depth-weighted'
            #self.npix = hfile[self.variable].attrs.get("npix")
            self.header = wizard['Header']
            # determine pixel size
            self.pix_kms = wizard['pixkms']

            # determine length of spectrum
            self.box_kms = wizard['sightline']['Boxkms']['Value']
            self.npix    = int(self.box_kms/self.pix_kms) + 1 
            #self.box_kms = self.box_kms['Value']
            
                    # create velocity array
            self.vHubble = np.arange(self.npix) * self.pix_kms
            
            
        
        else:
            self.header = self.ReadHeader()
            fname = self.dirname + '/' + self.fname
            hfile = h5py.File(fname, 'r')

            # determine number of sightlines
            self.nsight = hfile['Header'].attrs.get('number_of_sightlines')

            # determine redshift
            self.z = hfile['Header'].attrs.get('Redshift')

            # sightline groups present in the file (LOS_<n>, sorted by n)
            self.los_names = self.find_los_groups(hfile)
            los0 = self.los_names[0]

            # determine number of pixels for each sight line
            self.variable = self.find_od_group(hfile, los0)

            self.npix = hfile[self.variable].attrs.get("npix")

            # determine pixel size
            try:
                self.pix_kms = unyt.unyt_array.from_hdf5(fname,dataset_name='pixel_kms',group_name=self.variable)
            except:
                self.pix_kms = hfile[self.variable + '/pixel_kms'][...]

            # determine length of spectrum
            try:
                self.box_kms = unyt.unyt_array.from_hdf5(fname,dataset_name='Box_kms', group_name=los0)
            except:
                self.box_kms = self.ReadVariable(los0 + '/Box_kms')
                self.box_kms = self.box_kms['Value']

            # create velocity array
            self.vHubble = np.arange(self.npix) * self.pix_kms
            hfile.close()

    @staticmethod
    def find_los_groups(hfile):
        '''Return the names of the sightline groups ('LOS_<n>') in an open hdf5 file, sorted by n.'''
        names = [key for key in hfile.keys() if key.startswith('LOS_')]
        def los_number(name):
            try:
                return int(name[len('LOS_'):])
            except ValueError:
                return np.inf
        return sorted(names, key=los_number)

    def find_od_group(self, hfile, los):
        '''Return the path of the optical depth-weighted group of this ion for sightline los.
           Accepts both OD_GROUP ('Ion optical depth-weighted', preferred) and
           OD_GROUP_LEGACY ('optical depth-weighted').'''
        base = los + '/' + self.element + '/' + self.ion + '/'
        for groupname in (OD_GROUP, OD_GROUP_LEGACY):
            if base + groupname in hfile:
                return base + groupname
        raise KeyError("No optical depth-weighted group found under " + base)

    def ReadHeader(self):
        groupname = "Header"
        hfile = h5py.File(self.dirname + self.fname, "r")
        group = hfile[groupname]
        grp_dict = {}
        for k in group.attrs.keys():
            grp_dict[k] = group.attrs[k]
        hfile.close()
        header = dict(grp_dict)

        # read extra variables
        box = self.ReadVariable(varname="Header/Box")
        header["Box"] = box

        return header

    def ReadGroup(self, groupname='Header'):
        # read all entries for this particular hdf5 group
        hfile = h5py.File(self.dirname + self.fname, "r")
        group = hfile[groupname]
        grp_dict = {}
        for k in group.attrs.keys():
            grp_dict[k] = group.attrs[k]
        hfile.close()
        return dict(grp_dict)

    def ReadVariable(self, varname='Header/Box'):
        info = self.ReadGroup(groupname=varname)
        try:
            data_name = varname.split("/")[-1]
            group_name = varname[:-len(data_name)]
            values     = unyt.unyt_array.from_hdf5(self.dirname + self.fname,dataset_name=data_name,group_name=group_name)
            del info['unit_registry']
            del info['units']
        except:
            hfile = h5py.File(self.dirname + self.fname, "r")
            values = np.array(hfile[varname][...])
            hfile.close()
        return {'Value': values, 'Info': info}

    def read_optical_depths(self):
        """
        Read optical depths from an HDF5 file.

        Returns:
            dict: A dictionary containing information about the optical depths.

        """
        # Construct the full file path
        fname = self.dirname + '/' + self.fname

        # Open the HDF5 file
        hfile = h5py.File(fname, 'r')

        # Create an array to store results
        result = []
        los_names = self.find_los_groups(hfile)
        var_path = self.find_od_group(hfile, los_names[0]) + '/'
        self.line_f0 = self.ReadVariable(var_path+'f-value')
        self.line_l0 = self.ReadVariable(var_path+'lambda0')

        # self.line_f0 = hfile[var_path+'f-value'][...]
        # self.line_l0 = hfile[var_path+'lambda0'][...]
        # Iterate over the sightlines present in the file and read optical depths
        for los in los_names:
            try:
                 
                varname = self.find_od_group(hfile, los) + '/Optical depths'
                OD = self.ReadVariable(varname)
                values = OD['Value']
#                values = np.array(hfile[varname][...])
                result.append(values)
            except KeyError:
                print(f"Warning! Problem reading sightline {los}")

        # Close the HDF5 file
        hfile.close()

        # Create a dictionary with information about the optical depths
        result_dict = {
            'Info': "List of Optical depths (tau)",
            'Value': result,
        }

        return result_dict


    def mean_transmission(self, ODs, scale_factor=1.0):
        '''
        Calculate the mean transmission from optical depths.

        Args:
            ODs (numpy.ndarray or list): Optical depths. If a list, it should contain 1D arrays.
            scale_factor (float, optional): Scaling factor for optical depths. Defaults to 1.0.

        Returns:
            float: Mean transmission value.

        '''
        # Convert ODs to a numpy array
        ODs = np.array(ODs)

        # Check the dimensionality of ODs
        if ODs.ndim == 1:
            # If ODs is a 1D array, calculate the mean transmission
            return np.mean(np.exp(-scale_factor * ODs))
        else:
            # If ODs is a list of arrays, concatenate them and calculate the mean transmission
            AllODs = np.concatenate([ODs[i][:] for i in range(len(ODs))])
            return np.mean(np.exp(-scale_factor * AllODs))


    def scale_tau(self, ODs, meanflux=0.9, accuracy=1e-3, maxsteps=1500):
        '''
        Determine the scale factor for the optical depth so that mean transmission is equal to meanflux
        within the specified accuracy.

        Args:
            ODs (numpy.ndarray or list): Optical depths. If a list, it should contain 1D arrays.
            meanflux (float, optional): Target mean flux. Defaults to 0.9.
            accuracy (float, optional): Desired accuracy for mean transmission. Defaults to 1e-3.
            maxsteps (int, optional): Maximum number of steps for convergence. Defaults to 1500.

        Returns:
            float: Scale factor for the optical depth.

        '''
        # Initialize scale factor and calculate initial mean transmission
        scale_factor = 1.0
        meansim = self.mean_transmission(ODs, scale_factor=scale_factor)

        # Iteratively adjust the scale factor until desired accuracy is reached or maximum steps are reached
        nsteps = 0
        while (np.abs(meansim - meanflux) > accuracy) and (nsteps < maxsteps):
            nsteps += 1
            scale_factor *= np.sqrt(meansim / meanflux)
            meansim = self.mean_transmission(ODs, scale_factor=scale_factor)

        # Print a warning message if maximum steps are reached without reaching the desired accuracy
        if nsteps == maxsteps:
            print("Warning! Accuracy was not reached!")

        return scale_factor


    def BootStrapped_Flux(self,ODs,nsteps=5000):
        '''SimpleBootstrap procedure to get mean flux and standard deviation
           Input: 
           -Ods: List of optical depths
           -nsteps: number of iterations
           Output: Dictionary with:
           -Mean: Mean bootstraped flux 
           -STD : Standard Deviation
        '''
        bootstraped_flux = {}
        all_flux  = np.exp(-np.array(ODs))
        bootstraped_mean_flux = np.array([np.mean(flx) for flx in all_flux])
        hist_means = [np.mean([ random.choice(bootstraped_mean_flux) for i in range(len(bootstraped_mean_flux))]) for i in range(nsteps)]

        bootstraped_flux['Info']  = "Bootstrapped mean and standard deviation" 
        bootstraped_flux['Mean']  = np.mean(hist_means)#{}
        bootstraped_flux['STD']   = np.std(hist_means)#{}
        
        return bootstraped_flux
    def Onorbe_EffectiveTau(self, z):
        # fit from https://ui.adsabs.harvard.edu/abs/2017ApJ...837..106O/abstract
        A = 0.00126
        B = 3.294
        return A * np.exp(B * np.sqrt(z))
    
    def kim2020_powerlawtaufit(self,z,ver=2):
        ''' Power Laws presented in Kim2020, in the paper they present two power law fits. A simple one (ver=1) and a picewise (ver=2) 
            Input: z: Redshift, ver: (default:2) The type of the powerlaw from the paper.
            Output: tau
        '''
        if ver==1:
            A0    = -0.0060
            alpha = 2.87
        
        if ver==2:
            if z < 1.5:
                A0    = -0.0145
                alpha = 1.86
            if z >1.5:
                A0    = -0.0040
                alpha = 3.18
            
            
        return -1*A0*(1+z)**alpha
            
    def kim2007_TauFit(self,z):
        '''
        Computes the effective optical depth (tau) using the power-law fit from Kim et al. 2007.

        Args:
            z (float): Redshift value (should be between 1.7 and 4).

        Returns:
            float: Computed optical depth.
        '''
        if (z>1.7) and (z<4):
            A0    = 0.0023
            alpha = 3.65 
            return A0*(1+z)**alpha
        

    def specwizard_tau_fit(self, z):
        '''
        Fits the effective optical depth (tau) for a given redshift using a cubic polynomial function.

        Args:
            z (float): Redshift value.

        Returns:
            float: Computed effective optical depth.
        '''
        # Coefficients for the fit function
        a0 = 0.04300355
        a0 = 0.05100355

        b0 = -0.03759746
        c0 = 0.01261603

        a0 = 0.04669865
        b0 = -0.03550454
        c0 = 0.01225017

       
       # a0 = 0.051#00355
       # b0 = -0.04#759746
       # c0 = 0.012#61603


        # Compute the effective optical depth (tau) using the fit function
        tau = a0 * (1 + z) + b0 * (1 + z)**2 + c0 * (1 + z)**3

        return tau

    def flux_ps(self, flux, meanf, N=None, V=None):
        '''
        Computes the dimensionless flux power spectrum.

        Args:
            flux (numpy.ndarray): 1D array representing flux data.
            meanf (float): Mean flux value.
            N (int, optional): Number of pixels. Defaults to self.npix if None.
            V (float, optional): Box size in km/s. Defaults to self.box_kms if None.

        Returns:
            tuple: A tuple containing:
                - numpy.ndarray: Frequency values.
                - numpy.ndarray: Dimensionless flux power spectrum.
        '''
        # Set default values if not provided
        if N is None:
            N = self.npix
        if V is None:
            V = self.box_kms

        # Calculate velocity bin size
        dv = V / N

        # Calculate frequency values
        freqs = np.fft.fftfreq(N)
        freqs *= (2 * np.pi / dv)

        # Sort frequencies and remove negative values
        indx = np.argsort(freqs)
        indx = indx[freqs[indx] >= 0]
        freqs = freqs[indx]

        # Calculate delta and perform Fourier transform
        delta = (flux - meanf) / meanf
        fourier = np.fft.fft(delta)[indx]
        fourier /= N

        # Calculate power spectrum
        pwr_spec = np.abs(fourier)**2
        pwr_spec *= V

        # Calculate dimensionless flux power spectra
        kPS = pwr_spec * freqs / np.pi

        return freqs, kPS

    
    def bin_PS(self,kphys,kPk):
        """
        Bin the power spectrum data into logarithmic and custom bins for analysis.

        Args:
            kphys (numpy.ndarray): Physical wavenumber array.
            kPk (list of numpy.ndarray): List containing power spectra for each wavenumber.

        Returns:
            Tuple (numpy.ndarray, numpy.ndarray): Tuple of binned central wavenumber values and the corresponding binned power spectrum values.
        """


        kbins     = np.arange(np.log10(0.0005), np.log10(0.07), 0.2)
        ksmall    = [0.001, 0.005, 0.007, 0.009] 
        klarge    = 10**np.arange(-2, -1, 0.1)
        kbins     = np.concatenate([ksmall, klarge])
        kcent     = 0.5*(kbins[1:]+kbins[0:-1])
        kPkbinned = np.zeros_like(kcent)
        for i in np.arange(len(kcent)):
            k1       = kbins[i]
            k2       = kbins[i+1]

            combined_kPk = []

            kphys    = kphys 
            kPk      = kPk
            mask     = ((kphys>=k1) & (kphys<k2))
            allkPk   = np.concatenate([kPk[i][mask] for i in range(len(kPk))])
            combined_kPk.append(allkPk)
            allkPk = np.concatenate([combined_kPk[i][:] for i in range(len(combined_kPk))])

            if allkPk.size > 0:
                kPkbinned[i] = np.mean(allkPk)
            else:
                kPkbinned[i] = 0 
        return kcent,kPkbinned    


    def even(self,n):
        
        # return true if input n is even, else returns false
        return int(n) % 2 == 0

    def Convolve(self,flux, FWHM, vx=None):
        """
        Convolve the input flux with a Gaussian line-spread function simulating instrumental broadening.

        The Gaussian is normalised to unit sum on the pixel grid, so that the total flux is conserved
        (away from the edges of the spectrum, which are zero-padded).

        Args:
            flux (numpy.ndarray): Array of flux values.
            FWHM (float): Full-width at half maximum for the Gaussian broadening, in the units of the
                velocity grid (km/s).
            vx (numpy.ndarray, optional): Velocity grid of flux. Defaults to self.vHubble.

        Returns:
            dict: Dictionary containing the convolved flux, wavelength, and FWHM.
        """
        
#        wave = spectrum["wave"]
        if vx is None:
            vx = self.vHubble
        wave = np.asarray(vx, dtype=float)
        dx   = wave[1:] - wave[0:-1]
#        dx   = np.concatenate([dx, [spectrum['L']-wave[-1]]])
        dx   = np.concatenate([dx, [dx[-1]]])

        wave = wave + 0.5 * dx
#        flux = spectrum["flux"]

        # create Gaussian
        sigmaG    = float(FWHM) / (2*np.sqrt(2*np.log(2)))  # Gaussian's standard deviation
        n         = len(wave)
        if self.even(n):
            nc = int(n/2-1)
        else:
            nc = int((n+1)/2)-1
        waveG     = wave - wave[nc]
        Gauss     = np.exp(-(waveG)**2 / (2*sigmaG**2)) / (np.sqrt(2.*np.pi*sigmaG**2))
        #
        convolved = convolve(flux, Gauss, mode='same') / np.sum(Gauss)
        # convolved = flux
        #
        newspectrum = {}
        newspectrum["wave"] = wave
        newspectrum["flux"] = convolved
        newspectrum["FWHM"] = FWHM
        return newspectrum


    def Rebin(self,spectrum, wave):
        """
        Rebin the flux data to match new wavelength or Hubble velocity bins.

        Args:
            spectrum (numpy.ndarray): Input flux data.
            wave (numpy.ndarray): Array defining the new wavelength bins.

        Returns:
            numpy.ndarray: Array of rebinned flux values.
        """
        # determine pixel size
        L    = self.box_kms #spectrum["L"]
        npix = len(spectrum) #spectrum["npix"]
        pix  = L/npix
        x0   = np.arange(npix) * pix
        vHubble = self.vHubble
        dx = vHubble[1:] -vHubble[0:-1]
        dx = np.concatenate([dx, [L - x0[-1]]])
        #
        xR = np.copy(vHubble) + dx  # right side of pixel

        # cumulative sum of the function y0(x0)
        f = np.cumsum(spectrum * dx)

        # new pixels
        dxnew = wave[1:] - wave[0:-1]  # size of pixels
        dxnew = np.concatenate([dxnew, [L - wave[-1]]])
        xnewR = np.copy(wave) + dxnew  # right side of pixels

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

    @staticmethod
    def _rng(seed=None):
        '''Random number generator; seed=None or a negative seed (old convention: -1) gives a random initialisation.'''
        if seed is not None and seed < 0:
            seed = None
        return np.random.default_rng(seed)

    def Noise(self, flux, SNR=100, sigma_readout=0., seed=None):
        '''Add Gaussian noise to a (continuum normalised) flux array.

        The noise has standard deviation sigma = sqrt(flux/SNR**2 + sigma_readout**2):
        the first term is photon noise scaled such that the signal-to-noise is SNR
        at the continuum level (flux = 1), the second is a flux-independent read-out noise.

        Args:
            flux (numpy.ndarray): flux, e.g. exp(-tau), normalised to 1 at the continuum.
            SNR (float): signal-to-noise at the continuum level.
            sigma_readout (float): standard deviation of the read-out noise (in units of the continuum).
            seed (int, optional): random seed; None (or negative) initialises the generator randomly.

        Returns:
            numpy.ndarray: flux + noise.
        '''
        rng   = self._rng(seed)
        flux  = np.asarray(flux, dtype=float)

        # compute standard deviation
        sigma = np.sqrt(np.clip(flux, 0, None) / SNR**2 + sigma_readout**2)

        # generate noise
        noise = rng.normal(loc=0., scale=1., size=flux.shape) * sigma
        return flux + noise
        
    def add_instrument_gaussian(self,flux,FWHM_kms = 2.6,vx =None):
        """
        Convolve a flux array with a Gaussian line-spread function to simulate the instrumental resolution.

        Note: the convolution must be applied to the flux, i.e. pass exp(-tau), not the optical depth tau.

        Args:
            flux (numpy.ndarray): Flux (exp(-tau)) on the velocity grid vx.
            FWHM_kms (float): Full-width at half maximum in km/s. Defaults to 2.6 km/s.
            vx (numpy.ndarray): Velocity array [km/s] of flux (uniform pixels). Required; if not given
                self.vHubble is used when available.

        Returns:
            numpy.ndarray: Convolved flux, same length as flux.
        """
        if vx is None:
            if not hasattr(self, 'vHubble'):
                raise ValueError("add_instrument_gaussian: a velocity array vx is required")
            vx = self.vHubble
        vx    = np.asarray(vx, dtype=float)
        flux  = np.asarray(flux, dtype=float)
        if len(vx) != len(flux):
            raise ValueError("add_instrument_gaussian: vx and flux must have the same length")

        sigma    = float(FWHM_kms)/(2*np.sqrt(2*np.log(2)))
        dv       = np.abs(np.median(np.diff(vx)))
        # Gaussian kernel on the pixel grid out to +- 4 sigma, normalised to unit sum
        nhalf    = max(int(np.ceil(4 * sigma / dv)), 1)
        x        = np.arange(-nhalf, nhalf + 1) * dv
        gaussian = np.exp(-x**2 / (2 * sigma**2))
        gaussian /= np.sum(gaussian)
        # pad with the edge values so the continuum is not suppressed at the ends of the spectrum
        padded    = np.pad(flux, nhalf, mode='edge')
        flux_conv = convolve(padded, gaussian, mode='same')[nhalf:nhalf + len(flux)]

        return flux_conv

    def read_out_noise(self,rebinned_flux, variance=0.05,seed=-1, SNR=None, sigma=None):
        """
        Add Gaussian read-out noise to rebinned flux data.

        The standard deviation of the noise is sigma if given, else 1/SNR if SNR is given,
        else sqrt(variance).

        Args:
            rebinned_flux (numpy.ndarray): Array of rebinned flux values (continuum = 1).
            variance (float): Variance of the Gaussian noise to add. Default is 0.05.
            seed (int): Seed for random number generation; if -1 (or None), initializes randomly.
            SNR (float, optional): signal-to-noise at the continuum; sets sigma = 1/SNR.
            sigma (float, optional): standard deviation of the noise.

        Returns:
            numpy.ndarray: rebinned flux + read-out noise.
        """
        rng = self._rng(seed)
        if sigma is None:
            sigma = 1. / SNR if SNR is not None else np.sqrt(variance)
        rebinned_flux = np.asarray(rebinned_flux, dtype=float)
        
        noise = rng.normal(loc=0,scale = sigma, size = rebinned_flux.shape)
        
        return rebinned_flux + noise
    
    def sh_noise(self,rebinned_flux, mean=1,seed=-1, SNR=100):
        """
        Add Poisson (photon/shot) noise to the rebinned flux data.

        The flux is converted to photon counts, flux * SNR**2, so that the signal-to-noise is SNR
        at the continuum (flux = 1); the counts are Poisson sampled and converted back to flux.

        Args:
            rebinned_flux (numpy.ndarray): Array of rebinned flux values (continuum = 1).
            mean (float): Ignored; kept for backwards compatibility.
            seed (int): Seed for random noise generation; if -1 (or None), initializes randomly.
            SNR (float): signal-to-noise at the continuum level. Default is 100.

        Returns:
            numpy.ndarray: flux with Poisson noise.
        """
        rng    = self._rng(seed)
        counts = np.clip(np.asarray(rebinned_flux, dtype=float), 0, None) * SNR**2
      
        return rng.poisson(lam=counts) / SNR**2
        

    def gauss_decomposition(self,  ODs,  tresh=[14, 15, 16],scale_factor=1):
        """
        Perform Gaussian decomposition on optical depths.

        Args:
            ODs (list or dict): List or dictionary of optical depth values.
            tresh (list): Threshold list for selecting data. Default is [14, 15, 16].
            scale_factor (float): Scaling factor applied to optical depths. Default is 1.

        Returns:
            Tuple (dict, dict): Dictionaries of optical depth and flux results per threshold.
        """

        # Initialize threshold values for column density
        cds_tresh = 10**np.array(tresh)

        # Dictionaries to store optical depth and flux results for each threshold
        tau_f = {}
        flux_f = {}
        sigma = self.get_sigma()
        # Initialize entries in the dictionaries for each threshold
        for trsh in tresh:
            tau_f[trsh] = []
            flux_f[trsh] = []
        tau_f['total'] = []
        flux_f['total'] = []
        pixkms = self.pix_kms
        boxkms = self.box_kms

        # Loop over each spectrum in the input list ODs
        ODs = np.array(ODs['Value'])* scale_factor
        for i in range(len(ODs)):
            # Extract necessary information about the spectrum
            optical_depth = ODs[i]
            npix = len(optical_depth)
            velocity = np.arange(npix) * pixkms

            # Decompose the spectral line
            line_maxima, line_start, line_end, column, column2, equv_w, nHtot = self.line_decomp(
                velocity, optical_depth, boxkms, sigma)

            # Create an array to store column density values
            cdens = np.zeros_like(velocity)

            # Populate the cdens array with column density values from the decomposition
            for start, end, cd in zip(line_start, line_end, column2):
                cdens[start:end] = cd

            # Loop over each column density threshold
            for cds in cds_tresh:
                key_trsh = np.log10(cds)

                # Create a mask for pixels below the current column density threshold
                mask = cdens < cds

                # If any pixels satisfy the condition, calculate optical depth and flux
                if any(mask):
                    tau_f[key_trsh].append(-np.log(np.mean(np.exp(-optical_depth[mask]))))
                    flux_f[key_trsh].append(np.exp(-optical_depth[mask]))
                else:
                    # If no pixels satisfy the condition, set the optical depth to 0
                    tau_f[key_trsh].append(0)

            # Calculate and append total optical depth and flux for the entire spectrum
            tau_f['total'].append(-np.log(np.mean(np.exp(-optical_depth))))
            flux_f['total'].append(np.exp(-optical_depth))

        # Finalize the results
        for cds in cds_tresh:
            key_trsh = np.log10(cds)
            # Recalculate the total optical depth for each threshold
            tau_f[key_trsh] = -np.log(np.mean(np.exp(-np.array(tau_f[key_trsh]))))

        # Recalculate the total optical depth for all spectra
        tau_f['total'] = -np.log(np.mean(np.exp(-np.array(tau_f['total']))))

        # Return the dictionaries containing the final results
        return tau_f, flux_f

    def line_decomp(self, velocity, optical_depth, boxkms, sigma):
        """
        Decompose spectral lines by identifying minima and maxima in optical depth.

        Args:
            velocity (numpy.ndarray): Velocity data array.
            optical_depth (numpy.ndarray): Optical depth values.
            boxkms (float): Width of the spectral box in km/s.
            sigma (float): Parameter used for column density calculations.

        Returns:
            tuple: Contains data arrays for line maxima, start, end, and column densities.
        """
        # Calculate the number of pixels
        npix = len(velocity)
        
        # Calculate the velocity resolution per pixel
        pixkms = velocity[1] - velocity[0]
        
        # Calculate the total hydrogen column density
        nHtot = np.sum(optical_depth) * (pixkms * 1e5) / sigma

        # Extend arrays for analysis
        vel = np.concatenate((velocity - boxkms, velocity, velocity + boxkms))
        tau = np.concatenate((optical_depth, optical_depth, optical_depth))

        # Find minima and maxima in the optical depth
        minima = np.where(((tau <= np.roll(tau, -1)) & (tau < np.roll(tau, +1))) |
                        ((tau < np.roll(tau, -1)) & (tau <= np.roll(tau, +1))))[0]
        maxima = np.where((tau > np.roll(tau, -1)) & (tau > np.roll(tau, +1)))[0]

        # Handle cases with no maxima
        if len(maxima) == 0:
            return [[], [], [], [], [], [], 0]

        # Adjust indices if the first maximum occurs before the first minimum
        if maxima[0] < minima[0]:
            maxima = maxima[1:]
            minima = minima[:-1]

        # Define line start and end indices
        line_start = minima[0:-1]
        line_end = minima[1:]

        # Calculate derived quantities
        dderiv = (np.roll(tau, +1) + np.roll(tau, -1) - 2 * tau) / (pixkms * 1e5) ** 2
        vel_zero = vel[maxima]
        tau_zero = tau[maxima]
        bpar2 = -2 * tau_zero / dderiv[maxima]
        column = tau_zero * np.sqrt(np.pi * bpar2) / sigma

        # Calculate column density using a different method
        ctau = np.cumsum(tau) * (pixkms * 1e5)
        column2 = ctau[minima[1:]] - ctau[minima[:-1]]
        column2 /= sigma

        # Calculate equivalent width
        w = 1 - np.exp(-tau)
        cw = np.cumsum(w) * (pixkms)
        equv_w = cw[minima[1:]] - cw[minima[:-1]]

        # Mask velocities within a specified range
        vel_mask = np.where((vel_zero >= 0) & (vel_zero < boxkms))[0]

        # Extract relevant quantities based on the velocity mask
        line_maxima = maxima[vel_mask] - npix
        line_start = line_start[vel_mask] - npix
        line_end = line_end[vel_mask] - npix
        column = column[vel_mask]
        column2 = column2[vel_mask]
        equv_w = equv_w[vel_mask]

        # Return the results
        return line_maxima, line_start, line_end, column, column2, equv_w, nHtot

    def get_sigma(self):
        """
        Calculate and return the sigma parameter used in Gaussian decomposition.

        Returns:
            float: Sigma parameter for the line decomposition.
        """
        line_f     = self.line_f0['Value']
        line_l0    = self.line_l0['Value']
        sigmaT     = constants['sigmaT']

        sigma_line   = np.sqrt(3*np.pi*sigmaT/8) * line_f * line_l0 * 1e-8 * constants['c']
        return sigma_line.value