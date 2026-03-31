%% Description
% OCT-based two-layer tissue model (epidermis + dermis) derived from
% Example1_StandardTissue.m. Geometry is tailored to the OCT scan size and
% measured epidermal thickness (mean ~180.4 µm). Optical properties are
% kept simple and distinct between layers. Excitation is broadband.

%% MCmatlab abbreviations
% G: Geometry, MC: Monte Carlo, FMC: Fluorescence Monte Carlo, HS: Heat
% simulation, M: Media array, FR: Fluence rate, FD: Fractional damage.
%
% There are also some optional abbreviations you can use when referencing
% object/variable names: LS = lightSource, LC = lightCollector, FPID =
% focalPlaneIntensityDistribution, AID = angularIntensityDistribution, NI =
% normalizedIrradiance, NFR = normalizedFluenceRate.
%
% For example, "model.MC.LS.FPID.radialDistr" is the same as
% "model.MC.lightSource.focalPlaneIntensityDistribution.radialDistr"

%% Geometry definition
MCmatlab.closeMCmatlabFigures();
model = MCmatlab.model;

% Thickness options (from OCT table, in micrometers)
% If USE_AVG_THICKNESS = true, uses mean of all body sites.
% Otherwise set BODY_SITE to one of: Ankle, Fingertip, External_wrist, Internal_wrist, Earlobe, Temple
USE_AVG_THICKNESS = false;
BODY_SITE = 'Ankle';
thickness_um_map = struct();
thickness_um_map.Ankle = 153.648;
thickness_um_map.Fingertip = 229.636;
thickness_um_map.External_wrist = 168.872;
thickness_um_map.Internal_wrist = 146.828;
thickness_um_map.Earlobe = 154.264;
thickness_um_map.Temple = 117.172;
all_um = [thickness_um_map.Ankle, thickness_um_map.Fingertip, thickness_um_map.External_wrist, ...
          thickness_um_map.Internal_wrist, thickness_um_map.Earlobe, thickness_um_map.Temple];
if USE_AVG_THICKNESS
  thickness_um = mean(all_um);
else
  thickness_um = thickness_um_map.(BODY_SITE);
end
thickness_cm = thickness_um * 1e-4;

% NOTE: Full OCT lateral resolution is typically too large for MCmatlab
% runs. Keep physical size but downsample nx/ny for feasibility.
model.G.nx                = 151; % Number of bins in the x direction
model.G.ny                = 151; % Number of bins in the y direction
model.G.nz                = 460; % Number of bins in the z direction
model.G.Lx                = .5962; % [cm] x size of simulation cuboid
model.G.Ly                = .5962; % [cm] y size of simulation cuboid
model.G.Lz                = .2024; % [cm] z size of simulation cuboid

model.G.mediaPropertiesFunc = @mediaPropertiesFunc; % Media properties defined as a function at the end of this file
model.G.geomFunc          = @geometryDefinition; % Function to use for defining the distribution of media in the cuboid. Defined at the end of this m file.
model.G.geomFuncParams    = {thickness_cm};

model = plot(model,'G');

%% Monte Carlo simulation
model.MC.simulationTimeRequested  = .1; % [min] Time duration of the simulation
model.MC.matchedInterfaces        = true; % Assumes all refractive indices are the same
model.MC.boundaryType             = 1; % 0: No escaping boundaries, 1: All cuboid boundaries are escaping, 2: Top cuboid boundary only is escaping, 3: Top and bottom boundaries are escaping, while the side boundaries are cyclic

% Broadband excitation: array of wavelengths (power equally split unless a
% spectrum function is provided). Adjust range/resolution as needed.
model.MC.wavelength               = linspace(850,1050,81); % [nm]
model.MC.spectrumFunc             = @Sfunc; % LED spectral power (relative)

model.MC.lightSource.sourceType   = 5; % 0: Pencil beam, 1: Isotropically emitting line or point source, 2: Infinite plane wave, 3: Laguerre-Gaussian LG01 beam, 4: Radial-factorizable beam (e.g., a Gaussian beam), 5: X/Y factorizable beam (e.g., a rectangular LED emitter)

% LED-like emitter: small rectangular source + Lambertian angular distribution
model.MC.lightSource.focalPlaneIntensityDistribution.XDistr = 0; % 0: Top-hat
model.MC.lightSource.focalPlaneIntensityDistribution.XWidth = 0.0365; % [cm] 0.73 mm / 2
model.MC.lightSource.focalPlaneIntensityDistribution.YDistr = 0; % 0: Top-hat
model.MC.lightSource.focalPlaneIntensityDistribution.YWidth = 0.0365; % [cm] 0.73 mm / 2

% Approximate LED angular distribution with a Gaussian using given half-angles
% (half-angle = angle at 50% intensity). Convert to 1/e^2 half-angle.
halfAngleX = deg2rad(50); % [rad] horizontal half-angle
halfAngleY = deg2rad(70); % [rad] vertical half-angle
fwhmX = 2*halfAngleX;
fwhmY = 2*halfAngleY;
sigmaX = fwhmX/2.355;
sigmaY = fwhmY/2.355;
model.MC.lightSource.angularIntensityDistribution.XDistr = 1; % 1: Gaussian
model.MC.lightSource.angularIntensityDistribution.YDistr = 1; % 1: Gaussian
model.MC.lightSource.angularIntensityDistribution.XWidth = sqrt(2)*sigmaX; % [rad] 1/e^2 half-angle
model.MC.lightSource.angularIntensityDistribution.YWidth = sqrt(2)*sigmaY; % [rad] 1/e^2 half-angle
model.MC.lightSource.psi          = 0; % [rad] axial rotation

% Place the LED just above the tissue surface, centered laterally:
model.MC.lightSource.xFocus       = 0; % [cm] x position of focus
model.MC.lightSource.yFocus       = 0; % [cm] y position of focus
model.MC.lightSource.zFocus       = 0.0020; % [cm] at air/skin interface

model.MC.lightSource.theta        = 0; % [rad] Polar angle of beam center axis
model.MC.lightSource.phi          = 0; % [rad] Azimuthal angle of beam center axis

% Spectrum plot options
PLOT_LOG_Y = false;

%% Plot LED spectrum (relative)
wl = model.MC.wavelength;
spec = arrayfun(model.MC.spectrumFunc, wl);
figure('Name','LED Spectrum');
plot(wl, spec ./ max(spec), 'LineWidth', 2);
xlabel('Wavelength [nm]');
ylabel('Relative power');
title('Source Spectrum (normalized)');
if PLOT_LOG_Y; set(gca,'YScale','log'); end
grid on;


% These lines will run the Monte Carlo simulation with the provided
% parameters and subsequently plot the results:
model = runMonteCarlo(model);
model = plot(model,'MC');

%% Spectrum function
% LED spectrum centered at 950 nm (peak) with FWHM ~37 nm (relative power)
function spectralpower = Sfunc(wavelength)
  fwhm = 37; % [nm]
  sigma = fwhm/2.355;
  spectralpower = exp(-0.5*((wavelength-950)./sigma).^2);
end

%% Geometry function(s) (see readme for details)
% A geometry function takes as input X,Y,Z matrices as returned by the
% "ndgrid" MATLAB function as well as any parameters the user may have
% provided in the definition of Ginput. It returns the media matrix M,
% containing numerical values indicating the media type (as defined in
% mediaPropertiesFunc) at each voxel location.
function M = geometryDefinition(X,Y,Z,parameters)
  % Epidermal thickness passed as parameter (cm)
  zAir = 0.0020;        % 20 µm air layer
  zEpidermis = zAir + parameters{1};
  M = ones(size(X));    % Air
  M(Z > zAir) = 2;      % Epidermis
  M(Z > zEpidermis) = 3; % Dermis
end

%% Media Properties function (see readme for details)
% The media properties function defines all the optical and thermal
% properties of the media involved by filling out and returning a
% "mediaProperties" array of "mediumProperties" objects with various
% properties. The j indices are the numbers that are referred to in the
% geometry function (in this case, 1 for "air" and 2 for "epidermis", 3 for
% "dermis")
% See the readme file or the examples for a list of properties you may
% specify. Most properties may be specified as a numeric constant or as
% function handles.
% 
% The function must take one input; the cell array containing any special
% parameters you might specify above in the model file, for example
% parameters that you might loop over in a for loop. In most simulations
% this "parameters" cell array is empty. Dependence on wavelength is shown
% in examples 4 and 23. Dependence on excitation fluence rate FR,
% temperature T or fractional heat damage FD can be specified as in
% examples 12-15.
function mediaProperties = mediaPropertiesFunc(parameters)
  % Always leave the following line in place to initialize the
  % mediaProperties array:
  mediaProperties = MCmatlab.mediumProperties;

  % Put in your own media property definitions below:
  j=1;
  mediaProperties(j).name  = 'air';
  mediaProperties(j).mua   = 1e-8; % Absorption coefficient [cm^-1]
  mediaProperties(j).mus   = 1e-8; % Scattering coefficient [cm^-1]
  mediaProperties(j).g     = 1; % Henyey-Greenstein scattering anisotropy

  j=2;
  mediaProperties(j).name  = 'epidermis';
  mediaProperties(j).mua   = 1; % Absorption coefficient [cm^-1]
  mediaProperties(j).mus   = 100; % Scattering coefficient [cm^-1]
  mediaProperties(j).g     = 0.9; % Henyey-Greenstein scattering anisotropy

  j=3;
  mediaProperties(j).name  = 'dermis';
  mediaProperties(j).mua   = 0.6; % Absorption coefficient [cm^-1]
  mediaProperties(j).mus   = 80; % Scattering coefficient [cm^-1]
  mediaProperties(j).g     = 0.8; % Henyey-Greenstein scattering anisotropy
end
