%% Description
% OCT-based two-layer tissue model with a 4-die ams-OSRAM SFH 7014H source.
% Runs four MC simulations (B/G/R/IR dies), placed at their package offsets,
% then combines results using combineModels.

%% MCmatlab abbreviations
% G: Geometry, MC: Monte Carlo, FMC: Fluorescence Monte Carlo, HS: Heat
% simulation, M: Media array, FR: Fluence rate, FD: Fractional damage.

%% Paths
thisDir  = fileparts(mfilename('fullpath'));
repoRoot = fullfile(thisDir, '..', '..');
addpath(repoRoot);
setup_paths();

%% Geometry definition
MCmatlab.closeMCmatlabFigures();
baseModel = MCmatlab.model;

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
baseModel.G.nx                = 151; % Number of bins in the x direction
baseModel.G.ny                = 151; % Number of bins in the y direction
baseModel.G.nz                = 460; % Number of bins in the z direction
baseModel.G.Lx                = .5962; % [cm] x size of simulation cuboid
baseModel.G.Ly                = .5962; % [cm] y size of simulation cuboid
baseModel.G.Lz                = .2024; % [cm] z size of simulation cuboid

baseModel.G.mediaPropertiesFunc = @mediaPropertiesFunc; % Media properties defined as a function at the end of this file
baseModel.G.geomFunc          = @geometryDefinition; % Function to use for defining the distribution of media in the cuboid. Defined at the end of this m file.
baseModel.G.geomFuncParams    = {thickness_cm};

baseModel = plot(baseModel,'G');

%% Monte Carlo setup (common)
baseModel.MC.simulationTimeRequested  = .1; % [min] Time duration of the simulation
baseModel.MC.matchedInterfaces        = true; % Assumes all refractive indices are the same
baseModel.MC.boundaryType             = 1; % 0: No escaping boundaries, 1: All cuboid boundaries are escaping, 2: Top cuboid boundary only is escaping, 3: Top and bottom boundaries are escaping, while the side boundaries are cyclic

% Shared wavelength grid to allow combining models
baseModel.MC.wavelength               = linspace(400,1000,81); % [nm]

% LED-like emitter (rectangular area + angular distribution)
baseModel.MC.lightSource.sourceType   = 5; % X/Y factorizable beam (LED-like)
baseModel.MC.lightSource.theta        = 0; % [rad] Polar angle of beam center axis
baseModel.MC.lightSource.phi          = 0; % [rad] Azimuthal angle of beam center axis
baseModel.MC.lightSource.psi          = 0; % [rad] Axial rotation

% Place source just above tissue surface (zAir = 0.002 cm)
zSource = 0.0020; % [cm] at air/skin interface

%% SFH 7014H package + die layout
pkgX_mm = 1.85;
pkgY_mm = 1.65;

% Default die centers in normalized UV coordinates
uvCenters = struct();
uvCenters.G  = [-0.25,  0.25];
uvCenters.IR = [ 0.25,  0.25];
uvCenters.B  = [-0.25, -0.25];
uvCenters.R  = [ 0.25, -0.25];

% Die active area (mm)
dieSize_mm = struct();
dieSize_mm.B  = [0.3, 0.3];
dieSize_mm.G  = [0.5, 0.5];
dieSize_mm.R  = [0.3, 0.3];
dieSize_mm.IR = [0.3, 0.3];

% Channel spectral/optical parameters (typical values)
channels = repmat(struct('name','','center_nm',0,'fwhm_nm',0,'halfAngle_deg',0,'Phi_mW',0),1,4);
channels(1) = struct('name','B','center_nm',460,'fwhm_nm',21,'halfAngle_deg',60,'Phi_mW',14.75);
channels(2) = struct('name','G','center_nm',530,'fwhm_nm',32,'halfAngle_deg',60,'Phi_mW',9.5);
channels(3) = struct('name','R','center_nm',655,'fwhm_nm',17,'halfAngle_deg',60,'Phi_mW',10.5);
channels(4) = struct('name','IR','center_nm',940,'fwhm_nm',42,'halfAngle_deg',60,'Phi_mW',8.75);

models = MCmatlab.model.empty;

% Plot all channel spectra in one figure (weighted by channel power)
PLOT_LOG_Y = true;
wl = baseModel.MC.wavelength;
figure('Name','SFH7014H Spectra (weighted)');
hold on;

for i = 1:numel(channels)
  ch = channels(i);
  m = baseModel; %#ok<NASGU>

  % Plot channel spectrum (relative)
  spec = gaussianSpectrum(wl, ch.center_nm, ch.fwhm_nm);
  spec = spec ./ max(spec) * ch.Phi_mW;
  plot(wl, spec, 'LineWidth', 2, 'DisplayName', ch.name);

  % Set channel spectrum and relative power
  m.MC.spectrumFunc = @(w) gaussianSpectrum(w, ch.center_nm, ch.fwhm_nm);
  m.MC.P = ch.Phi_mW/1000; % [W], used as weight when combining

  % Set source position from package UV -> mm -> cm
  uv = uvCenters.(ch.name);
  x_mm = uv(1) * pkgX_mm;
  y_mm = uv(2) * pkgY_mm;
  m.MC.lightSource.xFocus = x_mm / 10; % [cm]
  m.MC.lightSource.yFocus = y_mm / 10; % [cm]
  m.MC.lightSource.zFocus = zSource;   % [cm]

  % Set emitter size per die (top-hat)
  sz = dieSize_mm.(ch.name);
  m.MC.lightSource.focalPlaneIntensityDistribution.XDistr = 0; % 0: Top-hat
  m.MC.lightSource.focalPlaneIntensityDistribution.XWidth = (sz(1)/2)/10; % [cm]
  m.MC.lightSource.focalPlaneIntensityDistribution.YDistr = 0; % 0: Top-hat
  m.MC.lightSource.focalPlaneIntensityDistribution.YWidth = (sz(2)/2)/10; % [cm]

  % Approximate angular distribution with a Gaussian from half-angle
  halfAngle = deg2rad(ch.halfAngle_deg);
  fwhm = 2*halfAngle;
  sigma = fwhm/2.355;
  m.MC.lightSource.angularIntensityDistribution.XDistr = 1; % 1: Gaussian
  m.MC.lightSource.angularIntensityDistribution.YDistr = 1; % 1: Gaussian
  m.MC.lightSource.angularIntensityDistribution.XWidth = sqrt(2)*sigma; % [rad] 1/e^2 half-angle
  m.MC.lightSource.angularIntensityDistribution.YWidth = sqrt(2)*sigma; % [rad] 1/e^2 half-angle

  % Run MC
  m = runMonteCarlo(m);
  models(i) = m; %#ok<AGROW>
end

hold off;
xlabel('Wavelength [nm]');
ylabel('Relative power (scaled by \Phi mW)');
title('SFH7014H Channel Spectra (weighted by power)');
legend('show');
if PLOT_LOG_Y; set(gca,'YScale','log'); end
grid on;

% Combine and plot
model = combineModels(models,'MC');
model = plot(model,'MC');

%% Geometry function(s) (see readme for details)
function M = geometryDefinition(X,Y,Z,parameters)
  % Epidermal thickness passed as parameter (cm)
  zAir = 0.0020;        % 20 µm air layer
  zEpidermis = zAir + parameters{1};
  M = ones(size(X));    % Air
  M(Z > zAir) = 2;      % Epidermis
  M(Z > zEpidermis) = 3; % Dermis
end

%% Media Properties function (see readme for details)
function mediaProperties = mediaPropertiesFunc(parameters)
  mediaProperties = MCmatlab.mediumProperties;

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

%% Spectrum helper
function spectralpower = gaussianSpectrum(wavelength, center_nm, fwhm_nm)
  sigma = fwhm_nm/2.355;
  spectralpower = exp(-0.5*((wavelength-center_nm)./sigma).^2);
end
