function cfg = config_glucose_v2()
% CONFIG_GLUCOSE_V2  Single source of truth for all glucose v2 parameters.
%
% Edit THIS file to change wavelengths, grid, photon count, tissue, etc.
% All scripts (worker, gather, plot) call this function.

  %% ---- Emitter / Sensor geometry ----
  cfg.P_W             = 1.0;         % [W] optical power
  cfg.emitterHalfX_cm = 0.05;        % [cm] emitter half-width X
  cfg.emitterHalfY_cm = 0.05;        % [cm] emitter half-width Y
  cfg.sensorSide_cm   = 0.1;         % [cm] sensor side length
  cfg.sensorGap_cm    = 0.05;        % [cm] emitter–sensor gap (0.5 mm)

  %% ---- Body site ----
  cfg.BODY_SITE         = 'Temple';
  cfg.USE_AVG_THICKNESS = false;

  %% ---- Blood / tissue composition ----
  cfg.USE_SITE_VAD = true;
  cfg.VAD_pct_map  = struct( ...
    'Ankle',17.43, 'Fingertip',36.40, 'External_wrist',22.57, ...
    'Internal_wrist',20.46, 'Earlobe',40.05, 'Temple',32.80);
  cfg.SpO2     = 0.65;
  cfg.W_dermis = 0.65;
  cfg.F_dermis = 0.05;

  %% ---- Glucose concentrations ----
  cfg.C_glu_low  = 5;      % [mM] normoglycemia
  cfg.C_glu_high = 20;     % [mM] hyperglycemia
  cfg.DeltaC_glu = cfg.C_glu_high - cfg.C_glu_low;

  %% ---- Perturbation fractions ----
  cfg.mua_pert_frac  =  0.10;   % +10% dermis μ_a
  cfg.musp_pert_frac = -0.05;   % −5%  dermis μ_s'

  %% ---- Glucose optical-clearing model ----
  cfg.alpha_glu  = 2.73e-5;     % [RIU/mM]
  cfg.n_collagen = 1.47;
  cfg.n_ISF      = 1.35;
  cfg.Delta_n_tissue     = cfg.n_collagen - cfg.n_ISF;
  cfg.Delta_musp_rel_glu = -2 * cfg.alpha_glu * cfg.DeltaC_glu / cfg.Delta_n_tissue;

  %% ---- Wavelength grid ----
  cfg.lambdaVec = [700:10:1200, 1400:10:1900];   % 102 wavelengths

  %% ---- MC simulation parameters ----
  cfg.nPhotonsPerLambda = 3e6;

  %% ---- Voxel grid (match sim_epigap) ----
  cfg.nx = 151;   cfg.ny = 151;   cfg.nz = 460;
  cfg.Lx = 0.5962;  cfg.Ly = 0.5962;  cfg.Lz = 0.2024;  % [cm]

  %% ---- Epidermal thickness look-up [µm] ----
  cfg.thickness_um_map = struct( ...
    'Ankle',153.648, 'Fingertip',229.636, 'External_wrist',168.872, ...
    'Internal_wrist',146.828, 'Earlobe',154.264, 'Temple',117.172);

  cfg.zAir_cm = 0.0020;   % 20 µm air layer

  %% ---- Derived: VAD ----
  if cfg.USE_SITE_VAD
    cfg.VAD = cfg.VAD_pct_map.(cfg.BODY_SITE) / 100;
  else
    cfg.VAD = 0.05;
  end

  %% ---- Derived: epidermis thickness ----
  if cfg.USE_AVG_THICKNESS
    all_um = structfun(@(x) x, cfg.thickness_um_map);
    cfg.thickness_cm = mean(all_um) * 1e-4;
  else
    cfg.thickness_cm = cfg.thickness_um_map.(cfg.BODY_SITE) * 1e-4;
  end

  %% ---- Derived: sensor placement ----
  cfg.sensorHalf_cm    = cfg.sensorSide_cm / 2;
  cfg.sensorArea_cm2   = cfg.sensorSide_cm^2;
  cfg.sensorCenterX_cm = cfg.emitterHalfX_cm + cfg.sensorHalf_cm + cfg.sensorGap_cm;

  %% ---- LSF / HPC settings ----
  cfg.nLambda      = numel(cfg.lambdaVec);
  cfg.mem_GB       = 8;
  cfg.walltime     = '12:00';
end
