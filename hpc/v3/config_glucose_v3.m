function cfg = config_glucose_v3()
% CONFIG_GLUCOSE_V3  Full-spectrum 400–1800 nm sweep at 1 nm resolution.
%
% 1401 wavelengths × 3 MC runs each × 13M photons.
% Designed for DTU HPC with 15-hour wall time per worker.
%
% Usage: called by analysis_glucose_v3_worker.m and _gather.m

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

  %% ---- Wavelength grid — FULL SPECTRUM 1 nm resolution ----
  cfg.lambdaVec = 400:1:1800;    % 1401 wavelengths
  % Covers: visible (400-700), NIR-I (700-1000), NIR-II (1000-1400), SWIR (1400-1800)

  %% ---- MC simulation parameters ----
  % Tiered photon count: high-absorption bands are faster per photon,
  % so we can afford more photons there too. Using uniform 13M for simplicity
  % since worst-case workers (700-1200, 1400-1700) at 13M take ~892 min (14.9h),
  % while high-absorption bands (400-700, 1200-1400) run ~2× faster per photon.
  cfg.nPhotonsPerLambda = 13e6;   % 4.3× more than v2 → 2.1× SNR improvement

  %% ---- Voxel grid (same as v2) ----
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
  cfg.nLambda      = numel(cfg.lambdaVec);   % 1401
  cfg.mem_GB       = 4;      % workers use ~1.4 GB; 4 GB gives margin
  cfg.walltime     = '15:00'; % 15 hours
end
