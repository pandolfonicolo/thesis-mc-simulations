%% analysis_glucose_v2_plot.m
% LOCAL plotting script — loads HPC results and generates all figures.
% Run this on your Mac after downloading the .mat file from HPC.
%
% Usage:
%   1. Place glucose_v2_results_Temple.mat in this folder (or adjust path)
%   2. Run this script in MATLAB

%% Load results
thisDir  = fileparts(mfilename('fullpath'));          % .../hpc/v2/
hpcDir   = fullfile(thisDir, '..');                    % .../hpc/
matFiles = dir(fullfile(thisDir, 'glucose_v2_results_*.mat'));
if isempty(matFiles)
  % Also check parent hpc/ folder
  matFiles = dir(fullfile(hpcDir, 'glucose_v2_results_*.mat'));
  if isempty(matFiles)
    error('No glucose_v2_results_*.mat found. Download it from HPC first.');
  end
  matPath = fullfile(hpcDir, matFiles(end).name);
else
  matPath = fullfile(thisDir, matFiles(end).name);
end

fprintf('Loading: %s\n', matPath);
r = load(matPath);

% Unpack for readability
lambdaVec          = r.lambdaVec;
BODY_SITE          = r.BODY_SITE;
sensorGap_cm       = r.sensorGap_cm;
C_glu_low          = r.C_glu_low;
C_glu_high         = r.C_glu_high;
DeltaC_glu         = r.DeltaC_glu;
P_W                = r.P_W;
mua_derma_baseline = r.mua_derma_baseline;
musp_derma_baseline= r.musp_derma_baseline;
Delta_mua_glu      = r.Delta_mua_glu;
Delta_musp_glu     = r.Delta_musp_glu;
reflFrac_base      = r.reflFrac_base;
L_derma_cm         = r.L_derma_cm;
S_musp             = r.S_musp;
relDeltaR_abs      = r.relDeltaR_abs;
relDeltaR_scat     = r.relDeltaR_scat;
relDeltaR_total    = r.relDeltaR_total;
deltaP_abs_W       = r.deltaP_abs_W;
deltaP_scat_W      = r.deltaP_scat_W;
deltaP_total_W     = r.deltaP_total_W;
Delta_musp_rel_glu = r.Delta_musp_rel_glu;
if isfield(r,'totalTime_s')
  totalTime_s = r.totalTime_s;
else
  totalTime_s = r.totalWorkerTime_s;
end

fprintf('Site: %s | Computed in %.1f min | %s\n', BODY_SITE, totalTime_s/60, r.timestamp);

%% ============================================================
%%  SPLIT INTO TWO SPECTRAL BANDS
%% ============================================================
% Detect the gap automatically: find where consecutive wavelengths jump
% by more than 100 nm. This splits e.g. [800..1100] and [1500..1750].
gapIdx = find(diff(lambdaVec) > 100);
if isempty(gapIdx)
  % No gap — single band, nothing special to do
  idx1 = 1:numel(lambdaVec);  idx2 = [];
  bandLabel1 = '';  bandLabel2 = '';
else
  idx1 = 1:gapIdx(1);
  idx2 = (gapIdx(1)+1):numel(lambdaVec);
  bandLabel1 = sprintf('Band I (%d–%d nm)',  lambdaVec(idx1(1)),   lambdaVec(idx1(end)));
  bandLabel2 = sprintf('Band II (%d–%d nm)', lambdaVec(idx2(1)),   lambdaVec(idx2(end)));
end
lam1 = lambdaVec(idx1);  lam2 = lambdaVec(idx2);
hasTwoBands = ~isempty(idx2);

% Common plot settings
FS_TITLE = 13;  FS_LABEL = 12;  FS_TICK = 10;  FS_LEGEND = 10;
LW = 1.8;  LW_TOTAL = 2.5;  MS = 6;

% Helper: apply consistent formatting to an axes
formatAx = @(ax) set(ax, 'FontSize', FS_TICK, 'LineWidth', 0.8, ...
  'Box', 'on', 'TickDir', 'out');

%% ============================================================
%%  PLOTS
%% ============================================================

% ---------- 1) Tissue optical properties ----------
figure('Name','Tissue optical properties','Position',[100 100 900 600]);
if hasTwoBands
  % --- mua + musp baseline ---
  subplot(2,2,1);
  yyaxis left;  semilogy(lam1, mua_derma_baseline(idx1), 'r-o','LineWidth',LW,'MarkerSize',MS);
  ylabel('\mu_a [cm^{-1}]','FontSize',FS_LABEL);
  yyaxis right; plot(lam1, musp_derma_baseline(idx1), 'b-s','LineWidth',LW,'MarkerSize',MS);
  ylabel('\mu_s'' [cm^{-1}]','FontSize',FS_LABEL);
  xlabel('Wavelength [nm]','FontSize',FS_LABEL); title(bandLabel1,'FontSize',FS_TITLE);
  legend('\mu_a','\mu_s''','Location','best','FontSize',FS_LEGEND); grid on; formatAx(gca);

  subplot(2,2,2);
  yyaxis left;  semilogy(lam2, mua_derma_baseline(idx2), 'r-o','LineWidth',LW,'MarkerSize',MS);
  ylabel('\mu_a [cm^{-1}]','FontSize',FS_LABEL);
  yyaxis right; plot(lam2, musp_derma_baseline(idx2), 'b-s','LineWidth',LW,'MarkerSize',MS);
  ylabel('\mu_s'' [cm^{-1}]','FontSize',FS_LABEL);
  xlabel('Wavelength [nm]','FontSize',FS_LABEL); title(bandLabel2,'FontSize',FS_TITLE);
  grid on; formatAx(gca);

  % --- Glucose-induced changes ---
  subplot(2,2,3);
  yyaxis left;  semilogy(lam1, abs(Delta_mua_glu(idx1)), 'r-o','LineWidth',LW,'MarkerSize',MS);
  ylabel('|\Delta\mu_a^{glu}| [cm^{-1}]','FontSize',FS_LABEL);
  yyaxis right; plot(lam1, abs(Delta_musp_glu(idx1)), 'b-s','LineWidth',LW,'MarkerSize',MS);
  ylabel('|\Delta\mu_s''^{glu}| [cm^{-1}]','FontSize',FS_LABEL);
  xlabel('Wavelength [nm]','FontSize',FS_LABEL);
  title(sprintf('\\Delta from glucose (\\DeltaC=%d mM)',DeltaC_glu),'FontSize',FS_TITLE);
  legend('\Delta\mu_a','\Delta\mu_s''','Location','best','FontSize',FS_LEGEND); grid on; formatAx(gca);

  subplot(2,2,4);
  yyaxis left;  semilogy(lam2, abs(Delta_mua_glu(idx2)), 'r-o','LineWidth',LW,'MarkerSize',MS);
  ylabel('|\Delta\mu_a^{glu}| [cm^{-1}]','FontSize',FS_LABEL);
  yyaxis right; plot(lam2, abs(Delta_musp_glu(idx2)), 'b-s','LineWidth',LW,'MarkerSize',MS);
  ylabel('|\Delta\mu_s''^{glu}| [cm^{-1}]','FontSize',FS_LABEL);
  xlabel('Wavelength [nm]','FontSize',FS_LABEL);
  title(sprintf('\\Delta from glucose (\\DeltaC=%d mM)',DeltaC_glu),'FontSize',FS_TITLE);
  grid on; formatAx(gca);

  sgtitle('Baseline dermis optical properties','FontSize',FS_TITLE+2,'FontWeight','bold');
else
  subplot(2,1,1);
  yyaxis left;  semilogy(lambdaVec, mua_derma_baseline, 'r-o','LineWidth',LW,'MarkerSize',MS);
  ylabel('\mu_a [cm^{-1}]','FontSize',FS_LABEL);
  yyaxis right; plot(lambdaVec, musp_derma_baseline, 'b-s','LineWidth',LW,'MarkerSize',MS);
  ylabel('\mu_s'' [cm^{-1}]','FontSize',FS_LABEL);
  xlabel('Wavelength [nm]','FontSize',FS_LABEL);
  title('Baseline dermis optical properties','FontSize',FS_TITLE);
  legend('\mu_a','\mu_s''','Location','best','FontSize',FS_LEGEND); grid on; formatAx(gca);

  subplot(2,1,2);
  yyaxis left;  semilogy(lambdaVec, abs(Delta_mua_glu), 'r-o','LineWidth',LW,'MarkerSize',MS);
  ylabel('|\Delta\mu_a^{glu}| [cm^{-1}]','FontSize',FS_LABEL);
  yyaxis right; plot(lambdaVec, abs(Delta_musp_glu), 'b-s','LineWidth',LW,'MarkerSize',MS);
  ylabel('|\Delta\mu_s''^{glu}| [cm^{-1}]','FontSize',FS_LABEL);
  xlabel('Wavelength [nm]','FontSize',FS_LABEL);
  title(sprintf('Glucose-induced changes (\\DeltaC=%d mM)',DeltaC_glu),'FontSize',FS_TITLE);
  legend('\Delta\mu_a','\Delta\mu_s''','Location','best','FontSize',FS_LEGEND); grid on; formatAx(gca);
end

% ---------- 2) Baseline reflectance ----------
figure('Name','Baseline reflectance','Position',[100 100 900 350]);
if hasTwoBands
  subplot(1,2,1);
  semilogy(lam1, reflFrac_base(idx1), 'b-o','LineWidth',LW,'MarkerSize',MS,'MarkerFaceColor','b');
  xlabel('Wavelength [nm]','FontSize',FS_LABEL); ylabel('R_0 [-]','FontSize',FS_LABEL);
  title(bandLabel1,'FontSize',FS_TITLE); grid on; formatAx(gca);

  subplot(1,2,2);
  semilogy(lam2, reflFrac_base(idx2), 'b-o','LineWidth',LW,'MarkerSize',MS,'MarkerFaceColor','b');
  xlabel('Wavelength [nm]','FontSize',FS_LABEL); ylabel('R_0 [-]','FontSize',FS_LABEL);
  title(bandLabel2,'FontSize',FS_TITLE); grid on; formatAx(gca);

  sgtitle(sprintf('Baseline reflectance — %s, gap = %.1f mm', BODY_SITE, sensorGap_cm*10), ...
    'FontSize',FS_TITLE+1,'FontWeight','bold');
else
  semilogy(lambdaVec, reflFrac_base, 'b-o','LineWidth',LW,'MarkerSize',MS,'MarkerFaceColor','b');
  xlabel('Wavelength [nm]','FontSize',FS_LABEL); ylabel('R_0 [-]','FontSize',FS_LABEL);
  title(sprintf('Baseline R_0 (%s, gap=%.1fmm)',BODY_SITE,sensorGap_cm*10),'FontSize',FS_TITLE);
  grid on; formatAx(gca);
end

% ---------- 3) Sensitivities ----------
figure('Name','MC sensitivities','Position',[100 100 900 550]);
if hasTwoBands
  subplot(2,2,1);
  plot(lam1, L_derma_cm(idx1)*10, 'r-o','LineWidth',LW,'MarkerSize',MS,'MarkerFaceColor','r');
  xlabel('Wavelength [nm]','FontSize',FS_LABEL);
  ylabel('\langle L_{derma} \rangle [mm]','FontSize',FS_LABEL);
  title([bandLabel1 ' — absorption'],'FontSize',FS_TITLE); grid on; formatAx(gca);

  subplot(2,2,2);
  plot(lam2, L_derma_cm(idx2)*10, 'r-o','LineWidth',LW,'MarkerSize',MS,'MarkerFaceColor','r');
  xlabel('Wavelength [nm]','FontSize',FS_LABEL);
  ylabel('\langle L_{derma} \rangle [mm]','FontSize',FS_LABEL);
  title([bandLabel2 ' — absorption'],'FontSize',FS_TITLE); grid on; formatAx(gca);

  subplot(2,2,3);
  plot(lam1, S_musp(idx1), 'b-s','LineWidth',LW,'MarkerSize',MS,'MarkerFaceColor','b');
  xlabel('Wavelength [nm]','FontSize',FS_LABEL);
  ylabel('S_{\mu_s''} [-]','FontSize',FS_LABEL);
  title([bandLabel1 ' — scattering'],'FontSize',FS_TITLE); grid on; formatAx(gca);
  yline(0,'--','Color',[.5 .5 .5]);

  subplot(2,2,4);
  plot(lam2, S_musp(idx2), 'b-s','LineWidth',LW,'MarkerSize',MS,'MarkerFaceColor','b');
  xlabel('Wavelength [nm]','FontSize',FS_LABEL);
  ylabel('S_{\mu_s''} [-]','FontSize',FS_LABEL);
  title([bandLabel2 ' — scattering'],'FontSize',FS_TITLE); grid on; formatAx(gca);
  yline(0,'--','Color',[.5 .5 .5]);

  sgtitle('MC sensitivities: mean path length & scattering log-derivative', ...
    'FontSize',FS_TITLE+1,'FontWeight','bold');
else
  subplot(2,1,1);
  plot(lambdaVec, L_derma_cm*10, 'r-o','LineWidth',LW,'MarkerSize',MS);
  xlabel('Wavelength [nm]','FontSize',FS_LABEL);
  ylabel('\langle L_{derma} \rangle [mm]','FontSize',FS_LABEL);
  title('Absorption sensitivity','FontSize',FS_TITLE); grid on; formatAx(gca);

  subplot(2,1,2);
  plot(lambdaVec, S_musp, 'b-s','LineWidth',LW,'MarkerSize',MS);
  xlabel('Wavelength [nm]','FontSize',FS_LABEL);
  ylabel('S_{\mu_s''} [-]','FontSize',FS_LABEL);
  title('Scattering sensitivity','FontSize',FS_TITLE); grid on; formatAx(gca);
  yline(0,'--','Color',[.5 .5 .5]);
end

% ---------- 4) Glucose deltaR/R decomposition ----------
figure('Name','Glucose deltaR/R decomposition','Position',[100 100 900 400]);
bandAnnot = {[960 1050], {'O-H 2nd','C-H comb.'}; ...
             [1550 1700], {'C-H 1st','C-H 1st'}};
if hasTwoBands
  subplot(1,2,1);
  plot(lam1, relDeltaR_abs(idx1)*100,  'r--o','LineWidth',LW,'MarkerSize',MS); hold on;
  plot(lam1, relDeltaR_scat(idx1)*100, 'b--s','LineWidth',LW,'MarkerSize',MS);
  plot(lam1, relDeltaR_total(idx1)*100,'k-d','LineWidth',LW_TOTAL,'MarkerSize',MS,'MarkerFaceColor','k');
  yline(0,'--','Color',[.5 .5 .5]); hold off;
  xlabel('Wavelength [nm]','FontSize',FS_LABEL); ylabel('\DeltaR/R [%]','FontSize',FS_LABEL);
  title(bandLabel1,'FontSize',FS_TITLE);
  legend('Absorption','Scattering (RI match)','Total','Location','best','FontSize',FS_LEGEND);
  grid on; formatAx(gca);
  % Annotate bands in Band I
  for ib = 1:numel(bandAnnot{1,1})
    xline(bandAnnot{1,1}(ib),':',bandAnnot{1,2}{ib},'Color',[.4 .4 .8], ...
      'LabelOrientation','horizontal','LabelVerticalAlignment','bottom','FontSize',9);
  end

  subplot(1,2,2);
  plot(lam2, relDeltaR_abs(idx2)*100,  'r--o','LineWidth',LW,'MarkerSize',MS); hold on;
  plot(lam2, relDeltaR_scat(idx2)*100, 'b--s','LineWidth',LW,'MarkerSize',MS);
  plot(lam2, relDeltaR_total(idx2)*100,'k-d','LineWidth',LW_TOTAL,'MarkerSize',MS,'MarkerFaceColor','k');
  yline(0,'--','Color',[.5 .5 .5]); hold off;
  xlabel('Wavelength [nm]','FontSize',FS_LABEL); ylabel('\DeltaR/R [%]','FontSize',FS_LABEL);
  title(bandLabel2,'FontSize',FS_TITLE);
  legend('Absorption','Scattering (RI match)','Total','Location','best','FontSize',FS_LEGEND);
  grid on; formatAx(gca);
  % Annotate bands in Band II
  for ib = 1:numel(bandAnnot{2,1})
    xline(bandAnnot{2,1}(ib),':',bandAnnot{2,2}{ib},'Color',[.4 .4 .8], ...
      'LabelOrientation','horizontal','LabelVerticalAlignment','bottom','FontSize',9);
  end

  sgtitle(sprintf('\\DeltaR/R: %d \\rightarrow %d mM glucose — %s, gap = %.1f mm', ...
    C_glu_low, C_glu_high, BODY_SITE, sensorGap_cm*10), ...
    'FontSize',FS_TITLE+1,'FontWeight','bold');
else
  plot(lambdaVec, relDeltaR_abs*100,  'r--o','LineWidth',LW,'MarkerSize',MS); hold on;
  plot(lambdaVec, relDeltaR_scat*100, 'b--s','LineWidth',LW,'MarkerSize',MS);
  plot(lambdaVec, relDeltaR_total*100,'k-d','LineWidth',LW_TOTAL,'MarkerSize',MS,'MarkerFaceColor','k');
  yline(0,'--','Color',[.5 .5 .5]); hold off;
  xlabel('Wavelength [nm]','FontSize',FS_LABEL); ylabel('\DeltaR/R [%]','FontSize',FS_LABEL);
  title(sprintf('\\DeltaR/R: %d\\rightarrow%d mM glucose',C_glu_low,C_glu_high),'FontSize',FS_TITLE);
  legend('Absorption','Scattering (RI match)','Total','Location','best','FontSize',FS_LEGEND);
  grid on; formatAx(gca);
end

% ---------- 5) Absolute deltaP decomposition ----------
figure('Name','Absolute power change','Position',[100 100 900 400]);
if hasTwoBands
  subplot(1,2,1);
  plot(lam1, deltaP_abs_W(idx1)*1e9,  'r--o','LineWidth',LW,'MarkerSize',MS); hold on;
  plot(lam1, deltaP_scat_W(idx1)*1e9, 'b--s','LineWidth',LW,'MarkerSize',MS);
  plot(lam1, deltaP_total_W(idx1)*1e9,'k-d','LineWidth',LW_TOTAL,'MarkerSize',MS,'MarkerFaceColor','k');
  yline(0,'--','Color',[.5 .5 .5]); hold off;
  xlabel('Wavelength [nm]','FontSize',FS_LABEL); ylabel('\DeltaP [nW]','FontSize',FS_LABEL);
  title(bandLabel1,'FontSize',FS_TITLE);
  legend('Absorption','Scattering','Total','Location','best','FontSize',FS_LEGEND);
  grid on; formatAx(gca);

  subplot(1,2,2);
  plot(lam2, deltaP_abs_W(idx2)*1e9,  'r--o','LineWidth',LW,'MarkerSize',MS); hold on;
  plot(lam2, deltaP_scat_W(idx2)*1e9, 'b--s','LineWidth',LW,'MarkerSize',MS);
  plot(lam2, deltaP_total_W(idx2)*1e9,'k-d','LineWidth',LW_TOTAL,'MarkerSize',MS,'MarkerFaceColor','k');
  yline(0,'--','Color',[.5 .5 .5]); hold off;
  xlabel('Wavelength [nm]','FontSize',FS_LABEL); ylabel('\DeltaP [nW]','FontSize',FS_LABEL);
  title(bandLabel2,'FontSize',FS_TITLE);
  legend('Absorption','Scattering','Total','Location','best','FontSize',FS_LEGEND);
  grid on; formatAx(gca);

  sgtitle(sprintf('\\DeltaP from glucose (%d \\rightarrow %d mM, P_{in} = %.0f W)', ...
    C_glu_low, C_glu_high, P_W), 'FontSize',FS_TITLE+1,'FontWeight','bold');
else
  plot(lambdaVec, deltaP_abs_W*1e9,  'r--o','LineWidth',LW,'MarkerSize',MS); hold on;
  plot(lambdaVec, deltaP_scat_W*1e9, 'b--s','LineWidth',LW,'MarkerSize',MS);
  plot(lambdaVec, deltaP_total_W*1e9,'k-d','LineWidth',LW_TOTAL,'MarkerSize',MS,'MarkerFaceColor','k');
  yline(0,'--','Color',[.5 .5 .5]); hold off;
  xlabel('Wavelength [nm]','FontSize',FS_LABEL); ylabel('\DeltaP [nW]','FontSize',FS_LABEL);
  title(sprintf('\\DeltaP from glucose (%d\\rightarrow%d mM)',C_glu_low,C_glu_high),'FontSize',FS_TITLE);
  legend('Absorption','Scattering','Total','Location','best','FontSize',FS_LEGEND);
  grid on; formatAx(gca);
end

% ---------- 6) Ratio: scattering / absorption ----------
ratioSA = abs(relDeltaR_scat) ./ (abs(relDeltaR_abs) + 1e-30);
figure('Name','Scattering vs absorption ratio','Position',[100 100 900 400]);
if hasTwoBands
  subplot(1,2,1);
  bar(lam1, ratioSA(idx1), 0.6, 'FaceColor',[0.3 0.5 0.8],'EdgeColor','k');
  xlabel('Wavelength [nm]','FontSize',FS_LABEL);
  ylabel('|scat| / |abs| [-]','FontSize',FS_LABEL);
  title(bandLabel1,'FontSize',FS_TITLE);
  yline(1,'--r','Equal','LineWidth',1.5);
  set(gca,'YScale','log'); grid on; formatAx(gca);

  subplot(1,2,2);
  bar(lam2, ratioSA(idx2), 0.6, 'FaceColor',[0.3 0.5 0.8],'EdgeColor','k');
  xlabel('Wavelength [nm]','FontSize',FS_LABEL);
  ylabel('|scat| / |abs| [-]','FontSize',FS_LABEL);
  title(bandLabel2,'FontSize',FS_TITLE);
  yline(1,'--r','Equal','LineWidth',1.5);
  set(gca,'YScale','log'); grid on; formatAx(gca);

  sgtitle('Relative importance: scattering vs absorption', ...
    'FontSize',FS_TITLE+1,'FontWeight','bold');
else
  bar(lambdaVec, ratioSA, 0.6, 'FaceColor',[0.3 0.5 0.8],'EdgeColor','k');
  xlabel('Wavelength [nm]','FontSize',FS_LABEL);
  ylabel('|scat| / |abs| [-]','FontSize',FS_LABEL);
  title('Relative importance: scattering vs absorption','FontSize',FS_TITLE);
  yline(1,'--r','Equal','LineWidth',1.5);
  set(gca,'YScale','log'); grid on; formatAx(gca);
end

% ---------- 7) Summary figure ----------
figure('Name','Summary','Position',[50 50 1100 750]);
if hasTwoBands
  % Row 1: Baseline reflectance (left=Band I, right=Band II)
  subplot(3,2,1);
  semilogy(lam1, reflFrac_base(idx1), 'b-o','LineWidth',LW,'MarkerSize',MS-1,'MarkerFaceColor','b');
  xlabel('\lambda [nm]','FontSize',FS_LABEL); ylabel('R_0 [-]','FontSize',FS_LABEL);
  title([bandLabel1 ' — R_0'],'FontSize',FS_TITLE-1); grid on; formatAx(gca);

  subplot(3,2,2);
  semilogy(lam2, reflFrac_base(idx2), 'b-o','LineWidth',LW,'MarkerSize',MS-1,'MarkerFaceColor','b');
  xlabel('\lambda [nm]','FontSize',FS_LABEL); ylabel('R_0 [-]','FontSize',FS_LABEL);
  title([bandLabel2 ' — R_0'],'FontSize',FS_TITLE-1); grid on; formatAx(gca);

  % Row 2: deltaR/R decomposition
  subplot(3,2,3);
  plot(lam1, relDeltaR_abs(idx1)*100,'r--o','LineWidth',LW,'MarkerSize',MS-1); hold on;
  plot(lam1, relDeltaR_scat(idx1)*100,'b--s','LineWidth',LW,'MarkerSize',MS-1);
  plot(lam1, relDeltaR_total(idx1)*100,'k-d','LineWidth',LW_TOTAL,'MarkerSize',MS-1,'MarkerFaceColor','k');
  hold off;
  xlabel('\lambda [nm]','FontSize',FS_LABEL); ylabel('\DeltaR/R [%]','FontSize',FS_LABEL);
  title(sprintf('%s — \\DeltaR/R (%d\\rightarrow%d mM)',bandLabel1,C_glu_low,C_glu_high),'FontSize',FS_TITLE-1);
  legend('Abs','Scat','Total','Location','best','FontSize',FS_LEGEND-1); grid on; formatAx(gca);

  subplot(3,2,4);
  plot(lam2, relDeltaR_abs(idx2)*100,'r--o','LineWidth',LW,'MarkerSize',MS-1); hold on;
  plot(lam2, relDeltaR_scat(idx2)*100,'b--s','LineWidth',LW,'MarkerSize',MS-1);
  plot(lam2, relDeltaR_total(idx2)*100,'k-d','LineWidth',LW_TOTAL,'MarkerSize',MS-1,'MarkerFaceColor','k');
  hold off;
  xlabel('\lambda [nm]','FontSize',FS_LABEL); ylabel('\DeltaR/R [%]','FontSize',FS_LABEL);
  title(sprintf('%s — \\DeltaR/R (%d\\rightarrow%d mM)',bandLabel2,C_glu_low,C_glu_high),'FontSize',FS_TITLE-1);
  legend('Abs','Scat','Total','Location','best','FontSize',FS_LEGEND-1); grid on; formatAx(gca);

  % Row 3: deltaP total
  subplot(3,2,5);
  plot(lam1, deltaP_total_W(idx1)*1e9, 'k-d','LineWidth',LW_TOTAL,'MarkerSize',MS-1,'MarkerFaceColor','k');
  xlabel('\lambda [nm]','FontSize',FS_LABEL); ylabel('\DeltaP [nW]','FontSize',FS_LABEL);
  title(sprintf('%s — \\DeltaP (P_{in}=%.0fW)',bandLabel1,P_W),'FontSize',FS_TITLE-1);
  grid on; formatAx(gca);

  subplot(3,2,6);
  plot(lam2, deltaP_total_W(idx2)*1e9, 'k-d','LineWidth',LW_TOTAL,'MarkerSize',MS-1,'MarkerFaceColor','k');
  xlabel('\lambda [nm]','FontSize',FS_LABEL); ylabel('\DeltaP [nW]','FontSize',FS_LABEL);
  title(sprintf('%s — \\DeltaP (P_{in}=%.0fW)',bandLabel2,P_W),'FontSize',FS_TITLE-1);
  grid on; formatAx(gca);

  sgtitle(sprintf('Glucose sensing summary — %s, gap = %.1f mm (HPC, %.0f min)', ...
    BODY_SITE, sensorGap_cm*10, totalTime_s/60), ...
    'FontSize',FS_TITLE+1,'FontWeight','bold');
else
  subplot(2,2,1);
  semilogy(lambdaVec, reflFrac_base,'b-o','LineWidth',LW,'MarkerSize',MS,'MarkerFaceColor','b');
  xlabel('\lambda [nm]','FontSize',FS_LABEL); ylabel('R_0 [-]','FontSize',FS_LABEL);
  title('Baseline reflectance','FontSize',FS_TITLE); grid on; formatAx(gca);

  subplot(2,2,2);
  plot(lambdaVec, L_derma_cm*10,'r-o','LineWidth',LW,'MarkerSize',MS); hold on;
  plot(lambdaVec, S_musp,'b-s','LineWidth',LW,'MarkerSize',MS); hold off;
  xlabel('\lambda [nm]','FontSize',FS_LABEL); ylabel('Sensitivity','FontSize',FS_LABEL);
  title('Sensitivities','FontSize',FS_TITLE);
  legend('\langle L \rangle [mm]','S_{\mu_s''}','Location','best','FontSize',FS_LEGEND);
  grid on; formatAx(gca);

  subplot(2,2,3);
  plot(lambdaVec, relDeltaR_abs*100,'r--o','LineWidth',LW,'MarkerSize',MS); hold on;
  plot(lambdaVec, relDeltaR_scat*100,'b--s','LineWidth',LW,'MarkerSize',MS);
  plot(lambdaVec, relDeltaR_total*100,'k-d','LineWidth',LW_TOTAL,'MarkerSize',MS); hold off;
  xlabel('\lambda [nm]','FontSize',FS_LABEL); ylabel('\DeltaR/R [%]','FontSize',FS_LABEL);
  title(sprintf('\\DeltaR/R (%d\\rightarrow%d mM)',C_glu_low,C_glu_high),'FontSize',FS_TITLE);
  legend('Abs','Scat','Total','Location','best','FontSize',FS_LEGEND); grid on; formatAx(gca);

  subplot(2,2,4);
  plot(lambdaVec, deltaP_total_W*1e9,'k-d','LineWidth',LW_TOTAL,'MarkerSize',MS);
  xlabel('\lambda [nm]','FontSize',FS_LABEL); ylabel('\DeltaP [nW]','FontSize',FS_LABEL);
  title(sprintf('\\DeltaP total (P_{in}=%.0fW)',P_W),'FontSize',FS_TITLE);
  grid on; formatAx(gca);

  sgtitle(sprintf('Glucose sensing — %s, gap=%.1fmm (HPC, %.0fmin)', ...
    BODY_SITE, sensorGap_cm*10, totalTime_s/60), ...
    'FontSize',FS_TITLE+1,'FontWeight','bold');
end

%% Print summary table
fprintf('\n=== RESULTS TABLE ===\n');
fprintf('%6s  %12s  %12s  %12s  %10s\n', ...
  'lam', 'DR/R_abs%', 'DR/R_sca%', 'DR/R_tot%', 'DP[nW]');
for iL = 1:numel(lambdaVec)
  fprintf('%6.0f  %12.6f  %12.6f  %12.6f  %10.4f\n', ...
    lambdaVec(iL), relDeltaR_abs(iL)*100, relDeltaR_scat(iL)*100, ...
    relDeltaR_total(iL)*100, deltaP_total_W(iL)*1e9);
end
