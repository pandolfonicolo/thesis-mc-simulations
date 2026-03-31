% Wrapper: run full gap-sweep and copy result to HPC folder
try
  run(fullfile(fileparts(mfilename('fullpath')), 'analysis_reflectance.m'));
  fprintf('\nSCRIPT_DONE_OK\n');
  src  = fullfile(fileparts(mfilename('fullpath')), 'gap_sweep_results.mat');
  dest = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'hpc', 'gap_sweep_results_Temple.mat');
  copyfile(src, dest);
  fprintf('Copied to: %s\n', dest);
catch ME
  fprintf('\nSCRIPT_ERROR: %s\n', ME.message);
  disp(getReport(ME));
end
