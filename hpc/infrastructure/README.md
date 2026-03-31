# HPC Infrastructure

Shell scripts for setting up, deploying to, and retrieving results from DTU HPC.

## Scripts

| Script | Purpose | Runs on |
|--------|---------|---------|
| `setup_hpc.sh` | One-time: uploads entire MCmatlab project to HPC via rsync | Local Mac |
| `download_results.sh` | Downloads `.mat` results and logs from HPC | Local Mac |
| `compile_mex.sh` | LSF job that compiles MCmatlab's MEX C code on HPC | HPC |

## Usage

```bash
# First time: upload project
chmod +x setup_hpc.sh download_results.sh
./setup_hpc.sh YOUR_DTU_ID

# After simulation completes: download results
./download_results.sh YOUR_DTU_ID

# If MEX needs recompiling on HPC
scp compile_mex.sh YOUR_DTU_ID@transfer.gbar.dtu.dk:~/MCmatlab/
ssh YOUR_DTU_ID@login1.hpc.dtu.dk
bsub < ~/MCmatlab/compile_mex.sh
```

## Connection

DTU HPC requires SSH key authentication for off-campus access. See [`../../docs/HPC_DOCUMENTATION.md`](../../docs/HPC_DOCUMENTATION.md) for SSH setup instructions.
