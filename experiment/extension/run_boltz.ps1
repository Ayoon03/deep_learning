param(
    [string]$BoltzExecutable = "boltz",
    [string]$PythonExecutable = "python",
    [string]$Cache = "$env:LOCALAPPDATA\boltz-cache"
)
$arguments = @(
    "predict",
    "experiment/extension/boltz2/inputs",
    "--out_dir", "experiment/extension/boltz2/output",
    "--cache", $Cache,
    "--model", "boltz2",
    "--accelerator", "gpu",
    "--devices", "1",
    "--no_kernels",
    "--max_parallel_samples", "1",
    "--num_workers", "1",
    "--seed", "20261130",
    "--recycling_steps", "3",
    "--sampling_steps", "200",
    "--diffusion_samples", "1",
    "--override"
)
& $BoltzExecutable @arguments
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& $PythonExecutable experiment/extension/summarize_boltz.py
exit $LASTEXITCODE
