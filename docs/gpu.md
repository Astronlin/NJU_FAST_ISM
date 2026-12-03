# GPU guide: optional CUDA processing

GPU processing is **off by default**. The existing CPU NumPy/SciPy/cygrid route
remains available without PyTorch installed. Enable CUDA explicitly for a new
comparison run; preserve an earlier CPU result when assessing the difference.

## Practical starting point

Start with CPU. Enable CUDA for a separate comparison when actual stage timings
show a benefit. A fast GPU kernel does not guarantee a faster pipeline: reads,
transfers, process startup and the one-GPU-worker policy also affect elapsed time.

| Measured IC443 pilot operation | CPU / GPU median | Interpretation |
| --- | --- | --- |
| Gain fit | 0.166 / 0.186 s | CPU faster in this sample |
| Gain application | 0.139 / 0.018 s | CUDA kernel about 7.74× faster |
| Ordered baseline fit | 0.697 / 0.266 s | About 2.62× faster per task |
| Ordered baseline application | 0.230 / 0.033 s | About 6.92× faster per task |
| Gridding | 0.113 / 0.197 s | CPU faster in this sample |

These are bounded, matched per-task measurements, not whole-run speedups or a
comparison with four CPU workers. Sun17's historical corrected baseline model
uses different fitting routines. A Sun17 multiworker GPU-gain attempt failed
during CUDA initialization; a bounded persistent-service test then showed no
net benefit including IPC and queueing (0.333 s versus CPU 0.319 s). CPU was chosen
for its remaining gain applications. The initialization failure's driver cause
was not established.

## 1. Turn CUDA on or off

In the FISH prompt, after loading/restoring a session:

```text
set gpu true
settings
```

Run stages normally (`tsyscal run`, `wait`, `applycal run`, `wait`,
`baseline run`, `wait`, `table run`, `wait`, then `xy_map run --validate` and
`wait` for spatially extended data). The compact Sun17 teaching extract still
omits gridding. Return to the CPU backend with:

```text
set gpu false
```

In Qt, select **GPU (CUDA)** beside the workflow guidance, then **Update preview**.
The choice is saved in the shared session. The GPU must be on the **data host**:
when using a remote worker, the desktop checkbox requests the server's GPU.
Selecting the checkbox is a draft until applied. An unavailable CUDA device
produces an error; it is not silently treated as GPU success or CPU fallback.
Refresh a viewer after changing settings from the terminal.

For configuration-driven processing, add the optional settings:

```json
{
  "gpu": false,
  "gpu_device": 0,
  "gpu_memory_fraction": 0.5
}
```

`gpu_device` is a CUDA-visible device index, not a physical device identifier
when CUDA_VISIBLE_DEVICES remaps devices. `gpu_memory_fraction` caps PyTorch's
allocator per process; accepted values are >0 and <=0.8. It is not an OS-level
reservation and does not constrain other applications. These advanced settings
belong in the observation config; the terminal/Qt switch changes `gpu` only.

## 2. Check the data host

This initial backend supports NVIDIA CUDA on the data host. It does not implement
Apple MPS, AMD ROCm, multi-GPU splitting or distributed training. A Mac can display
a remote CUDA worker's results or use the normal local CPU path.

Use a CUDA-enabled PyTorch build compatible with your Python, NVIDIA driver and
GPU, following [PyTorch's installation instructions](https://pytorch.org/get-started/locally/).
The optional package extra `.[gpu]` declares PyTorch; it does not guarantee that a
particular wheel/driver combination supports CUDA. Check the environment where
FISH's worker runs, not only the desktop's Python:

```bash
python -c "import torch; print(torch.__version__, torch.cuda.is_available())"
```

The first tested host used RTX 3090, PyTorch 2.4.0+cu121 and driver 550.163.01.
The server already had this installation; no driver or environment was replaced.

## 3. Which calculations use CUDA

| Operation | CUDA path | Work deliberately retained on CPU |
| --- | --- | --- |
| Calibration | Batched clipped log-polynomial gain fits; native gain evaluation and division | FITS reads, ON/OFF and Tpsr reference construction/interpolation, overlap matching onto reference channels, RFI decisions |
| Ordered baseline components | Float64 native polynomial/sin/cos bases, anchor reductions, eight robust fit iterations, model evaluation and subtraction, separately in AA/BB | Mask construction conventions and nonlinear sinusoidal period search/refinement |
| Spectral table | CUDA gain/baseline reconstruction before the table | Existing Doppler/rebin/Gaussian resampling and disk output |
| Spatial gridding | True spherical Gaussian weights and sparse weighted spectral/diagnostic accumulation | WCS pixel centres and unit-sphere neighbour search, scan combination, FITS output, independent CPU direct-grid validation |

The old fixed broad/local and separate corrective-run fitting routines retain
CPU fitting. GPU acceleration of baseline fitting targets the current ordered
component interface, not every historical estimator. Use the ordered-component interface for that path only when it is the intended
scientific model. The historical corrective comparisons and completed products have
not been changed or rerun.

No RFI thresholds, protected H I range, component ranges, iteration count, gain
model, spectral response or weights are changed to obtain a speed improvement.
The GPU gridding backend matches the current circular Gaussian: **1.5 arcmin
FWHM**, strict **3-sigma support**, evaluation at WCS pixel centres and unit
sample weights. It is not a new beam correction or destriping method.

## 4. Memory and worker limits

- GPU calibration, baseline, resampling and gridding tasks are initially limited
  to **one active worker per device per FISH scheduler**, even if the CPU maximum
  is four or 64. CPU reference/pointing scheduling keeps its normal limit.
- A same-user device lock serializes CUDA operations across FISH preview/batch
  processes and separate sessions. It does not lock out other users or unrelated
  CUDA applications. Do not start many independent runs to bypass the limit.
- Existing host-memory admission remains active. Native spectra are still read
  in bounded chunks. No full observation is moved to GPU memory.
- GPU gridding reduces its channel block against measured CUDA headroom and
  streams at most 256 input rows per sparse accumulation. The allocator is capped
  at half of total GPU memory by default, with additional headroom checks.
- If memory cannot accommodate a native chunk or even one grid channel, the task
  fails explicitly. For a new run, choose smaller `chunk_rows` / `grid_channel_block`
  values or use CPU, recording the settings and preserving the failed run. There is no
  silent change in science settings or CPU recomputation after CUDA failure.
- Numerical work uses **float64**, without gradients or TF32 matrix products.
  Final stored tables/cubes remain float32. Floating-point summation order differs
  from CPU, so bitwise identity is not promised. GPU's true-sphere accumulation
  uses float64 sums; cygrid's current input/output path uses float32 accumulation.

## 5. Check results and provenance

CPU/GPU mode is included in stage fingerprints; paths for the modes do not
collide. Stage summaries record the requested backend/device/runtime. GPU cube
headers contain GPU=true and COMPUTE=TORCH-CUDA-FP64. Do not reuse a CPU stage by
renaming its folder to a GPU fingerprint. If a compatible upstream checkpoint is
missing, run the dependency requested by FISH with the current settings.

Keep `--validate` for a GPU cube. Validation tests sampled channels, rather than
establishing correctness of every channel. Investigations of the IC443/Sun17
comparisons found that cygrid spatial indexing could omit samples inside the
Gaussian support. Direct-versus-merged agreement alone can miss a shared backend
error. For a backend comparison, also verify sampled channels against independent
spherical-distance sums. A trial exact-CPU backend used in those comparisons is
not installed as this package's default gridding implementation.

Keep the recorded numerical tolerance and inspect a failed check before choosing
a correction. The original failed validation and any subsequent reassessment are
separate provenance records.

For the packaged workflow, the direct reference remains **CPU cygrid**, not
another call to the CUDA implementation. It checks sampled channels, coverage,
RFI fractions and unavailable baseline diagnostics. This arithmetic check does
not establish astronomical baseline truth, absolute calibration or freedom from
RFI. Preserve and inspect spectra and maps as usual.

## 6. Numerical checks

Initial bounded tests used 16 real Sun17_A_01/M01 spectra with 65,536 channels:

- CPU/GPU calibration maximum difference: 2.53e-12 K.
- Ordered baseline/reconstruction difference: 3.84e-11 K.
- Synthetic masked polynomial/sinusoid difference: 1.14e-13 K; protected H I
  injection did not change the fitted coefficients, and local models remained
  zero outside their explicit ranges.
- Equatorial (including RA wrap) and Galactic gridding tests had identical finite
  support and maximum spectral difference 1.53e-5 K versus cygrid.

One timing observation on this small chunk was 0.54 to 0.31 seconds for baseline
fitting, but calibration was 0.30 to 1.04 seconds including its transfer/startup
cost. These are **not general speedup guarantees** or a full-observation
benchmark. Single-spectrum previews, small fits, IO-bound jobs and float64 work
on consumer GPUs can be slower. This is an opt-in experimental backend; default
off is appropriate until your actual workload demonstrates a benefit.

Full command-line integration also completed all four stages on 32 real spectra:
the saved 32x2485 table differed by at most 2.98e-8 K between CPU and CUDA; default
CPU output was bitwise unchanged from the prior package. A two-scan, four-field
CUDA cube passed the independent cygrid direct/merge check (maximum 9.54e-6 K,
RMS 2.04e-6 K), including 264 correctly unavailable sensitivity voxels. These
bounded tests do not validate a complete survey or establish baseline truth.

Portable regression tests live in `tests/test_gpu_backend.py`:

```bash
python -m unittest discover -s tests -p test_gpu_backend.py -v
```

CUDA cases skip when CUDA is unavailable; the CPU import/switch check still runs.
