# EIGCM 0.3.12 | Windows x64 preview

Extract the entire archive into a writable folder such as D:\EIGCM.
Keep eigcm.exe, _internal, bin, lib and cases together. No WSL, Bash,
separate Python installation or system Radiance installation is needed.
Use trusted input files only. Radiance can execute commands embedded in scenes.

Double-click Run_demo.cmd to run C3. The six numbers in
cases\C3-electrochromic\output_demo\dgp_annual.mtx are DGP values.
The two rows represent two directions at one position. The three columns
represent 10:30, 11:30 and 12:30 on 1 January (Shanghai weather).
Repeating the demo overwrites its test results. Annual results use a separate
output folder.

## PowerShell

```powershell
.\eigcm.exe inspect cases\C2-tensortree-prism\demo.cfg
.\eigcm.exe run cases\C2-tensortree-prism\demo.cfg
.\eigcm.exe plan cases\C3-electrochromic\eigcm.cfg
```

Each case includes demo.cfg for a short check and eigcm.cfg for a full
annual run. Use run in place of plan when ready to execute the annual case.
Copy a case directory before editing it. Keep relative paths to the common
files valid and use forward slashes inside configuration values. See
docs/CONFIGURATION.md for automatic window groups and manual overrides.
The scheduler accepts the same configuration on Linux. Embedded scene
commands must be available on the target OS. The package includes xform.

## Changes in 0.3.12

Repeated runs in the same output directory reuse completed steps when
their commands and files match. Changing the view directions can keep
daylight matrices. Changing the daily time window can keep both view and
daylight matrices. The first run rebuilds outputs without cache records.
Use `--force` for independent timing runs or after changing external
files that the scheduler cannot track.

For supported scenes, `specularcontrast` skips redundant rough reflection
branches when only one reflection is allowed. It keeps the direct lighting
calculation at the reflecting surface. Rays that permit two reflections
retain the original sampling procedure. The experimental solar disk
visibility check remains off by default. See docs/CONFIGURATION.md.

## Changes in 0.3.11

Views at the same eye position can now share fine sampling grids for
rough reflections. Each view retains its own visibility and solid-angle
weights. With at least three workers, the total daylight pass can use
the worker released when the direct pass finishes. The sample counts
are unchanged. Parallel runs can still differ slightly. To restore the
fixed worker split, use `--set runtime.daylight_rebalance=false`.
Use `--force` for the first run after upgrading.

## Changes in 0.3.10

Batch direct-sun calculations now share solar disk samples across views
at the same eye position. Directions retain their own illuminance and
glare weights. Very small openings and values near a glare threshold
can give different results. To use per-view sampling, append
`--no-share-sun` to `extra_args` in `[directlobecontrast]`.
Rough reflections now skip unused fine directions earlier.
Run with `--force` to refresh cached results after upgrading.

## Changes in 0.3.9

The hourly DGP matrix now has a matching CSV with local dates, times and
one column for each view. To select a daily time range, edit `[time]` in
the case configuration or set both limits on the command line.

```powershell
.\eigcm.exe run cases\C3-electrochromic\demo.cfg --set time.start=10:30 --set time.end=12:30
```

This example includes 10:30 and 11:30. The end time is excluded.
Open `cases\C3-electrochromic\output_demo\dgp_annual.csv` to check the two
rows. Without overrides, the demo runs all three times as before.

## Changes in 0.3.8

Two experimental Windows options reuse rcontrib processes. Both leave the
usual run unchanged unless requested. No service remains after the command.

```powershell
.\eigcm.exe run cases\C3-electrochromic\demo.cfg --force --set scene.nproc=8 --set runtime.daylight_pool=true
.\eigcm.exe view-pool cases\C3-electrochromic\demo.cfg --group south --out batches --set scene.nproc=8 --batch cases\common\views.pts
```

The first command shares one set of workers per daylight pass across up
to 64 generated geometry senders with identical sky, base octree and
tracing options. Direct and total passes remain separate. The scheduler
checks matrix sizes and writes the usual per-group files. Check the first
group's log for "Daylight pool". Single groups run as usual. Multi-bounce
results can vary with worker assignment. Use --force for comparisons.

The second command generates view matrices only. Repeat --batch for each
.pts file, or omit it and supply a path per line on standard input until
EOF. Paths are relative to the current directory. Each non-comment row
must contain x y z dx dy dz with a nonzero direction. The two passes keep
their respective scenes in memory for the same generated geometry group.
Use scene.nproc >= 2 and runtime.parallel_pairs=true. Each batch writes
Vtotal and Vdirect matrices in a new numbered subfolder. Use a fresh output
folder for a new session. Restart after changing geometry, group or settings.

## Changes in 0.3.7

directlobecontrast now reads DIRECTLOBE_DEBUG_SPAWNS, DIRECTLOBE_DEBUG_PATHS
and DIRECTLOBE_DEBUG_VALUES once at process startup. Repeated tracing no
longer has to look up these environment variables for individual rays or
samples. Set any diagnostic variables before launching the program.
Sampling and worker settings are unchanged. Run with --force to time a fresh run.

## Changes in 0.3.6

Windows can now run pairs of independent commands together. With
scene.nproc=8, each view matrix uses four workers. The daylight calculation
assigns seven workers to total transport and one to the direct pass, which
uses no ambient bounces. Each pair finishes before the next set of commands
reads its outputs. Short matrix utilities and internal solar and reflection
workers run without allocating an extra console.

Use runtime.parallel_pairs=false to run these commands sequentially with
the full worker budget for each tracing job. Setting scene.nproc=1 also
disables pairing. The worker limit applies to tracing, excluding launcher
and pipeline helper processes. Concurrent commands may require additional
memory. Sampling counts are unchanged, but stochastic matrix values can
vary with worker assignment. Use --force for a fresh comparison.

## Changes in 0.3.4

Windows specularcontrast uses scene.nproc (or -n on the command line) as
the process limit for built-in reflection tracing. It interleaves blocks of
64 targeted rays across workers and sends all blocks assigned to one worker
in one request per batch. Each ray retains its own target, reflection orders
and RGB result. Workers load their own scene once and stay available for
subsequent batches of the same backend. Small batches can run locally.
The parent counts toward the limit. Use -n 1 for serial execution, or reduce
the limit to save memory in large scenes. Without -q, the persistent backend
reports its peak process count on stderr.

The Windows backend initializes consistent source frames and seeds sampling
by target and unique-ray index. Some sampled values can differ from 0.3.3.
Use --force to regenerate previously cached results after upgrading. Linux 0.3.5
also batches independent targeted reflection rays.

## Changes in 0.3.3

On Windows, directlobecontrast --sun-mode batch uses -n as a process limit
for direct solar irradiance. The scheduler passes scene.nproc automatically.
Each process loads the scene once and handles a contiguous set of view rows.
Only the parent writes the final matrices and cross-term records. The limit
is capped by the view count and available logical CPUs. Short runs are
limited to one worker per 250,000 view x solar record x sample combinations,
with a minimum of one. Use -n 1 for the serial path or to conserve memory.

Batch solar sampling now fixes the solar-disk frame at scene load and seeds
each view from its row number. The same ordered C3 input gives repeatable
direct-sun rows across worker counts. Earlier versions used a time-dependent
frame, so small numerical differences are expected. Other matrix stages
still use stochastic sampling. Recompute with --force after upgrading.

## Changes in 0.3.2

For multi-process calculations with a receiver file and an existing
scene octree, rfluxmtx builds one temporary receiver octree per invocation.
The Windows workers share this file. The temporary directory must have
space for a copy of the combined scene. rcontrib waits for worker notifications
and limits the worker count to the number of available records for ordinary
single-column input. The requested sample counts and ray settings are retained.
For a new timing measurement use --force. Keep the new bin directory together
with its scheduler. Mixing different rcontrib versions is unsupported.

## Changes in 0.3.1

The renderer reads diagnostic switches during initialization. Windows
rcontrib workers load BSDF data on demand. The scheduler expands static
lists of xform includes once per run and shares the geometry between the
full, black and solar octrees. Dynamic scenes keep their original commands.
Set runtime.reuse_xform=false to disable this optimization. Use --force on
the first run after updating, so older matrices are regenerated.

The demo is a short functional check. Windows worker seeds can vary between
runs. Check convergence with adequate sampling before using the results
for design decisions, especially for C2.

## Scope of the preview

Matrix tracing via rcontrib can launch multiple processes. The adaptive
solar-disk and transmission-lobe paths in directlobecontrast still use one
worker on Windows. Linux retains its multi-process implementation. This preview
has no annual performance or accuracy certification.

In a short comparison of version 0.3.0 on Windows x64 and Ubuntu using the demo sampling
settings, the maximum absolute DGP differences across six pairs were

| Case | Independent runs | Same matrices at dcglare2 |
| --- | ---: | ---: |
| C1 | 0.0033185 | 0 |
| C2 | 0.0185160 | 0 |
| C3 | 0.0009522 | 0 |
| C4 | 0.0102067 | 0 |

The last column compares the two executables at printed precision with
identical Linux-generated inputs. Independent runs also recompute the
lighting matrices. With a lower sampling budget the largest C2 difference
was 0.4349909. Check convergence before drawing conclusions from small
samples. C1 uses automatic material selection with up to two reflections.
