# Scheduler configuration

EIGCM uses an INI file. Relative paths are resolved from the configuration
file's directory. `${section:option}` interpolation is supported. Blank numeric
sampling values inherit the selected quality profile.

```bash
eigcm init eigcm.cfg
eigcm inspect eigcm.cfg
eigcm plan eigcm.cfg --summary
eigcm run eigcm.cfg
```

## `[scene]`

| Key | Description |
| --- | --- |
| `name` | Case identifier used in reports. |
| `root` | Working directory for scene files and calculation processes. |
| `out` | Output/cache directory. |
| `views` | Six-column viewpoint file: origin followed by direction. |
| `nview` | View count or `auto` to count non-comment rows. |
| `nproc` | Radiance worker count. |
| `weather` | Radiance WEA file. |
| `sky_receiver` | Reinhart sky/ground receiver, normally MF1. |
| `materials` | One or more material files, one path per line. |
| `black_materials` | Matching black-interior material files. |
| `scene` | One or more geometry files. |

## Daily analysis window and timestamped results

Add this optional section to the case configuration to evaluate the same
local hours every day, including weekends.

```ini
[time]
start = 08:00
end = 18:00
```

The defaults are 00:00 and 24:00. Use the local clock printed in the WEA
file. The start is included and the end is excluded. Times are resolved to
minutes. Only records with the sun above the horizon are retained. For
hourly data stamped at half past the hour, the example can include 08:30
through 17:30. There is no interpolation or filling in of nighttime hours.
A window must begin and end within one day. An empty selection stops the run.

Both sky passes filter the records before matrix calculations. When changing
the interval, start the run at the beginning. The scheduler detects changes
to the time settings even with resume enabled. Precomputed annual matrices
and any external occupancy file must match the selected daylight columns.

With standard hourly DGP output you get two files side by side.

- `dgp_annual.mtx` retains one row per view and one column per time.
- `dgp_annual.csv` has one row per time, with `weather_index_0based`,
  `month`, `day`, `local_time` and one DGP column per view. `DGP_view_1`
  corresponds to the first viewpoint and direction in the view file.
  The index counts data records in the original weather file, excluding
  its header. With a custom matrix name the CSV uses the same stem.

The calculation writes `time_steps.txt` and `index.mod` alongside the
matrices. Keep these files when resuming. The CSV is omitted for the
glare autonomy and contrast index options. Use the matching 0.3.12
`gendaymtx` and `dcglare2` tools with this scheduler.

## `[workflow]`

`quality` is `draft`, `balanced`, or `high`. The four bundled manuscript cases
use `balanced`.

`directlobecontrast`, `specularcontrast`, `bsdf_matrix`, and `ttsuncontrast`
accept `auto`, `true`, or `false`. In `auto` mode the scheduler uses parsed
material types and active scene modifiers.

`ev_strategy` accepts:

- `auto`: `bsdf_sun` for a BSDF matrix workflow, otherwise `path_components`.
- `path_components`: separate total and matched direct eye-illuminance paths.
- `bsdf_sun`: replace coarse BSDF direct-sun illuminance with finite-sun rays.
- `total`: retain total vertical eye illuminance without matched subtraction.

`specularity_threshold` and `roughness_threshold` control automatic material
classification. `material_include` and `material_exclude` restrict scene
inspection when a material file contains unused definitions.

### Quality profiles

| Parameter | Draft | Balanced | High |
| --- | ---: | ---: | ---: |
| `background_ad` | 10000 | 50000 | 100000 |
| `background_lw` | 1e-4 | 2e-5 | 1e-5 |
| `view_ad` | 10000 | 40000 | 80000 |
| `view_lw` | 1e-4 | 2.5e-5 | 1.25e-5 |
| `daylight_ad` | 500 | 1000 | 4000 |
| `daylight_lw` | 0.002 | 0.001 | 0.00025 |
| `daylight_c` | 64 | 250 | 1000 |
| `sun_samples` | 1000 | 10000 | 40000 |
| `lobe_samples` | 8 | 16 | 64 |
| `lobe_disk_resolution` | 4 | 8 | 16 |
| `bsdf_samples` | 64 | 256 | 1024 |
| `bsdf_matrix_samples` | 256 | 1024 | 4096 |
| `sun_disk_samples` | 16 | 64 | 256 |
| `secondary_sun_disk_samples` | 4 | 16 | 64 |
| `rough_samples` | 256 | 1024 | 4096 |
| `rough_secondary_samples` | 4 | 16 | 64 |
| `reflection_level` | 4 | 5 | 6 |

## `[auto_window_groups]`

| Key | Description |
| --- | --- |
| `enabled` | `auto` groups remaining panes unless a group supplies a receiver file. Use `true` to force discovery or `false` for manual groups only. |
| `orientation_tolerance_deg` | Maximum angle between inward normals, in degrees (default 1, range 0 < angle ≤ 45). |
| `plane_tolerance` | Maximum perpendicular distance from each vertex to the other window's plane, in scene units (default 0.01, or 1 cm in a metre-based model). Zero permits only numerical roundoff. |
| `minimum_area` | Ignore smaller transmitting polygons. |
| `receiver_offset` | Shift generated glow polygons into the room. |
| `interior_point` | Optional `x y z` known to be indoors. |
| `material_include`, `material_exclude` | Restrict candidate fenestration materials. |
| `surface_exclude` | Omit named polygons from automatic grouping only. The physical geometry stays in the scene. |
| `open_scene` | Window-free geometry used for BSDF daylight matrices. |
| `open_materials` | Materials for the BSDF open scene. |
| `open_black_materials` | Black materials for the BSDF open scene. |

The scheduler first uses `interior_point` to orient window normals. If it is
blank, each window uses the nearest position in `scene.views`; the geometry
center is the final fallback. A group requires the same resolved material name
and type. For BSDF and aBSDF, the XML file and the side facing indoors must
also match. Use separate material definitions for different BSDF rotations.

Every pair of inward normals in a group must satisfy `orientation_tolerance_deg`,
including the two ends of a folded facade. The scheduler checks geometry
before applying `receiver_offset` and groups windows in two steps.

1. Join windows connected by full or partially overlapping edges in 3D.
   Connected panes may exceed `plane_tolerance`. The edge check uses a
   numerical tolerance of 0.000001 scene units for collinearity and requires
   a shared length greater than that tolerance. Corner contact alone or
   overlap in a projected view cannot establish a connection.
2. Merge separate windows or chains only if every pair in the combined
   group meets `plane_tolerance`. For each pair, all vertices of each window
   must lie within the tolerance of the plane through the other window's
   centroid. Separation along a common plane is unrestricted.

Each group shares one MF receiver, an area-weighted reference normal and
one daylight response. For folded facades this approximates the individual
pane orientations. To preserve local differences, define separate
[explicit window groups](#explicit-window-groups).

## `[runtime]`

| Key | Description |
| --- | --- |
| `shell` | Linux defaults to `bash`. Set `native` for direct binary pipelines. Windows always uses the native runner, including with existing Bash case files. |
| `resume` | Reuse completed steps with matching commands and file metadata. Default true. |
| `skip_preflight` | Skip executable discovery checks. |
| `path_prepend` | Extra tool directories, separated by `:` on Linux and `;` on Windows. The portable Windows package finds its own bin and lib directories. |
| `daylight_pool` | Windows only. Reuse workers across compatible generated geometry groups for each daylight pass. Default false. |
| `daylight_rebalance` | Native Windows only, default true. For parallel daylight passes with at least three workers, the total pass can use the freed slot once the direct pass exits. For example, 7 + 1 becomes 8 + 0. The per-record sample count stays fixed. Parallel sampling can vary across runs. Set false for the original fixed split. |
| `parallel_pairs` | On Windows, run independent pairs of weather, matrix and BSDF commands concurrently when `scene.nproc` is at least 2. Defaults to true. View passes each receive half the worker limit rounded down. One worker starts on direct daylight and the rest start on total daylight. Set false to run each pass with the full budget. |
| `reuse_xform` | Expand static xform file lists once for all octrees. Defaults to true on Windows and false on Linux. The expansion step tracks direct inputs and translated instances. Other scene files pass through unchanged. |

### Repeating a calculation

Run `eigcm run` again in the same output directory. The first run with
this scheduler rebuilds results that have no `.eigcm-cache` records.
A successful step records its command, execution options, tool stamps,
and input and output paths, sizes and modification times. Generating a
plan cannot mark a calculation as complete. Failed steps run again.

For example, changing only view directions normally preserves the
daylight matrices. Changing `directlobecontrast.sun_samples` reruns the
solar calculation and its dependents. Changing the daily window rebuilds
weather-dependent results while keeping compatible view and daylight
matrices. The scheduler also checks `EIGCM_DISK_VISIBILITY`.

Start at the beginning after changing inputs. `--from` assumes that earlier
outputs are ready. Use `--force` for independent timing runs, changes
that preserve file sizes and timestamps, or changes to external files
that are not listed as dependencies, such as custom Radiance functions.
Use separate output directories for simultaneous runs.

## `[commands]`

Override executable names or absolute paths for `oconv`, `gendaymtx`,
`rfluxmtx`, `rcontrib`, `dctimestep`, `rmtxop`, `rcrop`, `getinfo`, `rlam`,
`rcollate`, `bsdf2reinhart`, `directlobecontrast`, `specularcontrast`,
`ttsuncontrast`, and `dcglare2`.

## `[radiance]`

| Key | Description |
| --- | --- |
| `mf` | Reinhart multiplier; the validated default is 1. |
| `photometric_weights` | RGB-to-illuminance weights; default `47.4 119.9 11.6`. |
| `background_ab`, `background_direct_ab` | Ambient bounces for total and matched direct eye illuminance. |
| `background_ad`, `background_lw` | Eye-illuminance sampling controls. |
| `view_ab`, `view_ad`, `view_lw` | View-matrix controls. |
| `daylight_ab`, `daylight_ad`, `daylight_lw`, `daylight_c` | Daylight-matrix controls. |
| `daylight_direct_ss` | Specular source subdivisions in the matched direct route. |

## Solver sections

### `[directlobecontrast]`

`include_illuminance` is `auto`, `true`, or `false`. `sun_samples`,
`lobe_samples`, and `lobe_disk_resolution` override the profile.
`lobe_disk_pilot_resolution`, `lobe_disk_pilot_guard_angle`, and `extra_args`
map directly to the command documented in `CLI_REFERENCE.md`.

Batch solar sampling automatically shares disk rays across directions with
exactly the same eye coordinates. For every physical sun and eye position,
the solver traces a common set of rays and applies each view's positive
cosine to each sample. Visibility, vertical illuminance, Guth position
indices, glare contributions and residual overlap weights remain per view.
Only the direct disk uses this optimization.

Radiance normally offsets the eye by 0.0001 scene units along each view.
When common samples show partial obstruction, the solver integrates the
disk again at each affected view's offset. For fully visible or blocked
disks it first tests up to 64 rim rays at each offset. Any disagreement
triggers the same per-view calculation. This test can miss very small
openings. Shared and independent sampling use different random streams,
so small differences near an occlusion or glare threshold are possible.
The sample count is per disk integration, excluding these additional checks.

Single-direction positions in files with no repeated origins, adaptive
solar disks and requests for total irradiance including virtual sources
keep the original calculation. Set `extra_args = --no-share-sun` in
`[directlobecontrast]` to reproduce the previous per-view workflow.
Use `--force` when comparing modes or replacing the executable.

#### Experimental solar disk visibility check

Set the environment variable `EIGCM_DISK_VISIBILITY=1` before running
the scheduler. The default is off. Use `blocked` to skip
only disks fully covered by opaque surfaces. This option applies only to
shared, physical direct-sun batch sampling with co-located views.

The check bounds the disk footprint and the sensor offsets on each
polygon. Full opaque coverage gives zero direct sun. For a clear path
or a single uniform neutral glass pane, the solver keeps the original
disk samples, direction weights and Radiance shaders and skips the
octree searches. Uncertain visibility uses normal ray tracing. Scenes
with unsupported geometry or materials, including meshes, instances
and BSDFs, use the original tracing path. The prototype scans polygons
per active sun and eye position, which can be expensive in large scenes.

### `[specularcontrast]`

For rough reflections, the solver reuses angular grid coordinates and
tests the adaptive cell selection before constructing fine directions
where the grid permits it. Co-located views can share ray results for
the same solar target. Visibility, illuminance projection and glare
position indices are evaluated for each view. These optimizations
preserve the sampling settings and require no configuration changes.

With automatic material detection and adaptive rough cells, views in
one batch at exactly the same eye position can share a fine grid for
the same solar record, reflection order and sampling cap. The renderer
traces a direction on its first use. Each view keeps its own hemisphere
test, cell selection and solid-angle weights. The log reports both the
number of traced fine rays and the number of samples across views.
Use `--no-origin-reuse` to disable ray and grid sharing for diagnostics.

The built-in tracer can skip a redundant Gaussian reflection branch
when the ray is restricted to one reflection. Radiance already evaluates
the solar contribution by direct lighting at that surface. It rejects a
stray Gaussian hit on the sun, and another reflection would exceed the
allowed order. The direct solar sample and the rough-lobe grid remain
unchanged. Ideal mirrors and rays permitting a second reflection keep
their original treatment.

This optimization requires integrated path checks, ordinary geometry
with plastic, metal or glass materials, distant light sources and the
standard direct-only settings. Other materials, including BSDFs, use the
general path. On Linux only multi-process batches containing exclusively
first-order rays qualify, so the filter cannot shift the random sequence
of subsequent second-order calculations.

On Linux from 0.3.5, the built-in reflection tracer dispatches up to 64
independent targeted rays per worker request. Each ray has a separate
source, reflection mask and RGB result. The worker limit comes from
`scene.nproc` (`-n` on the command line). A single worker traces locally.
The interprocess packet size is independent of the solar `block_size`
and does not change the requested sampling density. Use `--force` to
recompute cached results after an upgrade.

`allowlist` optionally supplies a material list. Sampling keys are
`sun_disk_samples`, `secondary_sun_disk_samples`, `rough_samples`,
`rough_secondary_samples`, `reflection_level`, `max_specular_bounces`,
`block_size`, and `threshold`. `include_illuminance` is tri-state.
`extra_args` appends validated advanced command options.

### `[bsdf]`

| Key | Description |
| --- | --- |
| `xml` | Additional XML files not found through active materials. |
| `direction` | `tb` or `tf`. |
| `bsdf_matrix_samples` | Complete BSDF resampling count. |
| `diffuse_matrix_samples` | Diffuse-only resampling count. |
| `matrix_seed` | Deterministic resampling seed. |
| `sun_samples`, `sun_ad`, `sun_lw` | Finite-sun BSDF illuminance controls. |

### `[ttsuncontrast]`

`bsdf_samples`, `sun_disk_samples`, and `sample_seed` set the compact peak
solver. `extra_args` may adjust the validated adaptive-cell tolerances.

### `[dcglare2]`

`output` sets the final DGP matrix. `threshold` overrides the default source
luminance threshold. `extra_args` appends standard evaluation options such as
an occupancy schedule (`-sf`, one value per retained time). Use `[time]` for daily hours. The legacy `-ss` and `-se` options assume continuous 24-hour data.

## Explicit window groups

### Select window polygons by name

Run `python3 eigcm_scheduler.py inspect project.cfg` to see the polygon names.
Copy the desired names into one group. For example, the
[C2 mixed configuration](../cases/C2-tensortree-prism/eigcm_mixed.cfg)
selects two south apertures and leaves the west window automatic.

```ini
[windowgroup:south]
surfaces = f_405_0 f_406_0
```

The same selection works as a one-off command from the repository root.

```bash
python3 eigcm_scheduler.py inspect cases/C2-tensortree-prism/eigcm.cfg \
  --set 'windowgroup:south.surfaces=f_405_0 f_406_0'
```

Use the same override with `plan` or `run`. The scheduler builds the MF
receiver under `scene.out/receivers` when running and includes it in saved
scripts. It infers geometry or BSDF mode and the XML from the material.
BSDF open-scene settings are inherited from `[auto_window_groups]` unless
overridden. BSDF groups still need a window-free scene.

Names are case-sensitive and must uniquely identify transmitting polygons.
Selected panes must share optical properties and pass the normal-angle check.
Manual membership overrides the automatic distance and connectivity checks.
The scheduler removes only selected polygons from discovery. If the
remaining panes would use the selected name, their group gets a suffix.

For explicit blinds, select the glazing polygons at the aperture. Leave
the slats in the scene. If transmitting slats would be picked up as windows,
use `surface_exclude` or `material_exclude` in `[auto_window_groups]`.
If there is no aperture polygon, supply a receiver file as below.

### Supply a receiver file

Use either `surfaces` or `receiver` in each section. With a receiver file,
set `[auto_window_groups]` to `enabled = true` to keep automatic groups.

```ini
[windowgroup:south]
receiver = ./receivers/south_mf1.rad
mode = geometry

[windowgroup:west_bsdf]
receiver = ./receivers/west_mf1.rad
mode = bsdf
xml = ./system.xml
open_scene = ./room_no_windows.rad
open_materials = ./materials.rad
open_black_materials = ./materials_black.rad
```

`mode` is `auto`, `geometry`, `bsdf`, or `precomputed`. A `precomputed` group
also accepts `tds_total` and `tds_direct`. A group with a receiver file replaces
the entire automatic group with the same name.


The optional `[dcglare2]` setting `cross_terms` defaults to `true`. Set it to `false` to reproduce the scalar-only assembly. The [CLI reference](CLI_REFERENCE.md#residual-luminance-at-explicit-source-directions) describes the directional files.
