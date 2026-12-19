#!/usr/bin/env bash
set -euo pipefail
# C1. Use the EIGCM tools with cross-term support on PATH.
ROOT="${EIGCM_CASE_ROOT:?Set EIGCM_CASE_ROOT to the directory containing the case inputs}"
OUT="$ROOT/appendix_A/C1"
# C1 reuses the south and west window TDS matrices in REFERENCE.
REFERENCE="${EIGCM_TDS_ROOT:?Set EIGCM_TDS_ROOT to the directory containing the precomputed C1 TDS matrices}"
VIEWS="$ROOT/indoor_viewpoints_collision_free_0p5m_h1p3m.txt"
NVIEW=520
NPROC=16
MATERIALS="$ROOT/materials.rad"
BLACK_MATERIALS="$ROOT/materials_b.rad"
SCENE="$ROOT/Off_scene-1.rad"
SOUTH_RECEIVER_MF1="$ROOT/glow/winglowmf1.rad"
WEST_RECEIVER_MF1="$ROOT/glow/westglowmf1.rad"
cd "$ROOT" && mkdir -p "$OUT" || exit 1
oconv -f "$MATERIALS" "$SCENE" > "$OUT/model.oct"
oconv -f "$BLACK_MATERIALS" "$SCENE" > "$OUT/modelb.oct"
gendaymtx -u -of \
  -D "$OUT/suns.rad" -M "$OUT/suns.mod" \
  -G "$OUT/sunsglow.rad" -I "$OUT/index.mod" \
  -m 1 "$ROOT/weather/shanghai.wea" > "$OUT/shanghai.smx"
gendaymtx -u -m 1 -d "$ROOT/weather/shanghai.wea" \
  > "$OUT/shanghai_direct.smx"

rfluxmtx -v -u- -y "$NVIEW" -I+ -ab 1 -ad 40000 -lw 0.000025 \
  -n "$NPROC" -faf - "$SOUTH_RECEIVER_MF1" \
  -i "$OUT/model.oct" < "$VIEWS" > "$OUT/Vtotal_south.mtx"
rfluxmtx -v -u- -y "$NVIEW" -I+ -ab 1 -ad 40000 -lw 0.000025 \
  -n "$NPROC" -faf - "$SOUTH_RECEIVER_MF1" \
  -i "$OUT/modelb.oct" < "$VIEWS" > "$OUT/Vdirect_south.mtx"
rfluxmtx -v -u- -y "$NVIEW" -I+ -ab 1 -ad 40000 -lw 0.000025 \
  -n "$NPROC" -faf - "$WEST_RECEIVER_MF1" \
  -i "$OUT/model.oct" < "$VIEWS" > "$OUT/Vtotal_west.mtx"
rfluxmtx -v -u- -y "$NVIEW" -I+ -ab 1 -ad 40000 -lw 0.000025 \
  -n "$NPROC" -faf - "$WEST_RECEIVER_MF1" \
  -i "$OUT/modelb.oct" < "$VIEWS" > "$OUT/Vdirect_west.mtx"

rfluxmtx -u- -I+ -y "$NVIEW" -ab 5 -ad 50000 -lw 0.00002 \
  -n "$NPROC" --path-components total,direct \
  --path-direct-max-ambient 0 --path-direct-max-reflections 2 \
  - "$ROOT/skyglowR1.rad" -i "$OUT/model.oct" \
  < "$VIEWS" > "$OUT/Ev_dual_raw.mtx"
rcrop 0 0 "$NVIEW" 1 "$OUT/Ev_dual_raw.mtx" \
  | getinfo - > "$OUT/Ev_ground_total.dat"rcrop 0 1 "$NVIEW" 1 "$OUT/Ev_dual_raw.mtx" \
  | getinfo - > "$OUT/Ev_ground_direct.dat"
rcrop 0 2 "$NVIEW" 145 "$OUT/Ev_dual_raw.mtx" \
  | getinfo - > "$OUT/Ev_sky_total.dat"
rcrop 0 147 "$NVIEW" 145 "$OUT/Ev_dual_raw.mtx" \
  | getinfo - > "$OUT/Ev_sky_direct.dat"
rlam "$OUT/Ev_ground_total.dat" "$OUT/Ev_sky_total.dat" \
  | rcollate -hi -fa3 -or "$NVIEW" -oc 146 > "$OUT/Ev_total_coeff.mtx"
rlam "$OUT/Ev_ground_direct.dat" "$OUT/Ev_sky_direct.dat" \
  | rcollate -hi -fa3 -or "$NVIEW" -oc 146 > "$OUT/Ev_direct_coeff.mtx"
dctimestep "$OUT/Ev_total_coeff.mtx" "$OUT/shanghai.smx" \
  | rmtxop -fa -c 47.4 119.9 11.6 - > "$OUT/Ev_total.mtx"
dctimestep "$OUT/Ev_direct_coeff.mtx" "$OUT/shanghai_direct.smx" \
  | rmtxop -fa -c 47.4 119.9 11.6 - > "$OUT/Ev_direct.mtx"
rmtxop -fa "$OUT/Ev_total.mtx" + -s -1 "$OUT/Ev_direct.mtx" \
  > "$OUT/Ev_background.mtx"

oconv -f "$MATERIALS" "$OUT/suns.rad" "$SCENE" \
  > "$OUT/sunExplicit.oct"
directlobecontrast -q -vf "$VIEWS" -S "$OUT/suns.rad" \
  --cross-term-output "$OUT/direct.cross" \
  --sun-output "$OUT/direct_sun_contrast.mtx" \
  --lobe-output "$OUT/direct_lobe_contrast.mtx" \
  --sun-irradiance-output "$OUT/direct_sun_irradiance.mtx" \
  --sun-mode batch --sun-samples 10000 \
  -n "$NPROC" -o "$OUT/directlobe_contrast.mtx" \
  "$OUT/sunExplicit.oct"
specularcontrast -q -vf "$VIEWS" -S "$OUT/suns.rad" \
  --cross-term-output "$OUT/reflection.cross" \
  --sun-disk-samples 64 --secondary-sun-disk-samples 16 \
  --sun-disk-seed 0 --reflection-level 5 --reflection-seed 0 \
  --save-normals "$OUT/normals_level5.txt" \
  --max-specular-bounces 2 \
  --save-reflection-paths "$OUT/reflection_paths_explicit.txt" \
  --direct-specular-only --adaptive-sun-disk \
  --sun-disk-pilot-samples 16 \
  --secondary-sun-disk-pilot-samples 4 \
  --sun-disk-pilot-guard-angle 8 \
  --rough-samples 1024 --rough-secondary-samples 16 --rough-seed 0 \
  --adaptive-rough-sampling --rough-pilot-samples 64 \
  --rough-pilot-threshold 1e-6 --rough-pilot-guard-angle 5 \
  --rough-pilot-anchor-angle 5 --adaptive-rough-cells \
  --rough-medium-samples 64 --rough-cell-trigger 0.5 \
  --mirror-illuminance-output "$OUT/mirror_illuminance.mtx" \
  --auto-materials --normal-tolerance 0.25 \
  -n "$NPROC" -b 2048 -t 2000 \
  "$OUT/sunExplicit.oct" > "$OUT/specular_contrast_explicit.mtx"
rmtxop -fa -c 47.4 119.9 11.6 "$OUT/direct_sun_irradiance.mtx" \
  > "$OUT/direct_sun_illuminance.mtx"
rmtxop -fa "$OUT/Ev_background.mtx" \
  + "$OUT/direct_sun_illuminance.mtx" \
  + "$OUT/mirror_illuminance.mtx" > "$OUT/Ev.mtx"
rmtxop -fa "$OUT/directlobe_contrast.mtx" \
  + "$OUT/specular_contrast_explicit.mtx" \
  > "$OUT/explicit_contrast_combined.mtx"

dcglare2 -h -vf "$VIEWS" \
  -wgroup "$SOUTH_RECEIVER_MF1" \
    -wVTotal "$OUT/Vtotal_south.mtx" \
    -wTDSTotal "$REFERENCE/TDStotal_south.mtx" \
    -wVDirect "$OUT/Vdirect_south.mtx" \
    -wTDSDirect "$REFERENCE/TDSdirect_south.mtx" \
  -wgroup "$WEST_RECEIVER_MF1" \
    -wVTotal "$OUT/Vtotal_west.mtx" \
    -wTDSTotal "$REFERENCE/TDStotal_west.mtx" \
    -wVDirect "$OUT/Vdirect_west.mtx" \
    -wTDSDirect "$REFERENCE/TDSdirect_west.mtx" \
  -wSpecularContrast "$OUT/explicit_contrast_combined.mtx" \
  -wCrossTermSamples "$OUT/direct.cross" \
  -wCrossTermSamples "$OUT/reflection.cross" \
  "$OUT/Ev.mtx" > "$OUT/dgp_annual.mtx"
