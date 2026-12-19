#!/usr/bin/env bash
set -euo pipefail
# C2. Use the same EIGCM tools as in C1.
ROOT="${EIGCM_CASE_ROOT:?Set EIGCM_CASE_ROOT to the directory containing the case inputs}"
OUT="$ROOT/appendix_A/C2"
VIEWS="$ROOT/views/indoor_viewpoints_collision_free_0p5m_h1p3m.txt"
NVIEW=520
NPROC=16
SOUTH_RECEIVER_MF1="$ROOT/glow/winglowmf1.rad"
WEST_RECEIVER_MF1="$ROOT/glow/westglowmf1.rad"
cd "$ROOT" && mkdir -p "$OUT" || exit 1
oconv -f "$ROOT/materials_PRISM.rad" "$ROOT/Off_scene-PRISM_no_window.rad" \
  > "$OUT/prism_open_real.oct"
oconv -f "$ROOT/materials_b_PRSIM.rad" "$ROOT/Off_scene-PRISM_no_window.rad" \
  > "$OUT/prism_open_black.oct"
gendaymtx -u -of \
  -D "$OUT/suns.rad" -M "$OUT/suns.mod" \
  -G "$OUT/sunsglow.rad" -I "$OUT/index.mod" \
  -m 1 "$ROOT/weather/shanghai.wea" > "$OUT/shanghai.smx"
gendaymtx -u -m 1 -d "$ROOT/weather/shanghai.wea" \
  > "$OUT/shanghai_direct.smx"

oconv -f "$ROOT/materials_PRISM.rad" "$ROOT/Off_scene-PRISM.rad" \
  > "$OUT/Ev_model.oct"
oconv -f "$ROOT/materials_b_PRSIM.rad" "$ROOT/Off_scene-PRISM.rad" \
  > "$OUT/Ev_modelb.oct"
rfluxmtx -u- -I+ -y "$NVIEW" -ab 5 -ad 50000 -lw 0.00002 \
  -n "$NPROC" - "$ROOT/skyglowR1.rad" -i "$OUT/Ev_model.oct" \
  < "$VIEWS" > "$OUT/Ev_total_coeff.mtx"
rfluxmtx -u- -I+ -y "$NVIEW" -ab 1 -ad 50000 -lw 0.00002 \
  -n "$NPROC" - "$ROOT/skyglowR1.rad" -i "$OUT/Ev_modelb.oct" \
  < "$VIEWS" > "$OUT/Ev_direct_coeff.mtx"
dctimestep "$OUT/Ev_total_coeff.mtx" "$OUT/shanghai.smx" \
  | rmtxop -fa -c 47.4 119.9 11.6 - > "$OUT/Ev_total.mtx"
dctimestep "$OUT/Ev_direct_coeff.mtx" "$OUT/shanghai_direct.smx" \
  | rmtxop -fa -c 47.4 119.9 11.6 - > "$OUT/Ev_direct.mtx"

oconv -f "$ROOT/materials_b_PRSIM.rad" "$ROOT/Off_scene-PRISM.rad" \
  "$OUT/suns.rad" > "$OUT/Ev_sun.oct"
awk -v samples=1000 '{for (i=0; i<samples; i++) print}' "$VIEWS" \
  | rcontrib -u- -I+ -V+ -ab 0 -y "$NVIEW" -n "$NPROC" \
      -ad 10000 -lw 1e-4 -dt 0 -dc 1 -dj 1 -dp 0 -dr 1 \
      -faa -c 1000 -M "$OUT/suns.mod" "$OUT/Ev_sun.oct" \
  | rmtxop -fa -c 47.4 119.9 11.6 - > "$OUT/Ev_sun_accurate.mtx"
rcontrib -u- -I+ -V+ -ab 0 -y "$NVIEW" -n "$NPROC" \
  -ad 10000 -lw 1e-4 -dt 0 -dc 1 -dj 0 -dr 0 -faa \
  -M "$OUT/suns.mod" "$OUT/Ev_sun.oct" < "$VIEWS" \
  | rmtxop -fa -c 47.4 119.9 11.6 - > "$OUT/Ev_sun_coarse_direct.mtx"
rcontrib -u- -I+ -V+ -ab 1 -y "$NVIEW" -n "$NPROC" \
  -ad 10000 -lw 1e-4 -dt 0 -dc 1 -dj 0 -dr 0 -faa \
  -M "$OUT/suns.mod" "$OUT/Ev_sun.oct" < "$VIEWS" \
  | rmtxop -fa -c 47.4 119.9 11.6 - > "$OUT/Ev_sun_coarse_full.mtx"
rmtxop -fa "$OUT/Ev_sun_coarse_full.mtx" \
  + -s -1 "$OUT/Ev_sun_coarse_direct.mtx" \
  + "$OUT/Ev_sun_accurate.mtx" > "$OUT/Ev_sun.mtx"
rmtxop -fa "$OUT/Ev_total.mtx" + -s -1 "$OUT/Ev_direct.mtx" \
  + "$OUT/Ev_sun.mtx" > "$OUT/Ev.mtx"

rfluxmtx -v -u- -y "$NVIEW" -I+ -ab 1 -ad 40000 -lw 0.000025 \
  -n 8 -faf - "$SOUTH_RECEIVER_MF1" -i "$OUT/prism_open_real.oct" \
  < "$VIEWS" > "$OUT/Vtotal_south.mtx"
rfluxmtx -v -u- -y "$NVIEW" -I+ -ab 1 -ad 40000 -lw 0.000025 \
  -n 8 -faf - "$SOUTH_RECEIVER_MF1" -i "$OUT/prism_open_black.oct" \
  < "$VIEWS" > "$OUT/Vdirect_south.mtx"
rfluxmtx -v -u- -y "$NVIEW" -I+ -ab 1 -ad 40000 -lw 0.000025 \
  -n 8 -faf - "$WEST_RECEIVER_MF1" -i "$OUT/prism_open_real.oct" \
  < "$VIEWS" > "$OUT/Vtotal_west.mtx"
rfluxmtx -v -u- -y "$NVIEW" -I+ -ab 1 -ad 40000 -lw 0.000025 \
  -n 8 -faf - "$WEST_RECEIVER_MF1" -i "$OUT/prism_open_black.oct" \
  < "$VIEWS" > "$OUT/Vdirect_west.mtx"
rfluxmtx -v -u- -ff -ab 5 -ad 1000 -lw 0.001 -c 250 -n 8 \
  "$SOUTH_RECEIVER_MF1" "$ROOT/skyglowR1.rad" \
  -i "$OUT/prism_open_real.oct" > "$OUT/Dopen_total_south.dmx"
rfluxmtx -v -u- -ff -ab 0 -ad 1000 -lw 0.001 -c 250 -n 8 \
  "$SOUTH_RECEIVER_MF1" "$ROOT/skyglowR1.rad" \
  -i "$OUT/prism_open_black.oct" > "$OUT/Dopen_direct_south.dmx"
rfluxmtx -v -u- -ff -ab 5 -ad 1000 -lw 0.001 -c 250 -n 8 \
  "$WEST_RECEIVER_MF1" "$ROOT/skyglowR1.rad" \
  -i "$OUT/prism_open_real.oct" > "$OUT/Dopen_total_west.dmx"
rfluxmtx -v -u- -ff -ab 0 -ad 1000 -lw 0.001 -c 250 -n 8 \
  "$WEST_RECEIVER_MF1" "$ROOT/skyglowR1.rad" \
  -i "$OUT/prism_open_black.oct" > "$OUT/Dopen_direct_west.dmx"

bsdf2reinhart -q -ff -tb -mf 1 -n 1024 -s 19 -C all \
  "$ROOT/zhen1_vis_tt80.xml" "$OUT/Tall_mf1.mtx"
bsdf2reinhart -q -ff -tb -mf 1 -n 1 -s 19 -C diffuse \
  "$ROOT/zhen1_vis_tt80.xml" "$OUT/Tdiffuse_mf1.mtx"

rmtxop -ff "$OUT/Tall_mf1.mtx" . "$OUT/Dopen_total_south.dmx" \
  > "$OUT/TDtotal_south.dmx"
dctimestep -of "$OUT/TDtotal_south.dmx" "$OUT/shanghai.smx" \
  > "$OUT/TDStotal_south.mtx"
rmtxop -ff "$OUT/Tall_mf1.mtx" . "$OUT/Dopen_direct_south.dmx" \
  > "$OUT/TDdirect_all_south.dmx"
rmtxop -ff "$OUT/Tdiffuse_mf1.mtx" . "$OUT/Dopen_direct_south.dmx" \
  > "$OUT/TDdiffuse_south.dmx"
dctimestep -of "$OUT/TDdirect_all_south.dmx" "$OUT/shanghai_direct.smx" \
  > "$OUT/TDSdirect_all_south.mtx"
dctimestep -of "$OUT/TDdiffuse_south.dmx" "$OUT/shanghai_direct.smx" \
  > "$OUT/TDSdiffuse_south.mtx"
rmtxop -ff "$OUT/TDSdirect_all_south.mtx" + -s -1 \
  "$OUT/TDSdiffuse_south.mtx" > "$OUT/TDSdirect_nondiffuse_south.mtx"

rmtxop -ff "$OUT/Tall_mf1.mtx" . "$OUT/Dopen_total_west.dmx" \
  > "$OUT/TDtotal_west.dmx"
dctimestep -of "$OUT/TDtotal_west.dmx" "$OUT/shanghai.smx" \
  > "$OUT/TDStotal_west.mtx"
rmtxop -ff "$OUT/Tall_mf1.mtx" . "$OUT/Dopen_direct_west.dmx" \
  > "$OUT/TDdirect_all_west.dmx"
rmtxop -ff "$OUT/Tdiffuse_mf1.mtx" . "$OUT/Dopen_direct_west.dmx" \
  > "$OUT/TDdiffuse_west.dmx"
dctimestep -of "$OUT/TDdirect_all_west.dmx" "$OUT/shanghai_direct.smx" \
  > "$OUT/TDSdirect_all_west.mtx"
dctimestep -of "$OUT/TDdiffuse_west.dmx" "$OUT/shanghai_direct.smx" \
  > "$OUT/TDSdiffuse_west.mtx"
rmtxop -ff "$OUT/TDSdirect_all_west.mtx" + -s -1 \
  "$OUT/TDSdiffuse_west.mtx" > "$OUT/TDSdirect_nondiffuse_west.mtx"

oconv -f "$ROOT/materials_PRISM.rad" "$OUT/suns.rad" \
  "$ROOT/Off_scene-PRISM.rad" > "$OUT/prism_full_suns.oct"
ttsuncontrast -q -vf "$VIEWS" -S "$OUT/suns.rad" \
  --cross-term-output "$OUT/tt.cross" \
  --auto-bsdf "$OUT/prism_full_suns.oct" \
  --bsdf-samples 256 --sun-disk-samples 1 --sample-seed 1 \
  -n "$NPROC" -o "$OUT/ttcontrast.mtx"

specularcontrast -q -vf "$VIEWS" -S "$OUT/suns.rad" \
  --cross-term-output "$OUT/reflection.cross" \
  --auto-materials \
  --auto-material-allowlist "$ROOT/prism_specular_auto_allowlist.mod" \
  --sun-disk-samples 64 --secondary-sun-disk-samples 16 \
  --sun-disk-seed 0 --rough-samples 1024 \
  --rough-secondary-samples 16 --rough-seed 0 \
  --reflection-level 5 --reflection-seed 0 \
  --save-normals "$OUT/normals_level5.txt" \
  --max-specular-bounces 2 \
  --save-reflection-paths "$OUT/reflection_paths.txt" \
  --direct-specular-only --adaptive-sun-disk \
  --sun-disk-pilot-samples 16 \
  --secondary-sun-disk-pilot-samples 4 \
  --sun-disk-pilot-guard-angle 8 \
  --adaptive-rough-sampling --rough-pilot-samples 64 \
  --rough-pilot-threshold 1e-6 --rough-pilot-guard-angle 5 \
  --rough-pilot-anchor-angle 5 --adaptive-rough-cells \
  --rough-medium-samples 64 --rough-cell-trigger 0.5 \
  --normal-tolerance 0.25 -n "$NPROC" -b 2048 -t 2000 \
  "$OUT/prism_full_suns.oct" > "$OUT/specular_contrast.mtx"

rmtxop -fa "$OUT/ttcontrast.mtx" + "$OUT/specular_contrast.mtx" \
  > "$OUT/combined_contrast.mtx"

dcglare2 -h -vf "$VIEWS" \
  -wgroup "$SOUTH_RECEIVER_MF1" \
    -wVTotal "$OUT/Vtotal_south.mtx" \
    -wTDSTotal "$OUT/TDStotal_south.mtx" \
    -wVDirect "$OUT/Vdirect_south.mtx" \
    -wTDSDirect "$OUT/TDSdirect_nondiffuse_south.mtx" \
  -wgroup "$WEST_RECEIVER_MF1" \
    -wVTotal "$OUT/Vtotal_west.mtx" \
    -wTDSTotal "$OUT/TDStotal_west.mtx" \
    -wVDirect "$OUT/Vdirect_west.mtx" \
    -wTDSDirect "$OUT/TDSdirect_nondiffuse_west.mtx" \
  -wSpecularContrast "$OUT/combined_contrast.mtx" \
  -wCrossTermSamples "$OUT/tt.cross" \
  -wCrossTermSamples "$OUT/reflection.cross" \
  "$OUT/Ev.mtx" > "$OUT/dgp_annual.mtx"
