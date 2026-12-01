# CYP2E1 Necrosis Time Courses Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Publish CYP2E1 necrosis per position bin and per protein level at every matched time, beside the existing 24 h exports.

**Architecture:** `prepare_analysis` bins every matched-time frame it already samples and stores `matched-profiles.nc` per run. `render_analysis` concatenates those, filters the CYP2E1 cohort with the same frame builder as the 24 h tables, and writes two tables and two figures.

**Tech Stack:** Python, xarray, pandas, matplotlib, pytest.

**Spec:** `docs/superpowers/specs/2026-12-01-cyp2e1-necrosis-timecourses-design.md`

## Global Constraints

- Time grid is the matched grid (`AnalysisOptions.time_points`, default 51, 0 to 86,400 s).
- 24 h files, their columns and the 24 h cell table stay unchanged.
- `ANALYSIS_VERSION` 3 to 4; `ANALYSIS_PLOT_VERSION` 13 to 14.
- Plain dash only, no em dash, in code, docs and commits.

## Review Focus

- Last matched time differs from the last spatial time (custom `--spatial-times`): the time course still covers the matched grid, the 24 h tables still use the spatial end. Test in Task 2.
- Empty position bins at some times: rows kept with NaN, figures do not crash. Test in Task 3.
- A cache written at version 3 lacks `matched-profiles.nc`: it must be rebuilt, never read as missing. Test in Task 1.
- Necrosis drawn as percentage like the 24 h figures (`display_factor`). Test in Task 3.
- Run selection without CYP2E1: no time course file written. Test in Task 4.

---

### Task 1: Store matched-time profiles per run

**Files:**
- Modify: `research/spt/analysis_data.py` (`ANALYSIS_VERSION`, `prepare_analysis`, `load_analysis`)
- Test: `research/tests/test_spt_cyp2e1.py`

**Interfaces:**
- Produces: `load_analysis(source, output_root, "matched-profiles") -> xr.Dataset` with dims `(time, field, position)`, same variables as `"profiles"`, `time` equal to the matched times.

- [ ] **Step 1: Write failing test** `test_matched_profiles_cover_every_matched_time`: run `_cyp2e1_study` plus `process_analysis(..., options=AnalysisOptions(time_points=3, bins=4))`; assert `matched.time` equals `aligned.time`, and `matched.sel(time=last)` equals `profiles.sel(time=last)` with `xr.testing.assert_allclose`.
- [ ] **Step 2: Run** `uv run --no-sync pytest -q -x research/tests/test_spt_cyp2e1.py -k matched_profiles`; expect FAIL (unknown dataset).
- [ ] **Step 3: Implement**: in the sampling loop, append `spatial_profile(frame, all_fields, options.bins)` when `time in times`; concat on `time`; write as `matched-profiles.nc`; add the name to `load_analysis`; bump `ANALYSIS_VERSION` to 4 with a one-line comment.
- [ ] **Step 4: Run** the test and `research/tests/test_spt_analysis.py`; expect PASS.
- [ ] **Step 5: Commit** `feat: store position profiles at every matched time`.

### Task 2: Time course frames

**Files:**
- Modify: `research/spt/analysis_cyp2e1.py`
- Test: `research/tests/test_spt_cyp2e1.py`

**Interfaces:**
- Consumes: `_profiles` helper (extend with a `times` keyword).
- Produces: `cyp2e1_timecourse_frames(profiles: xr.Dataset, sources: list[PlotSource]) -> tuple[pd.DataFrame, pd.DataFrame]`, same columns as `cyp2e1_frames`, rows for every time in `profiles`. `cyp2e1_frames` keeps its signature and becomes the last-time selection of the shared builder.

- [ ] **Step 1: Write failing tests**: `test_timecourse_frames_hold_every_time` (3 times, 2 runs, 4 bins: 24 rows, `sorted(time.unique())` equals the 3 times); `test_timecourse_final_rows_match_the_final_frames` (rows at last time `assert_frame_equal` to `cyp2e1_frames` output after reset_index).
- [ ] **Step 2: Run** `-k timecourse_frames or final_rows`; expect FAIL (import error).
- [ ] **Step 3: Implement**: move the body of `cyp2e1_frames` into `_frames(profiles, sources)` over all times in `profiles`; `cyp2e1_frames` passes `profiles.isel(time=[-1])`; `cyp2e1_timecourse_frames` passes `profiles`. Sort rows by `run, time, position`.
- [ ] **Step 4: Run** all of `test_spt_cyp2e1.py`; expect PASS.
- [ ] **Step 5: Commit** `feat: build CYP2E1 necrosis frames over time`.

### Task 3: Time course figures

**Files:**
- Modify: `research/spt/analysis_cyp2e1.py`
- Test: `research/tests/test_spt_cyp2e1.py`

**Interfaces:**
- Produces: `render_cyp2e1_timecourses(necrosis: pd.DataFrame, paired: pd.DataFrame, directory: Path, options: RenderOptions) -> list[Path]` writing `cyp2e1-necrosis-position-timecourse.*` (one `pcolormesh` per flux, time in h on x, position on y, shared colorbar, necrosis in `display_factor` scale, fixed 0 to 1 range) and `cyp2e1-necrosis-timecourse.*` (one panel per flux, one line per bin colored by `YlOrBr` over bin protein mean, colorbar labelled with the protein label). Empty input returns `[]`.

- [ ] **Step 1: Write failing tests**: `test_timecourse_figures_are_written_in_every_format`; `test_timecourse_figures_have_one_panel_per_flux` (capture via monkeypatched `save_figure`; count axes excluding colorbars equals number of doses; panel titles `D1`, `D2`); `test_timecourse_figure_survives_empty_bins` (use `empty_bin=1`); `test_timecourse_necrosis_is_drawn_as_percentage` (line y max equals 0.9 times `display_factor`).
- [ ] **Step 2: Run**; expect FAIL.
- [ ] **Step 3: Implement** with `figure`, `save_figure`, the vector text `rc_context` and `art.clear()` in `finally`, as in `render_cyp2e1_figures`. Panel grid: up to 4 columns.
- [ ] **Step 4: Run** the file; expect PASS.
- [ ] **Step 5: Commit** `feat: render CYP2E1 necrosis time course figures`.

### Task 4: Publish, catalogue and document

**Files:**
- Modify: `research/spt/analysis_plots.py` (`ANALYSIS_PLOT_VERSION`, `render_analysis`)
- Modify: `research/spt/analysis.py` (catalogue columns)
- Modify: `docs/research/spt.md` (results tree and the CYP2E1 exports section)
- Test: `research/tests/test_spt_cyp2e1.py`

- [ ] **Step 1: Write failing tests**: extend `test_analysis_publishes_cyp2e1_exports` to assert both time course TSVs exist with `len == 2 runs * 3 times * 4 bins` and both figures in svg and png; extend `test_selection_without_cyp2e1_writes_no_exports` and `test_analysis_catalogue_records_the_export_paths` for columns `cyp2e1_position_timecourse`, `cyp2e1_protein_timecourse`; bump `PREVIOUS_ANALYSIS_PLOT_VERSION` handling if the test pins it.
- [ ] **Step 2: Run**; expect FAIL.
- [ ] **Step 3: Implement**: load `matched-profiles` per source, concat on `run`, write the two TSVs and call `render_cyp2e1_timecourses`; bump `ANALYSIS_PLOT_VERSION` to 14; add catalogue entries; document files, row counts (8,160 per table) and the grid in `spt.md`.
- [ ] **Step 4: Run** `uv run --no-sync pytest -q -x research/tests`, `ruff check`, `ruff format --check`, `mypy` per project config; expect clean.
- [ ] **Step 5: Run the real pipeline analysis stage** on `/data/koeniglab/spt/2026-11-24` and inspect both figures and the 24 h row equality on real data.
- [ ] **Step 6: Commit** `feat: publish CYP2E1 necrosis time courses from the analysis stage` and `docs: describe the CYP2E1 necrosis time courses`.
