# CYP2E1 necrosis time courses - design

## Intent and why

The CYP2E1 exports (`cyp2e1-necrosis-position.tsv`, `cyp2e1-necrosis-protein.tsv`,
`cyp2e1-necrosis-cells.tsv`) show necrosis by position and by CYP2E1 protein at
24 h only. The SPT analysis also needs how that pattern develops over time: the
same position- and protein-resolved necrosis at the time points before 24 h.

## Goals

- `cyp2e1-necrosis-position-timecourse.tsv`: necrosis per position bin at every
  matched time, same columns as `cyp2e1-necrosis-position.tsv`.
- `cyp2e1-necrosis-protein-timecourse.tsv`: protein and necrosis per position bin
  at every matched time, same columns as `cyp2e1-necrosis-protein.tsv`.
- `cyp2e1-necrosis-position-timecourse.png`: one heatmap per substrate flux,
  time on x, position on y, necrosis as color.
- `cyp2e1-necrosis-timecourse.png`: necrosis over time, one panel per substrate
  flux, one line per position bin colored by the bin's CYP2E1 protein level.
- Reproduced by a normal pipeline run, inside the published analysis generation.

## Non-goals

- No change to the 24 h files or the 24 h cell table.
- No unreduced cell table over time (about 230 MB at 51 frames).
- No other zonation pattern.

## Anti-goals

- A second time grid in the study. The time courses use the matched grid of
  `matched-timecourses.tsv`.
- Time course rows at 24 h that disagree with the 24 h tables.

## Constraints

- Matched grid: 51 times, 0 to 86,400 s, 1,728 s steps. With 8 fluxes and 20
  position bins each table holds 8,160 rows.
- The analysis stage samples cells at every matched time already, so binning
  those frames reads no extra native frame.

## Approaches

- **A. Matched-time profiles for every run (picked).** `prepare_analysis` bins
  each matched-time frame with `spatial_profile` and stores the result as
  `matched-profiles.nc` (about 40 KB per run). The render stage filters the
  CYP2E1 cohort exactly as the 24 h exports do. `ANALYSIS_VERSION` goes 3 to 4,
  so every per-run cache rebuilds once.
- B. Same, CYP2E1 runs only. Rejected: puts a condition check into a generic
  stage to save a few MB.
- C. Rebin at render time from the native cell cache. Rejected: duplicates the
  sampling outside the cached stage and slows every render.

## Builder's calls

- `matched-profiles.nc` keeps every analysis field, so other patterns can use it
  later without another version bump. It is not merged into `analysis.nc`.
- The time course frames reuse the 24 h frame builder with a time selection
  rather than a second implementation, so the 24 h rows match by construction;
  a test asserts it.
- Position bins in the line figure are colored with the `YlOrBr` colormap over
  the bin's protein mean averaged over the run; a line takes one color, and a
  bin's protein drifts only as deformation moves cells between bins.
