# GitHub Repository Publication Design

## Goal

Publish the MATLAB project at `F:\学科类竞赛\保研面试材料\论文原文\SMOMP-based FMCW radar target detection_yefeng` as a clean public GitHub repository owned by `maple-leaves51`.

## Repository

- Name: `smomp-fmcw-radar-target-detection`
- Visibility: public
- Default branch: `main`
- License: none added; public visibility does not grant reuse rights

## Content Policy

Track MATLAB source files and repository documentation. Exclude reproducible outputs and local development artifacts, including PDF figures, MAT data, generated images, logs, MATLAB autosave/cache files, and conventional output directories.

## Documentation

Create a Chinese-first `README.md` that covers:

- Project purpose and algorithm comparison: FFT, OMP, SOMP, and SMOMP
- FMCW radar detection pipeline and major capabilities
- MATLAB requirements
- Quick start with `Radar_Sim_for_cfar_n_4_SMOMP.m`
- Comparative run with `Radar_Sim_for_cfar_n_4_AllCS.m`
- Performance experiments using the three `Experiment_*.m` scripts
- Source-file overview and output behavior

## Git and Publication Flow

1. Initialize a Git repository with `main` as the initial branch.
2. Commit this approved design document separately.
3. Add `.gitignore` and `README.md`, then review the staged file list for accidental outputs or secrets.
4. Commit the publication-ready project.
5. Re-authenticate GitHub CLI for `maple-leaves51`.
6. Create the public GitHub repository and push `main`.
7. Verify the remote URL, branch state, and repository visibility.

## Validation

- No credential-like strings are present in the current project scan.
- No file exceeds GitHub's normal file-size limit; the largest current output is under 1 MB.
- `git status` must be clean after commit and push.
- Ignored PDF outputs must not appear in the tracked file list.
- The GitHub repository must resolve under the intended personal account.
