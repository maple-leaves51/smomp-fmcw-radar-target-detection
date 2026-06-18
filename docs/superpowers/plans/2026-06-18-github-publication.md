# GitHub Publication Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Publish the MATLAB FMCW radar target-detection project as a clean public GitHub repository.

**Architecture:** Keep the existing MATLAB source layout unchanged. Add repository-level documentation and ignore rules, validate the exact tracked file set, then create and push a public repository through GitHub CLI.

**Tech Stack:** MATLAB, Git, GitHub CLI, PowerShell

---

### Task 1: Repository hygiene

**Files:**
- Create: `.gitignore`

- [ ] **Step 1: Add MATLAB and generated-output ignore rules**

Create `.gitignore` with:

```gitignore
# MATLAB autosave, cache, generated binaries, and packaged apps
*.asv
*.m~
*.autosave
*.mex*
*.mlappinstall
*.mltbx
*.slxc
*.sfx
codegen/
slprj/
*.prj

# Generated data and results
*.mat
*.fig
*.pdf
*.png
*.jpg
*.jpeg
*.tif
*.tiff
*.gif
output/
outputs/
result/
results/
logs/

# Editor and OS metadata
.idea/
.vscode/
.DS_Store
Thumbs.db
desktop.ini
```

- [ ] **Step 2: Verify current PDF outputs are ignored**

Run:

```powershell
git check-ignore *.pdf
```

Expected: all 13 current PDF result files are listed.

### Task 2: Project documentation

**Files:**
- Create: `README.md`
- Delete: `readme.txt`

- [ ] **Step 1: Write a Chinese-first project README**

Create `README.md` with the project title, purpose, algorithm comparison, pipeline, MATLAB prerequisites, quick-start command `Radar_Sim_for_cfar_n_4_SMOMP`, comparison command `Radar_Sim_for_cfar_n_4_AllCS`, experiment entry points, source overview, output policy, and citation/contact notes. State that no license is granted.

- [ ] **Step 2: Remove the obsolete garbled text README**

Delete `readme.txt`; its useful content is incorporated into `README.md`.

- [ ] **Step 3: Validate README references**

Run:

```powershell
$names = 'Radar_Sim_for_cfar_n_4_SMOMP.m','Radar_Sim_for_cfar_n_4_AllCS.m','Experiment_Pd_SNR.m','Experiment_Grid.m','Experiment_Antenna_Scalability_mem.m'
$names | ForEach-Object { if (-not (Test-Path $_)) { throw "Missing README target: $_" } }
```

Expected: exit code 0 with no missing-file error.

### Task 3: Source commit

**Files:**
- Add: all `*.m` files
- Add: `.gitignore`, `README.md`, and existing `docs/superpowers/**`

- [ ] **Step 1: Stage intended content**

Run:

```powershell
git add .gitignore README.md *.m docs/superpowers
```

- [ ] **Step 2: Audit tracked files and secret patterns**

Run:

```powershell
git diff --cached --name-only
git grep -n -I -E 'token|password|secret|api[_-]?key|private[_-]?key' --cached
```

Expected: source and documentation only; no PDF/image/MAT output and no credential match.

- [ ] **Step 3: Commit the publication-ready source**

Run:

```powershell
git commit -m "feat: publish SMOMP FMCW radar simulation"
```

Expected: a new commit containing MATLAB source, `.gitignore`, and `README.md`.

### Task 4: GitHub authentication and publication

**Files:**
- Modify remote Git configuration only

- [ ] **Step 1: Authenticate the intended account**

Run:

```powershell
gh auth login --hostname github.com --web --git-protocol https
gh auth status
```

Expected: account `maple-leaves51` is active with a valid token.

- [ ] **Step 2: Create and push the public repository**

Run:

```powershell
gh repo create maple-leaves51/smomp-fmcw-radar-target-detection --public --source . --remote origin --push --description "MATLAB simulation of FMCW radar target detection using FFT, OMP, SOMP and SMOMP"
```

Expected: GitHub returns the repository URL and pushes `main`.

- [ ] **Step 3: Verify remote state**

Run:

```powershell
git status --short --branch
git remote -v
gh repo view maple-leaves51/smomp-fmcw-radar-target-detection --json nameWithOwner,url,visibility,defaultBranchRef
```

Expected: clean `main` branch tracking `origin/main`, correct remote URL, and `PUBLIC` visibility.
