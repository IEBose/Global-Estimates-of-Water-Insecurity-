# Demo data (simulated)

The Gallup World Poll / IWISE microdata used in the paper cannot be shared. These two files are **fully simulated** stand-ins with the same variable names and codes as the real Stata input files (and the same file names, with `_demo` added), so that the whole pipeline (A1 → C5) can be run to check that the code works.

| File | Contents |
|---|---|
| `IWISE_working_dataset_20260922_demo.dta` | 76 observed countries, 100 simulated respondents each (plus a few rows A1 drops), with the outcome `iwise12_imp` |
| `Gallup_World_Poll_Mar26_noWISE_demo.dta` | 85 prediction countries, 100 simulated respondents each, plus one non-UN territory (dropped by A1) |

**No real respondent data are used.** All values are random draws. The only real inputs are which countries are observed or predicted (as in the paper) and the public World Bank snapshot in `data/wb_snapshots/`, used to link simulated country prevalence to GNI and basic water access. **Results from these data are meaningless and will not match the paper.**

## How to run the pipeline on the demo data

1. Create an empty folder outside the repository (the demo root), with `INPUT/` and `INPUT/wb_snapshots/` inside it.
2. Copy the two `.dta` files into `INPUT/` and **remove `_demo` from their names** (`IWISE_working_dataset_20260922.dta`, `Gallup_World_Poll_Mar26_noWISE.dta`), the names `00_setup.R` expects. Copy the files in `data/wb_snapshots/` into `INPUT/wb_snapshots/`.
3. In `00_setup.R`, set `root_dir` to the demo root and `scripts_dir` to the scripts folder.
4. Run `source("run_all.R")`. Outputs are written to `<demo root>/OUTPUT/`. The main pipeline takes about 12 minutes on a Windows 11 (x64) laptop with 32 GB RAM (A0, A2, A3 and A4b not included).

Some A1 messages compare counts with the paper (e.g. "methods: 426" rows with missing outcome); with demo data they show different numbers. These are messages, not errors. The 76/85/33 country counts and the hold-out countries are the same as in the paper.

