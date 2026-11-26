# taxPProValidation

## Introduction

Bugphyzz is a database of microbial annotations harmonized from different sources with a controlled vocabulary and ontology terms. Furhtermore, these annotations were propagated to uncharacterized taxa using Ancestral State Reconstruction (ASR).

This repository contains the code for reproducing the 10-fold cross-validation of the ASR methods used for propagation.

This repository is one step of the bugphyzz pipeline; the table under [How the data are produced](https://github.com/waldronlab/bugphyzz#how-the-data-are-produced) in the bugphyzz README shows how the repositories fit together.

## Contents

### Main directory

Text file: `validation_summary.tsv`. This is the "final" file that 
will be reported in papers, etc. Everytime this file is updated, it most be copied to the `waldronlab/bugphyzz/inst/extdata/` repository and the `waldronlab/bugphyzz/inst/scripts/README.md` file must be updated accordingly. This must be done since the
`waldronlab/bugphyzz` package uses this file to attach validation
results to the bugphyzz annotations.

Text files: `validation_attributes.tsv` and `validation_states.tsv`, from
`create_attribute_summary.R`. The first has one row per rank and physiology
with the score that decides whether an attribute is imputed
(waldronlab/bugphyzzExports ADR 0006): Cohen's kappa for discrete attributes,
linearly weighted when bugphyzz `attributes.tsv` gives the states an
`ordinal_position`, and R2 for numeric attributes, with held-out tips weighted
so that their distance to the nearest annotated tip (NSTI) matches that of
the tips to be imputed. `score_lcb` is the lower bound of a two-sided 95%
t-interval over folds. The second has the precision of each predicted state
of discrete attributes, with the same weights. Both are copied to
`waldronlab/bugphyzz/inst/extdata/`.

Script: `create_summary_table.R`. This script is used to generate
the `validation_summmary.tsv` file. It must be run after all of the code
in the README files of the three directories mentioned below has been run.

Directories: `discrete-binary/`, `discrete-multistate-intersection/`, and `numeric/`. These contain the outputs of the progagation processs, including the files for each test and prediction fold (1 through 10). It also contains the scripts to get these folds, calculate MCC and R2 values, logs, and a table with the results.

The README files in each of the three directories mentioned above contain instructions about how to run the code.

## Steps for reproducing

### 1. Create result files

Go inside each of the `discrete-binary/`, `discrete-multistate-intersection/`, and `numeric/` directories and follow the instructions in their respective README.md files.

Some *.csv files must have been created in each of the directories. Proceed to step 2.

The per-physiology result files are tracked in git. Do not `git pull`, `checkout` or `reset` in the run directory while a run is in progress: it silently replaces fresh results with the committed ones (issue #4). Pull before launching and commit the results when the run is complete.

The `02_validation_*.sh` scripts take the method as their argument, for example `bash 02_validation_binary.sh phytools-ltp`. Without it the output files are named `<physiology>__mcc.tsv`.

### 2. Generate a summary file

In the main directory, run in a linux-like terminal:

```bash
Rscript --vanilla create_summary_table.R # R in PATH
/usr/bin/Rscript --vanilla create_summary_table.R # on supermicro
```

### 3. Attribute-level scores

```bash
Rscript create_attribute_summary.R  # optional: run directory, attributes.tsv
```

It reads the discrete fold files and the numeric `*_predictions.csv` files
that `01_numeric_val.R` writes, and needs bugphyzz's `attributes.tsv` with the
`ordinal_position` column (bugphyzz 1.7.15 or later, or a path to the file).

## Versioning

The version should be updated when generating a new `validation_summary.tsv` file.

Latest Version: v1.0.8

### Version log

Use these logs in addition to the commits. The version is important here because it is referenced in `waldonlab/bugphyzz/inst/scripts/README.md`.

### Logs

#### Attribute-level scores (validation_attributes.tsv, validation_states.tsv)
First attribute-level tables (issue #12, bugphyzzExports ADR 0006). The
discrete scores come from the v1.0.7 fold files (run of 2026-11-08); the
numeric part was re-run on 2026-11-09 with the same packages (bugphyzz
1.7.11, taxPPro 1.0.1, private library) to write its fold predictions, with
`physiologies()` reading that day's sheets and sources. At rank `all`, kappa
lower bounds: gram stain 0.929, spore formation 0.856, aerophilicity 0.786
(weighted), motility 0.586, COGEM pathogenicity rating 0.552, shape 0.548,
biosafety level 0.475; R2: G+C content 0.942, coding genes 0.882, genome size
0.882, growth temperature 0.739, length 0.220, optimal pH 0.195, width 0.021.

#### v1.0.8
Re-run with the Wikipedia_2026 source (waldronlab/bugphyzzExports#107) and
three new multistate physiologies from it, `halophily class`, `temperature
class` and `ph class` (waldronlab/bugphyzzExports#106). Run of 2026-11-11 on
supermicro with bugphyzz 1.7.18, taxPPro 1.0.1 and bugphyzzExports ccf4ff2;
all three steps and `create_attribute_summary.R` were run.

The attributes that pass the export's thresholds (kappa 0.7, R2 0.5) are the
same as before. Lower bounds at rank `all`, before and after: gram stain 0.929
to 0.933, spore formation 0.856 to 0.865, aerophilicity 0.786 to 0.782,
motility 0.586 to 0.598, shape 0.548 to 0.565, plant pathogenicity 0.362 to
0.430, animal pathogen 0.426 to 0.350, arrangement 0.364 to 0.354, spore
shape 0.193 to 0.172; R2 of growth temperature 0.739 to 0.742, length 0.220
to 0.084, width 0.021 to -0.011. All of these were below the thresholds
before and stay below. For length and width the spread over folds grows (the
mean R2 of width rises from 0.08 to 0.21 while its lower bound falls). The
source adds 70 lengths and 64 widths to the tree. A possible cause of the
loss of R2 is the giant sulfur bacteria among them (*Thiomargarita
namibiensis*, 100 to 750 um, against a few um for most taxa): one such value
in a held-out fold adds a large squared error. This was not checked by
leaving those taxa out. Attributes with no Wikipedia rows are
unchanged.

New rows: temperature class 0.269 (542 held-out tips), halophily class 0.082
(477), host-associated 0.139 (904; it had one value only before). `ph class`
has values for fewer than 1% of the tips and is not predicted. `non-halophilic`
has one taxon and is dropped. The scores of the two classes rest on few
held-out tips: the effective sample size of the distance weights is 22% of
477 tips for halophily class (largest weight 7.7) and 64% of 542 for
temperature class.

The prediction scripts no longer stop with an R error when an attribute has
fewer than 10 taxa at a rank (the message used `keep_this` before it was
defined), and the "Quitting" messages have a separator. The run was made
before that fix, with the one such exit (COGEM pathogenicity rating at rank
strain) checked by hand; the fixed script was then run for that case and
exits cleanly.

#### v1.0.7
The validation now calls a predicted state positive at the score the export
ships, 0.5 or more (ADR 0002), instead of above 0.8. The export keeps every
imputed state with a score of 0.5 or more (`taxPPro::scores2Freq()`:
"sometimes" and up), so the MCC in `validation_summary.tsv` now describes the
data users receive. The held-out truth is still the curated state with a
score above 0.8. Same predictions as v1.0.6; only the 02 and 03 steps were
re-run (`run_v110_step4.sh` without the prediction step). The two
cut-offs live in `validation_calls.R`, tested by `test_validation_calls.R`. Rank `all`: 36 of
41 discrete classes gain, median 0.03; anaerobic 0.85 to 0.90, aerobic 0.65 to
0.68, motility 0.52 to 0.61, extreme environment 0.45 to 0.57; antimicrobial
sensitivity 0.51 to 0.45. No class changes side of 0.7 at rank `all`; shape
"filamentous" passes at genus (0.69 to 0.79). Numeric results are unchanged.

#### v1.0.6
The prediction scripts drop the rows the bugphyzzExports export drops before
validating (`export_inputs.R`): the 2020 Bergey's scrape, superseded by
`Bergeys_2026` (bugphyzzExports ADR 0002), and the corrections in
`sources/sheet_overrides.tsv` (ADR 0005). `02_validation_binary.sh` now looks
for `biofilm_formation`, the name the prediction step writes. `run_all.sh`
(the full prediction driver) is now tracked.
Re-run for bugphyzzExports v1.1.0 on the sources of 2026-11-07 (Bergeys_2026
with arrangement, spore shape, width and length; The Microbe Directory from its
2018 table). Rank `all` changes against v1.0.5: COGEM 3 MCC 0.69 to 0.71 and
passes 0.7; coding genes R2 0.78 to 0.88, genome size 0.82 to 0.88, G+C content
0.92 to 0.95; arrangement "branched" 0.13 to 0.50. host-associated has only
TRUE values since The Microbe Directory import and is no longer validated;
biofilm formation covers too little of the tree; COGEM has too little data at
strain rank.
Run on supermicro on 2026-11-07/08 with bugphyzz 1.7.11 (devel a47be34) and
taxPProValidation's taxPPro 1.0.1 (main 4f149c6) in a private library, after
`physiologies("all", forceDownload = TRUE)` so the cache matched the export
(bugphyzzExports 07a5072).

#### v1.0.5
Folds are assigned per species (strains and subspecies take their species'
fold) and, in the numeric scripts, per NCBI id rather than per tree tip, so
no taxon is predicted from its own strains or from a duplicate tip of itself
(issue #1). Re-run on the 2026-11 sources (Bergey's 2026 extraction, Madin
2020 in full, BacDive from the API) with `gc_content` added to the numeric
list (issue #2). Rank `all` changes against v1.0.4: G+C content R2 0.92 (new);
genome size 0.72 to 0.82, coding genes 0.72 to 0.78, growth temperature 0.55
to 0.74; aerobic MCC 0.71 to 0.66, spirillum 0.70 to 0.47 and COGEM 3 0.72 to
0.69 fall below 0.7; the shape class "tail" has too few species for five folds
and no longer has a row.
Run on supermicro on 2026-11-05 with bugphyzz 1.7.5 and taxPPro 1.0.1;
`physiologies()` read the Google Sheets and bugphyzzExports `sources/` (BacDive
API table fetched 2026-11-03) that day. Seeds are fixed in the 01 scripts. The
fold CSVs are not tracked (`.gitignore`); they stay in the run directories on
supermicro.

#### v1.0.4
Update the code based on the waldronlab/bugphyzzExports script.
Compress "Folds" into a tar.gz file for numeric, binary, and multistate.

#### v1.0.3
Remove previous attempts at performing ASR, such as using castor for
discrete attributes and using data.tree and taxonomy.

#### v1.0.2
The validation was run by setting the values accepted as TRUE to 0.8 for
binary and multistate attributes. The code and summary tables were
updated accordingly.
