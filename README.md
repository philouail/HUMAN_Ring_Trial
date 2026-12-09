# HUMAN Ring Trial

This repository contains the workflow for the **HUMAN Ring Trial**, part of the HUMAN Doctoral Network.

## Study overview

**The goal of this branch is to build a mass-spectrometry spectral library** from the MetaSci standard mixtures. Because the composition of each mixture is known in advance, the spike-in panel can be annotated **fully automatically**: every MS2-bearing feature is analysed with SIRIUS / CSI:FingerID, without manual curation. The resulting annotations, together with their acquisition provenance, are used as input for spectral-library generation.

The wider **Ring Trial study** (HUMAN Doctoral Network) compares LC–MS setups across four participating laboratories (Afekta, Cembio, HMGU, and ICL) to investigate sources of inter-laboratory variability. The library generated here provides a reference for that comparison.

### Data

1. **Samples:** mixtures from the MetaSci metabolite standard library. The known composition of each mixture provides the ground truth.
2. **HUMAN reference method:** all laboratories analyse the same mixtures using a standardised method with a common column and gradient. The **HE** class covered here uses this method.
3. **Laboratory-specific method:** each laboratory also analyses the samples using its routine in-house protocol; these data are used elsewhere in the study.

### Study at a glance

| Item | Description |
|---|---|
| Laboratories | **4** — Afekta, Cembio, HMGU, ICL |
| Standard mixtures | **83** |
| Distinct compounds | **1,242** (skeleton level); 1,293 when stereochemistry is considered |
| Panel size per mixture | 2–20 compounds (median: 15) |
| Chemical classes | HE, FE, Others (five exposome panels) |
| Acquisition | HUMAN reference method (reverse phase, all laboratories) and laboratory-specific methods (Afekta: in-house RP and HILIC) |

| Chemical class | Mixtures | Compounds* |
|---|---:|---:|
| **HE** — Human Endosome | 19 | 347 |
| **FE** — Food Exposome | 28 | 432 |
| **Others** — Chemical / Plant / Eukaryotic / Microbiota Exposome | 36 | 488 |
| **Total** | **83** | **1,242 distinct** |

\*Some standards occur in more than one class. Therefore, the class-specific counts overlap and sum to more than the number of distinct compounds.

> **This branch contains the fully automated library-building workflow.** It starts from preprocessed data, annotates MS2-bearing features with SIRIUS / CSI:FingerID, and records the provenance of the resulting annotations without manual curation. The **semi-automated, expert-curated annotation workflow** and the **downstream cross-laboratory reproducibility analysis** are maintained in the `semi-automated-and-downstream` branch, which has its own README.
>
> Current coverage is limited to the **HE** chemical class. The same pipeline is intended to be applied to FE and Others.

---

## Project structure and workflow

The workflow is organised into three numbered folders and is intended to be run in sequence:

1. preprocess the raw mass-spectrometry data;
2. annotate MS2-bearing features with SIRIUS / CSI:FingerID;
3. assemble the annotations and their provenance for spectral-library generation.

```mermaid
flowchart LR
    subgraph "1. Preprocessing"
        A[Raw mzML] --> B{XCMS peak picking}
        B --> C[Spectra and MS2 scans]
    end

    subgraph "2. All-MS2 SIRIUS / CSI:FingerID annotation"
        C --> G{Group MS2<br/>20 ppm / 15 s}
        G --> P[Primary pass<br/>per-laboratory representative]
        G --> S[Secondary pass<br/>single richest scan]
        P --> U{Union}
        S --> U
        U --> R[sirius_full_*.csv<br/>ranked candidates]
    end

    subgraph "3. Library generation"
        R --> LIB[spectral_library_provenance.xlsx]
    end

    style C fill:#ccf,stroke:#333,stroke-width:2px
    style U fill:#cfc,stroke:#333,stroke-width:2px
    style LIB fill:#ffc,stroke:#333,stroke-width:2px
```

### 1. Preprocessing (`1_preprocessing/`)

**Goal:** convert raw data into processed `xcms` and `Spectra` objects.

- `generic_preprocessing.qmd` is the template preprocessing script. `setup.R` loads the required packages and shared definitions.
- `standards.xlsx` and `NAPS_info.xlsx` contain the MetaSci panel information (per-mixture spike-in composition, InChIKeys, and neutral masses) and NAPS anchor details.
- The laboratory folders (`afekta`, `cembio`, `hmgu`, and `icl`) each contain an `HE` subfolder for the standardised reference method. These folders include the laboratory-specific `preprocessing_script.qmd`, the `seq_pos.xlsx` and `seq_neg.xlsx` sequence tables, and `naps.csv`.

Raw mzML files and large `Spectra` objects are not tracked in Git (see [What is and is not included in the repository](#what-is-and-is-not-in-the-repository)).

### 2. All-MS2 SIRIUS / CSI:FingerID annotation (`2_annotation/sirius_all_ms2/`)

**Goal:** annotate every MS2-bearing feature from every laboratory with SIRIUS / CSI:FingerID, without cross-laboratory consensus or manual curation.

#### Annotation workflow

`sirius_annotation_all_ms2_pg.qmd` is the annotation workflow. All laboratories use the same grouping step: MS2 scans are grouped by precursor m/z within 20 ppm and then split when the retention-time gap exceeds 15 seconds. This produces one feature per precursor peak; the representative precursor m/z is the median m/z of the feature.

Each feature is annotated in two passes, and the results are combined:

| Pass | Scans supplied to SIRIUS / CSI:FingerID |
|---|---|
| **Primary** | The laboratory-specific representative, as described below |
| **Secondary** | The single richest scan, used for every laboratory as a common baseline |

A compound is considered recovered if either pass identifies it. Neither pass is a superset of the other.

#### Primary-pass strategy by laboratory

| Laboratory | Primary representative | MS1 isotope pattern | Preprocessing step |
|---|---|---|---|
| **Afekta** | Richest scan per collision energy (approximately 3 spectra) | Yes | None |
| **Cembio** | All scans (maximum 40) | Yes, from a separate MS1 injection | Attach the isotope pattern (see below) |
| **ICL** | All scans (maximum 40) | Yes | Re-derive precursor m/z with `estimatePrecursorMz()` because the Waters mzML value is unreliable |
| **HMGU** | Single richest scan | Yes | Precursor-abundance filter (`prec_thr = 300`, maximum across the feature's scans) |

**Cembio MS1 data:** the MS2 injection does not contain a usable isotope pattern. A separate MS1 injection, acquired 55 days apart, is therefore used; no retention-time correspondence is assumed. The isotope pattern is searched for each feature within its own retention-time window and retained only when the M+1 peak is genuinely present.

SIRIUS / CSI:FingerID is run through **RuSirius**. Per-laboratory, per-mixture output files are written to:

```text
results/<pass>/sirius_full_<lab>_mix_<mix>.csv
```

These files contain ranked structure candidates with CSI:FingerID and COSMIC scores. The `results/` directory is not tracked by Git.

#### Supporting files

- **`run_cluster_standalone.R`** — self-contained cluster runner for the annotation workflow. It discovers the `<lab>/<class>/` data directories located alongside the script, accepts upper- or lower-case laboratory directory names, and reads the SIRIUS password from the `SIRIUS_PASSWORD` environment variable. The password is not hard-coded.
- **`results_summary.qmd`** — recovery report showing how many of the 20 spike-in standards in each mixture are recovered by SIRIUS / CSI:FingerID at any rank, by laboratory and pass. The semi-automated curated workflow is used as a comparison reference. The report also documents the Cembio MS1 rescue and the HMGU group-2 vial mislabel. It can render from a fresh clone using committed data; the HMGU vial-mislabel section additionally requires the raw HMGU mzML file.
- **`reference/*_lab_annotations_sirius_curated.xlsx`** — semi-automated curated annotations, included only as the comparison baseline for `results_summary.qmd`. The curation workflow itself is maintained in the other branch.
- **`build_render_bundle.R`** and **`recovery_bundle.csv`** — reproducible builder script and committed summary data that allow `results_summary.qmd` to render its recovery tables without the untracked `results/` CSV files. Re-run the builder whenever the annotation results change. The HMGU vial-mislabel figures are recalculated by the Quarto document from the raw HMGU mzML file and are skipped if that file is unavailable.

### 3. Library generation (`3_library_generation/`)

**Goal:** convert the SIRIUS / CSI:FingerID annotations into the spectral-library input produced by this branch.

`build_spectral_library_provenance.R` reads the annotation CSV files from `results/` and writes `spectral_library_provenance.xlsx`. This workbook contains a per-compound provenance table (laboratory, mixture, pass, ranks, and scores), linking each library entry to the acquisition from which it originated. It is the input used for assembling the spectral library.

---

## Reproducing the results summary

The recovery tables use committed data only:

- `1_preprocessing/standards.xlsx`;
- the four workbooks in `2_annotation/sirius_all_ms2/reference/`;
- `2_annotation/sirius_all_ms2/recovery_bundle.csv`.

A fresh clone can therefore render the recovery tables using `readxl`, `knitr`, and `ggplot2`.

The HMGU vial-mislabel section also recalculates evidence from the raw HMGU mzML file and requires the `Spectra` package stack. If that mzML file is unavailable, this section is skipped while the remainder of the report can still be rendered.

Run:

```bash
quarto render 2_annotation/sirius_all_ms2/results_summary.qmd
```

To regenerate the render-bundle CSV files from a local `results/` directory (and the HMGU mzML file), run:

```bash
Rscript 2_annotation/sirius_all_ms2/build_render_bundle.R
```

---

## What is and is not included in the repository

**Tracked:** analysis code (`.qmd` and `.R` files); panel metadata (`standards.xlsx` and `NAPS_info.xlsx`); laboratory sequence tables; semi-automated curated reference workbooks; render-bundle CSV files; and the `spectral_library_provenance.xlsx` output.

**Not tracked (local files):**

| Pattern | Reason |
|---|---|
| `*.mzML`, `*.raw`, `*.wiff`, `*.d/` | Raw instrument data. Obtain these files from the original acquisitions or the relevant data provider. |
| `2_annotation/sirius_all_ms2/results/` | Per-laboratory SIRIUS / CSI:FingerID annotation CSV files and `.sirius` project files. The panel-relevant summary is committed in the render bundle, and the full table is written to `spectral_library_provenance.xlsx`. |
| `*.html`, `*_cache/`, `.quarto/` | Rendered reports and caches. Recreate them by rendering the Quarto documents. |
| `*.RData`, `*.rds` | `Spectra` objects and pipeline caches generated from the raw mzML data. |
| `run_sirius_cluster.R` | Local cluster runner that may contain the SIRIUS password. Keep it out of the repository; use `run_cluster_standalone.R` with `SIRIUS_PASSWORD` instead. |

A fresh clone contains the analysis code, panel metadata, and the files required to render `results_summary.qmd`. Re-running the SIRIUS / CSI:FingerID annotation workflow requires the raw mzML files (available locally or from the data provider) and a SIRIUS login.

---

## Package and workflow information

**Project title:** Building the HUMAN Ring Trial MS/MS spectral library  
**Version:** 0.1.0  
**R requirement:** R (>= 4.4.0)  
**License:** MIT  
**Encoding:** UTF-8

**Authors:**

- Andres Martinez Bilesio — a.martinez@uni-jena.de
- Philippine Louail — philippine.louail@uni-jena.de
- Johannes Rainer — johannes.rainer@eurac.edu

**Description:** Reproducible workflows for processing mass-spectrometry data from the HUMAN Ring Trial and generating spectral libraries and `compDb` objects.

**R package imports listed in the project metadata:** `CompoundDb`, `Spectra`, `AnnotationFilter`, `readxl`, `RSQLite`, `dplyr`, `stringr`, `purrr`, and `tibble`.

## Library-generation workflow

The repository contains the code and metadata required to reproduce the spectral-library generation workflow used for the HUMAN Ring Trial. The workflow is based on the RforMassSpectrometry ecosystem and operates on mzML input files supplied separately from this repository.

### Requirements

- R (version 4.4.0 or later);
- RStudio, or another R environment capable of running Quarto;
- Quarto;
- the R and Bioconductor packages specified by the project;
- access to the required HUMAN Ring Trial mzML files.

### Installation and environment setup

Clone the repository and open the project in RStudio. Restore the R environment with:

```r
renv::restore()
```

This installs the package versions recorded in `renv.lock`.

### Configure the data location

Open `3_library_generation/ring_trial_library_building.qmd` and set the path to the top-level data directory:

```r
data_dir <- "PATH/TO/HUMAN_RING_TRIAL_DATA"
```

For example:

```r
data_dir <- "D:/HUMAN_Ring_Trial_Data"
```

The mzML files are not stored in this GitHub repository. Users must obtain the required data separately. See [Data description and availability](#data-description-and-availability) for the expected directory structure and information about access.

### Provenance file

The expected mzML filenames and associated metadata are documented in:

```text
3_library_generation/spectral_library_provenance.xlsx
```

The provenance table provides the information needed to associate each sample with its laboratory, filename, and polarity.

### Running the workflow

After configuring the input data location, open `3_library_generation/ring_trial_library_building.qmd` and render it. According to the workflow description, the document:

1. reads the provenance metadata;
2. locates the corresponding mzML files;
3. processes the mass-spectrometry data;
4. generates the required spectral-library objects;
5. generates the corresponding `compDb` output.

The exact outputs depend on the workflow version and configuration.

Package versions are recorded using `renv`. To recreate the project environment, run `renv::restore()` as shown above. The repository intentionally separates code and metadata from the large mzML input files.

---

## Data description and availability

### Input data and expected directory structure

The HUMAN Ring Trial mzML files are not included in this repository because of their size and data-distribution considerations. Users must have access to the mzML files used by the analysis.

The top-level data directory is configured locally using `data_dir`, as described above. The expected directory structure is:

```text
data_dir/
├── AFEKTA/
├── CEMBIO/
├── HMGU/
├── ICL/
└── AUTH/
```

### File provenance

The workflow uses the provenance workbook to locate the corresponding mzML files and associate them with the relevant laboratory and polarity. The project directory and provenance file can be defined in R as follows:

```r
project_dir <- "PATH/TO/PROJECT_DIR"

library_dir <- file.path(
    project_dir,
    "3_library_generation"
)

provenance_file <- file.path(
    library_dir,
    "spectral_library_provenance.xlsx"
)
```

### Data availability by laboratory

The following accessions and status values are reproduced from the project information supplied for this README. Please verify the accessions, assay names, public-status values, and links before publishing.

| Laboratory | MTBLS ID / request ID | Public status | Link |
|---|---|---:|---|
| AFEKTA | MTBLS14343 | TRUE | [MetaboLights MTBLS14343](https://www.ebi.ac.uk/metabolights/MTBLS14343) |
| CEMBIO | REQ20251003213571 | FALSE | — |
| HMGU | MTBLS15694 | FALSE | [MetaboLights MTBLS15694](https://www.ebi.ac.uk/metabolights/MTBLS15694) |
| ICL | MTBLS14274 | FALSE | [MetaboLights MTBLS14274](https://www.ebi.ac.uk/metabolights/MTBLS14274) |
| AUTH | Not specified | FALSE | — |

If the mzML files are publicly available, provide the corresponding repository, accession numbers, and download instructions. If access is restricted, users should obtain permission from the data provider before attempting to reproduce the workflow.
