# bulkexperiment

S4 container class `BulkExperiment` and all data processing methods for bulk multi-omic cancer cohort analysis. This package is the processing engine of the HaifengPackages system.

## Role in the Pipeline

```
utiltools
    └── assay
         └── bulkexperiment  <-- YOU ARE HERE
              └── analysis
```

`bulkexperiment` defines the `BulkExperiment` S4 class, which holds all assay data for a cohort in ~20 typed slots, along with patient and sample metadata. All QC, normalization, batch correction, secondary assay derivation, and cohort subsetting operations live here as `update*()` methods.

## The BulkExperiment Class

```
BulkExperiment
├── project / experiment_name     — identifiers
├── patient_info                  — data.frame, one row per patient (Patient_ID, clinical cols)
├── sample_info                   — data.frame, one row per sample (Sample_ID, Patient_ID, Assay, ...)
├── columns_for_biofunctional_id  — character vector defining the functional sample identity
├── Typed assay slots:
│   ├── snp_assay                 RawAssay / DerivedAssay
│   ├── indel_assay               RawAssay / DerivedAssay
│   ├── snp_indel_assay           DerivedAssay (merged SNP+INDEL in tool format)
│   ├── cnv_assay                 RawAssay / DerivedAssay
│   ├── purity_assay              RawAssay
│   ├── mRNA_assay                RawAssay / DerivedAssay
│   ├── fusion_assay              RawAssay / DerivedAssay
│   ├── mdl_assay                 RawAssay
│   ├── icf_assay                 DerivedAssay (immune cell fractions, 14-method consensus)
│   ├── activity_assay            DerivedAssay (TF/protein activity, VIPER)
│   ├── pathway_activity_assay    DerivedAssay (pathway activity, PROGENy)
│   ├── lr_activity_assay         DerivedAssay (ligand-receptor activity, BulkSignalR)
│   ├── gs_assay                  DerivedAssay (gene-set scores, ssGSEA/GSVA)
│   └── ... additional slots
├── contingen_table               — sample x assay coverage (TRUE/FALSE)
├── meta_table                    — full merged metadata
├── activeassays_table            — pivot by biofunctional IDs
└── log                           — character vector; all update*() calls append here
```

## Processing Methods

All `update*()` methods follow the same signature shape: `update*(obj, ..., log = "description")` and return the modified `obj`.

### Quality Control

| Method | Input | Key params | Adds to sample_info |
|---|---|---|---|
| `updateSampleLowExpressionPCT()` | mRNA_assay (raw) | `low_expression_cutoff`, `low_expression_pct_outlier_factor` | `PCT_low_expression`, `Estimate_purity`, `Estimate_ImmuneScore`, `mRNAsi` |
| `updateSamplePurity()` | purity_assay | — | `cellularity`, `ploidy` |

### Core Assay Processing

| Method | Input | Key params | Output |
|---|---|---|---|
| `updateProcessedmRNA()` | mRNA_assay raw | `batch_factors`, `remove_batch_method`, `log2`, `filter_low_expression` | Processed mRNA + UMAP SVGs (before/after batch correction) |
| `updateProcessedSNP()` | snp_assay raw | 22 filter params (MQ, LODT, tumor_f, coverage, VAF, etc.) | Filtered SNPs + `traced_mutect.txt` |
| `updateProcessedINDEL()` | indel_assay raw | SNP filters + deletion length, homopolymer, repeat | Filtered INDELs + trace file |
| `updateProcessedSNPINDEL()` | processed SNP + INDEL | `target = c("maftools","mutsig2cv","pynbs")` | `snp_indel_assay` in tool format |
| `updateProcessedCNV()` | cnv_assay + purity_assay | — | ISAR purity/ploidy-corrected CNV segments |

### Secondary Assay Derivation

These all require a processed `mRNA_assay`. They are independent and can be run in parallel.

| Method | Output assay | Speed | Method details |
|---|---|---|---|
| `updateICFAssay()` | `icf_assay` | Slow (hours) | 14-method consensus immune deconvolution |
| `updateActivityAssay()` | `activity_assay` | Medium-slow | VIPER or decoupleR TF/protein activity |
| `updatePathwayActivityAssay()` | `pathway_activity_assay` | Medium | PROGENy or decoupleR pathway activity |
| `updateLRActivityAssay()` | `lr_activity_assay` | Slow | BulkSignalR ligand-receptor activity |
| `updateGSAssay()` | `gs_assay` | Medium | ssGSEA or GSVA gene-set scores |
| `updateSignatureActivityAssay()` | any named DerivedAssay slot | Varies | Generic activity scores via decoupleR/VIPER/PROGENy |

### Metadata and Subsetting

| Method | Description |
|---|---|
| `updateContingeMetaActivessaytable()` | Builds `contingen_table` (coverage), `meta_table`, and `activeassays_table`. Always run before subsetting. |
| `subsetExperiment(obj, query, compact)` | SQL-query-based sample subsetting via in-memory RSQLite. `compact = TRUE` keeps only patients with all selected assays. |
| `saveExperiment(obj, output_dir, ...)` | Writes the full experiment to disk (patient_info, sample_info, log, and all assay data). |

## Installation

```r
# Install dependencies first
devtools::install("utiltools")
devtools::install("assay")
devtools::install("bulkexperiment")

# For interactive development:
devtools::load_all("bulkexperiment")
```

## Basic Usage

```r
library(BulkExperiment)

# Construct the container
exp <- new("BulkExperiment",
    project                      = "MyProject",
    experiment_name              = "cohort_v1",
    patient_info                 = patient_df,
    sample_info                  = sample_df,
    columns_for_biofunctional_id = c("Patient_ID", "Timepoint", "Tissuesite"),
    snp_assay    = snp_raw,
    indel_assay  = indel_raw,
    cnv_assay    = cnv_raw,
    purity_assay = purity_raw,
    mRNA_assay   = rna_raw,
    fusion_assay = fusion_raw
)

# QC
exp <- updateSampleLowExpressionPCT(exp)   # REVIEW: plot PCT_low_expression
exp <- updateSamplePurity(exp)

# Exclude outlier samples before processing
exp <- subsetExperiment(exp, query = "PCT_low_expression < 0.7")

# Process core assays
exp <- updateProcessedmRNA(exp,
    batch_factors        = c("Batch", "Sequencing_center"),
    remove_batch_method  = "combat",
    log2                 = TRUE,
    filter_low_expression = TRUE
)
# REVIEW: open saved UMAP SVGs before continuing

exp <- updateProcessedSNP(exp)
exp <- updateProcessedINDEL(exp)
exp <- updateProcessedSNPINDEL(exp, target = "maftools")
exp <- updateProcessedCNV(exp)

# Derive secondary assays (independent; run after processed mRNA)
exp <- updateICFAssay(exp)
exp <- updateActivityAssay(exp)
exp <- updatePathwayActivityAssay(exp)
exp <- updateGSAssay(exp)

# Build metadata tables, then subset cohort for analysis
exp <- updateContingeMetaActivessaytable(exp)
# REVIEW: exp@contingen_table

exp_sub <- subsetExperiment(exp,
    query   = "Timepoint IN ('Baseline','TP2') AND Tissuesite='Primary'",
    compact = TRUE
)

# Save
saveExperiment(exp, output_dir = "results/cohort_v1", save_assays = TRUE, save_log = TRUE)
```

## Adding a New Assay Type

1. Add a `DerivedAssay` slot to the `setClass` call in `bulkexperiment/R/BulkExperiment.R`.
2. Add an `update*Assay()` method following the pattern of `updateICFAssay()`.
3. Add the slot name to `updateContingeMetaActivessaytable()` so it appears in coverage tracking.
4. Run `devtools::document("bulkexperiment")` to regenerate NAMESPACE.

## Dependencies

Internal: `assay`, `utiltools`

External: `AnnotationDbi`, `aracne.networks`, `BulkSignalR`, `decoupleR`, `dplyr`, `magrittr`, `org.Hs.eg.db`, `progeny`, `tibble`, `tidyr`, `viper`

## Author

Haifeng Zhu, MD Anderson Cancer Center (`zhuhf77@mdanderson.org`)
