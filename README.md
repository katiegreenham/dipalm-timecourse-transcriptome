# DiPALM time-course transcriptomics chapter

This repository contains the data, R scripts, and figures for an R500 control-versus-cold example dataset in a *Methods in Molecular Biology* chapter on DiPALM. The protocol can be applied to other time-course comparisons; `R500` identifies this example, not a DiPALM requirement.

## Start here

Install R and `DiPALM` 1.3 or later from CRAN (`install.packages("DiPALM")`). DiPALM installs WGCNA as a dependency. Run commands from the repository root. The prepared `R500_DiPALM_input.csv` and `R500_sample_metadata.csv` let you start at quality control. To recreate these files from the supplied source object first, run `Rscript prepare_r500_dipalm.R`.

```sh
Rscript r500_sample_clustering.R
Rscript r500_clock_qc.R BraR500.05G351900 BraR500.09G068800
Rscript r500_full_power_diagnostic.R
Rscript r500_dipalm_full.R --iterations=10 --threads=4
Rscript r500_dipalm_clusters.R --iterations=10
Rscript r500_call_examples.R
Rscript r500_figure5_selected_clusters.R
```

The 10-iteration analysis is a teaching example. It requires significance in all 10 replicate shuffles and has coarser stability resolution than a 95-of-100 analysis. For biological interpretation, consider more iterations and assess call stability. A 100-iteration run can be requested with `Rscript r500_dipalm_full.R --iterations=100 --threads=4`. Choose `--threads` for the available machine; runtime and memory requirements depend on the input data and hardware. Full DiPALM results and iteration files are not included because of their size. The supplied 10-iteration cluster tables allow readers to explore downstream steps without repeating the full run.

## Optional cluster review and genotype comparison

The complete 10-iteration result RDS, if you generated it, contains the `patternCor` matrix needed to recalculate the kME cluster-similarity table:

```sh
Rscript r500_kme_merge_review.R
```

The derived similarity table and candidate pairs are already supplied. These scripts use those files and the supplied expression data:

```sh
Rscript r500_kme_dendrogram_figure.R
Rscript r500_kme_merge_example.R
Rscript r500_phase_grouping.R
```

The example merge changes cluster 71 labels to 57 in a **separate** CSV. The original assignments remain unchanged. The phase-grouping script summarizes one genotype; repeat the same steps for another genotype before comparing groups.

## Files

- `R500_DiPALM_input.csv`, `R500_sample_metadata.csv`: prepared expression matrix and matching sample information.
- `ExprsGenes.RData`, `prepare_r500_dipalm.R`, `R500_gene_id_map.csv`: source object, conversion script, and identifier map for the example.
- `R500_post_DiPALM_10_iterations/`: completed kME and kMed assignment tables, optional peak-change groups, and complete cluster-profile PDFs.
- `R500_kME_merge_review/`: cluster similarity, candidate pairs, and a separate illustrative merged assignment table.
- `figures/`: separate chapter figure files. Figures 2–6 have vector EPS exports with embedded fonts and PDF previews; Figure 1 is the current author-supplied PDF. Captions are in the manuscript. Figure 2 and Figure 6 have individually labeled A and B panels.

The R scripts use R500 file names and dimensions to document this worked example. For another dataset, update paths, expected sample counts, biological replicate labels, power choice, and any selected cluster identifiers before running them. Do not interpret cluster numbers as portable across runs.
