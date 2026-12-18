# Pre-registration: four claims from the cell-state notes, tested on CD4 T cell activation data

Status: written on 2026-12-18, BEFORE any of the data has been examined.
Any change made after looking at the data goes in the DEVIATIONS section at the bottom, with the reason.

## Dataset

Soskic et al. 2022, Nature Genetics (Cytoimmgen, Wellcome Sanger Institute). Human CD4+ T cells from 119 healthy donors, naive and memory, profiled resting and at 16h, 40h and 5 days after activation.

Files (trynkalab.sanger.ac.uk):
- resting cells
- stimulated "highly active" cells at 16h, 40h, 5d
- stimulated "lowly active" cells (all time points in one file)

Important: the 16h/40h/5d files contain only the highly active cells. Test 4 needs the lowly active cells too, otherwise we would be selecting on the outcome.

## Claims being tested (from the notes)

1. "Same cell, same DNA, different states" (One Cell, Many Lives)
2. A memory cell is "quieter again, but fundamentally changed" (One Cell, Many Lives)
3. A memory cell is "ready to respond faster than it ever could before" (One Cell, Many Lives)
4. A state change happens when "enough of the system changed together to produce a new collective condition" (The Cell Is Never Just Sitting There)

## Shared definitions

- Identity: naive (TN) vs memory (TM), from the dataset's own metadata.
- State: position in PCA space (first 30 PCs) on log-normalized expression, using genes shared across the files used.
- Activation score: mean expression of an activation gene signature (scanpy `score_genes`). The signature is the top 100 genes rising from resting to 40h in BOTH naive and memory cells. It is derived on a random half of donors (seed 731) and all tests are scored on the other half, so the signature is not circular.
- Uncertainty: 95% confidence intervals by bootstrapping over donors, not cells.
- Four primary tests, alpha = 0.0125 (Bonferroni). Effect sizes are reported alongside every p-value.

## Test 1: state change vs donor (genome) difference

For each donor and cell type with both resting and 40h cells:
- d_state = distance between that donor's resting centroid and 40h centroid in PC space
- d_donor = median distance between that donor's resting centroid and the resting centroids of other donors
- R = d_state / d_donor

Also: variance in PCs 1-10 explained by condition (type x time point) vs by donor.

Prediction: median R >= 2 in both cell types, and condition explains more PC variance than donor.
Counts against the claim: median R < 1 (donor differences exceed the state change).
If 1 <= R < 2: "different states" is supported, "radically different" is not.

## Test 2: quiet but changed (naive vs resting memory)

Prediction (a): resting naive and resting memory both score low on activation (Cohen's d >= 1 against 40h cells).
Prediction (b): a classifier on the full state (30 PCs, logistic regression, leave-donor-out cross-validation) separates resting naive from resting memory with AUC >= 0.90, while a classifier using the activation score alone has AUC <= 0.65.
Counts against the claim: AUC_full - AUC_activity < 0.15.

Note: naive and memory cells are known to differ, so this test is close to a sanity check. It is included because it checks that "level of activity" and "state" are different things in this data.

## Test 3: memory cells respond faster

For each donor with both types at 16h (all stimulated cells, highly + lowly active): the fraction of cells whose activation score exceeds the 95th percentile of resting cells of the SAME type.

Prediction: the fraction is higher in memory than in naive, across donors (paired Wilcoxon, p < 0.0125, and the direction holds in most donors).
Counts against the claim: no difference, or naive >= memory.

## Test 4: tipping point (switch-like vs graded)

At 16h, within each cell type, on the activation score, using all stimulated cells (highly + lowly active):
- Hartigan dip test for bimodality
- 1 vs 2 component Gaussian mixture, compared by BIC
- Ashman's D for separation of the two components

Prediction: at 16h all three indicate bimodality (dip p < 0.0125, BIC prefers 2 components by > 10, Ashman's D > 2), while resting and 5d cells do not.
Technical control: repeat after regressing out the number of genes detected. The early activation cells are reported to express far fewer genes, so a depth artifact is a real risk. The conclusion holds only if bimodality survives the control.
Counts against the claim: unimodal at 16h, or bimodality disappears after the control. Then activation in this data looks graded, not switch-like.
Caveat even if supported: asynchronous timing or mixed subpopulations (for example regulatory T cells) can also create two peaks. Bimodality is consistent with a threshold, but does not prove one.

## Known limitations (stated in advance)

- The transcriptome is a partial readout of "everything happening in the cell". These tests measure expression-level state only.
- The memory cells here are resting blood memory cells that were re-stimulated. They were not followed through infection, so the full naive -> effector -> memory story is not tested.
- Tests 1-3 mostly replicate known biology. Their value is that the notes' claims are stated, tested and reported honestly.
- The processed files contain highly variable genes only. This may limit later organelle-level analysis (Test 5, not part of this pre-registration).

## Out of scope

Malignancy, tissue-scale coherence, and organelle convergence (Test 5, to be pre-registered separately if the full gene matrix is used).

## DEVIATIONS

(none yet)
