# Open work for paper 2

Open items only. Design reasons and evidence are in
[`MODEL_NOTES.md`](MODEL_NOTES.md); how to run everything is in
[`README.md`](README.md).

- **Scenario analyses.** The surveillance-improvement scenarios of the paper are
  not run yet. They are the planned use of the stochastic cohort engine
  (`simulate_by_adherence()`), with the fitted parameters in `data/Parameters.csv`.
- **Stage-0 sojourn penalty.** The base keeps the centre of 16.2 months as an interim choice.
  Decide whether to keep it, drop the penalty, or re-derive the centre with the aetiology shift and the
  length-bias correction of the growth types. The stage-0 progression and
  sensitivity depend on this choice (MODEL_NOTES N-09, N-14;
  `data/nh_fit_sensitivity.csv`).
- **Bootstrap draws near the `p_B` bound.** Refit the draws with `p_B` close to
  1 from several starts, to see whether they belong to the local optimum that
  one of the 16 starts finds (MODEL_NOTES N-12).
- **Growth-type uncertainty in the intervals.** The intervals of `p_0`..`p_D`
  are conditional on the growth types. Propagate the uncertainty of the types
  into them, for example by a nested bootstrap (MODEL_NOTES N-14, N-15;
  `analysis/S1_bayesian_model.qmd`).
- **Owner and contact.** Name the owner of the paper and a contact for
  questions (to be named).
- **Onboarding check.** Follow the README from a fresh clone (clone, `git lfs
  pull`, `rig proj sync`, `run_all.R`) and fix what fails.
- **Manuscript figures and tables.** Map each figure and table of the final
  manuscript to the script that produces it, and add the mapping to the
  "Results and scripts" table in `README.md`.
- **Expert questionnaire.** Ask clinical experts about the growth types and
  about the adaptation of the growth data to cured hepatitis C (the shift).
