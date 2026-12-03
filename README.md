# Klebsiella pneumoniae resistance and virulence convergence

Code for prospective genomic prediction of resistance and virulence convergence in 8,318 *Klebsiella pneumoniae* genomes: Mash deduplication, HyperTraPS evolutionary accumulation modelling, temporal validation, robustness analyses, and sequence-type-adjusted plasmid-context analysis.

## Requirements

Python 3.11, R 4.6.1.

```bash
pip install -r requirements.txt
```

R packages: `pROC` 1.19.1, `phangorn` 2.12.1, `data.table` 1.18.6.1, `dplyr`, `readr`.

| Tool | Version |
|---|---|
| NCBI datasets CLI | 18.36.0 |
| Kleborate | 3.2.4 |
| Mash | 2.3 |
| HyperTraPS-CT (`hypertraps.ce`) | commit 49b0a88 |
| abricate | 1.4.0 |
| CARD database | 2026-04-03 |
| PlasmidFinder database | 2026-04-03 |
| MOB-suite | 3.1.9 |

HyperTraPS-CT is built in `hypertraps-ct/`; scripts read and write `hypertraps-ct/Data`. Run all scripts from the repository root, or set `KP_BASE_DIR`.

## Pipeline

**1. Download and genotype.** Assemblies and BioSample collection dates from NCBI, genotyping with Kleborate. `data_download_and_genotype.py`, `data_cohort_overview_plots.py`.
Output: `kp_pull_20k/kp_metadata_FULL.csv`, `kp_pull_20k/03_download_manifest.csv`.

**2. Mash deduplication.** 15,764 genomes reduced to 9,108 representatives (single linkage, distance 0.0003).

```bash
tail -n +2 kp_pull_20k/03_download_manifest.csv | cut -d',' -f2 | tr -d '\r' \
  | sed "s|^|$(pwd)/|" > mash_test/paths_all.txt
mash sketch -o mash_test/sketch_full -l mash_test/paths_all.txt -p 8
mash triangle mash_test/sketch_full.msh > mash_test/distances_full.tsv
python3 data_mash_dedup.py \
  --triangle mash_test/distances_full.tsv \
  --threshold 0.0003 \
  --out mash_test/representative_genomes.txt
```

**3. Deduplicated metadata.**

```python
import pandas as pd
df = pd.read_csv('kp_pull_20k/kp_metadata_FULL.csv')
manifest = pd.read_csv('kp_pull_20k/03_download_manifest.csv')
manifest['path'] = manifest['path'].str.strip()
with open('mash_test/representative_genomes.txt') as f:
    rep_paths = set(line.strip() for line in f)
rep_acc = set(manifest[manifest['path'].isin(rep_paths)]['assembly_accession'])
df[df['genome_id'].isin(rep_acc)].to_csv('kp_pull_20k/kp_metadata_FULL_dedup.csv', index=False)
```

**4. Character matrix.** 8,318 genomes, 20 characters (14 resistance classes, 6 virulence loci). `data_select_resistance_characters.py` sets the resistance characters from prevalence.

```bash
python3 data_build_character_matrix.py \
  --csv kp_pull_20k/kp_metadata_FULL_dedup.csv \
  --manifest kp_pull_20k/03_download_manifest.csv \
  --genome-list mash_test/representative_genomes.txt \
  --outdir phase3_out
```

Output: `phase3_out/character_matrix.csv`.

**5. Tree and acquisition events.** Neighbour-joining tree from Mash distances, Fitch parsimony ancestral state reconstruction.
`tree_build_and_acquisition_events.R`, `tree_flag_acquisition_events.R`, `tree_make_figure.py`.

**6. Temporal split and baselines.** TRAIN ≤2017, VALIDATE 2018 to 2020, TEST 2021 to 2022.
`data_temporal_split_analysis.py`, `baseline_lineage_models.py`, `baseline_fair_comparison.R`, `baseline_within_state_comparison.R`, `baseline_cv_seed_sweep.R`.

**7. HyperTraPS.** Flags: `--length 4 --kernel 5 --model 1`, 3 seeds.
- Full data: `model_build_hypertraps_input.py` writes `kp-full-data-20char.txt`, labels `kp_full_run_model1_s{0,1,2}`.
- Train only: `eval_build_train_input.py` writes `kp-train-data-20char.txt`.
- Synthetic recovery and null control: `model_synthetic_recovery_test.py`.
- Seed agreement and burn-in: `model_compare_seeds.py`, `model_burnin_trimmed_bubbles.py`.

**8. Evaluation.** `eval_build_outcome_tables.R`, `eval_score_lineages.R`, `eval_paired_comparison_vs_baseline.R`, `robustness_delong_confidence_intervals.R`, `make_figure4.py`.

**9. Robustness.** 3 seeds each.
- Lineage holdout: `robustness_lineage_holdout_split.R`, `robustness_lineage_holdout_train_input.py`, `robustness_lineage_holdout_run_model.sh`.
- Geographic holdout: `robustness_geo_country_diagnostic.R`, `robustness_geo_holdout_split.R`, `robustness_geo_holdout_train_input.py`, `robustness_geo_holdout_run_model.sh`.
- Pooled scoring and re-scoring: `robustness_score_holdouts_pooled.R`, `robustness_verify_holdout_arms.py`.
- Subsampling (`phase9_subsample_out/`): `robustness_subsample_train_input.py`, `robustness_score_subsampling.R`.
- Coarse 15-character model (`phase9_coarse_out/`): `robustness_coarse_virulence_input.py`, `robustness_score_character_set.R`.
- Assembly QC: `robustness_assembly_qc.py`.

**10. Genomic context.** abricate (CARD, PlasmidFinder), MOB-suite, sequence-type-adjusted association tests.
`plasmid_run_abricate.sh`, `plasmid_run_mob_suite.sh`, `plasmid_consolidate_mob_results.py`, `plasmid_fuse_master_table.py`, `plasmid_localize_amr_genes.py`, `plasmid_validate_bla_mapping.py`, `plasmid_association_analysis.py`, `plasmid_make_figures.py`.

**11. Current lineage shortlist and stress tests.** `risk_current_lineage_shortlist.py`, `robustness_stress_tests.py`. Both use `shared_lib.py`.

## Demonstration

`demo/` contains a notebook on a small synthetic dataset (data checks, chronological split, baseline evaluation). Its outputs are not research results.

## Data availability

Genome assemblies are available from NCBI. The 8,318 accessions are listed in `accessions_8318.txt`.

## License

MIT.
