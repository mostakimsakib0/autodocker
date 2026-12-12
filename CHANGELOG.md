# Changelog

## Unreleased

### Changed
- **Consensus scoring compared two near-identical functions.** Until now `--consensus` re-docked with SMINA's
  default scoring function, which is the Vina scoring function. On the same pose the two agree at
  Spearman rho 0.989 (mean difference 0.06 kcal/mol, 40 FDA drugs against 1HSG), so the reported
  rho mostly measured search reproducibility, not independent agreement between two scoring
  functions. **Historical Vina-vs-SMINA rho values (the report's "Scorer Agreement" section and the
  `# Global scorer agreement` line in `consensus_ranking.csv`) should not be cited as independent agreement.**
- The Scorer Agreement text and the `consensus_ranking.csv` footer now say what was compared and
  warn when SMINA's default scoring is used. The report metadata records the consensus mode and the
  SMINA scoring function.
- A `--consensus` run with SMINA's default scoring now logs a warning saying the same.

### Added
- `--consensus-mode {redock,score}` (default `redock`): `score` scores each ligand's best Vina pose with
  `smina --score_only` instead of a second search (about 0.07 s versus about 20 s per ligand in our test).
- `--smina-scoring {default,vinardo}` (default `default`). With `vinardo` the consensus value is the mean of
  each scorer's rank fraction (rank / n), because vinardo scores are not on the Vina scale. With
  `default` the consensus is still the mean of the two raw scores, so existing results stay comparable.
- Both options require `--consensus`; they are rejected with `--smina-only`, and `score` is rejected with
  flexible docking.

### Fixed
- **`--cluster-poses`, `--rmsd-threshold` and the report's "Pose Clustering" section did nothing.** Clustering only
  read per-pose files named `<name>_pose_*.pdbqt`, which the pipeline never writes, so `pose_clusters.json` was
  always `{}` and the report section was empty. It now clusters the models of each ligand's multi-model
  `<name>_out.pdbqt` (affinity from `REMARK VINA RESULT`, flexible-residue blocks excluded). Per-pose files, if you
  supply them, still take precedence. `pose_clusters.json` and the report section are therefore no longer empty.
