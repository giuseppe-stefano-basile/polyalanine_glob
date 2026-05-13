# Capped ALA15 NPBC/PBC Force Comparison

This repo prepares and runs a small neutral capped alanine helix,
`ACE-(ALA)15-NME`, with MACE-OFF2023 in LAMMPS. It compares raw MACE solute
forces in:

- `NPBC`: `R=20 A` spherical cavity, frozen external R20 bias, standard R20 VDW parameter file.
- `PBC`: `40 A` periodic cube, the minimum direct comparison box for the `R=20 A` cavity.

All runtime paths are taken from `configs/leonardo.env` and passed to LAMMPS as
absolute paths. The scripts do not infer inputs from the current working
directory.

## Configure On Leonardo

Edit `configs/leonardo.env` after copying the repo to Leonardo:

- `REPO_ROOT`: absolute path to this repo on Leonardo.
- `SLURM_ACCOUNT`: your project account.
- `NPBC_GAU_FILE`: absolute path to your actual optimized R20 bias on the cluster.
- `MACE_MODEL_FILE`: keep the bundled model path or point to your cluster model.

Optional sanity check after editing:

```bash
bash scripts/preflight.sh
```

The standard VDW parameter file is bundled at:

```text
assets/bias/vdw_parameter_R20_standard.dat
```

## Run Order

Use the wrapper so Slurm gets account/output paths from the config:

```bash
bash scripts/submit.sh npt
bash scripts/submit.sh npbc-eq
bash scripts/submit.sh pbc-eq
```

Then repeatedly submit production chunks until completion markers appear:

```bash
bash scripts/submit.sh npbc-chunk
bash scripts/submit.sh pbc-chunk
```

Each production chunk advances from the newest numbered restart in
`runs/{npbc,pbc}/restarts/`. Defaults are `250000` steps per chunk and
`5000000` total steps, with sbatch wall time set to `23:30:00`.

## Outputs

- Raw solute forces:
  - `runs/npbc/chunks/chunk_*/npbc_raw_forces.dump`
  - `runs/pbc/chunks/chunk_*/pbc_raw_forces.dump`
- All-atom chunk trajectories:
  - `runs/npbc/chunks/chunk_*/npbc_all_atoms.dump`
  - `runs/pbc/chunks/chunk_*/pbc_all_atoms.dump`
- Completion markers:
  - `runs/npbc/NPBC_PRODUCTION_COMPLETE`
  - `runs/pbc/PBC_PRODUCTION_COMPLETE`

Summarize raw solute force dumps after chunks finish:

```bash
python scripts/analyze_raw_solute_forces.py --repo-root /absolute/path/to/Alanine_polypeptide
```

## Optional Local Regeneration

The capped ALA15 helix PDB is included. To regenerate it on a machine with
Amber `tleap`:

```bash
REPO_ROOT=/absolute/path/to/Alanine_polypeptide bash scripts/build_ala15_helix.sh
```
