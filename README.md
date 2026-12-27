# zprep

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25596527.svg)](https://doi.org/10.5281/zenodo.25596527)

Fast, standalone Zig CLI & library for **mmCIF biological assembly expansion, structure cleaning, covalent unit unification, and missing-residue mapping**, built on `zbiokit-commons` (`prep`, `compress`, `thread`).

## Features

- **Full PDBx biological assembly expansion**: handles single operators (including non-numeric IDs `P`, `H`, `X0`, `X1`, `X2`), numeric ranges `(1-60)`, lists `(1,2,6,10)`, and Cartesian products `(X0)(1-60)` (`M_A * M_B` matrix composition), as well as `--assembly all` and `--assembly asym`.
- **Covalent unit unification across linked `asym_id`s**:
  - Assigns each expanded `(asym_id, oper)` copy a `subunit_id` and merges covalently bonded partners (e.g., N-linked glycans, covalent ligands, cyclic/branched sugars) via Union-Find into `covalent_unit_id` (all covalent links) and `same_type_unit_id` (same `entity_type` only).
  - Preserves coordination (`metalc`) and H-bond (`hydrog`) entries in `_struct_conn` without merging subunits.
  - Explicit `--merge-disulfides` toggle (default: off, keeping antibody H/L chains distinct while still recording disulfide bonds).
  - Maps both same-operator and cross-symmetry (`ptnr*_symmetry != '1_555'`) `_struct_conn` entries.
- **Explicit missing-residue tracking**: aligns observed coordinates against `_entity_poly_seq` to emit per-polymer `resolved_residues`, `missing_residues`, `coverage`, and N-term / internal / C-term `missing_spans` without injecting NaN dummy atoms into coordinate arrays.
- **Structure cleaning & selectable altloc conformer enumeration**:
  - Single-conformer altloc resolution (`--altloc auto|highest|all|none|<char>`).
  - `--altloc-expand by-id`: generates one conformer per unique altloc ID (`A`, `B`, `C`, ...) with automatic per-residue fallback (`auto` or `highest`) so residues lacking an ID are never dropped.
  - `--altloc-expand cartesian`: exact best-first K-best residue-site Cartesian enumeration ordered by descending joint occupancy ($\prod_i \mathrm{occ}_i$), capped safely by `--max-conformers` (default `64`) without combinatorial explosion, reporting exact saturated `total_combinations` and `truncated`.
  - `--prune-clashes` (cutoff `--altloc-clash-cutoff`, default `1.6` Å): prunes sterically clashing conformer combinations via `spatial.AutoGrid` (and adds an automatic `absent` state for partial-occupancy single-altloc groups that clash with another state, e.g. catalytic intermediate `2HHJ`).
  - Spatial hetero-overlap grouping (enabled by default; `--no-resolve-hetero` to disable): automatically merges distinct overlapping non-polymer/branched molecules in different `label_asym_id`s (e.g. competing ligands at the same pocket) into one mutually-exclusive variable site.
  - Microheterogeneity normalization (enabled by default; `--no-normalize-microhet` to disable): normalizes shared blank-altloc backbone `comp_id`s to the selected conformer's residue identity (e.g. `1EJG` residue 22 `PRO`/`SER`).
  - Output layouts: `--output-layout multi-model` (default: single multi-model mmCIF with `pdbx_PDB_model_num = 1..M` and `_zbiokit_conformer`) or `--output-layout split` (one `.cif[.gz]` per conformer).
  - Optional water/hydrogen/crystallization-aid removal (retains catalytic metals), `MSE -> MET` normalization, and symmetry-center duplicate non-polymer clash deduplication.
- **Real-PDB edge-case handling**:
  - `--assembly canonical` selects the highest-priority PDB biological assembly (`author_and_software_defined` > `author_defined` > `software_defined` > `complete ...`), plus `--max-atoms` / `--max-subunits` safety guards for giant capsids during batch runs.
  - `--remove-zero-occ` strips unobserved `occupancy <= 0.0` coordinates; summary reports `exp_method`, `resolution`, `zero_occ_atoms`, `is_ca_only`, and `unk_residues`.
  - `_pdbx_struct_mod_residue` parent mapping + `--normalize-mod-residues` (converts `SEP -> SER`, `TPO -> THR`, `PTR -> TYR`, `MLY -> LYS`, `MSE -> MET`, `PSU -> U`, etc. while stripping extra non-canonical heavy atoms).
  - Symmetry-axis water deduplication (`--no-dedup-waters` to disable), optional inter-subunit clash count (`--check-assembly-clashes`), cyclic peptide (`is_cyclic`) and BIRD/PRD (`_pdbx_molecule.prd_id`) annotations.
  - `--expand-models` expands multi-model NMR ensembles into separate models/files; automatic neutron H/D isotope deduplication within 0.3 Å (`--no-dedup-deuterium` to disable).
- **Transparent compression, BinaryCIF 0.3.0 & parallel batch**: reads `.cif`, `.cif.gz`, `.cif.zst`, `.cif.lz4`; writes `.cif`, `.cif.gz`, `.bcif`, or `.bcif.gz` (`--out-format cif|cif.gz|bcif|bcif.gz` or extension auto-detection); `--batch <dir>` or `--manifest <file>` runs LPT file-size-scheduled multithreading with `--shard-by-pdb`, `--stem-filename`, `--skip-existing`, `--fallback-asym` (clean fallback to asymmetric unit when `--max-atoms`/`--max-subunits` is exceeded), and automatic conformer fallback (`by_id` → `single`) when `--prune-clashes` prunes all combinations.

## Usage

```bash
# Inspect biological assemblies in an entry
zprep --info 1bev.cif.gz

# Expand first biological assembly, clean, and write prepared mmCIF + JSON summary
zprep 6vxx.cif.gz \
  --remove-waters --remove-hydrogens --remove-aids --mse-to-met \
  -o 6vxx_asm1.cif.gz --summary 6vxx_summary.json

# Expand a specific assembly (e.g. icosahedral capsid assembly 6)
zprep 1bev.cif.gz --assembly 6 -o 1bev_asm6.cif.gz

# Unify disulfide-linked chains (e.g. insulin or IgG2a antibody)
zprep 1igt.cif.gz --merge-disulfides --summary -

# Enumerate conformers by altloc ID (A, B, ...) into a multi-model mmCIF
zprep 1crn.cif.gz --altloc-expand by-id -o 1crn_conformers.cif --summary -

# Enumerate top-16 clash-free highest joint-occupancy combinations as split files
zprep 2hhj.cif.gz --remove-waters --altloc-expand cartesian --prune-clashes \
  --max-conformers 16 --output-layout split -o 2hhj_conf.cif.gz --summary -

# Parallel batch directory processing to sharded BinaryCIF (.bcif.gz) with resume & fallback
zprep --batch /path/to/mmcif_dir \
  --out-dir ./prepared_bcif --out-format bcif.gz \
  --assembly canonical --altloc-expand cartesian --prune-clashes \
  --max-conformers 8 --expand-models --max-atoms 500000 --fallback-asym \
  --shard-by-pdb --stem-filename --skip-existing \
  --summary-jsonl prepared_summary.jsonl --threads 8
```

## Output Annotations

Prepared mmCIF and BinaryCIF (`.bcif` / `.bcif.gz`) files include:
- `_zbiokit_prep`: assembly ID/details, resolution, conformer count/truncation, altloc/microheterogeneity/hetero-overlap/clash-pruning counts, and `fallback_asym` / `conformer_fallback` flags.
- `_zbiokit_conformer`: per-model conformer label, weight, atom count, and unit counts.
- `_zbiokit_subunit`: per-subunit table mapping `id`, `label`, `orig_asym_id`, `oper_id`, `entity_type`, `same_type_unit_id`, `covalent_unit_id`, `prd_id`, and `is_cyclic`.
- `_entity`, `_entity_poly`, `_entity_poly_seq`, and `_zbiokit_missing_span` (in `.bcif` exports): full polymer sequences and explicit missing-residue gaps for self-contained downstream repair.
- `_struct_conn`: normalized bond edges referencing expanded subunit labels.
- `_atom_site`: standard coordinates plus `zbiokit_subunit_id`, `zbiokit_same_type_unit_id`, and `zbiokit_covalent_unit_id`.

## Scope & Limitations

- Input format is currently mmCIF (`.cif`/`.mmcif`, plain or `.gz`/`.zst`/`.lz4`); BinaryCIF (`.bcif`) and legacy PDB inputs are not yet supported directly.
- Missing-residue mapping reports residue-level gaps from `_entity_poly_seq`; atomic sidechain/loop reconstruction is out of scope (use `zfixer` for coordinate repair).
- Crystallization-aid filtering uses a curated list of common buffer/cryoprotectant CCD codes (`SO4`, `GOL`, `EDO`, `PEG`, etc.) and intentionally retains metal ions.

## Build & Test

```bash
zig build -Doptimize=ReleaseFast
zig build test
```
