# zprep — biological assembly expansion & mmCIF structure preparation CLI

## Checks

```bash
zig fmt --check src/ build.zig
zig build test
zig build -Doptimize=ReleaseFast
```

## Reference & data

- Core logic lives in `zbiokit-commons` (`prep`, `compress`, `thread`).
- Real PDB mmCIF mirror for verification: `~/pdb/data/structures/divided/mmCIF/` (read-only).

## Invariants

- `--batch` JSONL output order must be deterministic (lexicographically sorted by input path) regardless of `--threads` count or LPT completion order.
- Default `--merge-disulfides=false` keeps inter-chain disulfide partners in separate `covalent_unit_id`s while preserving the `disulf` bond in `_struct_conn`.
- Missing residues are reported in `SequenceMap` / `missing_spans` and never injected as NaN dummy atoms in `_atom_site`.
