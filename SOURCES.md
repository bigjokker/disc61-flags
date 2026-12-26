# Where the parts of this package come from

## Data (`data/`)

The 18 input files are byte-identical copies of computation outputs of the project by the same author (December 2026),
identified by their SHA-256 in [data/PROVENANCE.json](data/PROVENANCE.json), which also gives the role of each file and
the construction it belongs to:

| Construction | Files |
|---|---|
| lattice data (inputs of the rebuild in `regen/`) | `ENDPOINTS.json` (60 vertex Gram matrices, edges), `FLAGS5.json` (13 conductor-5 Gram matrices, 46 flags) |
| flag classes (used by both implementations) | `FLAGS177.json` (flags, Swap, iota, archived vector) |
| implementation I | `OPS13.json`, `OPS19.json`, `OPS41_LIGHT.json`, `OPS5.json`, `MAPS_R179.json` (maps at 3, tau3, tau5); its point/plane algorithm also gave `INDEPENDENT47.json` |
| implementation II | `PLACE3.json`, `PLACE5.json` (tau3, tau5), `PLACE13.json`, `PLACE19.json`, `PLACE41.json`, `PLACE47.json` (rulings), `OLD_THREE.json` (summary of its maps at 3) |
| computation records | `FLAG_ALGEBRA.json` (dimensions, ranks, factor table), `ALG179.json` (old part, 109 boolean checks; read but not used as evidence) |

The two implementations were written independently in a computer algebra system and agree entry by entry
(`replay/replay_places.py`, `replay/replay_records.py`).

Some metadata fields inside these files (the keys of `inputs_sha256`, `note` strings, check names) and three file names
(`FLAGS177`, `MAPS_R179`, `ALG179`) keep historical internal labels of the computations: round numbers and names of
working folders that are not part of this package. Nothing in this package depends on them, and the files are kept
byte-identical so that their SHA-256 identifies them.

## Programs (`replay/`, `check/`, `regen/`)

- `replay/replay_intertwiner.py`, `replay_places.py`, `replay_flag_line.py` and the helper `qlib.py`: independent
  implementations written from the definitions.
- `replay/replay_old_three.py`: the verifier of the first construction of the maps at 3.
- `replay/controls/ctlA.py`, `ctlB.py`, `ctlC.py` and the helper `libctl.py`: the exact controls of an internal reading
  of Sections 9 and 10 of the paper.
- `replay/replay_old_single.py` and `replay_genus_mass.py`: written for this edition from the definitions; they
  recompute or certify every number of Sections 9 and 10 and the genus and mass arithmetic, reading only `data/`.
- `replay/replay_kernel_lf.py`: a second implementation of Proposition 4.1 by block linear algebra, written for this
  edition from the definitions without reading `replay_kernel.py`.
- `regen/old5_values.py` (reads only a rebuild folder) and `regen/exchange3.py` (uses the library of `regen/`):
  written for this edition.
- `replay/replay_line.py`, `replay_records.py`, `replay_kernel.py` and `check/`: written for this edition
  (`replay_kernel.py` by an implementation independent of the one that first found the statement).
- `regen/`: a standard-library rebuild of the inputs from the Gram matrices and a search-free witness checker, written
  for this edition.

The copied programs differ from their originals only in their module docstrings, in input paths (which now point into
`data/`) and in four `assert` statements replaced by explicit checks, so that `python -O` cannot skip them.

## Text

The paper (`paper/`) is a new edition of an internal working manuscript of December 2026 by the same author.
