# How to check this edition

Everything runs offline from the extracted folder, with Python 3.11 or later and only its standard library. Use
`python -I -B` and never `-O`: the programs refuse `-O`, and none of their checks is an `assert`. Keep the original bytes
of every file (`.gitattributes` disables line-ending conversion). Nothing writes inside the package; output folders must
not exist beforehand and must lie outside the package. The paper can be read without running anything.

Three kinds of status are kept apart in the output: file integrity (`INTEGRITY_OK` or `INTEGRITY_FAIL`), mathematics
(`HOLDS`, `FAILS` or `NOT_RUN`) and the run itself (`PASS`, `FAIL` or `INCOMPLETE`). Exit status 0 means every check
held; 1 means a mathematical check failed; 2 means an integrity failure or wrong usage.

## 1. Quick check (about one second, under 50 MB)

```text
python -I -B check/quick.py
```

Expected output, exactly (the number of files is the number of lines of `SHA256SUMS`):

```text
INTEGRITY_OK 73 files
PASS flags 320; fixed points of Swap, iota, Swap*iota: 16, 128, 40
PASS vertex graph connected: 76 vertices, 44 fixed by iota
PASS dimensions: S 152 (98/54), E 75 (59/16), N 77 (39/38)
PASS rank witness: 76x76 minor of Delta = 6 mod 13; rank Delta = 76 = 38 + 38
PASS commutation on N: [T, Delta] = [T, iota] = 0 for B7, B11, T61, tau3, tau5, R13, R19, R41, R47
PASS values on L (signed traces): B7 2, B11 -22, T61 -10, tau3 -1, tau5 -1; both rulings 2, -4, -6, 0 at 13, 19, 41, 47
RESULT quick: PASS
```

What it proves: the dimensions of Proposition 2.2 from the flag table alone; the rank statement of Theorem A(1) from one
76 x 76 minor modulo 13 together with the 39/38 split; the commutation hypotheses of Theorem A(3) for the nine operators;
and the values of Theorem A(5) as signed traces. What it does not: orthogonality (Theorem A(2), which uses the weights),
the line E0 of Theorem B, and anything about how the matrices were obtained.

## 2. Full replay (about four minutes on one core, under 100 MB)

```text
python -I -B check/full.py "../disc61 full"
```

Expected output: the integrity line as above, then one line per program in this order, each of the form
`PASS <name> (<k> checks as expected, <t> s)` with these names and numbers of checks (the times vary):

| Name | Program | Checks | Supports |
|---|---|---:|---|
| places | `replay/replay_places.py` | 10 | two implementations agree (Section 5) |
| flag_line | `replay/replay_flag_line.py` | 9 | the fifteen values and 30a (Section 4) |
| intertwiner | `replay/replay_intertwiner.py` | 17 | Lemma 2.1, Lemma 3.1, Theorem A |
| old_three | `replay/replay_old_three.py` | 24 | the maps at 3 (Section 9) |
| control_wrong_weight | `replay/replay_intertwiner.py --control wrong-weight` | 17 | control: exactly one check fails, exit 1 |
| control_basis_change | `replay/replay_intertwiner.py --control basis-change` | 17 | control: every check passes |
| old_factors | `replay/controls/ctlA.py` | 21 | Theorem 9.5 (equal squares) |
| quartic | `replay/controls/ctlB.py` | 12 | Proposition 10.1 |
| zero_and_falsifier | `replay/controls/ctlC.py` | 4 | Proposition 10.1 |
| records | `replay/replay_records.py` | 5 | data bindings (Sections 5 and 9) |
| line | `replay/replay_line.py` | 5 | Theorem B |
| kernel | `replay/replay_kernel.py` | 6 | Proposition 4.1 |
| old_single | `replay/replay_old_single.py` | 22 | Propositions 9.2(4), 9.2(5), 9.3, Theorem 9.5 witnesses, Section 10 factor table, simple spectrum of 10J + tau3, classes, held-out prime 47 |
| genus_mass | `replay/replay_genus_mass.py` | 6 | genus count of route B (Section 7); masses (Section 5, Appendix A.7) |
| kernel_second | `replay/replay_kernel_lf.py` | 22 | Proposition 4.1, second implementation; K is not the span of the fixed-flag indicators |

and finally

```text
MATH HOLDS
JOB PASS
RESULT full: PASS
```

A program passes only if its exit code, its verdict and the exact set of its named checks with their outcomes equal
those in `check/expected.json`. A program that produces no output file is reported `INCOMPLETE`, never `PASS`.

## 3. Rebuild of the inputs from the Gram matrices (about four minutes)

See [regen/README.md](regen/README.md): `python -I -B regen/rebuild.py "../disc61 regen"`, then `compare.py`,
`verify_geometry.py`, `algebra47.py` and `old5_values.py` on the same folder, and `exchange3.py`, with their exact
expected lines. The rebuild uses only the
60 + 13 Gram matrices of `data/ENDPOINTS.json` and `data/FLAGS5.json`.

## 4. What a damaged package does

Change one byte of any file, add a file or remove one: both checks print `INTEGRITY_FAIL` with the reason, run no
mathematics and exit with 2. Change a matrix or a weight and update `SHA256SUMS` and `data/PROVENANCE.json` to match:
the integrity line passes, and only the mathematics can reject the change.

- A change that alters the action of an operator on S/E (the Swap-odd functions modulo vertex differences), or a matrix
  of the wrong shape, makes the quick check fail (a `FAIL` line, `RESULT quick: FAIL`, exit 1).
- The quick check reads the operators only through that action and does not read the weights. A changed weight, or a
  changed matrix entry that leaves the action on S/E unchanged (for instance in the row and column of one of the 16
  flags fixed by Swap), passes the quick check. The full replay rejected each such change in our tests (exit 1),
  through the identities of Lemma 2.1 on all 320 flag functions and the weighted checks.
- A child program whose output records a check as anything other than a JSON boolean, or whose checks differ from
  `check/expected.json`, makes the full replay fail (`JOB FAIL`, exit 1).

## 5. Scope

The programs check finite statements about the supplied matrices and their rebuild from Gram matrices. The
identification of the exceptional line with the base change of 30a (Theorem C) and the period explanation (Theorem D)
rest on the imported theorems named in the paper; no program checks those. The names of Hilbert modular forms in the
LMFDB are references only.
