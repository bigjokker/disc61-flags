# An exceptional line in the Hecke action on lattice flags of discriminant 61

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25651309.svg)](https://doi.org/10.5281/zenodo.25651309)

**bigjokker · Version 1.0.0 · 26 December 2026**

[Read the paper](paper/main.pdf) · [Check the results](VERIFY.md) · [TeX source](paper/main.tex) ·
[Where the parts come from](SOURCES.md) · [Licenses](LICENSE.md) · [Cite this edition](CITATION.cff)

Let K = Q(sqrt 61), the real quadratic field of discriminant 61. A genus of positive definite quaternary lattices
attached to K has 76 proper classes, and 320 proper classes of *flags*: a lattice together with one of the five
isotropic points of the lattice modulo 2. Two involutions act on flags: Swap (pass to the other end of the edge given by
the mark) and iota (reverse the orientation).

The functions on the 320 flags that are odd under Swap, modulo the differences of functions on the two ends, form a
space N of dimension 77, and iota splits it as N+ + N- with dimensions 39 and 38.

**Theorem A (finite).** For the integer matrices supplied in `data/`, the map
Delta = Phi(13) + 3 Phi(19) + 9 Phi(41), with Phi(p) the difference of the two ruling operators at p, has ranks 38 and 38
on N+ -> N- and N- -> N+. It carries N- isomorphically onto the weighted orthogonal complement of a rational line L in
N+, and it intertwines the computed operators that preserve the orientation. On L: B7 = 2, B11 = -22, T61 = -10,
tau3 = tau5 = -1, and both rulings act by 2, -4, -6, 0 at 13, 19, 41, 47.

**Theorem B (the measured line).** {f : B7 f = 2 f, B11 f = -22 f} is a line in all 320 flag functions; it lies in N+,
so iota = +1 on it, and it equals L.

A further finite statement (Proposition 4.1): the common kernel of Phi(13), Phi(19), Phi(41) on all 320 flag functions
has dimension 128, the number of flags fixed by iota, and iota = +1 on it.

These are exact finite statements and need no automorphic theory. The paper then identifies L, under named
imported theorems, with the base change of the elliptic curve 30a (Theorem C), and explains the sign by a period
argument stated with a hypothesis at the places over 5, which holds at the levels used (Theorem D); with the
dictionary, Proposition 4.1 also gives the signs of 15a and 30a without the period argument. A dependency table
in the paper says which conclusions survive if an import or an identification is withdrawn. The old part at 3 and the
single-copy factors are treated at the end.

## Check it

Python 3.11 or later, standard library only, from the extracted folder:

```text
python -I -B check/quick.py
python -I -B check/full.py "../disc61 full"
```

The quick check takes about one second and ends with `RESULT quick: PASS`. The full replay (fifteen programs) takes about
four minutes on one core and ends with `MATH HOLDS`, `JOB PASS` and `RESULT full: PASS`. The rebuild of every operator from the 73 Gram
matrices takes about four minutes (`regen/README.md`). [VERIFY.md](VERIFY.md) gives every command with its exact
expected output.

## Status

Research, proofs, programs, tests and writing used AI assistance. Review to date has been internal; there is no
independent human referee report. Code is licensed under MIT; the paper, guides and original data under CC BY 4.0
([LICENSE.md](LICENSE.md)). The works cited in the paper are not included and keep their own rights.
