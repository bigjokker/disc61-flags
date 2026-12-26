# Regenerating the operators from the Gram matrices

This folder rebuilds every operator matrix used in the article from two lists of Gram matrices, and checks the
result in two independent ways. It needs Python 3.11 or later, as the rest of the package, and nothing else (standard library only; no Sage, no
PARI). Every computation is exact (integers and fractions). Every check raises an exception or sets a false flag
when it fails; no check is an `assert`, so `python -O` skips nothing.

Layout: this folder next to `data/`, which holds the article's data files. The programs read `../data` unless
`--data DIR` is given, and write only into the output folder named on the command line.

## The primitives

* `data/ENDPOINTS.json`, key `grams`: 60 Gram matrices G_0, ..., G_59 of the vertex genus (even, determinant
  13,725 = 3^2 5^2 61), one for each class up to improper isometry, in the order of the class index j.
* `data/FLAGS5.json`, key `grams`: 13 Gram matrices of the conductor-5 genus (determinant 1,525 = 5^2 61).

`rebuild.py` reads nothing else. Everything else in the data files (flags, weights, Swap, iota, the rulings with
their labels, tau_3, tau_5, B7, B11, T61, the maps alpha and beta, the conductor-5 operators) is recomputed from these
Gram matrices and the conventions below, and then compared with the stored matrices.

## Conventions

1. B(x, y) = x^T G y and q(x) = x^T G x / 2. An isometry from (Z^4, A) to (Z^4, G) is an integer T with
   T^T G T = A; it maps coordinates x to Tx.
2. Marks: the five nonzero v in {0,1}^4 with q(v) even, sorted lexicographically; mark index 0..4.
3. O(L) is the full orthogonal group (it contains -1), SO(L) its determinant-one part. A class is chiral when
   O(L) = SO(L). rep[a] = least mark index in the SO(L)-orbit of mark a; size[a] = the orbit size.
4. Flags (j, s, r): class j, orientation s = +1 or -1 relative to the basis of G_j (s = -1 only for chiral j),
   r = rep of the mark. For an achiral class the flag (j, -1, a) is the flag (j, +1, rep[tau(a)]), tau = the action
   of any improper automorphism. Order: j ascending, then s = +1 before -1, then r ascending (320 flags at
   conductor 15, 46 at conductor 5). Weights w(j, s, r) = size[r] / |SO(L_j)|.
5. Matrices: M[x, y] = number of terms of flag x that land at flag y, so (Mf)(x) = sum_y M[x, y] f(y). Stored as
   sparse rows: row x is the sorted list of pairs [y, count].
6. A local lattice N (given by basis rows H in the coordinates of L) is identified with a class j by an isometry T
   from its Gram A to G_j. The image flag has orientation s * det T. A mark v of L is carried by a vector of N that is
   congruent to v modulo 2 (an odd multiple of v), written in the basis of N, mapped by T and reduced mod 2.
7. Swap: the 2-neighbour of L along the mark; the new mark is the vector 2e_k of L, which points back to L.
   Kneser p-neighbours (B7, B11; B13, B19 as controls): the p^2 + 1 (inert p) or (p+1)^2 (split p) neighbours.
   T61: the 62 lattices 61L + Zr + Zv with form q/61 (r spans the radical mod 61, v isotropic in the quotient).
8. Rulings at a split prime p: for a maximal isotropic plane W of L/pL and any f_1, f_2 with B(e_i, f_j) = delta_ij
   mod p, lambda(W) = det(e_1, e_2, f_1, f_2) * r * s mod p, where r = 15 at conductor 15 and r = 5 at conductor 5
   (the square root of det G / 61), and s is the least square root of 61 mod p: s = 1 at 3 (conductor 5 only),
   3 at 13, 2 at 19, 15 at 41, 22 at 47. lambda is +1 on one family and -1 on the other. T(P) collects the planes with
   s_flag * lambda = -1 and T(P') those with +1, where s_flag is the orientation of the source flag. The new lattice is
   N = pL + W~ with form q/p. Phi(p) = T(P) - T(P'). Exchanging the two families at p negates Phi(p) only.
9. Partial duals tau_l (l = 3, 5): N = lL + rad~ (the radical of G mod l, of dimension 2), form q/l.
   alpha (conductor 15 to conductor 5): the two overlattices (1/3)(3M + Zx), x in the radical mod 3 with
   x^T G x = 0 mod 9 (form q); beta: the two sublattices 3M + rad~ + Zu, u isotropic outside the radical (form q/3).
   (alpha f)(M) = f(L_1) + f(L_2), (beta f)(M) = f(K_1) + f(K_2).

## Commands (run from the parent folder of this one)

Each program prints progress lines and ends with exit status 0 exactly when every check holds. Times and memory
were measured on one core of a desktop PC (Python 3.11, Windows); only the line `total seconds` varies between runs.

1. `python -I -B regen/rebuild.py out` (about 190 s, peak memory under 100 MB). Expected output, in this order:
   `flags 320 46`; then `conductor15 X done` for X = B7, B11, T61, tau5, tau3, R13, R19, R41, R47, B13, B19;
   `conductor5 X done` for X = B7, B11, T61, tau5, B3, R3, R13, R19, R41, R47, B13, B19; `map alpha done`;
   `map beta done`; `checks all true: True []`;
   `REBUILD.json sha256 31ed5425c92201740382e00d27b08d60febe7b2d0b34825efac495f0f4d0c1bb`;
   `classifications {"conductor15": 65100, "conductor5": 14644}`; `total seconds ...`.
   The internal checks are: Swap and iota are involutions, and every operator is independent of the representative
   of a flag class (both orientations, all five marks, each labelled ruling separately). With `--quick` the control
   operators B13 and B19 are skipped (about 90 s); compare.py then lists their four comparisons as NOT_RUN.
2. `python -I -B regen/compare.py out` (under 1 s). Expected output: a JSON block with `"count": 76`,
   `"equal": 76`, `"not_run": []`, `"unequal": []`. The 76 comparisons cover the flag ids, weights, Swap and iota at
   both levels, B7, B11, T61, B13 and both rulings at 13 (OPS13.json), at 19 with the neighbour control
   (OPS19.json), at 41 (OPS41_LIGHT.json) and at 47 (PLACE47.json, INDEPENDENT47.json), the operators and the
   per-plane multisets (source class, label, target class) of PLACE3/5/13/19/41/47.json, tau3, tau5, alpha, beta and
   the weights of MAPS_R179.json, the 13 conductor-5 operators of OPS5.json, the automorphism-group orders and
   the sums of 1/|O(L)| stored with the Gram matrices, and the transport counts of OLD_THREE.json.
3. `python -I -B regen/verify_geometry.py out` (about 17 s, under 60 MB). Expected output: 18 lines `done ...`
   (classes, swap, the rulings, T61 and the neighbours), then `geometry checks all true: True` and
   `comparisons with the data files: 36 of 36 equal`. A damaged witness makes it fail: changing one label in
   out/WITNESS_conductor15_R13.json raises CheckFailed ('ruling', 0, 'label'), also under python -O; deleting one
   record of out/WITNESS_conductor15_T61.json gives `geometry checks all true: False` and 35 of 36 equal.
4. `python -I -B regen/algebra47.py out` (about 21 s, under 50 MB). Expected output:
   `spaces {"E": [59, 16], "N": [39, 38], "S": [98, 54]}`;
   `ranks {"13": [28, 28], "19": [36, 36], "41": [35, 35], "47": [36, 36]}` (ranks of Phi(p) on N+ -> N- and
   N- -> N+); a `joint` line with the joint-kernel dimensions on (N+, N-), among them `"13": [11, 10]`,
   `"13,19": [2, 1]`, `"13,19,41": [1, 0]` and `"13,19,47": [1, 0]`; a `delta` line in which all sixteen sign
   choices give `[38, 38]`; and `expected values all hold: True`. The file out/ALGEBRA47.json also records the values
   on L (both rulings 2, -4, -6, 0 at 13, 19, 41, 47; B7 2, B11 -22, T61 -10, tau3 = tau5 = -1) and the two broken
   controls at 47 (a wrong label on the flags of one class, a missing plane), both detected.
5. `python -I -B regen/old5_values.py "../disc61 old5.json" out` (under 1 s; it reads only out/REBUILD.json and
   refuses it unless its sha256 is the value printed in step 1). Expected last line: `PASS old5_values (4 checks)`:
   on both orientations at conductor 5, c13 = 64, 9, 0; c19 = 64, 144, 64; c41 = 16, 36, 0; c47 = 4, 9, 16 for the three
   doubled systems, and Phi(13), Phi(41) vanish on the third.
6. `python -I -B regen/exchange3.py "../disc61 exchange3.json"` (under 1 s; reads only ../data/ENDPOINTS.json). Expected
   last line: `PASS exchange3 (3 checks)`: a proper automorphism exchanges the two index-3 overlattices in exactly 16 of
   the 60 classes (0-7, 24-27, 40, 56, 58, 59), with a checked witness in class 0.

## What this proves and what it does not

* It proves, by exact computation from the 73 Gram matrices and the conventions above, that the stored matrices of
  the data files are the operators they are said to be: each entry counts the local lattices of the stated kind,
  identified with the stated class by an explicit isometry, with the stated orientation and mark. The rebuild finds
  the isometries by its own search; `verify_geometry.py` does not search: it checks a witness matrix C for every
  local lattice (C^T G_j C = m G_i), recovers the local lattice from C, checks its kind and that every local lattice
  occurs once, and recomputes marks and orientations.
* It does not prove that the 60 (13) Gram matrices are all classes of their genus. The programs check that the
  representatives are pairwise non-isometric, that every neighbour lands among them, and that the sum of 1/|O(L)|
  is 44/3 (11/6); these sums are compared with the values recorded with the Gram matrices, not with an independent
  local-density computation of the mass.
* It does not prove that the label lambda at 13 matches the prime ideal P = (13, sqrt61 - 3) of the article; that
  identification was made separately against ideals of norm P. Only the sign of Phi(13) depends on it, and
  `algebra47.py` shows that the ranks of Delta are the same for all eight choices of signs at 13, 19 and 41.
* It does not touch the identification of the exceptional line with the base change of 30a, or the period
  argument; those are separate results of the article.

## Worked example: one ruling step at 13

Class 0 has G_0 = [[2, 0, 0, -1], [0, 4, 1, 0], [0, 1, 4, 0], [-1, 0, 0, 458]] (determinant 13,725).

* The vectors e_1 = (0, 2, 12, 8) and e_2 = (10, 1, 9, 0) span a plane W of L/13L with B(e_i, e_j) = 0 mod 13 for
  i, j = 1, 2, so W is totally isotropic (and maximal, being of dimension 2).
* With f_1 = (0, 2, 0, 0) and f_2 = (2, 6, 0, 0) one has B(e_i, f_j) = delta_ij mod 13. Then
  det(e_1, e_2, f_1, f_2) = 2 mod 13 and lambda(W) = 2 * 15 * 3 = 90 = -1 mod 13, so W contributes to T(P).
* C = [[2, 1, 2, 0], [1, 3, 0, -4], [1, -1, -1, 5], [0, 0, 0, 13]] satisfies C^T G_10 C = 13 G_0, where
  G_10 = [[6, -3, -3, 0], [-3, 6, 2, 1], [-3, 2, 16, -6], [0, 1, -6, 38]], and det C = -169. The lattice
  13 C^-1 Z^4 is 13L + W~ (its reduction mod 13 is W), so x -> Cx/13 is an isometry from (13L + W~, q/13) onto
  L_10 with determinant -1: the image flag has the opposite orientation, and since class 10 is achiral it is a flag
  (10, +1, r).
* The marks are carried by v -> Cv mod 2: (0,0,1,0) -> (0,0,1,0), (0,1,0,0) -> (1,1,1,0), (0,1,1,1) -> (1,1,1,1),
  (1,1,1,0) -> (1,0,1,0), (1,1,1,1) -> (1,0,0,1), that is, marks 0, 1, 2, 3, 4 of class 0 go to marks 0, 3, 4, 2, 1
  of class 10.

Every number here can be checked with pencil and paper; out/WITNESS_conductor15_R13.json contains this record among
the 28 of class 0.

## Files

| File | Role |
|---|---|
| lat4.py | exact LLL reduction, short vectors, isometry search, automorphism groups (rank 4) |
| native.py | marks, class data, flags, and every local construction (Swap, neighbours, T61, rulings and labels, tau_l, alpha, beta) |
| rebuild.py | builds all operators at both levels and writes REBUILD.json and the witness files |
| compare.py | compares REBUILD.json with the stored matrices of the data files, entry by entry |
| verify_geometry.py | independent check of the witnesses without search (imports none of the files above) |
| algebra47.py | exact linear algebra on the rebuilt matrices: the ranks at 47, joint kernels, all label choices, controls |
| LICENSE | MIT |
| old5_values.py | the conductor-5 values of Section 9 from the rebuild folder (step 5) |
| exchange3.py | the classes in which a proper automorphism exchanges the two overlattices at 3 (step 6) |

Author: bigjokker. The code was written with AI assistance and checked by exact computation; see the article for
the review history.
