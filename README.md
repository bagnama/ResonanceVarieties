# ResonanceVarieties

A [Macaulay2](https://macaulay2.com) package to compute the **first resonance variety** R₁(𝒜) of a central hyperplane arrangement 𝒜, both algebraically (from the Aomoto complex) and combinatorially (from the intersection lattice).

R₁(𝒜) is the set of weights a ∈ ℂⁿ for which the first cohomology of the Orlik–Solomon algebra with the Aomoto differential `d_a = a ∧ -` is non-trivial. It is a union of linear subspaces, and its structure is governed by *local components* (coming from points of multiplicity ≥ 3) and *non-local components* (coming from nets and multinets).

## What the package does

- **Algebraic computation** (`firstResonance`): builds the Aomoto differential `d₁` and decomposes the ideal of its minors of order `n − 1` (here `n` is the number of hyperplanes). Correct, but the number of minors grows very quickly with `n`.
- **Combinatorial computation**: local components from the rank-2 flats (`localComponents`), non-local components from reduced nets, i.e. nets with all weights equal to 1 (`findNets`, `netIdeal`, `nonLocalComponentsFlat`). No minors are computed.
- **Verification** of the structure theorem and of the local / non-local component theorems against the components obtained with the minors (`structureTheorem`, `localComponentsTheorem`, `nonLocalComponentsTheorem`).

## Installation

The package depends on `HyperplaneArrangements`, which is distributed with Macaulay2.

```
git clone https://github.com/bagnama/ResonanceVarieties.git
```

Then, from Macaulay2, either run it from the folder containing the file:

```
needsPackage "HyperplaneArrangements"
needsPackage "ResonanceVarieties"
```

or install it once and for all:

```
installPackage("ResonanceVarieties", FileName => "path/to/ResonanceVarieties.m2")
```

## Quick example: the braid arrangement A₃

```
needsPackage "HyperplaneArrangements"
needsPackage "ResonanceVarieties"

A = typeA 3;                 -- 6 hyperplanes
n = #hyperplanes A;
R = QQ[a_1..a_n];            -- ring of the weights
Flats = flats(2, A);         -- rank 2 flats
AllLines = toList(0..n-1);   -- hyperplane j  <->  variable a_(j+1)

-- combinatorial computation (no minors)
Loc = localComponents(R, Flats)                      -- 4 local components
NonLoc = nonLocalComponentsFlat(R, AllLines, Flats)  -- 1 non-local component

-- algebraic computation
C = firstResonance A;        -- 5 components

-- verification of the theorems
structureTheorem(C, Verbose => true)
localComponentsTheorem(Flats, C)
nonLocalComponentsTheorem(Flats, AllLines, C)
```

For A₃ one gets four local components (one for each triple point) and one non-local component, associated to the (3,2)-net given by the whole arrangement partitioned in three pairs of "opposite" hyperplanes.

## Main functions

| Function | Description |
|---|---|
| `firstResonance` | components of R₁ from the minors of the Aomoto differential |
| `extendedOS`, `aomotoDiff` | extended Orlik–Solomon algebra and matrix of the Aomoto differential (over QQ) |
| `localComponents` | local components from the rank-2 flats |
| `nonLocalComponentsFlat` | non-local components from reduced nets |
| `findNets`, `isNet`, `netIdeal` | search, test and ideal of reduced nets |
| `equiPartition`, `Connected`, `allConnected`, `subarrangementPoints`, `baseLocus` | combinatorial tools for nets |
| `separateComponents` | splits a list of components into local and non-local ones |
| `structureTheorem`, `localComponentsTheorem`, `nonLocalComponentsTheorem` | verification of the theorems |

Documentation is available inside Macaulay2 with `viewHelp ResonanceVarieties` after installing the package.

# Examples

Complete pipelines for three arrangements. Run each one from the root of the repository:

```
M2 --script examples/braid3.m2
M2 --script examples/nonfano.m2
M2 --script examples/ceva3.m2
```

| Script | Arrangement | Hyperplanes | Result |
|---|---|---|---|
| `Braid3.m2` | braid arrangement A3 | 6 | 4 local + 1 non-local components; minors and combinatorial method, theorems verified |
| `Non-Fano.m2` | non-Fano arrangement | 7 | 6 local + 3 non-local components; set `useMinors = false` to skip the slow computation with minors |
| `Ceva3.m2` | Ceva(3) arrangement over QQ(w), w^2+w+1=0 | 9 | 12 local + 4 non-local components; combinatorial method only (the ideal of minors is too large) |

`--script` prints only what the script prints explicitly, so the scripts use `print` and `netList`.n

## Known limitations

- **Only nets with unit weights** (reduced nets) are searched. Non-local components coming from multinets with non-trivial weights are therefore missed. For example, for the arrangement B₃ the package finds 18 of the 19 components: the missing one is the essential component coming from a (3,4)-multinet with weights.
- **`findNets` is exponential** in the number of hyperplanes. It is fast up to 9 lines (B₃ takes a few seconds) but becomes the bottleneck already for arrangements such as B₄ (16 lines). Improving it is planned work.
- `extendedOS` and `aomotoDiff` work over QQ only.

## References

The package implements the characterization of the components of the first resonance variety from the following works.

- M. Falk, S. Yuzvinsky, *Multinets, resonance varieties, and pencils of plane curves*, Compositio Math. 143 (2007).
- A. Libgober, S. Yuzvinsky, *Cohomology of the Orlik–Solomon algebras and local systems*, Compositio Math. 121 (2000).
- M. Falk, *Arrangements and cohomology*, Ann. Comb. 1 (1997).
- J. V. Pereira, S. Yuzvinsky, *Completely reducible hypersurfaces in a pencil*, Adv. Math. 219 (2008).
- A. Suciu, *Fundamental groups of line arrangements: enumerative aspects*, Contemp. Math. 276 (2001).

To our knowledge, no other implementation of this combinatorial approach is available.

## Citation

If you use this package in your work, please cite this repository.

## License

Copyright (C) 2026 Marco Bagnara.

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version. See the file `LICENSE` for details.
