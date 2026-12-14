-- Braid 3 (A_3): 6 hyperplanes x_i = x_j
-- Run from the root of the repository with:  M2 --script examples/braid3.m2
-- (ResonanceVarieties.m2 must be in the current folder, or installed)

needsPackage "HyperplaneArrangements";
needsPackage "ResonanceVarieties";

-- 1. The arrangement, its lines (0-based indices) and its flats of rank 2
A = typeA 3;
n = #hyperplanes A;
AllLines = toList(0..n-1);
Flats = flats(2, A);
print("Number of hyperplanes: " | toString n);
print("Flats of rank 2: " | toString Flats);

-- 2. Matrices of the Aomoto differential (rows: basis of OS^(k+1), columns: basis of OS^k)
d0 = aomotoDiff(0, A);
d1 = aomotoDiff(1, A);
print("d0 is " | toString numRows d0 | " x " | toString numColumns d0);
print("d1 is " | toString numRows d1 | " x " | toString numColumns d1);
print d0;
print d1;

-- 3. First resonance variety through the ideal of minors
print "--- Ideal of minors and its decomposition ---";
I = time minors(n-1, d1);
Components = time decompose I;
print netList Components;

-- 4. Verification of the three theorems
print "--- Structure Theorem ---";
print structureTheorem(Components, Verbose => true);
print("Local Components Theorem: " | toString localComponentsTheorem(Flats, Components));
print("Multinet characterization: " | toString nonLocalComponentsTheorem(Flats, AllLines, Components));

-- 5. Combinatorial computation of the components
R = ring first Components;
print "--- Local components (combinatorial) ---";
Loc = time localComponents(R, Flats);
print netList Loc;
print "--- Non-local components (combinatorial) ---";
NonLoc = time nonLocalComponentsFlat(R, AllLines, Flats);
print netList NonLoc;
print("Local: " | toString(#Loc) | ", non-local: " | toString(#NonLoc));

-- 6. Same ideals with reduced generators (compare with the minors)
print "--- Combinatorial components with reduced generators (trim) ---";
print netList apply(Loc | NonLoc, trim);
