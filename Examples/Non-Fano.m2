-- Non-Fano arrangement: 7 planes in QQ^3
-- Run from the root of the repository with:  M2 --script examples/nonfano.m2
-- WARNING: decomposing the ideal of minors takes several minutes.
-- Set useMinors = false to skip the algebraic computation and only run the combinatorial one.

needsPackage "HyperplaneArrangements";
needsPackage "ResonanceVarieties";

useMinors = false;

-- 1. The arrangement (lines are indexed 0..6 in this order)
S = QQ[x, y, z];
A = arrangement({x, y, z, x - y, x - z, y - z, x + y - z}, S);
n = #hyperplanes A;
AllLines = toList(0..n-1);
Flats = flats(2, A);
print("Number of hyperplanes: " | toString n);
print("Flats of rank 2: " | toString Flats);

-- 2. Combinatorial computation of the components
R = QQ[a_1..a_7];
print "--- Local components (combinatorial) ---";
Loc = time localComponents(R, Flats);
print netList Loc;
print "--- Non-local components (combinatorial) ---";
NonLoc = time nonLocalComponentsFlat(R, AllLines, Flats);
print netList NonLoc;
print("Local: " | toString(#Loc) | ", non-local: " | toString(#NonLoc));

-- 3. First resonance variety through the ideal of minors, and verification
if useMinors then (
    d1 = aomotoDiff(1, A);
    print("d1 is " | toString numRows d1 | " x " | toString numColumns d1);
    print "--- Ideal of minors and its decomposition ---";
    I = time minors(n-1, d1);
    Components = time decompose I;
    print netList Components;
    print "--- Structure Theorem ---";
    print structureTheorem(Components, Verbose => true);
    print("Local Components Theorem: " | toString localComponentsTheorem(Flats, Components));
    print("Multinet characterization: " | toString nonLocalComponentsTheorem(Flats, AllLines, Components));
);
