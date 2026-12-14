-- Ceva(3) arrangement: 9 planes over Q(omega), omega^2 + omega + 1 = 0
-- Run from the root of the repository with:  M2 --script examples/ceva3.m2
-- The ideal of minors is not computed here: the matrix of d_1 is 24 x 9 and it has
-- 6 619 239 minors of order 8. Only the combinatorial approach is used.

needsPackage "HyperplaneArrangements";
needsPackage "ResonanceVarieties";

-- 1. The arrangement (lines are indexed 0..8 in this order)
K = toField(QQ[w]/(w^2 + w + 1));   -- Q(omega)
w = K_0;
S = K[x, y, z];
L = flatten {
    apply(3, k -> x - w^k*y),    -- indices 0,1,2
    apply(3, k -> y - w^k*z),    -- indices 3,4,5
    apply(3, k -> x - w^k*z)     -- indices 6,7,8
};
A = arrangement(L, S);
n = #hyperplanes A;
AllLines = toList(0..n-1);
Flats = flats(2, A);
print("Number of hyperplanes: " | toString n);
print("Number of flats of rank 2: " | toString(#Flats));

-- 2. Size of the matrix of the Aomoto differential
d1 = aomotoDiff(1, A);
print("d1 is " | toString numRows d1 | " x " | toString numColumns d1);
print("Number of minors of order n-1: " | toString (binomial(numRows d1, n-1) * binomial(numColumns d1, n-1)));

-- 3. Combinatorial computation of the components
P = QQ[a_1..a_9];
print "--- Local components ---";
Loc = time localComponents(P, Flats);
print netList Loc;
print "--- Non-local components ---";
NonLoc = time nonLocalComponentsFlat(P, AllLines, Flats);
print netList NonLoc;
print("Local: " | toString(#Loc) | ", non-local: " | toString(#NonLoc));

-- 4. Check of the Structure Theorem on the computed components
Components = Loc | NonLoc;
print "--- Structure Theorem on the combinatorial components ---";
print structureTheorem(Components, Verbose => true);
