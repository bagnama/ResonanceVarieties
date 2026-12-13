-- ResonanceVarieties
-- Computation of the first resonance variety of central hyperplane
-- arrangements, via the Aomoto complex and via local components and nets.
--
-- Copyright (C) 2026 Marco Bagnara
--
-- This program is free software: you can redistribute it and/or modify
-- it under the terms of the GNU General Public License as published by
-- the Free Software Foundation, either version 3 of the License, or
-- (at your option) any later version.
--
-- This program is distributed in the hope that it will be useful,
-- but WITHOUT ANY WARRANTY; without even the implied warranty of
-- MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
-- GNU General Public License for more details.
--
-- You should have received a copy of the GNU General Public License
-- along with this program.  If not, see <https://www.gnu.org/licenses/>.

newPackage("ResonanceVarieties",
    Headline => "Computes combinatorially the first resonance variety of a hyperplane arrangement",
    Version => "1.5",
    Date => "December 2026",
    HomePage => "https://github.com/bagnama/ResonanceVarieties",
    Authors => {{Name => "Marco Bagnara", Email => "mbagnar@uwo.ca"}},
    AuxiliaryFiles => false,
    DebuggingMode => true,
    PackageImports => {"HyperplaneArrangements"}
)

export {
    "structureTheorem", "separateComponents", "localComponents",
    "localComponentsTheorem", "equiPartition", "Connected", "allConnected",
    "subarrangementPoints", "baseLocus", "isNet", "findNets",
    "noBaseLocus", "netIdeal", "nonLocalComponentsFlat", "extendedOS", "aomotoDiff",
    "firstResonance", "nonLocalComponentsTheorem"
    }

-- AUXILIARY HEADERS (not exported)
constantMatrix = method();
kCandidates = method();
divisorsOf = method();
rowConstant = method();
eqWeight = method();
allEqual = method();
isLocalComp = method();
idealMember = method();
minimalIdeal = method();

-- MAIN HEADERS
structureTheorem = method(Options => {Verbose => false});
separateComponents = method();
localComponents = method();
localComponentsTheorem = method();
equiPartition = method();
Connected = method();
allConnected = method();
subarrangementPoints = method();
baseLocus = method();
isNet = method();
findNets = method();
noBaseLocus = method();
netIdeal = method();
nonLocalComponentsFlat = method();
extendedOS = method();
aomotoDiff = method();
firstResonance = method();
nonLocalComponentsTheorem = method();

-------------- AUXILIARY FUNCTIONS ---------------------

idealMember (Ideal,
    List) := (I, L) -> any(L, J -> I == J);

isLocalComp (Ideal) := I -> (
    R := ring I;
    S := select(toList(0..numgens R - 1), i -> (R_i) % I != 0);
    dim I == #S - 1
);

allEqual (List) := L -> (
    f := first L;
    all(L, X -> X == f)
);

eqWeight (List) := Part -> allEqual apply(Part, X -> #X);

rowConstant (Matrix) := M -> all(entries M, row -> allEqual row);

divisorsOf (ZZ) := N -> select(toList(1..N), n -> N % n == 0);

kCandidates (ZZ) := N -> select(divisorsOf N, k -> k >= 3 and k <= N // 2);

constantMatrix (Matrix, ZZ) := (M, k) -> all(flatten entries M, x -> x == k);

minimalIdeal (List) := (L) -> (

    Ind := toList(0..#L-1);
    Irr := {};
            
    for i in Ind do(
        I := L#i;

        Others := drop(L, {i, i});
        Flag := not any(Others, J -> J != I and isSubset(J, I));
        if Flag and not any(Irr, K -> K == I) then Irr = append(Irr, I);
    );

    return Irr;
);

----------- MAIN FUNCTIONS -----------------------------

-- Aomoto differential

extendedOS (Arrangement) := A -> (

    J := orlikSolomon(A);
    E := ring J;

    a := getSymbol "a";
    e := getSymbol "e";
    
    
    n := numgens E;
    R := QQ[a_1..a_n, e_1..e_n,    
        Degrees => {n:{1,0}, n:{0,1}},
        SkewCommutative => toList(n..2*n-1)];

    phi := map(R, E, apply(n, i ->R_(n+i)));

    return R / phi(J);
);

aomotoDiff (ZZ, Arrangement) := (Deg, A) -> (

    OS := extendedOS(A);

    B0 := basis({0,Deg}, OS);
    B1 := basis({0,Deg+1}, OS);

    n := (numgens OS)//2;

    a := sum(n, i -> OS_i * OS_(n+i));

    evars := apply(n, i -> OS_(n+i));

    P := QQ[take(gens OS, n)]; 

    dp := sub(last coefficients(a * B0, Variables => evars, Monomials => B1), P);

    return dp;
);

-- first resonance variety using minors

firstResonance (Arrangement) := A -> (

    d := aomotoDiff(1, A);
        
    return decompose minors(numColumns d - 1, d);
);

-- theorem verifications

structureTheorem (List) := opts -> Components -> (
    ComponentsRing := ring first Components;
    AllLinear := all(Components, I -> all(flatten entries gens I, x -> first degree x == 1));
    AllContained := all(Components, I -> (sum gens ComponentsRing) % I == 0);
    DimensionTwo := all(Components, I -> dim I >= 2);
    O := ideal vars ComponentsRing;
    IntersectionAtO := all(subsets(Components, 2), P -> P#0 + P#1 == O);
    if opts.Verbose then (
        print("All the components are linear: " | toString AllLinear);
        print("All components are contained in the subspace sum(a_i) = 0: " | toString AllContained);
        print("All components have dimension at least 2: " | toString DimensionTwo);
        print("Two components intersect only in the origin: " | toString IntersectionAtO);
    );
    AllLinear and AllContained and DimensionTwo and IntersectionAtO
);

localComponentsTheorem (List, List) := (Flats, Components) -> (

    ComponentsRing := ring first Components;
    LocComponents := localComponents(ComponentsRing, Flats);
    LocComponentsVar := first separateComponents Components;
    FirstInclusion := all(LocComponents, I -> idealMember(I, Components));
    SecondInclusion := all(LocComponentsVar, I -> idealMember(I, LocComponents));

    return FirstInclusion and SecondInclusion;
);

nonLocalComponentsTheorem (List, List, List) := (Flats, AllLines, Components) -> (

    ComponentsRing := ring first Components;

    NonLocalComponents := nonLocalComponentsFlat(ComponentsRing, AllLines, Flats);
    NonLocCompVar := last separateComponents Components;

    FirstInclusion := all(NonLocalComponents, I -> idealMember(I, Components));
    SecondInclusion := all(NonLocCompVar, I-> idealMember(I, NonLocalComponents));

    return FirstInclusion and SecondInclusion;
);

separateComponents (List) := Components -> (
    LocalComponentList := {};
    NonLocalComponentList := {};
    for I in Components do (
        if isLocalComp I then LocalComponentList = append(LocalComponentList, I)
        else NonLocalComponentList = append(NonLocalComponentList, I);
    );
    (LocalComponentList, NonLocalComponentList)
);

localComponents (Ring, List) := (R, Flats) -> (
    PList := apply(Flats, Y -> toList Y);
    LocalComponentPoints := select(PList, X -> #X > 2);
    Indexes := toList(0..numgens R - 1);
    localComponentIdeal := X -> ideal(
        apply(select(Indexes, i -> not member(i, X)), i -> R_i) | {sum(X, i -> R_i)});
    apply(LocalComponentPoints, localComponentIdeal)
);

equiPartition (List, ZZ) := (ListToPart, NumberOfClasses) -> (
    if NumberOfClasses == 1 then return {{ListToPart}};
    ElementsPerClass := (#ListToPart) // NumberOfClasses;
    FirstElement := first ListToPart;
    flatten apply(subsets(drop(ListToPart, 1), ElementsPerClass - 1), X -> (
        FirstClass := {FirstElement} | X;
        OtherElements := sort toList(set ListToPart - set FirstClass);
        apply(equiPartition(OtherElements, NumberOfClasses - 1), Y -> {FirstClass} | Y)
    ))
);

Connected (List, List, List) := (Class, BaseLocus, Flats) -> (
    Chain := {first Class};
    Temp := {first Class};
    while #Temp > 0 do (
        H1 := first Temp;
        Temp = drop(Temp, 1);
        for H2 in Class do (
            if not member(H2, Chain) then (
                Y := first select(Flats, X -> member(H1, X) and member(H2, X));
                if not member(Y, BaseLocus) then (
                    Chain = append(Chain, H2);
                    Temp = append(Temp, H2);
                )
            )
        )
    );
    (#Chain == #Class, Chain)
);

allConnected (List, List, List) := (ClassList, BaseLocus, Flats) ->
    all(ClassList, X -> first Connected(X, BaseLocus, Flats));

subarrangementPoints (List, List) := (LineList, Flats) -> (
    LineSet := set LineList;
    select(apply(Flats, X -> X * LineSet), Y -> #Y >= 2)
);

baseLocus (List, List) := (ClassList, PointList) -> (
    linesPerClass := Y -> apply(ClassList, C -> #(Y * set C));
    multiP := Y -> #select(linesPerClass Y, X -> X > 0) >= 2;
    select(PointList, multiP)
);

isNet (List, List, List) := (LineList, ClassList, Flats) -> (
    PointsB := subarrangementPoints(LineList, Flats);
    BL := baseLocus(ClassList, PointsB);
    if BL == {} then return false;
    Balance := apply(BL, Y -> apply(ClassList, C -> #(Y * set C)));
    (#ClassList >= 3) and rowConstant matrix Balance
        and allConnected(ClassList, BL, PointsB) and eqWeight ClassList
);

findNets (List, List) := (AllLines, Flats) -> (
    FoundNets := {};
    for m from 6 to #AllLines do (
        for k in kCandidates m do (
            for B in subsets(AllLines, m) do (
                for Part in equiPartition(B, k) do (
                    if isNet(B, Part, Flats) then FoundNets = append(FoundNets, (B, Part));
                )
            )
        )
    );
    FoundNets
);

noBaseLocus (List, Sequence, List, List) := (AllLines, OneNet, BaseLocus, Flats) -> (
    OutsideLines := toList(set AllLines - set OneNet#0);
    if OutsideLines == {} then return null;
    BaseFlatsA := apply(BaseLocus, P -> first select(Flats, X -> isSubset(P, X)));
    matrix apply(OutsideLines, L -> apply(BaseFlatsA, P -> #(set {L} * P)))
);

netIdeal (Ring, List, Sequence) := (R, AllLines, OneNet) -> (
    SubArrangement := OneNet#0;
    ClassList := OneNet#1;
    NoSubarrangementGen := apply(select(AllLines, i -> not member(i, SubArrangement)), j -> R_j);
    SameClassGen := flatten apply(ClassList, C -> apply(drop(C, 1), i -> R_(C#0) - R_i));
    TotalGen := sum apply(ClassList, C -> R_(C#0));
    ideal(NoSubarrangementGen | SameClassGen | {TotalGen})
);

nonLocalComponentsFlat (Ring, List, List) := (R, AllLines, Flats) -> (
    FS := apply(Flats, X -> set toList X);
    Nets := findNets(AllLines, FS);
    IdealList := {};
    -- NonLocalComponents := {};
    
    for OneNet in Nets do (
        -- PointsB := subarrangementPoints(OneNet#0, FS);
        -- BL := baseLocus(OneNet#1, PointsB);
        IdealList = append(IdealList, netIdeal(R, AllLines, OneNet));
        -- M := noBaseLocus(AllLines, OneNet, BL, FS);
        -- if M === null or M == 0 then
           -- NonLocalComponents = append(NonLocalComponents, netIdeal(R, AllLines, OneNet));
    );

    return minimalIdeal(IdealList);
);

beginDocumentation()
doc ///
  Key
    ResonanceVarieties
  Headline
    first resonance variety of a hyperplane arrangement
  Description
    Text
      Tools to compute and study the first resonance variety of a central hyperplane
      arrangement. The variety can be computed from the minors of the Aomoto differential,
      or combinatorially, from the local components and the reduced nets (nets with unit weights).
      The package also verifies the structure theorem, the local components theorem and the
      characterization of the non local components by reduced nets.
  Subnodes
    structureTheorem
    separateComponents
    localComponents
    localComponentsTheorem
    equiPartition
    Connected
    allConnected
    subarrangementPoints
    baseLocus
    isNet
    findNets
    noBaseLocus
    netIdeal
    nonLocalComponentsFlat
    extendedOS
    aomotoDiff
    firstResonance
    nonLocalComponentsTheorem
    [structureTheorem, Verbose]
///

doc ///
    Key
        nonLocalComponentsTheorem
        (nonLocalComponentsTheorem, List, List, List)
    Headline
        verify the multinet characterization of the non local components
    Usage
        nonLocalComponentsTheorem(Flats, AllLines, Components)
    Inputs
        Flats:List
            of the flats of rank 2 of the arrangement
        AllLines:List
            of the indices of the hyperplanes of the arrangement
        Components:List
            of the irreducible components of the resonance variety, computed with minors
    Outputs
        :Boolean
            true if the non local components computed combinatorially coincide with those in Components
    Description
        Text
            Computes the non local components with @TO nonLocalComponentsFlat@ and checks that they
            are exactly the non local components found in Components.
///

doc ///
    Key
       firstResonance
       (firstResonance, Arrangement)
    Headline
        the irreducible components of the first resonance variety, computed with the ideal of minors
    Usage
        L = firstResonance(A)
    Inputs
        A:Arrangement
            the arrangement to compute the first resonance variety of
    Outputs
        L:List
            the list of irreducible components of the first resonance variety
    Description
        Text
          Given an arrangement it returns the list of the irreducible components
          of the first resonance variety. The computation is done over QQ.
///

doc ///
    Key
       extendedOS
       (extendedOS, Arrangement)
    Headline
        the Orlik-Solomon algebra extended with variables
    Usage
        B = extendedOS A
    Inputs
        A:Arrangement
            the arrangement to compute the Orlik-Solomon algebra of
    Outputs
        B:Ring
            a ring in which half of the generators commute and the other half are skew-commutative;
            it represents the Orlik-Solomon algebra of the arrangement extended with commuting variables
    Description
        Text
          Given an arrangement it returns the Orlik-Solomon algebra extended with variables.
          The coefficient ring is QQ: the construction is not available over other fields.
///

doc ///
    Key
       aomotoDiff
       (aomotoDiff, ZZ, Arrangement)
    Headline
        the matrix of the Aomoto differential from the given degree to the next one
    Usage
        aomotoDiff(k, A)
    Inputs
        k:ZZ
            the degree of the source of the differential
        A:Arrangement
            the arrangement whose Orlik-Solomon algebra is used
    Outputs
        :Matrix
            the matrix associated to the differential
    Description
        Text
          Given an arrangement and a degree it returns the matrix of the differential
          of the specified degree. The entries are polynomials over QQ: other coefficient
          rings are not supported.
///

doc ///
    Key
       nonLocalComponentsFlat
       (nonLocalComponentsFlat, Ring, List, List)
    Headline
        the non local components of the first resonance variety
    Usage
        nonLocalComponentsFlat(R, AllLines, Flats)
    Inputs
        R:Ring
            the polynomial ring QQ[a_1..a_n] in which the ideals are written
            (hyperplane j corresponds to the (j+1)-th variable)
        AllLines:List
            the indices of all the hyperplanes of the arrangement
        Flats:List
            the list of the rank 2 flats of the arrangement
    Outputs
        :List
            the ideals of the non local irreducible components of the first resonance variety
    Description
        Text
          Given the rank 2 flats of an arrangement it returns the non local components of the
          first resonance variety coming from reduced nets, keeping only the components that are
          maximal with respect to inclusion. Only nets with unit weights are considered, so the
          components coming from multinets with non trivial weights are not detected.
///

doc ///
    Key
       netIdeal
       (netIdeal, Ring, List, Sequence)
    Headline
       the irreducible component associated to a reduced net
    Usage
        netIdeal(R, AllLines, OneNet)
    Inputs
        R:Ring
            the polynomial ring QQ[a_1..a_n] in which the ideals are written
        AllLines:List
            the indices of all the hyperplanes of the arrangement
        OneNet:Sequence
            a pair (Subarrangement, Partition) that is a reduced net
    Outputs
        :Ideal
            the ideal associated to the net
    Description
        Text
          Given a reduced net in the arrangement, it returns the ideal of the linear subspace
          associated to the net.
///

doc ///
    Key
       noBaseLocus
       (noBaseLocus, List, Sequence, List, List)
    Headline
       the incidence matrix between the lines outside of a net and its base locus
    Usage
        noBaseLocus(AllLines, OneNet, BaseLocus, Flats)
    Inputs
        AllLines:List
            the indices of all the hyperplanes of the arrangement
        OneNet:Sequence
            a pair (Subarrangement, Partition) that is a reduced net
        BaseLocus:List
            the list of points in the base locus
        Flats:List
            the list of flats of rank 2 of the arrangement
    Outputs
        :Matrix
            entry (i,j) is 1 if the i-th outside line passes through the j-th base point, 0 otherwise; null if there are no outside lines
    Description
        Text
            Given a net and its base locus it returns the incidence matrix between the lines outside of the subarrangement and the base points.
            The matrix is zero exactly when no outside line passes through the base locus.
            This is a diagnostic tool only: it is not a correct criterion for selecting maximal components
            (for example it fails for the arrangement B3), and nonLocalComponentsFlat does not use it.
///

doc ///
    Key
       findNets
       (findNets, List, List)
    Headline
       the reduced nets of an arrangement
    Usage
       findNets(AllLines, Flats)
    Inputs
        AllLines:List
            the indices of the hyperplanes of the arrangement
        Flats:List
            the rank 2 flats of the arrangement, each one a Set of indices
    Outputs
        :List
            the list of all the reduced nets of the arrangement
    Description
        Text
           Given a hyperplane arrangement it returns the list of all the reduced nets (nets with unit weights)
           in the arrangement. Each net is a pair (Subarrangement, Partition). The running time grows
           exponentially with the number of hyperplanes.
///

doc ///
    Key
       isNet
       (isNet, List, List, List)
    Headline
       tests whether a subarrangement with a partition is a reduced net
    Usage
       isNet(LineList, ClassList, Flats)
    Inputs
        LineList:List
            the hyperplanes of the subarrangement
        ClassList:List
            a partition of the hyperplanes of the subarrangement
        Flats:List
            the rank 2 flats of the whole arrangement (Sets of indices)
    Outputs
        :Boolean
            true if the subarrangement and the partition form a reduced net
    Description
        Text
            Given a subarrangement and a partition of its hyperplanes it tests whether they form a reduced net.
///

doc ///
    Key
       baseLocus
       (baseLocus, List, List)
    Headline
       the base locus of a partition
    Usage
       baseLocus(ClassList, PointList)
    Inputs
        ClassList:List
            the partition associated to a reduced net
        PointList:List
            the flats of rank 2 of the subarrangement
    Outputs
        :List
            the base locus of the partition
    Description
        Text
           Given a partition and the flats of rank 2 of the subarrangement it returns the base locus
           of the reduced net, that is the set of points lying on lines of at least two different classes.
///

doc ///
    Key
       subarrangementPoints
       (subarrangementPoints, List, List)
    Headline
       the flats of rank 2 of a subarrangement
    Usage
       subarrangementPoints(LineList, Flats)
    Inputs
        LineList:List
            the hyperplanes of the subarrangement
        Flats:List
            the flats of rank 2 of the arrangement
    Outputs
        :List
            the list of the flats of rank 2 of the subarrangement
    Description
        Text
            Given a subarrangement and the flats of rank 2 of the arrangement it returns the flats
            of rank 2 of the subarrangement.
///

doc ///
    Key
       allConnected
       (allConnected, List, List, List)
    Headline
       tests whether all the classes of a partition are connected through points outside of the base locus
    Usage
        allConnected(ClassList, BaseLocus, Flats)
    Inputs
        ClassList:List
            the partition to check
        BaseLocus:List
            the points of the base locus
        Flats:List
            the flats of rank 2 of the arrangement
    Outputs
        :Boolean
          true if all the classes of the partition are connected through points outside the base locus
    Description
        Text
            Given a partition, the base locus and the flats of rank 2 of the arrangement, it returns
            true if all the classes of the partition satisfy the property described in
            @TO Connected@, and false otherwise.
///

doc ///
    Key
       Connected
       (Connected, List, List, List)
    Headline
       tests whether a class is connected through points outside of the base locus
    Usage
        Connected(Class, BaseLocus, Flats)
    Inputs
        Class:List
            the class to check
        BaseLocus:List
            the points of the base locus
        Flats:List
            the flats of rank 2 of the arrangement
    Outputs
        :Sequence
           a pair whose first element is true if the class is connected and false otherwise,
           and whose second element is the chain of elements reached
    Description
        Text
            Given the flats, a class of the partition and the base locus, it returns true if every element
            of the class can be reached from the first one through a chain of elements such that the
            intersection of consecutive elements lies outside of the base locus. As a second element
            it returns the chain that was found.
///

doc ///
    Key
       equiPartition
       (equiPartition, List, ZZ)
    Headline
       all the partitions of a list into classes of the same size
    Usage
        equiPartition(ListToPart, NumberOfClasses)
    Inputs
        ListToPart:List
            the list to partition
        NumberOfClasses:ZZ
            the number of classes of the partitions
    Outputs
        :List
            the list of all the partitions of the given list with the given number of classes
    Description
        Text
            Given a list and an integer it generates all the partitions with the given number of
            classes, in which every class has the same cardinality.
///

doc ///
    Key
        localComponentsTheorem
        (localComponentsTheorem, List, List)
    Headline
        verify the local components theorem
    Usage
        localComponentsTheorem(Flats, Components)
    Inputs
        Flats:List
            of the flats of rank 2 of the arrangement
        Components:List
            of the irreducible components of the resonance variety
    Outputs
        :Boolean
            true if the theorem holds, false otherwise
    Description
        Text
            Verifies that the local components computed from the flats coincide with the local
            components found in Components.
///

doc ///
    Key
        structureTheorem
        (structureTheorem, List)
    Headline
        verify the structure theorem
    Usage
        structureTheorem Components
        structureTheorem(Components, Verbose => true)
    Inputs
        Components:List
            of the irreducible components of the ideal defining the resonance variety
        Verbose => Boolean
            if true it prints all the single checks
    Outputs
        :Boolean
            true if the theorem holds, false otherwise
    Description
        Text
            Given the list of components of the resonance variety, it verifies that the structure theorem
            holds for the given list.
///

doc ///
    Key
        [structureTheorem, Verbose]
    Headline
        print the single checks
    Description
        Text
            If true, @TO structureTheorem@ prints the result of each of the four checks.
///

doc ///
    Key
        localComponents
        (localComponents, Ring, List)
    Headline
        the local components, computed from the flats of rank 2
    Usage
        localComponents(R, Flats)
    Inputs
        R:Ring
            the ring in which the ideals of the components are written
        Flats:List
            of the rank 2 flats of the arrangement
    Outputs
        :List
            of the local components of the resonance variety
    Description
        Text
            Given the rank 2 flats (points) of the arrangement it computes the local
            components of the first resonance variety, one for each point of multiplicity at least 3.
///

doc ///
    Key
        separateComponents
        (separateComponents, List)
    Headline
        separate local and non local components
    Usage
        separateComponents(Components)
    Inputs
        Components:List
            of the components of the resonance variety
    Outputs
        :Sequence
            a pair (LocalComponents, NonLocalComponents) with the list of local components
            and the list of non local components of the resonance variety
    Description
        Text
            Given the list of irreducible components of the ideal defining the resonance variety, it separates
            the local components from the non local ones.
///
end

-- Things to add:
-- 1. valutare piu verbosità in altri controlli dei teoremi
-- 2. generalizzare a multinet con pesi diversi da 1 (valutare se tenere due funzioni separate, una per le ridotte e una generica,
--    cosi se uno vuole lavorare in modo piu leggero su unesempio in cui bastano quelle ridotte puo usare direttamente quella).
-- 3. aggiungere un tipo per le net
-- 4. aggiungere metodo per generare una net dati dei dati di partenza (da partizione a base locus e vicenversa)
--    Nome metodo: newNet
--    Diverse versioni: Una che che prende in ingresso la il sottoarrangiamento, e la partizione e ritorna la net (calcola il base locus),
--                      Una che prende in ingresso la partizione e il base locus e ritorna la net.
--                      Valutare altre versioni.

-- lavoriamo con le oneNet (net con tutti i pesi a uno)
-- newNet (Subarrangemnt, Partizione):
            -- clacolo il base locus
            -- ritorno la net con il base locus
