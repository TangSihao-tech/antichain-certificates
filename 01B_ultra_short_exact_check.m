// Ultra-short Certificate 01B: no search, no loops, exact arithmetic only.
Q := Rationals();
vmajor, vminor, vrelease := GetVersion();
print "Magma version =", vmajor, vminor, vrelease;
Z := Integers();
E := EllipticCurve([Q!0,Q!0,Q!1,Q!-10713,Q!520204]);

P1 := E![Q!1561/100,Q!-597809/1000,1];
P2 := E![Q!889/25,Q!-53713/125,1];
P3 := E![Q!1072/9,Q!26081/27,1];
P4 := E![Q!7,Q!667,1];

G1 := E![Q!56954/529,Q!-9545969/12167,1];
G2 := E![Q!7,Q!-668,1];
G3 := E![Q!-122,Q!106,1];
G4 := E![Q!889/25,Q!-53713/125,1];

ok1 := G1 eq -P2+P3+P4;
ok2 := G2 eq -P4;
ok3 := G3 eq P1-P3;
ok4 := G4 eq P2;

U := Matrix(Z,4,4,[
    0,-1, 1, 1,
    0, 0, 0,-1,
    1, 0,-1, 0,
    0, 1, 0, 0
]);
d := Determinant(U);

print "relation 1 verified =",ok1;
print "relation 2 verified =",ok2;
print "relation 3 verified =",ok3;
print "relation 4 verified =",ok4;
print "change-of-basis matrix =";
print U;
print "determinant =",d;

assert ok1 and ok2 and ok3 and ok4 and d eq -1;
print "CERTIFICATE 01B VERIFIED: STATED POINTS FORM THE SAME BASIS";
