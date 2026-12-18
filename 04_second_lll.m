// Web certificate 04: second elliptic-logarithm LLL/CVP reduction.
// Self-contained part of elliptic_computational_certificate_v2.m.

Q := Rationals();
Z := Integers();

vmajor, vminor, vrelease := GetVersion();
print "Magma version =", vmajor, vminor, vrelease;

E := EllipticCurve([
    Q!0, Q!0, Q!1, Q!-10713, Q!520204
]);

P1 := E![Q!1561/100, Q!-597809/1000, 1];
P2 := E![Q!889/25,   Q!-53713/125,    1];
P3 := E![Q!1072/9,   Q!26081/27,      1];
P4 := E![Q!7,        Q!667,           1];
Ps := [P1,P2,P3,P4];

function NormalizedLog(z, omega, RR)
    x := RR!Real(z);
    while x lt 0 do
        x := x + omega;
    end while;
    while x ge omega do
        x := x - omega;
    end while;
    return x;
end function;

function RoundedEllipticData(E, Ps, C, prec)
    RR := RealField(prec);
    periods := Periods(E : Precision := prec);
    omega := Abs(RR!Real(periods[1]));

    u := [];
    for i in [1..4] do
        zi := EllipticLogarithm(Ps[i] : Precision := prec);
        Append(~u, NormalizedLog(zi, omega, RR));
    end for;

    R<t> := PolynomialRing(Q);
    K<a> := NumberField(t^3 - 6*t^2 - 6*t - Q!3/2);
    EK := ChangeRing(E,K);

    x0 := (5484 + 8507*a)/(51 + 5*a);
    y0 := (-2361 - 34477*a + 41646*a^2)/(51 + 5*a);
    assert y0^2 + y0 eq x0^3 - 10713*x0 + 520204;

    Q0 := EK![x0,y0,1];
    z0 := EllipticLogarithm(Q0, 1 : Precision := prec);
    u0 := NormalizedLog(z0, omega, RR);

    scaled := [
        (RR!C)*u[1],
        (RR!C)*u[2],
        (RR!C)*u[3],
        (RR!C)*u[4],
        (RR!C)*omega,
        (RR!C)*u0
    ];

    rounded := [Z!Round(x) : x in scaled];

    // Distance from the nearest half-integer boundary.  This is a
    // high-precision stability check, not an interval-arithmetic proof.
    margins := [
        RR!1/2 - Abs(scaled[i] - RR!rounded[i])
        : i in [1..6]
    ];
    minimum_margin := Minimum(margins);
    guard := (RR!1)/(RR!10)^50;
    margin_ok := minimum_margin gt guard;
    assert margin_ok;

    return rounded, minimum_margin, margin_ok;
end function;

function CVPCertificate(rounded)
    r1 := rounded[1];
    r2 := rounded[2];
    r3 := rounded[3];
    r4 := rounded[4];
    rw := rounded[5];
    r0 := rounded[6];

    B := Matrix(Z,5,5,[
        1,0,0,0,r1,
        0,1,0,0,r2,
        0,0,1,0,r3,
        0,0,0,1,r4,
        0,0,0,0,rw
    ]);

    L := LatticeWithBasis(B);
    Bred := LLLBasisMatrix(L);
    Lred := LatticeWithBasis(Bred);
    V := RSpace(Q,5);
    target := V![0,0,0,0,r0];
    CV, d2 := ClosestVectors(Lred,target);

    return B, Bred, target, CV, d2;
end function;

print "============================================================";
print "WEB CERTIFICATE 04: SECOND LLL/CVP REDUCTION";
print "============================================================";

M0_second := 36;
C_second := 10^14;

rounded_second_100, margin_second_100, margin_ok_second_100 :=
    RoundedEllipticData(E,Ps,C_second,100);
rounded_second_150, margin_second_150, margin_ok_second_150 :=
    RoundedEllipticData(E,Ps,C_second,150);
assert rounded_second_100 eq rounded_second_150;
assert margin_ok_second_100 and margin_ok_second_150;
rounded_second := rounded_second_150;

known_rounded_second := [
    Z!21280243348613,
    Z!19317404932168,
    Z!51724675948407,
    Z!39552131548802,
    Z!61513468559117,
    Z!57857075785177
];
assert rounded_second eq known_rounded_second;

print "stable rounded data at 100 and 150 digits =";
print rounded_second;
print "minimum rounding margin at 100 digits =", margin_second_100;
print "minimum rounding margin at 150 digits =", margin_second_150;

B_second, Bred_second, target_second, CV_second, d2_second :=
    CVPCertificate(rounded_second);

assert #CV_second eq 1;
assert d2_second eq 116890;

print "original lattice basis =";
print B_second;
print "LLL-reduced lattice basis =";
print Bred_second;
print "target =";
print target_second;
print "closest vector(s) =";
for v in CV_second do
    print v;
end for;
print "second squared distance =", d2_second;

second_coeffs := Vector(Z,[151,114,-212,190,-31]);
second_lattice_vector := second_coeffs*B_second;
second_displacement :=
    second_lattice_vector - Vector(Z,[0,0,0,0,rounded_second[6]]);
assert second_displacement eq Vector(Z,[151,114,-212,190,7]);
assert &+[x^2 : x in Eltseq(second_displacement)] eq 116890;

threshold2_second :=
    Q!20*M0_second^2 + Q!8*M0_second + Q!1;
assert Q!d2_second gt threshold2_second;

RR_bound := RealField(100);
delta_second :=
    Sqrt(RR_bound!d2_second - RR_bound!4*(RR_bound!M0_second)^2)
    - (RR_bound!4*(RR_bound!M0_second) + RR_bound!1);
M2_real :=
    Sqrt((Log(RR_bound!C_second) + RR_bound!16 - Log(delta_second))
         /(RR_bound!81/100));

print "second delta =", delta_second;
print "second real bound =", M2_real;
assert M2_real gt 7 and M2_real lt 8;
print "SECOND REDUCTION VERIFIED: M <= 7";

certificate_04_ok :=
    rounded_second_100 eq rounded_second_150
    and margin_ok_second_100 and margin_ok_second_150
    and rounded_second eq known_rounded_second
    and #CV_second eq 1
    and d2_second eq 116890
    and second_displacement eq Vector(Z,[151,114,-212,190,7])
    and &+[x^2 : x in Eltseq(second_displacement)] eq 116890
    and Q!d2_second gt threshold2_second
    and M2_real gt 7 and M2_real lt 8;
assert certificate_04_ok;
if certificate_04_ok then
    print "CERTIFICATE 04 VERIFIED: SECOND LLL/CVP REDUCTION";
end if;
