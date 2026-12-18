// Web certificate 05: exact enumeration in [-7,7]^4.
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

print "============================================================";
print "WEB CERTIFICATE 05: EXACT ENUMERATION IN [-7,7]^4";
print "============================================================";

search_bound := 7;
integral_points := [];
target_points := [];
exceptional_points := [];
number_checked := 0;
zero_vector_count := 0;

for n1 in [-search_bound..search_bound] do
for n2 in [-search_bound..search_bound] do
for n3 in [-search_bound..search_bound] do
for n4 in [-search_bound..search_bound] do
    number_checked +:= 1;
    P := n1*P1 + n2*P2 + n3*P3 + n4*P4;

    if P eq E!0 then
        assert n1 eq 0 and n2 eq 0 and n3 eq 0 and n4 eq 0;
        zero_vector_count +:= 1;
    else
        x := Q!P[1];
        y := Q!P[2];

        Dxy :=
            288*x^2 + 5*x*y - 95951*x - 8507*y + 6618599;

        if Dxy eq 0 then
            Append(~exceptional_points,<n1,n2,n3,n4,P>);
        else
            mrat := (x-5866)*(25*x-889)/Dxy;
            srat :=
                -3*(373*x^2 + 5*x*y - 62303*x - 1566*y + 2338958)
                /Dxy;

            if Denominator(mrat) eq 1 and Denominator(srat) eq 1 then
                m := Z!mrat;
                s := Z!srat;
                F :=
                    3*m^3 + 12*m^2*s + 6*m^2 + 12*m*s^2
                    + 18*m*s - 3*m - 2*s^3 - 15*s^2 - 31*s - 12;
                assert F eq 0;

                Append(~integral_points,<n1,n2,n3,n4,m,s,P>);
                if m ge 7 and 6*m lt s and s lt 7*m then
                    Append(~target_points,<n1,n2,n3,n4,m,s,P>);
                end if;
            end if;
        end if;
    end if;
end for;
end for;
end for;
end for;

assert number_checked eq 15^4;
assert zero_vector_count eq 1;
assert #integral_points eq 2;
assert #exceptional_points eq 2;
assert #target_points eq 0;
assert &and[
    (Tup[5] eq 1 and Tup[6] eq -2)
    or (Tup[5] eq 0 and Tup[6] eq -4)
    : Tup in integral_points
];

print "number checked =", number_checked;
print "zero vector handled separately =", zero_vector_count;
print "integral inverse images =";
for Tup in integral_points do
    print Tup;
end for;
print "exceptional inverse-map points =";
for Tup in exceptional_points do
    print Tup;
end for;
print "number of target points =", #target_points;

certificate_05_ok :=
    number_checked eq 15^4
    and zero_vector_count eq 1
    and #integral_points eq 2
    and #exceptional_points eq 2
    and #target_points eq 0
    and &and[
        (Tup[5] eq 1 and Tup[6] eq -2)
        or (Tup[5] eq 0 and Tup[6] eq -4)
        : Tup in integral_points
    ];
assert certificate_05_ok;
if certificate_05_ok then
    print "CERTIFICATE 05 VERIFIED: NO TARGET INTEGER SOLUTIONS";
end if;
