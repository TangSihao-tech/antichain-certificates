// Certificate 01A: compute and certify the full Mordell-Weil group only.
// This shortened web version deliberately omits the change-of-basis search.

Q := Rationals();
vmajor, vminor, vrelease := GetVersion();
print "Magma version =", vmajor, vminor, vrelease;
E := EllipticCurve([Q!0, Q!0, Q!1, Q!-10713, Q!520204]);

P1 := E![Q!1561/100, Q!-597809/1000, 1];
P2 := E![Q!889/25,   Q!-53713/125,    1];
P3 := E![Q!1072/9,   Q!26081/27,      1];
P4 := E![Q!7,        Q!667,           1];
Ps := [P1,P2,P3,P4];

print "============================================================";
print "CERTIFICATE 01A: FULL MORDELL-WEIL GROUP";
print "============================================================";
print E;

assert &and[P in E : P in Ps];
print "the four stated points lie on E = true";

T, torsion_map := TorsionSubgroup(E);
print "torsion subgroup =";
print T;

MW, mwmap, rank_proved, saturation_proved := MordellWeilGroup(E);
MWgens := [mwmap(MW.i) : i in [1..Ngens(MW)]];
MWrelations := Relations(MW);
print "abstract Mordell-Weil group =";
print MW;
print "Magma-selected generators =";
print MWgens;
print "number of abstract-group generators =", Ngens(MW);
print "number of defining relations =", #MWrelations;
print "rank proved =", rank_proved;
print "full group (saturation) proved =", saturation_proved;

certificate_01A_ok :=
    #T eq 1
    and Ngens(MW) eq 4
    and #MWrelations eq 0
    and #MWgens eq 4
    and rank_proved
    and saturation_proved;

assert certificate_01A_ok;
if certificate_01A_ok then
    print "CERTIFICATE 01A VERIFIED: FULL MORDELL-WEIL GROUP";
end if;
