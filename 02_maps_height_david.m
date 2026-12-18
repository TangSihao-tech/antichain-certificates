// Web certificate 02: birational identities and David-parameter
// normalization.
// Self-contained part of elliptic_computational_certificate_v2.m.

Q := Rationals();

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

print "============================================================";
print "WEB CERTIFICATE 02: MAPS AND DAVID PARAMETERS";
print "============================================================";

// Exact rational-function certificate for both birational maps.
Rms<mv,sv> := PolynomialRing(Q,2);
Kms := FieldOfFractions(Rms);
mff := Kms!mv;
sff := Kms!sv;
denff := 51*mff + 5*sff + 15;
xff := (5484*mff + 8507*sff + 4698)/denff;
yff :=
    (-2361*mff^2 - 34477*mff*sff + 52353*mff
     + 41646*sff^2 + 187407*sff + 83292)/(mff*denff);
Fff :=
    3*mff^3 + 12*mff^2*sff + 6*mff^2 + 12*mff*sff^2
    + 18*mff*sff - 3*mff - 2*sff^3 - 15*sff^2 - 31*sff - 12;

curve_residual := yff^2 + yff - xff^3 + 10713*xff - 520204;
expected_residual :=
    -9*(30587*mff + 69410*sff + 34705)
      *(97894*mff + 6941*sff + 27764)*Fff
      /(mff^2*denff^3);
assert curve_residual eq expected_residual;

Dff := 288*xff^2 + 5*xff*yff - 95951*xff - 8507*yff + 6618599;
mback := (xff-5866)*(25*xff-889)/Dff;
sback :=
    -3*(373*xff^2 + 5*xff*yff - 62303*xff - 1566*yff + 2338958)
    /Dff;
assert mback eq mff;
assert sback eq sff;

Fmff :=
    9*mff^2 + 24*mff*sff + 12*mff + 12*sff^2 + 18*sff - 3;
Fsff :=
    12*mff^2 + 24*mff*sff + 18*mff - 6*sff^2 - 30*sff - 31;
xmff := (5484*denff - 51*(5484*mff + 8507*sff + 4698))/denff^2;
xsff := (8507*denff - 5*(5484*mff + 8507*sff + 4698))/denff^2;
differential_residual :=
    (xmff*Fsff - xsff*Fmff)/(2*yff+1) + 1;
expected_differential_residual :=
    -(406437*mff + 69410)*Fff
    /(denff*(-1557*mff^2 - 22983*mff*sff + 34907*mff
             + 27764*sff^2 + 124938*sff + 55528));
assert differential_residual eq expected_differential_residual;

print "exact forward map, inverse map, and differential identities verified";

// The rigorous Neron--Tate height-pairing lower bound is proved
// independently by Certificate 06H.  It is intentionally not inferred
// here from Magma's differently normalized HeightPairingMatrix output.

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

prec_parameters := 150;
RR_parameters := RealField(prec_parameters);
periods_parameters := Periods(E : Precision := prec_parameters);
omega_parameters := Abs(RR_parameters!Real(periods_parameters[1]));
period_area := Abs(RR_parameters!Imaginary(
    periods_parameters[2]*Conjugate(periods_parameters[1])));
period_parameter :=
    3*Pi(RR_parameters)*omega_parameters^2/(3*period_area);

u_parameters := [];
for i in [1..4] do
    zi := EllipticLogarithm(Ps[i] : Precision := prec_parameters);
    Append(~u_parameters,
        NormalizedLog(zi,omega_parameters,RR_parameters));
end for;

Rq<tq> := PolynomialRing(Q);
Kq<aq> := NumberField(tq^3 - 6*tq^2 - 6*tq - Q!3/2);
Eq := ChangeRing(E,Kq);
xq := (5484 + 8507*aq)/(51 + 5*aq);
yq := (-2361 - 34477*aq + 41646*aq^2)/(51 + 5*aq);
assert yq^2 + yq eq xq^3 - 10713*xq + 520204;
Q0q := Eq![xq,yq,1];
zq := EllipticLogarithm(Q0q,1 : Precision := prec_parameters);
u0_parameters := NormalizedLog(zq,omega_parameters,RR_parameters);

point_period_parameters :=
    [ period_parameter*(u/omega_parameters)^2
      : u in u_parameters cat [u0_parameters] ];

hE_parameter := Log(RR_parameters!559565271994368);
assert hE_parameter gt RR_parameters!33.958;
assert hE_parameter lt RR_parameters!33.959;
assert period_parameter gt RR_parameters!16.712;
assert period_parameter lt RR_parameters!16.713;
assert period_parameter lt 51;
assert &and[v lt 34 : v in point_period_parameters];

print "h_E =", hE_parameter;
print "period parameter =", period_parameter;
print "five point-period parameters =", point_period_parameters;
print "HIGH-PRECISION DAVID PARAMETER CHECK: D=3, k=5, E=e, A0=51, Ai=34";

// High-precision numerical checks for the explicit David constant used
// in the paper.  These RealField computations are not interval arithmetic.
// With D=3, k=5, E=e, A0=51, and A1=...=A5=34, the
// normalized constant is bounded above by 5.41*10^218.
RR_david := RealField(150);
c4_david :=
    (RR_david!2.9)*(RR_david!10)^42
    *(RR_david!3)^14*(RR_david!4)^72
    *Exp((RR_david!138.3)*Log(RR_david!7))
    *(RR_david!51)*(RR_david!34)^5;
c4_upper := (RR_david!5.41)*(RR_david!10)^218;
assert c4_david lt c4_upper;

c5_david := RR_david!1 + Log(RR_david!3);
c6_david := RR_david!hE_parameter
    + RR_david!1 + Log(RR_david!3);
assert c5_david lt RR_david!2.099;
assert c6_david lt RR_david!36.099;

// The small-N alternative is exp(e*h_E), which is below 10^41.
small_N_bound :=
    Exp(Exp(RR_david!1)*(RR_david!hE_parameter));
assert small_N_bound lt (RR_david!10)^41;

// Check the endpoint inequality that yields the initial bound
// M < M0_david = 2*10^116.
M0_david := (RR_david!2)*(RR_david!10)^116;
log5M0_david := Log((RR_david!5)*M0_david);
david_denominator :=
    (RR_david!0.81)*M0_david^2 - RR_david!16 - Log(RR_david!2);
print "David endpoint denominator convention = 0.81*M0^2 - 16 - log(2)";
assert david_denominator gt 0;
david_ratio :=
    c4_upper
    *(log5M0_david + RR_david!2.099)
    *(Log(log5M0_david) + RR_david!36.099)^7
    /david_denominator;
assert david_ratio gt RR_david!0.993;
assert david_ratio lt RR_david!0.994;

// The logarithmic derivative of the numerator is below 0.005 at M0.
// Since both summands decrease for M >= M0, this verifies the
// monotonicity comparison used after the endpoint check.
david_log_derivative :=
    1/(log5M0_david + RR_david!2.099)
    + 7/(log5M0_david
         *(Log(log5M0_david) + RR_david!36.099));
assert david_log_derivative lt RR_david!0.005;

print "David c4 =", c4_david;
print "David c4 upper bound =", c4_upper;
print "David c5 =", c5_david;
print "David c6 =", c6_david;
print "small-N bound =", small_N_bound;
print "David ratio at M0 =", david_ratio;
print "David numerator logarithmic derivative at M0 =",
      david_log_derivative;
print "HIGH-PRECISION DAVID CONSTANT CHECKS COMPLETED";

certificate_02_ok :=
    curve_residual eq expected_residual
    and mback eq mff and sback eq sff
    and differential_residual eq expected_differential_residual
    and yq^2 + yq eq xq^3 - 10713*xq + 520204
    and hE_parameter gt RR_parameters!33.958
    and hE_parameter lt RR_parameters!33.959
    and period_parameter gt RR_parameters!16.712
    and period_parameter lt RR_parameters!16.713
    and period_parameter lt 51
    and &and[v lt 34 : v in point_period_parameters]
    and c4_david lt c4_upper
    and c5_david lt RR_david!2.099
    and c6_david lt RR_david!36.099
    and small_N_bound lt (RR_david!10)^41
    and david_denominator gt 0
    and david_ratio gt RR_david!0.993
    and david_ratio lt RR_david!0.994
    and david_log_derivative lt RR_david!0.005;
assert certificate_02_ok;
if certificate_02_ok then
    print "CERTIFICATE 02 VERIFIED: MAPS AND DAVID PARAMETERS";
end if;
