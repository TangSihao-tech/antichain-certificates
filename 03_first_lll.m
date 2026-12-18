// Web certificate 03: first elliptic-logarithm LLL/CVP reduction.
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
print "WEB CERTIFICATE 03: FIRST LLL/CVP REDUCTION";
print "============================================================";

M0_first := 2*10^116;
C_first := 10^590;

// Exact integer data certified independently by Certificate 07 using
// Arb ball arithmetic.  Certificate 07 proves, for each of the six
// entries z, that
//
//     10^590 I_z subset (r_z - 1/2, r_z + 1/2),
//
// where I_z is a certified interval containing z.  Hence these are the
// unique nearest-integer roundings used in the first lattice.
known_rounded_first := [
    21280243348613294002285816104886200372635670706422349488652152924135527401792550473930430137849519000231859333108273286547719413089863591188248592212402878173424188019570406934915014372891163227500856431105178477231605942325132200622066884320703260676096259733621453828468001694342033022788946784109727352571078703851591401684103842021099939176061948907023969192704014212485961903722035938014303766171156604177954353997000489337679461607120521041343663006727957680978488915828642133515586823935232134669831408877305073313341151444986559610671871589942464073295439156998286317695495251342361,
    19317404932167862200519821039057697873414226108834434368883413872364798906526766545101350646445544108463054767686230443118214347370192552316643232365494481390355774439715577359735997552698549555946276614776949538217079354696373466715313222368178584465458508760885085785298237915905096910711966839597776905685736026965608346003138989784853100011230277536007251091375877484309245246466623118820727603426002609720201468126736119245801615715406142580844579322179207508169627674123650776655381576431625100845116224464342884642010093536736629868396145212074565162196573839400536023829937147771655,
    51724675948407308283972862477492399861701354093728303737469556803582948205970719172462847451600588870908780195469670607017401476105349668810684377180433667314859652127948228834482712614394573755123735248024666848610093812501171234265360009810238624251810518748590001709589073466764486566010047563121210784333442013583725366341524828530663808430433295269922999470703012479779724025128430895051753285746853524173517416086160465708044513657532855157655300271978313012676650086877437492177820722646119865573974032367523688616688412659717287920406206618550416062642085329512196111280311193842289,
    39552131548801700532797129320206707118371161572101374067499014795504788418691913001916930530181220069445562746713218499598579046411601794888271637068651564838234175599344618051920713557862695124655803988896287836001802405672372969900568267961808605486568781872570337777632766222925965289843596718972724496299184069983617675060740915733746814348490818354732644034935866245898457260719406433038634410557698073589088328810336524476495960748813242596776810920929030651456761623083016371867149580415994146037324048410826282746707964879278061208730630503515894254232063929940611316401763109449143,
    61513468559116760409951851435024179046445079514144176562560628649595911061004275702313206065726700498200729052923196511879065742776332770039000063682836778203479418363077579214919446494697072502518903286795587147334746861255067227247340166184250120605686324441322113317095723613213423417659672126756258060052580712898882794346087245617039125633937899098025170063354062304116530968841095263870690366016506811721463658466134384485475823016605953923652827945859532891649178786389215212568178644826464896441315342810432263666057718647523973707966945726260106007504738192797316444994337737835674,
    57857075785176988919296451566844333148039312982021688681798397713213280394127061887716100626968414503124056452018267427851971221005916638208611635782896438811959421694374130819391547098109518805809294194985410406769045287548700781394093478943067339040750905828521696519546326363361440012789063658281752621240930280228721127744114724900841691106585550383996688363810746088628182485100984856974630755055582194678974942445567674619619383326014034758889196487328161844302912635586277430229150892234909689103313147676781869151537551420522020546255264766919373906711866567083285519530387460574644
];

rounded_first_700, margin_first_700, margin_ok_first_700 :=
    RoundedEllipticData(E,Ps,C_first,700);
rounded_first_750, margin_first_750, margin_ok_first_750 :=
    RoundedEllipticData(E,Ps,C_first,750);
assert rounded_first_700 eq rounded_first_750;
assert margin_ok_first_700 and margin_ok_first_750;
assert rounded_first_700 eq known_rounded_first;
assert rounded_first_750 eq known_rounded_first;

// The exact certified integers, rather than floating-point values, are
// used to construct the lattice below.
rounded_first := known_rounded_first;

print "Certificate 07 rounded data reproduced at 700 and 750 digits:";
for x in rounded_first do
    print x;
end for;
print "minimum rounding margin at 700 digits =", margin_first_700;
print "minimum rounding margin at 750 digits =", margin_first_750;

B_first, Bred_first, target_first, CV_first, d2_first :=
    CVPCertificate(rounded_first);

known_d2_first :=
68458651583052304198049256658341101449164082617855023404034831462994523915275720679666489054639119918899321652451357386473101793791173211652658065456026403132013911769143373597219754663454588548340762869144210215948097731569879560663200;

assert #CV_first eq 1;
assert d2_first eq known_d2_first;

print "original lattice basis =";
print B_first;
print "LLL-reduced lattice basis =";
print Bred_first;
print "target =";
print target_first;
print "closest vector(s) =";
for v in CV_first do
    print v;
end for;
print "first squared distance =";
print d2_first;

threshold2_first :=
    Q!20*M0_first^2 + Q!8*M0_first + Q!1;
assert Q!d2_first gt threshold2_first;

// Exact strengthening used in the manuscript: delta_first > 7*10^117.
strong_distance_first := d2_first - 4*M0_first^2
    gt (7*10^117 + 4*M0_first + 1)^2;
assert strong_distance_first;
print "exact lower bound delta_first > 7*10^117 verified =",
    strong_distance_first;

// The manuscript uses log(10)<2.303 and log(7)>1.94.
// The remaining comparison is exact over Q, not a RealField test.
exact_bound_first := 473*(Q!2303/1000) + 16 - Q!194/100;
assert exact_bound_first eq Q!1103379/1000;
assert exact_bound_first lt (Q!81/100)*37^2;
print "exact final comparison for M < 37 verified = true";

RR_bound := RealField(100);
delta_first :=
    Sqrt(RR_bound!d2_first - RR_bound!4*(RR_bound!M0_first)^2)
    - (RR_bound!4*(RR_bound!M0_first) + RR_bound!1);
M1_real :=
    Sqrt((Log(RR_bound!C_first) + RR_bound!16 - Log(delta_first))
         /(RR_bound!81/100));

print "first delta =", delta_first;
print "first real bound =", M1_real;
assert M1_real gt 36 and M1_real lt 37;
print "FIRST REDUCTION VERIFIED: M <= 36";

certificate_03_ok :=
    rounded_first_700 eq rounded_first_750
    and margin_ok_first_700 and margin_ok_first_750
    and rounded_first_700 eq known_rounded_first
    and rounded_first_750 eq known_rounded_first
    and #CV_first eq 1
    and d2_first eq known_d2_first
    and Q!d2_first gt threshold2_first
    and strong_distance_first
    and exact_bound_first lt (Q!81/100)*37^2
    and M1_real gt 36 and M1_real lt 37;
assert certificate_03_ok;
if certificate_03_ok then
    print "CERTIFICATE 03 VERIFIED: FIRST LLL/CVP REDUCTION";
end if;
