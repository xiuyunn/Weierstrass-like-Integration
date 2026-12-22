# Run from the directory containing both .mpl files:
#   maple weierstrass_examples.mpl
# Or in 1-D Maple input after setting the current directory:
#   read "weierstrass_examples.mpl":
read "weierstrass_reduction.mpl":

RunWeierstrassExamples := proc()
    local R, Check, Same, Identity, t, y, x, g2, g3, K, C, V, B, q, m, d,
          dn, ds, f, nf, sf, g, f0, f1, h, s, ell, eta, fPoly, fSpecial,
          fNormal, expected, result, j, recG, recEta, coeffDeriv, H, rejected;

    R := WeierstrassReduction;
    Check := proc(condition, message)
        if not condition then error "%1", message; end if;
    end proc;
    Same := proc(a, b, field, message)
        Check(evalb(R:-Normalize(a-b, field) = 0), message);
    end proc;
    Identity := proc(f, g, residual, field, message)
        Same(f, R:-Deriv(g, field)+residual, field, message);
    end proc;

    # The final splitting example from the original worksheet, with its unit.
    m := y^2-(t^3-2*t-1);
    d := x^2*(t+1)^2*(t-x)^2*(x*t-2);
    dn, ds := R:-SplittingFactorization(d, m, t, y, x);
    Check(evalb(normal(ds-(t+1)^2) = 0), "worksheet splitting special part");
    Check(evalb(normal(dn*ds-d) = 0), "worksheet splitting product");
    dn, ds := R:-SplittingFactorization(3/x, m, t, y, x);
    Check(evalb(normal(dn-3/x) = 0 and ds = 1), "constant denominator split");

    # The paired Hermite and special examples in main(3).tex.
    K := R:-QuadraticField(4*t^3+4, t, y, x);
    f := ((t^2-t-1)*y-4+(2*x+2)*t^4+(4*x+2)*t^3-4*x*t^2-4*t)/((t+1)*t^2);
    nf, sf := R:-CanonicalParts(f, K);
    Same(nf, (-4-y)/t^2, K, "paper example normal part");
    Same(sf, (2*(x+1)*t^2+2*(2*x+1)*t-4*x+y)/(t+1), K,
         "paper example special part");
    g, f0, h := R:-HermiteReduction(f, K);
    Identity(nf, g, f0+h, K, "paper Hermite identity");
    Same(f0, -2*t, K, "paper Hermite obstacle");
    Same(h, 0, K, "paper Hermite remainder");
    g, f1, s := R:-SpecialReduction(f, K);
    Identity(sf, g, f1+s, K, "paper special identity");
    Same(f1, 2*t, K, "paper special obstacle");
    Same(s, 0, K, "paper special remainder");
    g, h, s, ell, eta := R:-WholeReduction(f, K);
    Same(g, (1+y)/t+x*y/(t+1), K, "paper example primitive");
    Check(evalb([h,s,ell,eta] = [0,0,0,0]), "paper example remainders");

    # Both high-pole stages must repeat and keep the prescribed simple poles.
    fNormal := R:-Deriv((1+y)/t^3+(2-y)/(t-1)^2, K)+1/(t-2);
    fSpecial := R:-Deriv((1+x*y)/(t+1)^3+y/(t^2-t+1)^2, K)+y/(t+1);
    f := normal(fNormal+fSpecial+t^5+x*t*y);
    g, h, s, ell, eta := R:-WholeReduction(f, K);
    Identity(f, g, h+s+ell+eta, K, "mixed repeated poles identity");
    Same(h, 1/(t-2), K, "mixed simple normal remainder");
    Same(s, y/(t+1), K, "mixed simple special remainder");
    Check(evalb(ell = 0 and degree(eta,t) < 2), "mixed polynomial remainder shape");
    Same(R:-Normalize(1/(y+1), K), (y-1)/(4*t^3+3), K, "rationalization");
    result := [R:-WholeReduction(0, K)];
    Check(evalb(result = [0,0,0,0,0]), "zero input");

    # Even-degree q and coefficient-dependent polynomial y-part.
    B := R:-QuadraticField(t^4-t, t, y, x);
    fPoly := R:-Deriv(x^2*t^2*y+x*t^4, B)+t^2;
    g, ell, eta := R:-PolynomialReduction(fPoly, B);
    Identity(fPoly, g, ell+eta, B, "even-degree polynomial identity");
    Check(evalb(ell = 0 and eta = t^2), "even-degree polynomial remainder");

    # A variable-coefficient q exercises the differential denominator.
    # These are decomposition checks with only constant special blocks.
    q := (t-1)*(t+1)*(t-x);
    V := R:-QuadraticField(q, t, y, x);
    Check(evalb(normal(R:-DifferentialDenominator(V)-(t-x)) = 0),
          "moving differential denominator");
    f := R:-Deriv((1+y)/(t-x)^2+y/(t-1)^2+x*t^2*y, V)
         +y/(t+1)+1/(t+2)+t;
    g, h, s, ell, eta := R:-WholeReduction(f, V);
    Identity(f, g, h+s+ell+eta, V, "moving differential denominator identity");
    Same(h, 1/(t+2), V, "moving q normal remainder");
    Same(s, y/(t+1), V, "moving q special remainder");
    Same(ell+eta, t, V, "moving q polynomial and q_N remainders");
    g, ell, eta := R:-PolynomialReduction(y/(t-x), V);
    Check(evalb(g = 0 and eta = 0), "proper q_N fraction");
    Same(ell, y/(t-x), V, "nonzero q_N remainder");

    # beta=x solves (beta')^2=q(beta) for this q, and is nonconstant.
    H := R:-QuadraticField(t^3-x^3+1, t, y, x);
    nf, sf := R:-CanonicalParts(1/(t-x), H);
    Same(sf, 1/(t-x), H, "classification of a nonconstant special point");
    rejected := false;
    try
        result := [R:-SpecialReduction(sf, H)];
    catch:
        rejected := true;
    end try;
    Check(rejected, "nonconstant special point rejected");

    # General Hermite reduction, non-power integral basis, special correction.
    C := R:-Field(y^3-t, t, y, x, [1,y+1,2*y^2+t]);
    Check(evalb(R:-DifferentialDenominator(C) = t), "cubic differential denominator");
    expected := t*y/(t-1);
    f := R:-Deriv(expected, C);
    g, f0, h := R:-HermiteReduction(f, C);
    nf, sf := R:-CanonicalParts(f, C);
    Identity(nf, g, f0+h, C, "general Hermite normal-part identity");
    Same(g, expected, C, "correction for a special differential-denominator factor");
    Same(f0, 1/6, C, "general Hermite polynomial obstacle");
    Same(h, 0, C, "general Hermite remainder");
    Same(sf, -1/6, C, "general Hermite canonical polynomial part");

    # Rational base-field decision and a custom coefficient derivation.
    Same(R:-InFieldPrimitive(1/x^3+2*x, K), x^2-1/(2*x^2), K,
         "rational base primitive");
    Check(evalb(R:-InFieldPrimitive(1/x, K) = FAIL), "simple base pole");
    Check(evalb(R:-InFieldPrimitive(t, K) = FAIL), "nonzero polynomial remainder");
    Check(R:-ElementaryDegreeObstruction(t, K), "cubic degree obstruction");
    coeffDeriv := u -> x*diff(u,x);
    H := R:-QuadraticField(4*t^3+4, t, y, coeffDeriv);
    Same(R:-InFieldPrimitive(x, H, u -> u), x, H, "custom base primitive");

    # Polynomial reduction and the recurrence must agree, including the sign
    # of the t-term in the polynomial remainder of t^4.
    B := R:-QuadraticField(4*t^3-g2*t-g3, t, y, x);
    Same(R:-Deriv(y, B), 6*t^2-g2/2, B, "differential relation");
    for j from 0 to 8 do
        g, ell, eta := R:-PolynomialReduction(t^j, B);
        recG, recEta := R:-WpPowerReduction(j, t, y, g2, g3);
        Identity(t^j, g, eta+ell, B, "polynomial power identity");
        Identity(t^j, recG, recEta, B, "Weierstrass power recurrence identity");
        Same(g, recG, B, "power primitives agree");
        Same(ell+eta, recEta, B, "power remainders agree");
    end do;
    recG, recEta := R:-WpPowerReduction(4, t, y, g2, g3);
    Same(recEta, 5*g2^2/336+g3*t/7, B, "paper t^4 remainder sign");

    printf("All Weierstrass reduction examples passed.\n");
end proc:

RunWeierstrassExamples():
