# Maple implementation of Symbolic Integration in Weierstrass-like Extensions

Save weierstrass_reduction.txt and weierstrass_examples.mpl in the same directory. In a Maple worksheet, set the current directory to that folder or use absolute paths in the read commands. Use 1-D Maple input.

```maple
read "weierstrass_reduction.txt":
R := WeierstrassReduction:
K := R:-QuadraticField(4*t^3-g2*t-g3, t, y, x):
g, h, s, ell, eta := R:-WholeReduction(t^4, K);
R:-Normalize(t^4 - R:-Deriv(g, K) - h - s - ell - eta, K);
```

Here `t` and `y` are unassigned Maple names, `y` represents $t'$, and `x` is the base variable. Symbols `g2` and `g3` are constants under `diff(..., x)`. This call gives

$$
g=\left(\frac{t^2}{14}+\frac{5g_2}{168}\right)y,
\qquad h=s=\ell=0,
\qquad \eta=\frac{5g_2^2}{336}+\frac{g_3}{7}t.
$$

The last command checks the decomposition and returns zero.

## Procedures

| Maple call | Output |
| --- | --- |
| `SplittingFactorization(D, m, t, y, x)` | $D_N,D_S$. Their product is $D$, with the leading coefficient assigned to $D_N$. |
| `Field(m, t, y, x, basis)` | Field description for general Hermite reduction. Supply $m(t,y)$ and an integral basis as a list of expressions. |
| `QuadraticField(q, t, y, x)` | Field description for $y^2=q(t)$ with integral basis $[1,y]$. |
| `Normalize(f, K)`, `Deriv(f, K)` | Power-basis representatives for $f$ and its total derivative. |
| `FractionDecomposition(f, K)` | Monic denominator $D$ and list $[A_1,\ldots,A_n]$, where $f=\sum_i A_i\omega_i/D$. |
| `CanonicalParts(f, K)` | $\mathcal N(f),\mathcal S(f)$. The polynomial contribution belongs to $\mathcal S(f)$. |
| `DifferentialDenominator(K)` | Monic differential denominator $e$ for the chosen integral basis. |
| `HermiteReduction(f, K)` | $g,f_0,h$, with $\mathcal N(f)=g'+f_0+h$. The denominator of $f_0$ divides $e$, and $h$ has proper coefficients with a squarefree normal denominator coprime to $e$. |
| `SpecialReduction(f, K)` | $g,f_1,s$, with $\mathcal S(f)=g'+f_1+s$. The denominator of $f_1$ divides $q_N$, and $s$ is a proper multiple of $y$ with squarefree special denominator. |
| `PolynomialReduction(f, K)` | $g,f_2,\eta$, with $f=g'+f_2+\eta$. The input denominator must divide $q_N$. The coefficients of $f_2$ are proper fractions and $\deg_t\eta<\deg_t q-1$. |
| `WholeReduction(f, K)` | $g,h,s,\ell,\eta$, with $f=g'+h+s+\ell+\eta$. Here `ell` is the output $f_2$ of polynomial reduction applied to $f_0+f_1$. |
| `InFieldPrimitive(f, K)` | A primitive in $K$, or `FAIL` if no primitive exists. Uses rational integration in the base variable after the reductions. |
| `ElementaryDegreeObstruction(eta, K)` | Whether the supplied polynomial remainder exceeds the degree bound in the corollary. Under the corollary's assumptions, `true` rules out an elementary integral. |
| `WpPowerReduction(n, t, y, g2, g3)` | $g,\eta$ for the `n >= 0` Weierstrass power recurrence, with $t^n=g'+\eta$. Use `WholeReduction` for negative powers. |

The default base is a rational-function field with derivation $d/dx$, using exact coefficients and symbolic constants. You can pass a Maple procedure in place of `x`. It must implement the coefficient-wise derivation on rational expressions while holding `t` and `y` fixed. With this choice, pass a base solver as the third argument to `InFieldPrimitive` when a nonzero constant-in-`t` remainder needs integration. The solver receives that remainder and returns a base primitive or `FAIL`.

The general `Field` constructor takes an absolutely irreducible monic relation and a global integral basis as inputs, as in the Hermite theorem. Special, polynomial, and whole reduction require a `QuadraticField` model with squarefree $q$ and $\deg_t q\ge 3$. The constant-special-point hypothesis is an assumption on that model. The implementation checks the special factors encountered in the input and raises an error if one falls outside the hypothesis.


## Run the examples

```maple
read "weierstrass_examples.mpl":
```

