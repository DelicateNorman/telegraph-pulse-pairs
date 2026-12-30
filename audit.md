# Scope and audit

## Physical model and adjacent work

The time unit fixes the mean of the two switching rates at one. For positive modulation the first state exits at rate 1 minus eta and accumulates positive phase. The forward generator acts on columns. Scaling by the square roots of stationary weights makes the generators adjoints of one another. A full period returns the sign to its initial value. The optimized quantity is the logarithmic spectral rate of conditional coherences. A single projected scalar signal can lose the dominant mode.

We checked Ramon's single-source pure dephasing equations and pulse propagators (reference 1 in the note), the discussion of general and unequal intervals in reference 2 and the random telegraph setting of reference 3. Comparisons of specified pulse protocols do not provide the supremum over arbitrary periodic dwell times used here. A search for related Physics Commons entries, including terms for telegraph noise and spin echoes, found no matching optimization problem. This is a limited search.

## Proof checks

- At equal switching rates, the direction is a real line modulo pi. When the invariant interval exists, interior passage counts agree almost everywhere. At the boundary value v = 1 the vector field can vanish at an endpoint, but both signs in a period send that endpoint into the interior. Above one, a complete projective turn has matrix minus the identity. Its time cost is positive. Removing turns still requires accounting for the integer winding of the residual arcs.
- The half trace and the equal-time norm formula were checked from the determinant and direct exponentiation. In the curvature calculation a separate symbolic expansion checked the square difference, the second derivative numerator, and the factorization giving (6). The last trigonometric estimate uses the sign of the derivative of arctan(y) minus 3y/(2+2y), and the polynomial difference (1-x)^2(2x+1)/2.
- For unequal reference parameters, the two left eigenvector normalizations give the two exact tangencies. The majorization of the Hessian is in quadratic form. The strict norm test includes time zero. The trace coefficient multiplying the sine term has opposite imaginary-part conventions for the two adjoint propagators.
- A separate calculation with matrix exponentials, left and right eigenvectors and generalized Hermitian eigenvalues recovered the eight approximate second derivatives at the maxima in Section 8. In table order, first plus then minus, these were (-0.4580, -0.8356), (-0.3828, -0.6893), (-0.0674, -0.1782), (-0.1302, -0.2926). The strict signs follow rigorously from the interval test.
- In Section 9, differentiation gives h_aa = z^2 h and h_bb = conjugate(z)^2 h. The uniform fixed point test is evaluated with the exact inverse at the center enclosed by ball arithmetic. The stationary times are enclosed before applying the two-metric test to the full box. All zero identities at the stationary times are analytical.
- Mutation tests change a slope, a height or one trace coefficient in each fixed example. A further four tests enlarge the target radius to 0.1 without enlarging the time square.

## Independent numerical evidence

The physical generator calculation uses generic matrix exponentiation, an eigenvalue computation and numerical differentiation. It does not use the closed pair formula for these operations. At both precisions the fixed-time prices and margins matched the verifier midpoints within 1e-48. The four prescribed central prices gave roots within 1e-14 of the listed time centers. For four equal-switching examples the projective quadrature agreed with the spectral objective and both independent stationarity residuals were below 1e-48.

The search used 36 sets of parameters, 16 starts each at N = 1 through 4 and dwell times between 1e-6 and 12/max(1,v). At N greater than one the starts included the repeated best pair found and four perturbations. The objective and analytic gradient were checked at random test points against direct exponentiation and centered differences. The largest absolute gradient discrepancy was below 3e-9. None of 108 comparisons exceeded the one-pair value found by more than 1e-8. These are finite local searches. Neither the search nor failure to find a pair of certifying inner products can resolve (1).

All five programs were rerun from copies in a fresh directory and the recorded outputs and plot matched byte for byte in the test environment.
