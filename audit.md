# Scope and checks

## Search and prior work

We read original studies of stellar line shapes, inclination, rotational shear and local broadening, and work on Gaussian convolution using matched moments. Search terms included stellar differential rotation, inclination from line profiles, limb darkening, rotational broadening, Fourier zeros, compact support and Gaussian location mixtures. The note lists the closest sources we used. Related project records include Zeeman spectra for a distribution of velocities and magnetic fields. Here the unknowns are a rotation law and inclination for an unresolved disk, with a known projected equatorial speed. We found no determination of this normalized ambiguity. Literature coverage is necessarily incomplete.

The line model omits center-to-limb changes of local width, spots, gravitational darkening and oblateness. Its linear limb weight includes both a constant and a term proportional to the direction cosine. The admissible class bounds curvature of an inverse latitude coordinate. A rigid rotator is excluded. The result should not be extrapolated to arbitrary line physics.

## Checks of the proof

- At fixed squared sine of latitude and fixed positive projected velocity, the four direction cosines have the signs of the two latent coordinates. Summing positive parts gives twice a maximum. Squared positive parts instead give twice the sum of squares. These separate the two leading terms at the wing. Both pole and equator integrals are finite.
- The transform has endpoint value 5/3 for every star because the projected area integral of the limb weight is 5π/3. Its moment of degree k in the complementary coordinate corresponds to velocity moment 2k+2. The zeroth velocity moment must be handled separately.
- The edge inverse becomes singular for zero shear. Retaining the specified curvature margins ensures the initial slope stays below one. For the upper estimate, the two filters of widths n and 2n have different responses to the two leading powers.
- For the lower estimate an earlier candidate bound H(s) ≥ s/1.3 failed close to zero already for the reference law. The corrected estimate H(s) ≥ 0.7s follows from the chord bound on the inverse coordinate. Both kernel contributions together are still below 0.7 in the weighted estimate. The exact arithmetic test uses the corrected bound.
- We checked the change of variables removing the support boundary in the angular integral. Near zero the inverse scale tends to 0.4 for the chosen reference. The derivative of the weighted average S(u)/u contributes a factor 1/2 in the curvature estimate. The singular term remaining in the other integral cancels with the local power and the target coefficient.
- The compact fixed point argument only requires an invariant set. No globally convergent numerical inversion is assumed. The construction works at a fixed sufficiently small amplitude for all sufficiently large integers. The paper supplies no optimal threshold for either.

## Finite examples

The exact checker expands the trigonometric factor by integer convolution. It verifies 61 zero coefficients across degrees N equal to 2, 3, 4, 7, 13 and 32, and verifies the first surviving coefficient in each example. It rejects seven corrupted tests, including shifts of the high frequency in both directions.

For the disk calculation, we used latitude integrals to solve the transformed profile equation on two grids. At the last point we used the known total-mass identity after checking the direct quadrature against it. An initial test demanding agreement there to near machine precision reflected quadrature error from the interpolated derivative. This endpoint check permits 2 times 10 to the minus 8. Interior residuals are checked separately. A second code path uses observer coordinates, projected radius, viewing azimuth and inversion of the spline to compute moments of the implied velocities. The comparison does not rely on the transformed moment formula. Discrepancies for small differences can be dominated by finite precision. Neither the moment beyond the matching degree nor the small spectral uncertainty is reliably resolved by this diagnostic for all examples.
