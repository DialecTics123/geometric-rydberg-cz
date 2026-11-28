# A validated north-pole shooting root for the equatorial parking extremal

This release proves that exactly one triple (t,h,a_R) in the specified small real cube sends the selected positive-turn-rate Briot–Bouquet germ to both north poles. It proves stationarity of this joined control once the geometric switching, reflection and endpoint arguments in the accompanying derivation are applied. Uniqueness concerns this branch and this cube. It gives neither positive second variation nor exclusion of other controls.

## Reproduce

Keep lockproof_regular and lockproof_bb as adjacent directories. Use a C++17 compiler and a Python installation containing NumPy and mpmath. In lockproof_regular run

    g++ -std=c++17 -O2 -fPIC -shared -ffp-contract=off flow.cpp -o flow.so
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 validate.py 1e-9 128 9 3

The top-level script runs this calculation in Step 3. No saved launch data, external interval library or optimization solver is needed. The launch is recomputed by default. The binary64 runs assume correctly rounded basic IEEE operations and square roots, the usual underflow mode, finite quantities and no reassociation from compiler fast-math. Dense point matrix products use a conservative error allowance well above the standard dot-product bound. These assumptions can be checked on another implementation by reproducing the calculation.

The cube radius is 10⁻⁹ in all three component coordinates. The first two centres are the exact decimals −0.8972655124061637 and 1.1492678982743525. Its final centre is the exact binary64 number represented by float("1.4133289436854681"). It differs from that decimal by less than 1.2×10⁻¹⁶. The larger cube of radius 10⁻⁷ is checked independently in certified.log by running the same command with radius 1e-7.

## Regular ODE

The first part of the access arc is propagated by the BB certificate up to exact τ₀=1/256. The regular integrator receives twelve physical entries, ordered as the weak and strong r, followed by the weak and strong P, with three rotating-frame Cartesian components per vector. With s_q=√(v_q²+z_q²), use the field in the original backward variable τ as derived in focus1_shoot/README.md. Norms and Hamiltonian invariants are used analytically for the physical conclusions; their near preservation is not used to truncate an interval.

Every local state tube is built by an interval Picard enclosure. Each division and square root needed by the field, including in the variational equations, must be regular on the full tube. At the root true states are on the two unit spheres; successful square-root tests and denominator tests throughout the enclosure also guarantee each access angular maximum is regular. The end parameters vary independently.

## Validated C¹ Taylor maps

For a given local step length d, define Y_k(y) as the coefficients of the flow with initial y in the time variable u=(τ−τ_j)/d. Y_0=y and Y_(k+1)=d[f(Y)]_k/(k+1). Evaluate the coefficients with interval series arithmetic. Up to the penultimate coefficient the state calculation uses the centre point; the last coefficient is evaluated on the whole Picard tube, giving Taylor's rigorous remainder. The C¹ envelope uses forward-mode derivatives of the same recursion. For the final derivative coefficient, the derivative seeds cover the full local variational flow throughout the step. Specifically with T_ij=d sup|Df_ij| the code proves Z≥T+TZ entrywise and bounds the variational matrix by I+[-Z,Z]. The local Taylor order for the point state is 9; the bound on the Jacobian uses order 3, with the third derivative coefficient as the interval remainder. This last enclosure is valid on the convex box covering both the centre and all possible starting states.

For the accumulated arc length, apply the same time Taylor formula to s₁+κsκ, integrating the coefficients explicitly. Moving from the centre to any state in its initial box costs at most the Lipschitz bound on the two transverse vector norms, propagated by the local variational enclosure. The BB part of the same integral is returned independently by bb.initial(...,extras=True).

## Avoiding repeated interval wrapping

For each local step choose an ordinary point matrix M inside the Jacobian enclosure and a componentwise uncertainty Δ at least as large as each deviation. Write the local error relation as e_(j+1)=M e_j+η_j. If R contains |e_j|, the new disturbance bound contains the point-equation defect together with ΔR. For the two parameter derivative columns use reference derivatives propagated by M, and add local disturbance Δ(|S|+R_S) plus the rounding uncertainty of MS. This also works when the initial-state, parameter and derivative errors are correlated since the enclosures allow independent variation.

The implementation stores consecutive blocks of pc-wise affine maps on a binary stack. Combining two blocks propagates the earlier disturbance by the absolute envelope of the *signed matrix product* of the later block; combining the signed products uses separate directed bounds on their rounding and uncertainty. This avoids replacing the signed system by a system of absolute matrices at every single time cell. No cancellation among the unknown disturbances is assumed. For a nonnegative 12-term dot product the routine inflates the binary64 result by 64 machine epsilons plus 10⁻³⁰⁰. This safely bounds summation and multiplication error, including underflow, under the assumptions above. The time mesh consists of stored binary numbers. Adjacent endpoints are within a factor of 2; their difference is exact by Sterbenz's lemma.

## Certifying the boundary equations and the whole gate

The terminal interval for a_R is covered in both time directions by an additional short Picard enclosure. The endpoints F use

    F = (v₁, vκ, z₁ tκ − κ zκ t₁).

The two initial parameter derivatives of F are evaluated by the chain rule. The a_R derivative is the terminal vector field. All three derivative columns are bounded over the whole cube. The q-sector adjoint orthogonalities, axial conservation and zero free-area Hamiltonian give the previously derived exact equivalence with both physical north-pole returns when z₁,zκ>0.

The point preconditioner P is an approximate numerical inverse. Its computed floating entries are treated as exact constants for interval multiplication. In the small cube, the following strict bounds are certified.

- ‖I−P DF‖∞ < 0.045346.
- ‖P F(c)‖∞ < 3.640×10⁻¹¹.
- ‖I−P DF‖∞ + ‖P F(c)‖∞/10⁻⁹ < 0.081736.

Thus x↦x−P F(x) is a contraction and maps the cube strictly into itself. Since ‖I−P DF‖∞<1, P is nonsingular as well. The fixed point is the unique root in the cube.

The certified arc invariants for the root are

    13.2826346658 < J < 13.2826354125
    10.2503873598 < A < 10.2503873759.

They include the strict nonzero holding times h. The analytic parking selector λ(u) has endpoints exactly −1; its maximum is at u=0 because 0<h<π/2, t<0, and sin u≥u cos u on [0,h]. The computed centre value is in (−0.165864880,−0.165864870). Thus the full parking interval satisfies the allowed subgradient constraint |λ|≤1. The exact reflection/repetition construction yields a purely geometric CZ and the free local-phase transversality by P_q·r_q=0 at both poles.
