# Exact single-circle result and universal lower bounds

`formulas.py` evaluates the relative-loop bound and both single-circle minima with mpmath intervals. The rigidity proof in Section 4 fixes a forward traversal of one circle; zero real dynamical integral and transversality constrain the remaining drive. The explicit strong-branch great-circle solution has total length 13.515902… .

`combined.py` bisects the normalized unknown endpoint phase on [0,1]. It first applies the four Aharonov–Anandan inequalities, then a Fourier-spinor constraint in the only unresolved subintervals. `headbounds.py` resolves the adjacent positive harmonic subject to a Gram determinant restriction. `check_five.py` supplies outward-rounded NumPy operators. The squared-error comparison integrates radial strips on both sides of the synchronized return. Every interval terminates with a strict exclusion; a depth overflow raises an exception instead of assigning an unresolved box. On the reference platform, 462 phase boxes establish the strict 12.5512 lower bound. `FOURIER_REVIEW.md` records the Fourier inequalities used by the calculation.

## Radial estimate used by the phase cover

For the strong-branch horizontal spinor lift on normalized Bloch arc length, write \(\chi(s)=\exp[i(\pi-\gamma)s]\zeta(s)\), \(\ell=\pi-\gamma\), \(D=L^2/4-\gamma(2\pi-\gamma)\), and \(\nu=\sqrt{\pi^2+D}\). Its endpoints on the real unit three-sphere are antipodal. If \(e_\theta\) is the round polar tangent from the initial spinor and \(H=\chi'-\pi e_\theta\), direct integration gives \(\int_0^1|H|^2=D\). The polar angle differs from \(\pi s\) by at most \(h=\nu-\pi\). For the imaginary part \(m\) of the ground coordinate, the radial projection and Cauchy–Schwarz give

\[
 |m(s)-(\ell/\pi)\sin(\pi s)| \leq |\ell|sh+
 \sqrt{D\,[s/2-\sin(2\pi s)/(4\pi)+sh]}.
\]

The real ground coordinate differs from \(\cos(\pi s)\) by at most \(h\). Combining both component estimates encloses the strong-branch polarization. Reflection gives the corresponding terminal bound. The program intersects these bounds with the northern and southern strips, applies the exact common-field synchronization and checks the weighted moment exclusion. Division by polarization is restricted to strips on which its sign is certified. The search variable is the unknown return phase, and no time mesh or phase grid is imposed on the physical drive.
