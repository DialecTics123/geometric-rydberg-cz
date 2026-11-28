# Certification of the analytic launch from an equatorial parking junction

This is a certificate for one germ with positive incoming turn rate, and for its propagation up to τ₀=1/256. The north-pole terminal root and local optimality require independent arguments. All clocks and pulse amplitudes in this computation have been removed by the optical-area parametrization.

## Coordinates and non-singular integral equations

Backwards optical area is τ, measured from the junction. Let W=(t₁,v₁,z₁,P₁x,P₁y,P₁z,Pκx,Pκy,Pκz). Take vκ=−τV, zκ=τ²Z, tκ=−sqrt(1−τ²V²−τ⁴Z²). With s₁=sqrt(v₁²+z₁²), S=sqrt(V²+τ²Z²), the real, incoming sheet uses sκ=τS for τ>0. In the complex proof all square roots continue from the positive real choices. The real physical Bloch speed is only identified with this analytic sheet on τ>0.

The three evolution systems are

    W′=f(τ,W,V,Z),
    τV′=−V+G(τ,W,V,Z), G=−ωtκ−κτ²Z,
    τZ′=−2Z+κV.

The explicit f, ω and initial W₀,V₀=ω(0),Z₀=κV₀/2 are in trap.py functions calc and data. The normalized ratios are vκ/sκ=−V/S, zκ/sκ=τZ/S, zκ²/sκ³=τZ²/S³. Consequently every right-hand side entering f and G is holomorphic around each junction in the admitted parameter neighborhood. G(0,W,V,Z) depends only on W.

Equivalently W=W₀+τ∫₀¹f(aτ)da, V=∫₀¹G(aτ)da, Z=κ∫₀¹a V(aτ)da. These integral operators select a unique bounded continuous germ with the stated initial values and give its holomorphic solution, jointly in time and the two shooting parameters near the initial data. For a direct proof, choose weights ε,1,1 for perturbations of W,V,Z. On a small neighborhood the V operator has Lipschitz bound C ε+o(1) since the V,Z derivatives of G vanish at τ=0 for every W in that neighborhood. The Z Lipschitz bound is κ/2<1. The W Lipschitz bound is O(r/ε) on a time disk of radius r. Choose ε first, then r, and use the contraction mapping theorem in the sup norm for functions with common initial data inside a fixed closed polydisk (bounded analytic functions for complex parameters). The initial constant guess and its first image are arbitrarily close for small r. Equivalently this is the Briot–Bouquet nonresonant analytic branch.

## Uniform complex-time radius and two sensitivity tails

Real parameter centres are the decimal numbers TC=−0.8972655124061637 and HC=1.1492678982743525. Allow *complex* perturbations of both parameters of modulus at most 10⁻⁵. In the complex time disk |τ|≤1/100 put the following bounds on |Wᵢ(τ)−Wᵢ(0)|, |V−V₀| and |Z−Z₀| in order:

    .00235 .0071 .00197 .0164 .00160 .0101 .00427 .00630 .0140 .123 .092

Check them by substituting complex disks into calc, bounding each regular variation by .01 sup|fᵢ|, the V variation by sup|G−V₀| and the Z variation by κ·.123/2. For V the implementation uses two disks about independent real interval centres for G and V₀, which is conservative. The resulting ratios of these bounds to their proposed radii are all less than .962. Every reciprocal and square root is guarded against its singularity. ball.py tracks complex disks with a real interval of centres; multiplication, reciprocal and positive-root bounds follow from the triangle inequality and Re sqrt(z)≥sqrt(Re z), for Re z>0. The sine and cosine of a perturbed real parameter have error bounded by r exp(r). All arithmetic in the test is directed by mpmath.iv.

For clarity about continuation, start in the local holomorphic germ above and continue radially. At a first contact with the boundary of the trapping polydisk the integral formula gives the *strict* interior inequality just verified, so no contact occurs. The ordinary holomorphic vector field away from τ=0 is bounded and regular on a neighborhood of that compact set; the solution and its analytic parameter dependence therefore extend to the whole disk (to see the full-disk assertion, continue the Taylor disk at each point of its limiting circle). This also supplies uniform bounds on the magnitudes Mᵢ of W,V,Z used in the Taylor remainder. On the real subinterval the checks also ensure V>0, Z>0 and z₁>0.

There is also a direct construction on the full complex disk that avoids invoking analytic continuation. Start with the constant initial functions W₀,V₀,Z₀ and simultaneously iterate the three integral formulas above. Every iterate is jointly holomorphic on the open complex polydisk and satisfies the indicated uniform bounds since the inequalities prove a self-map. The constant terms are always the specified data. Once the order <n coefficients have stabilized, the regular variables at order n stabilize after the next iteration, the V coefficient at order n after one more (Gₙ depends on Wₙ but not Vₙ,Zₙ) and Zₙ after one further iteration. Thus each finite Taylor coefficient is eventually fixed, uniformly as a holomorphic function of the parameters. The common Cauchy tail bound on each smaller time disk makes the Picard iterates Cauchy there. Their holomorphic limit solves the integral equations; uniqueness of bounded analytic solutions on the admitted germ follows recursively and then by continuation. This also shows why no contraction bound at the outer radius .01 is necessary.

## Taylor evaluation and outward endpoints

Expand all equations in ordinary power series in τ. For n≥1, first compute Wₙ=[τ^{n−1}]f/n. Next take Vₙ=[τⁿ]G/(n+1), Zₙ=κ Vₙ/(n+2). At this stage Gₙ only uses lower V,Z terms and W through order n, because G(0,W,V,Z) is independent of V and Z. The code writes provisional zeros in those two slots during Gₙ evaluation and invalidates higher graph layers before the following iteration. The coefficient operations are dual interval numbers, giving value and both first parameter derivatives without finite differences.

For T=1/256 and degree N=56 the tail by Cauchy in τ is ≤Mᵢ(100T)^{N+1}/(1−100T). In the real parameter box |t−TC|,|h−HC|≤4.9×10⁻⁶, a complex circle of radius 5×10⁻⁶ in either parameter fits in the previous polydisk. Cauchy on that circle bounds the corresponding derivative of the *entire Taylor remainder* by the preceding bound divided by 5×10⁻⁶. Add these separate tails after Horner evaluation; reconstruct tκ,vκ,zκ with dual intervals. Optional integrals are φ(τ)−φ(0)=−∫ω and ℓ(τ)=∫(s₁+κsκ). The complex test also verifies sup|ω|<5 and sup|s₁+κτS|<3, implying bounds .05,.03 on the extra integrated states.

## Reproduction

Use a Python environment with mpmath. For the complete launch proof plus center and sensitivity evaluation:

    python3 bb.py
    python3 bb.py 1e-7

The first line yields the 12 triples (state, d/dt, d/dh); the second allows t,h to vary simultaneously and independently over the stated real radius. The parent certificate can import bb.initial(t,h,extras=False). Input intervals use mpmath.iv; the optional T and polynomial degree can be changed if still inside the proved complex disk. The certificate itself uses directed assertions in bb.enclosure()/initial() and prints the resulting outward intervals. Data produced by the separate finite-difference or reference IVP comparisons are only a coding diagnostic.
