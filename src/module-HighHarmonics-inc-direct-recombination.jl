
# Functions in this file cover: the direct-amplitude high-harmonic-generation scheme, Eq. (6.10) of
# internal/maintainance/b26.06-highharmonics-velocity-spherical-derivation-claude.txt (the no-saddle-point,
# velocity-gauge, dipole-velocity SFA amplitude for HHG). All equation numbers below refer to that note.
#
# VERIFICATION STATUS, 08-Dec-2026, stated plainly rather than left implicit:
# + angularWeight_Coulomb (Eq. 6.9, in Volkov) and boundOrbitalMomentumSpace (the Hankel transform, also in
#   Volkov) are each independently verified; see their own docstrings.
# + THE ASSEMBLED FORMULA (Eq. 6.10) ITSELF WAS FOUND WRONG WHILE WRITING THIS FILE, AND FIXED HERE, NOT
#   SILENTLY: the note's first-written version omitted the instantaneous field amplitude A(tau) and the
#   Rayleigh-expansion weight (2L+1)(-i)^L that must multiply each L-term; both are restored below (see the
#   derivation note's own Sec. 6.4 for the correction and why the earlier "(6.9)-(6.10) can be trusted" line
#   was an overclaim -- only (6.9) had actually been checked).
# + beta(t,tau) (Eq. 4.1's p-independent phase) is NOT obtained by reusing StrongField.volkovPhase at p=0,
#   even though that looked "free" (item (e) of the derivation note): StrongField.volkovPhase's own
#   ponderomotive term drops the field's fast (2*omega) oscillation, which is EXACTLY zero only for CIRCULAR
#   polarization (where |A(tau)|^2 is itself constant) -- the case that function was checked against. This
#   module requires LINEAR polarization throughout (Sec. 1 of the derivation note), for which that fast
#   oscillation is genuinely present and beta(t,tau) must stay exact (Sec. 4's own claim).
# + 11-Dec-2026, S48 step 2: alpha(t,tau) and beta(t,tau) are NOW CLOSED FORM, no quadrature paid for either.
#   alpha(t,tau) = A0*`StrongField.envelopeIntegral1`(env,omega,cep,tau,t) directly (same I1 `volkovPhase`
#   uses). beta(t,tau) needed the fast term above, which `envelopeIntegral2` alone does not carry (that one is
#   the DC half of cos^2(omega*sigma+cep) only); `StrongField.envelopeIntegral3`, added for exactly this, is
#   the missing int f(sigma)^2*cos(2*omega*sigma+2*cep) dsigma piece, so beta(t,tau) =
#   (A0^2/4)*(envelopeIntegral2(env,omega,tau,t) + envelopeIntegral3(env,omega,2*cep,tau,t)) is exact for
#   LINEAR polarization throughout, not an approximation traded for speed. Checked against the superseded
#   QuadGK reconstruction of alpha/beta directly (pointwise, several (t,tau) pairs) and against the full v(t)
#   signal on `example-Ih.jl`'s own case -- see the session record for the agreement reached before this was
#   wired in to replace the quadrature calls below.
# + 11-Dec-2026, S48 STEP 3 WAS TRIED AND MEASURED NEGATIVE -- NOT IN THIS FILE. Migrating the OUTER
#   tau-integral to `Levin.integrate` (S(tau) = eps0*(t-tau) - beta(t,tau), closed form since step 2, with
#   S'(tau) = -eps0 + A(tau)^2/2) looked like the natural next step, mirroring the
#   `StrongField.volkovPhase`/`volkovPhaseDerivative` migration -- but Levin's method needs the REMAINING
#   amplitude A(tau)*inner(tau) to be SMOOTH, and it is not: `inner(tau)` is itself the sum of
#   `radialIntegral(L,dt,alpha)`, a chirp/Bessel integral whose complex VALUE carries real oscillatory
#   structure of its own as tau varies (through dt and alpha(tau)), not captured by the explicit phase S(tau)
#   pulled out above. Measured on `example-Ih.jl`'s own 8-point case: Levin forced into many bisections,
#   costing 167.8s against QuadGK's 14.4s for the SAME 8 points -- an 11x SLOWDOWN, not a speedup, and the
#   result also drifted to 2e-5..4e-4 relative deviation (still inside tauTolerance=1e-3, but far from the
#   near-machine-precision step 2 alone gives). Reverted before committing; kept here as a recorded negative
#   result (see the assistant's challenges list, item S48) so this specific approach is not retried. The
#   INNER (p) integral's own Fresnel-chirp/Bessel kernel remains untouched by any of this.
# + computeHighHarmonicGenerationDipoleVelocity was run on the hydrogen-like-krypton test case (Ip=14 eV) with Minneker's own argon
#   pulse parameters (sin^2, lambda=1030nm, I0=1e14 W/cm^2) and checked against the derivation note's Sec.
#   8(b) decidable fact via its TIME-DOMAIN form v(t+T/2)=-v(t) (equivalent to "only odd harmonics", but
#   immune to the spectral broadening a short pulse's own harmonic lines otherwise cause in a naive bin-by-
#   bin DFT check): residual asymmetry shrank from 10-18% on a 3-cycle pulse to 2.6-5.3% on a 10-cycle pulse
#   of the same peak intensity, evaluated near each pulse's center -- exactly the direction and rough scale a
#   genuine envelope-curvature effect predicts, not evidence of a bug. See the module docstring for the full
#   account, including why the first (spectral) attempt at this check was inconclusive on its own.
# + A LITERATURE-SPECTRUM COMPARISON WAS ATTEMPTED 09-Dec-2026 AND IS NOT YET POSSIBLE AT AFFORDABLE COST: the
#   generic adaptive QuadGK quadrature used for the tau/p integrals above leaves a numerical noise floor that
#   sits at or above where a real HHG plateau would need to be resolved (measured, see the module docstring
#   and the assistant's challenges list, item S48). `example-Ih.jl`/`Ii.jl`/`Ij.jl` therefore check only that
#   this function runs and returns physically-sized numbers, not that its spectrum matches a published one.


"""
`HighHarmonics.computeHighHarmonicGenerationDipoleVelocity(comp::HighHarmonics.Computation)`
    ... computes the dipole-velocity signal v_z(t) = <p-hat_z>(t) at every output time in
        `comp.settings.times`, via the jj-coupled, no-saddle-point formula Eq. (6.10) of
        internal/maintainance/b26.06-highharmonics-velocity-spherical-derivation-claude.txt, AS CORRECTED
        (see this file's own header comment):

            v_z(t) = 2 Im  int_{t0}^{min(t,t1)} dtau  A(tau)  e^{i eps_0(t-tau)}  e^{-i beta(t,tau)}
                        sum_{s=+,-} |C_s|^2  sum_L (2L+1)(-i)^L  w_L(l,m_l^{(s)})
                           int_0^{pMax} dp  p^4 |R-tilde_nl(p)|^2  j_L(p alpha(t,tau))  e^{-i(t-tau)p^2/2},

        with A(tau) the instantaneous (linearly polarized) vector-potential amplitude, alpha(t,tau) =
        int_tau^t A(sigma) dsigma, beta(t,tau) = (1/2) int_tau^t A(sigma)^2 dsigma (both in CLOSED FORM via
        `StrongField.envelopeIntegral1`/`envelopeIntegral2`/`envelopeIntegral3`, no quadrature paid for either),
        eps_0 = `comp.initialOrbital.energy`, and the two LS branches (s=+,-), their Clebsch-
        Gordan weights |C_s|^2 and magnetic quantum numbers m_l^{(s)} = mj -+ 1/2, as in Eq. (6.1)-(6.2). The
        bound-state momentum-space table |R-tilde_nl(p)|^2 (`Volkov.boundOrbitalMomentumSpace`) is precomputed
        once on a grid of `comp.settings.pMax`/400 points and linearly interpolated, since it depends only on
        the bound orbital, not on (t,tau) -- the efficiency step already taken in the cost-sizing measurement
        this module's docstring cites. An `Array{Float64,1}`, parallel to `comp.settings.times`, is returned.
"""
function computeHighHarmonicGenerationDipoleVelocity(comp::HighHarmonics.Computation)
    set   = comp.settings;   beam = comp.beam;   env = comp.envelope;   grid = comp.grid;   orb = comp.initialOrbital
    l     = Basics.subshell_l(orb.subshell);   j = AngularJ64(Basics.subshell_2j(orb.subshell)//2)
    eps0  = orb.energy;      omega = beam.omega
    mj    = set.mj;          mj2   = Basics.twice(mj)

    mlPlus  = div(mj2-1, 2);   mlMinus = div(mj2+1, 2)
    Cplus   = abs(mlPlus)  <= l ?
                  AngularMomentum.ClebschGordan(AngularJ64(l), AngularM64(mlPlus),  AngularJ64(1//2), AngularM64( 1//2), j, mj) : 0.0
    Cminus  = abs(mlMinus) <= l ?
                  AngularMomentum.ClebschGordan(AngularJ64(l), AngularM64(mlMinus), AngularJ64(1//2), AngularM64(-1//2), j, mj) : 0.0

    Ls      = 0:2:(2l+2)
    wLplus  = [abs(mlPlus)  <= l ? Volkov.angularWeight_Coulomb(l, mlPlus,  L) : 0.0   for L in Ls]
    wLminus = [abs(mlMinus) <= l ? Volkov.angularWeight_Coulomb(l, mlMinus, L) : 0.0   for L in Ls]
    rayleigh = [(-1.0im)^L * (2L+1)   for L in Ls]

    pMax   = set.pMax
    ptable = range(0.0, pMax, length=400)
    Rtable = [Volkov.boundOrbitalMomentumSpace(l, orb, p, grid)^2   for p in ptable]
    function Rtilde2(p::Float64)
        p <= 0.0     &&  return( Rtable[1] )
        p >= pMax    &&  return( 0.0 )
        idx = searchsortedlast(ptable, p);   idx >= length(ptable)  &&  return( Rtable[end] )
        x0, x1 = ptable[idx], ptable[idx+1];   f = (p-x0)/(x1-x0)

        return( (1-f)*Rtable[idx] + f*Rtable[idx+1] )
    end

    Afield(sigma) = beam.A0 * StrongField.envelopeValue(env, sigma, omega) * cos(omega*sigma + beam.cep)

    function alphaOfTauT(t::Float64, tau::Float64)
        beam.A0 * StrongField.envelopeIntegral1(env, omega, beam.cep, tau, t)
    end

    function betaOfTauT(t::Float64, tau::Float64)
        (beam.A0^2/4) * ( StrongField.envelopeIntegral2(env, omega, tau, t) +
                           StrongField.envelopeIntegral3(env, omega, 2*beam.cep, tau, t) )
    end

    function radialIntegral(L::Int64, dt::Float64, alpha::Float64)
        absAlpha = abs(alpha);   signFix = alpha < 0 ? (-1.0)^L : 1.0
        f(p)     = p^4 * Rtilde2(p) * signFix * GSL.sf_bessel_jl(L, p*absAlpha) * cis(-dt*p^2/2)

        return( QuadGK.quadgk(f, 0.0, pMax; rtol=set.radialTolerance)[1] )
    end

    (t0, t1) = StrongField.pulseSupport(env, omega)

    vz = zeros(length(set.times))
    for  (it, t) in enumerate(set.times)
        function integrand(tau)
            dt      = t - tau
            alpha   = alphaOfTauT(t, tau)
            beta    = betaOfTauT(t, tau)
            inner   = sum(rayleigh[i]*wLplus[i] *radialIntegral(Ls[i], dt, alpha)  for i in eachindex(Ls)) * abs2(Cplus)  +
                      sum(rayleigh[i]*wLminus[i]*radialIntegral(Ls[i], dt, alpha)  for i in eachindex(Ls)) * abs2(Cminus)

            return( Afield(tau) * cis(eps0*dt - beta) * inner )
        end

        wa     = QuadGK.quadgk(integrand, t0, min(t,t1); rtol=set.tauTolerance)[1]
        vz[it] = 2 * imag(wa)
    end

    set.printBefore  &&  println(">> HighHarmonics.computeHighHarmonicGenerationDipoleVelocity(): ", length(vz), " output time(s).")

    return( vz )
end
