
"""
`module  JAC.Volkov`
... a submodel of JAC that provides the shared infrastructure for strong-field physics: the Volkov continuum
    states of a photoelectron in a strong laser field, and the reduced matrix elements of the momentum operator
    between a bound orbital and such a continuum partial wave. It carries no `Settings`/`Computation`/`perform`
    of its own -- it is a library, consumed by `StrongField` (above-threshold ionization) and `HighHarmonics`
    (high-harmonic generation), the way `Continuum` and `RadialIntegrals` are consumed by many process modules.

    THE THEORY. This module implements the strong-field approximation (SFA) formulated in partial waves and
    spherical tensors, due to Boening & Fritzsche:

    + B. Boening and S. Fritzsche, "Partial-wave representation of the strong-field approximation,"
      Phys. Rev. A 102, 053108 (2020) -- the direct SFA amplitude in an uncoupled (orbital) partial-wave basis;
      Eq. (23) for the amplitude, Eqs. (24a,24b) for the pulse-shape integrals F_1/F_2, Eq. (C1) for the reduced
      matrix element of the momentum operator. `reducedMomentumME_nonrel` below implements Eq. (C1) exactly.
    + B. Boening and S. Fritzsche, "Partial-wave representation of the strong-field approximation. II. Coulomb
      asymmetry in the photoelectron angular distribution of many-electron atoms," Phys. Rev. A 107, 023108
      (2023) -- the jj-coupled (total angular momentum) generalization needed to combine the theory with JAC's
      own (relativistic) orbitals; Eq. (15) for the coupled-basis amplitude.
    + B. Boening, P. Abele, W. Paufler and S. Fritzsche, "A strong-field approach with realistic wave functions
      to the above-threshold ionization of Ba+," J. Phys. B 54, 025602 (2021) -- the first application combining
      the SFA with real (MCDHF) atomic-structure orbitals rather than a hydrogenic initial state.

    STATUS, 08-Dec-2026: THIS MODULE IS UNDER ACTIVE CONSTRUCTION, THE FIRST OF THREE (Volkov, StrongField,
    HighHarmonics) REBUILDING STRONG-FIELD PHYSICS FROM SCRATCH. It replaces the retired `module-StrongField.jl`
    (commit cc1e2fe9), whose direct-SFA amplitude path never ran (half-integer j carried as Float64 instead of
    Rational) and carried an ad hoc `1/sqrt(2j+1)` factor at its call sites -- exactly the convention Rule 18
    forbids. Nothing here is reused from that module beyond the formulas it was itself attempting to implement.

    WHAT IS BUILT, and WHAT IS NOT, so a later reader does not mistake a stub for a finished piece:
    + `PlaneWaveVolkov` -- `continuumOrbital` IS implemented (Eq. (13) of Part I, the spherical-Bessel radial
      function), and `reducedMomentumME_nonrel` IS implemented (Eq. (C1) of Part I, the nonrelativistic
      orbital-angular-momentum reduced matrix element of the momentum operator).
    + `CoulombVolkov` and `AtomVolkov` -- the structs exist, but their `continuumOrbital` methods RAISE,
      naming exactly what is missing (the Coulomb radial function w_lp(eta_p,pr) of Part I's Eq. (17)/Appendix A
      for the former; a numerically generated continuum orbital, which `Continuum.generateOrbitalForLevel`
      already knows how to build, wired in for the latter).
    + `reducedMomentumME_jj`, the jj-coupled generalization of Eq. (C1) via Part II's own decomposition
      formula -- STUBBED, RAISES. The formula was read from a rendered PDF page and the summation structure
      was not certain enough to commit without re-verifying it against the source at full resolution, or
      against the standard single-particle-spectator-spin 6j-symbol recoupling identity it should reduce to.
      Do not guess it into existence; re-read Part II Section II.B before implementing.

    A STATED APPROXIMATION, not a silent one: Eq. (C1) is a NONRELATIVISTIC formula, written for a single
    radial function P_nl(r). When `reducedMomentumME_nonrel` is called with a JAC `Radial.Orbital` (a Dirac
    4-spinor with large component P and small component Q), it reads only `.P`/`.Pprime` and NEGLECTS `.Q` --
    the same approximation the Atoms (2022) JAC implementation made when combining the SFA with real
    Dirac-Fock-Slater orbitals. State this wherever a caller relies on it; it is not an exact relativistic
    generalization of the theory.
"""
module  Volkov

using  GSL
using  ..AngularMomentum, ..Basics, ..Radial


#####  Volkov continuum states  #####

"""
`abstract type Volkov.AbstractVolkovState`
    ... defines an abstract type to distinguish the different representations of the outgoing photoelectron's
        continuum state in the strong-field approximation; see also:

    + struct PlaneWaveVolkov
        ... the original Volkov state: a plane wave dressed only by the laser field, with the photoion's own
            potential neglected entirely in the continuum.
    + struct CoulombVolkov
        ... a Coulomb wave (charge Z) dressed by the laser field, accounting for the long-range attraction of
            the photoion but not its short-range structure.
    + struct AtomVolkov
        ... a numerically generated continuum orbital in the target's own (e.g. Dirac-Fock-Slater) potential,
            dressed by the laser field -- the most realistic of the three, and the one that lets the SFA be
            combined directly with JAC's own atomic-structure machinery.
"""
abstract type  AbstractVolkovState  end


"""
`struct  Volkov.PlaneWaveVolkov  <: Volkov.AbstractVolkovState`
    ... the plane-wave Volkov state; it has no further parameters since the photoion's potential is neglected.
"""
struct   PlaneWaveVolkov  <: AbstractVolkovState   end


function Base.string(volkov::PlaneWaveVolkov)
    return( "plane-wave Volkov continuum (no photoion potential)" )
end

function Base.show(io::IO, volkov::PlaneWaveVolkov)
    print(io, Base.string(volkov), "\n")
end


"""
`struct  Volkov.CoulombVolkov  <: Volkov.AbstractVolkovState`
    ... the Coulomb-Volkov state for a residual ion of charge Z.

    + Z   ::Float64   ... Charge of the photoion that the outgoing electron moves in the Coulomb field of.
"""
struct   CoulombVolkov  <: AbstractVolkovState
    Z   ::Float64
end


"""
`Volkov.CoulombVolkov()`  ... constructor for an `empty` instance of Volkov.CoulombVolkov().
        A `volkov::Volkov.CoulombVolkov` is returned.
"""
function CoulombVolkov()
    CoulombVolkov( 0. )
end


function Base.string(volkov::CoulombVolkov)
    return( "Coulomb-Volkov continuum, photoion charge Z=$(volkov.Z)" )
end

function Base.show(io::IO, volkov::CoulombVolkov)
    print(io, Base.string(volkov), "\n")
end


"""
`struct  Volkov.AtomVolkov  <: Volkov.AbstractVolkovState`
    ... the atom-Volkov state: a numerically generated continuum orbital in the target's own potential, dressed
        by the laser field. It has no fields yet -- the shape this will take (a `Radial.Potential`, or a
        pre-generated `Radial.Orbital` per partial wave) is still open and belongs to the task that implements
        its `continuumOrbital` method, not to this frame.
"""
struct   AtomVolkov  <: AbstractVolkovState   end


function Base.string(volkov::AtomVolkov)
    return( "atom-Volkov continuum (numerically generated in the target's own potential)" )
end

function Base.show(io::IO, volkov::AtomVolkov)
    print(io, Base.string(volkov), "\n")
end


"""
`Volkov.continuumOrbital(volkov::Volkov.PlaneWaveVolkov, lp::Int64, p::Float64, grid::Radial.Grid)`
    ... builds the radial function P_(eps_p,lp)(r) = r j_lp(pr) of the plane-wave Volkov partial wave with
        orbital angular momentum lp and asymptotic momentum p, on the given grid; cf. Eq. (13) of Boening &
        Fritzsche, Phys. Rev. A 102, 053108 (2020). An array P::Array{Float64,1}, of the same length as
        grid.r, is returned; P[1] (r=0) is left at zero, following JAC's own convention for a radial function.
"""
function continuumOrbital(volkov::PlaneWaveVolkov, lp::Int64, p::Float64, grid::Radial.Grid)
    npts = length(grid.r)
    P    = zeros(npts)
    for  i = 2:npts   P[i] = grid.r[i] * GSL.sf_bessel_jl(lp, p * grid.r[i])   end

    return( P )
end


"""
`Volkov.continuumOrbital(volkov::Volkov.CoulombVolkov, lp::Int64, p::Float64, grid::Radial.Grid)`
    ... NOT YET IMPLEMENTED. Raises, naming what is missing: the Coulomb radial function w_lp(eta_p,pr) of
        Eq. (17)/Appendix A of Boening & Fritzsche, Phys. Rev. A 102, 053108 (2020), with eta_p = -Z/p.
"""
function continuumOrbital(volkov::CoulombVolkov, lp::Int64, p::Float64, grid::Radial.Grid)
    error("Volkov.continuumOrbital(::CoulombVolkov): not yet implemented. Needs the Coulomb radial function " *
          "w_lp(eta_p,pr) of Eq. (17)/Appendix A of Boening & Fritzsche, Phys. Rev. A 102, 053108 (2020), " *
          "with eta_p = -Z/p. Do not approximate this by PlaneWaveVolkov; ask before implementing.")
end


"""
`Volkov.continuumOrbital(volkov::Volkov.AtomVolkov, lp::Int64, p::Float64, grid::Radial.Grid)`
    ... NOT YET IMPLEMENTED. Raises, naming what is missing: wiring to a numerically generated continuum
        orbital, e.g. via `Continuum.generateOrbitalForLevel`, as Eq. (19) of Boening & Fritzsche, Phys. Rev. A
        102, 053108 (2020) describes.
"""
function continuumOrbital(volkov::AtomVolkov, lp::Int64, p::Float64, grid::Radial.Grid)
    error("Volkov.continuumOrbital(::AtomVolkov): not yet implemented. Needs a numerically generated continuum " *
          "orbital in the target's own potential (cf. Continuum.generateOrbitalForLevel) and the AtomVolkov " *
          "struct does not yet carry the field(s) to hold or address one; ask before implementing.")
end


#####  Reduced matrix elements of the momentum operator  #####

"""
`Volkov.reducedMomentumME_nonrel(lp::Int64, l::Int64, Pcont::Array{Float64,1}, boundOrbital::Radial.Orbital,
                                                                                            grid::Radial.Grid)`
    ... computes the NONRELATIVISTIC reduced matrix element <eps_p,lp || p-hat || n,l> of the momentum operator
        between a Volkov continuum partial wave (orbital angular momentum lp, radial function Pcont) and a bound
        orbital (orbital angular momentum l), following Eq. (C1) of Boening & Fritzsche, Phys. Rev. A 102,
        053108 (2020):

            <eps_p,lp || p-hat || n,l> = (-i)^(lp+1) <lp || C^1 || l>
                                           int_0^infty dr (Pcont(r)/r) [ r dP_nl(r)/dr - (lp-l)(lp+l+1)/2 P_nl(r) ]

        with the Gaunt coefficient <lp || C^1 || l> = -sqrt(2lp+1) <lp,0;1,0|l,0>. `Pcont` is ASSUMED REAL (the
        plane-wave and atom-Volkov radial functions are real by construction); a genuinely complex continuum
        radial function (Coulomb-Volkov) needs its complex conjugate taken here first, which this function does
        NOT yet do. `boundOrbital` is read through its `.P`/`.Pprime` fields ONLY -- if it is a relativistic
        (Dirac) `Radial.Orbital`, its small component `.Q` is NEGLECTED, which is a stated approximation (see
        this module's own docstring), not an exact relativistic generalization. A value::ComplexF64 is returned.
"""
function reducedMomentumME_nonrel(lp::Int64, l::Int64, Pcont::Array{Float64,1}, boundOrbital::Radial.Orbital,
                                                                                            grid::Radial.Grid)
    mtp = min(length(Pcont), length(boundOrbital.P), length(grid.wr))

    wa = 0.
    for  i = 2:mtp
        wa = wa + grid.wr[i] * (Pcont[i] / grid.r[i]) *
                  (grid.r[i] * boundOrbital.Pprime[i] - 0.5 * (lp-l) * (lp+l+1) * boundOrbital.P[i])
    end

    gaunt = -sqrt(2lp+1) * AngularMomentum.ClebschGordan(AngularJ64(lp), AngularM64(0), AngularJ64(1), AngularM64(0),
                                                          AngularJ64(l),  AngularM64(0))

    return( (-1.0im)^(lp+1) * gaunt * wa )
end


"""
`Volkov.reducedMomentumME_jj(lp::Int64, jp::AngularJ64, l::Int64, j::AngularJ64,
                                                        nonrelME::ComplexF64, grid::Radial.Grid)`
    ... NOT YET IMPLEMENTED. Raises. Intended to build the jj-coupled (total-angular-momentum) reduced matrix
        element <eps_p,lp,jp || p-hat || n,l,j> from the nonrelativistic value `reducedMomentumME_nonrel`
        returns, following the decomposition given in Section II.B of Boening & Fritzsche, Phys. Rev. A 107,
        023108 (2023) -- the formula at the bottom of that section's page, a triple sum over m, m_p and m_s of
        two Clebsch-Gordan coefficients. It was read once from a rendered PDF page and the summation structure
        was not certain enough to commit as working code; it should also reduce to the standard single-particle,
        spectator-spin recoupling identity (a Wigner 6j symbol, since the momentum operator acts on the orbital
        part alone), which is worth deriving and checking against the paper's own formula before implementing
        either way. Per Rule 18, whichever form is implemented must return the FULLY NORMALIZED jj-coupled
        reduced matrix element -- no caller may apply a further sqrt(2j+1)-type factor at its own call site.
"""
function reducedMomentumME_jj(lp::Int64, jp::AngularJ64, l::Int64, j::AngularJ64, nonrelME::ComplexF64,
                                                                                            grid::Radial.Grid)
    error("Volkov.reducedMomentumME_jj(): not yet implemented; see this function's own docstring for exactly " *
          "what is missing and why it was not guessed into existence. Ask before implementing.")
end

end # module
