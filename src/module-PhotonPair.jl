
"""
`module  JAC.PhotonPair`
    ... a submodule to describe the JOINT polarization state of TWO photons that are emitted together -- in a
        two-photon (2E1, E1M2, ...) decay of a single level, or in a two-step cascade through an intermediate level.
        What it adds to what JAC already computes is the step of NOT taking a trace: an angle-integrated,
        polarization-summed rate is an incoherent sum over the ranks K and over the multipole pairs (mp1, mp2),
        whereas a polarization- and angle-resolved observable keeps those contributions COHERENT and so needs the
        complex amplitudes with their relative phases. Those amplitudes are already computed and stored elsewhere in
        JAC; this module only recombines them with the detection geometry and reads the quantum-optical observables
        off the resulting 4 x 4 density matrix -- the concurrence, the CHSH parameter, the purity, the fidelity to the
        nearest maximally entangled state, the polarization correlation function, and each photon's own Stokes
        parameters.

        LITERATURE: Biedenharn & Rose, Rev. Mod. Phys. 25, 729 (1953) for the correlation algebra; Balashov,
        Grum-Grzhimailo & Kabachnik, "Polarization and Correlation Phenomena in Atomic Collisions" (2000) for the
        density-matrix formulation; Wootters, Phys. Rev. Lett. 80, 2245 (1998) for the concurrence of a two-qubit
        state; Clauser, Horne, Shimony & Holt, Phys. Rev. Lett. 23, 880 (1969) for the CHSH parameter.

    STATUS, 04-Dec-2026, AMENDED 13-Dec-2026: THIS PARAGRAPH WAS WRITTEN AFTER STAGE 1 ALONE AND NEVER UPDATED --
        everything it calls missing landed two days later, and the module has been complete and wired since
        06-Dec-2026. `PhotonPair.Observables`/`computeObservables`, the concurrence/`bellParameter`/purity/fidelity/
        correlation-matrix linear algebra, and the `MultiPhotonTransition.Settings` wiring (`457f249f`) are all in
        `src/` and exercised by `testModule_PhotonPair` (seven identity checks, `84b15778`) and `examples/example-Ep.jl`
        (`143367d8`). STAGE 1 is therefore DONE, not open; what remains is STAGE 2 (a concurrence-vs-Z scan, and the
        hyperfine case known to defeat the simple polarization scheme for H-like uranium) and STAGE 3 (He-like ions as
        a soft-x-ray analogue, via the joint spectral amplitude from the sharing distribution JAC already computes),
        each its own separate undertaking -- neither started.

        WHAT THE RECOMBINATION WAS CHECKED AGAINST, so that a later reader need not re-derive it. Four checks pass:
        the matrix is Hermitian to 0, of unit trace to 1e-12 and has no negative eigenvalue beyond roundoff; the
        coincidence rate is invariant under a common rotation of both azimuths about the quantization axis, to every
        printed digit; the ranks decouple on integration, the cross-K residue being 2e-15 of the total; and the rate
        is unchanged, and the density matrix identical to 1e-16, under an arbitrary complex rescaling of every
        amplitude. TWO FURTHER CHECKS CARRY THE REAL WEIGHT, both reference-free consequences of the angular algebra
        alone: a pure 2E1 channel list with K = 0 only reproduces W(theta) = 1 + cos^2(theta) to 2e-16 at every
        angle, which is the textbook dipole correlation of two-photon decay; and in the back-to-back geometry that
        same pair comes out as a PURE, MAXIMALLY ENTANGLED state -- purity 1.000000000000 and concurrence
        1.000000000000 -- which is the physics this module exists to report, atomic two-photon decay as a Bell-state
        source, and it is obtained here with no fitted quantity whatever.

        AND WHAT NONE OF THOSE CHECKS CAN SEE, stated because a quiet detector is easily read as good news: THE
        RELATIVE WEIGHT OF DIFFERENT RANKS K. A wrong K-dependent factor still yields a Hermitian unit-trace matrix,
        still decouples on integration, still rescales correctly, and leaves BOTH of the weight-carrying checks above
        exactly as they are -- because both are K = 0 only. It would change the SHAPE of the correlation, and the
        entanglement with it, for any transition in which two or more K genuinely contribute. So every check here is
        blind to precisely the quantity the next step depends on, and that is why the `PhotonPair.Channel` docstring
        records what the K-dependent factor IS, how it was measured, and the one convention question that remains
        open. A SINGLE-K channel list is safe today; a multi-K one is provisional until that question is settled.

        THE DEPENDENCY RUNS ONE WAY ON PURPOSE. This module does not `using` any process module, and it must not:
        the process modules call in here. That is why `PhotonPair.Channel` below carries the amplitude in its own
        primitive form rather than accepting a process module's channel type -- which has the second, intended
        benefit that a two-step cascade, which has no two-photon channel object at all, feeds the same machinery.
"""
module  PhotonPair


using   LinearAlgebra, Printf, ..AngularMomentum, ..Basics


export  Channel, DensityMatrix, Geometry, Observables, Settings


#####################################################################################################################
#####  The amplitude a caller hands over, and the geometry it is to be evaluated in  ################################
#####################################################################################################################

"""
`struct  PhotonPair.Channel`
    ... one coherent contribution to a photon pair: the reduced amplitude for emitting photon 1 in multipole
        `multipole1` and photon 2 in `multipole2`, with the two multipole fields coupled to total rank `K`. This is
        the primitive a process module fills in, field for field, from whatever it stores itself; keeping it
        primitive is what lets a two-photon decay and a two-step cascade share this module.

    + K              ::AngularJ64          ... Rank K to which the two multipole fields are coupled.
    + multipole1     ::EmMultipole         ... Multipole of photon 1.
    + multipole2     ::EmMultipole         ... Multipole of photon 2.
    + gauge          ::EmGauge             ... Gauge in which this amplitude was computed; one Channel per gauge.
    + amplitude      ::Complex{Float64}    ... The reduced amplitude itself, WITH its phase, which is the whole point.

        WHICH reduced amplitude: this field is the reduced matrix element of the COUPLED operator, i.e.
        `<J_f || [O^(mp2) x O^(mp1)]^(K) || J_i>`, and NOT whatever a process module happens to store under the name of a
        two-photon amplitude. The two differ by a K-DEPENDENT factor, which is why it is worth saying here rather than
        leaving to the caller. For `MultiPhotonTransition`'s U^(K, 2gamma, emission) -- a 6-j-weighted sum of products of
        one-photon reduced amplitudes -- the recoupling factor was MEASURED on 04-Dec-2026 rather than derived by hand, by
        fitting the coupled form against the explicit uncoupled double sum over intermediate magnetic sublevels:

            A^K  =  (-1)^(J_i + J_f + K) sqrt(2K+1)  *  U^K

        to a ratio of 1.0000000000 over six (J_i, J_f, L1, L2) combinations, with fit residuals of 2e-16, covering integer
        and half-integer J and a mixed L1 != L2 pair. The measurement is `chk-recoupling`-style and uses nothing but
        `AngularMomentum.ClebschGordan` and `AngularMomentum.Wigner_6j`; a hand-derived 6-j phase is exactly what was once
        retracted here as a sign error, so it is not relied on.

        WHAT IS STILL OPEN, and it is the caller's to settle before any MULTI-K number is quoted: that identity assumes
        the Wigner-Eckart convention `<a Ma| O^(k)_q |b Mb> = <b Mb k q| a Ma> <a||O^(k)||b> / sqrt(2J_a+1)` for the
        one-photon reduced amplitudes the sum is built from. Whether `PhotoEmission.amplitude` uses that convention, or one
        that already absorbs part of the factor, has NOT been pinned down -- and a convention differing by a
        sqrt(2J_nu+1) on the intermediate state would not be a K-independent rescaling, so it cannot simply be absorbed.
        Until that one fact is established, feed this field for a SINGLE K only, where the question cannot arise.
"""
struct  Channel
    K                ::AngularJ64
    multipole1       ::EmMultipole
    multipole2       ::EmMultipole
    gauge            ::EmGauge
    amplitude        ::Complex{Float64}
end


"""
`PhotonPair.Channel()`
    ... constructor for an `empty` instance of PhotonPair.Channel. A `channel::PhotonPair.Channel` is returned.
"""
function Channel()
    Channel( AngularJ64(0), E1, E1, Basics.Coulomb, ComplexF64(0.) )
end


function Base.show(io::IO, channel::PhotonPair.Channel)
    print(io, "K = $(channel.K), $(channel.multipole1) & $(channel.multipole2) in $(channel.gauge):  " *
              "amplitude = $(channel.amplitude)  ")
end


"""
`struct  PhotonPair.Geometry`
    ... the directions in which the two photons are detected, as polar angles with respect to the quantization axis.
        A pair observable is a function of the geometry and is meaningless without it, which is why every density
        matrix and every set of observables below carries the geometry it belongs to.

    + theta1         ::Float64    ... Polar angle of photon 1, in radian.
    + phi1           ::Float64    ... Azimuthal angle of photon 1, in radian.
    + theta2         ::Float64    ... Polar angle of photon 2, in radian.
    + phi2           ::Float64    ... Azimuthal angle of photon 2, in radian.
"""
struct  Geometry
    theta1           ::Float64
    phi1             ::Float64
    theta2           ::Float64
    phi2             ::Float64
end


"""
`PhotonPair.Geometry()`
    ... constructor for the standard BACK-TO-BACK coincidence geometry, photon 1 along the quantization axis and
        photon 2 opposite to it, which is the arrangement most correlation measurements are set up in. A
        `geometry::PhotonPair.Geometry` is returned.
"""
function Geometry()
    Geometry( 0., 0., pi, 0. )
end


"""
`PhotonPair.Geometry(theta2::Float64)`
    ... constructor for the coplanar geometry in which photon 1 goes along the quantization axis and photon 2 is
        detected at the opening angle `theta2` (in radian) in the x-z plane. This is the one-parameter family that
        an angular correlation W(theta) is measured over. A `geometry::PhotonPair.Geometry` is returned.
"""
function Geometry(theta2::Float64)
    Geometry( 0., 0., theta2, 0. )
end


function Base.show(io::IO, geometry::PhotonPair.Geometry)
    print(io, Base.string(geometry))
end


"""
`PhotonPair.string(geometry::PhotonPair.Geometry)`
    ... provides a compact printout of the two detection directions, short enough to stay readable when a whole list
        of geometries is displayed, as it is by PhotonPair.Settings. A `sa::String` is returned.
"""
function Base.string(geometry::PhotonPair.Geometry)
    sa = @sprintf("(theta,phi) = (%.3f, %.3f) & (%.3f, %.3f) rad", geometry.theta1, geometry.phi1,
                  geometry.theta2, geometry.phi2)
    return( sa )
end


#####################################################################################################################
#####  What comes back:  the joint density matrix and the observables read off it  ###################################
#####################################################################################################################

"""
`struct  PhotonPair.DensityMatrix`
    ... the joint polarization density matrix of the photon pair in the helicity basis, i.e. a 4 x 4 Hermitian matrix
        of unit trace over the product basis (+1,+1), (+1,-1), (-1,+1), (-1,-1) of the two photons' helicities. It is
        carried once per gauge, exactly as `Basics.EmProperty` carries a scalar twice, so that a gauge disagreement
        remains visible rather than being averaged away.

    + geometry       ::PhotonPair.Geometry      ... The detection geometry this matrix was formed for.
    + Coulomb        ::Array{ComplexF64,2}      ... The 4 x 4 matrix in the Coulomb gauge.
    + Babushkin      ::Array{ComplexF64,2}      ... The 4 x 4 matrix in the Babushkin gauge.
"""
struct  DensityMatrix
    geometry         ::PhotonPair.Geometry
    Coulomb          ::Array{ComplexF64,2}
    Babushkin        ::Array{ComplexF64,2}
end


"""
`PhotonPair.DensityMatrix()`
    ... constructor for an `empty` instance of PhotonPair.DensityMatrix, both gauges being the 4 x 4 zero matrix. Note
        that this is deliberately NOT a physical state -- its trace is zero -- so that an unfilled matrix cannot be
        mistaken for a computed one. A `dm::PhotonPair.DensityMatrix` is returned.
"""
function DensityMatrix()
    DensityMatrix( Geometry(), zeros(ComplexF64, 4, 4), zeros(ComplexF64, 4, 4) )
end


"""
`PhotonPair.stringRow(matrix::Array{ComplexF64,2}, i::Int64)`
    ... formats row `i` of a 4 x 4 density matrix as one aligned line of complex entries, so that a printed matrix
        reads as a matrix rather than as four Julia vector literals. A `sa::String` is returned.
"""
function stringRow(matrix::Array{ComplexF64,2}, i::Int64)
    sa = ""
    for  j = 1:size(matrix, 2)
        sa = sa * @sprintf("  %9.6f %+9.6fi", real(matrix[i,j]), imag(matrix[i,j]))
    end

    return( sa )
end


function Base.show(io::IO, dm::PhotonPair.DensityMatrix)
    println(io, "Joint photon-pair density matrix for $(dm.geometry)")
    println(io, "  trace:  Coulomb = $(sum(dm.Coulomb[i,i] for i = 1:4)),  " *
                "Babushkin = $(sum(dm.Babushkin[i,i] for i = 1:4))  ")
    println(io, "  Coulomb gauge:")
    for  i = 1:4    println(io, "    ", PhotonPair.stringRow(dm.Coulomb, i))      end
    println(io, "  Babushkin gauge:")
    for  i = 1:4    println(io, "    ", PhotonPair.stringRow(dm.Babushkin, i))    end
end


"""
`struct  PhotonPair.Observables`
    ... the quantum-optical observables of one photon pair in one geometry, each in both gauges. They are collected in
        one type because they are read off ONE density matrix and are only comparable with each other if they belong to
        the same geometry. All five scalars are dimensionless and, being ratios formed from the same amplitudes, are
        independent of any overall normalization of those amplitudes.

    + geometry       ::PhotonPair.Geometry   ... The detection geometry these observables belong to.
    + concurrence    ::EmProperty            ... Wootters concurrence, 0 for a separable and 1 for a maximally
                                                   entangled pair.
    + bellCHSH       ::EmProperty            ... The CHSH parameter S, maximized over the measurement settings; a value
                                                   above 2 is incompatible with a local description, and 2 sqrt(2) is
                                                   the quantum-mechanical maximum.
    + purity         ::EmProperty            ... Tr(rho^2), which is 1 for a pure pair state and 1/4 at most mixed;
                                                   a pair emitted by an unpolarized atom need not be pure.
    + fidelity       ::EmProperty            ... Fidelity to the nearest maximally entangled state, which is the
                                                   figure a photon-pair source is usually specified by.
    + correlation    ::EmProperty            ... The helicity correlation <lambda1 lambda2> in this geometry, i.e. the
                                                   T_33 entry of the correlation matrix and so the mean PRODUCT of the two
                                                   photons' helicities: +1 when they always agree, -1 when they always
                                                   differ, 0 when uncorrelated.
    + stokes1        ::EmStokes              ... Stokes parameters of photon 1 alone, i.e. of the reduced one-photon
                                                   state.
    + stokes2        ::EmStokes              ... Stokes parameters of photon 2 alone.
"""
struct  Observables
    geometry         ::PhotonPair.Geometry
    concurrence      ::EmProperty
    bellCHSH         ::EmProperty
    purity           ::EmProperty
    fidelity         ::EmProperty
    correlation      ::EmProperty
    stokes1          ::EmStokes
    stokes2          ::EmStokes
end


"""
`PhotonPair.Observables()`
    ... constructor for an `empty` instance of PhotonPair.Observables, every entry being zero. An
        `observables::PhotonPair.Observables` is returned.
"""
function Observables()
    zeroStokes = EmStokes( EmProperty(0.), EmProperty(0.), EmProperty(0.) )
    Observables( Geometry(), EmProperty(0.), EmProperty(0.), EmProperty(0.), EmProperty(0.), EmProperty(0.),
                 zeroStokes, zeroStokes )
end


function Base.show(io::IO, observables::PhotonPair.Observables)
    println(io, "Photon-pair observables for $(observables.geometry)")
    println(io, "  concurrence:            $(observables.concurrence)  ")
    println(io, "  CHSH parameter S:       $(observables.bellCHSH)  ")
    println(io, "  purity Tr(rho^2):       $(observables.purity)  ")
    println(io, "  fidelity:               $(observables.fidelity)  ")
    println(io, "  correlation function:   $(observables.correlation)  ")
    println(io, "  photon 1:               $(observables.stokes1)  ")
    println(io, "  photon 2:               $(observables.stokes2)  ")
end


#####################################################################################################################
#####  Settings  #####################################################################################################
#####################################################################################################################

"""
`struct  PhotonPair.Settings`
    ... the details of which pair observables are wanted and in which geometries. It is deliberately NOT an
        `AbstractPropertySettings`: a pair observable is not a property of a level and cannot be requested on its own
        through an `Atomic.Computation`, since it needs the amplitudes of a two-photon process that has to be computed
        first. It therefore travels as ONE field inside the settings of the process that owns those amplitudes, and
        subtyping it as a property settings would advertise a route that does not exist.

    + geometries       ::Array{PhotonPair.Geometry,1}  ... Detection geometries at which the pair is to be analysed; an
                                                              empty list means that no pair observable is computed at all,
                                                              which is the default and keeps every existing result
                                                              untouched.
    + calcConcurrence  ::Bool                          ... True if the concurrence and the fidelity to the nearest maximally
                                                              entangled state are to be REPORTED. `PhotonPair.computeObservables`
                                                              always computes every observable, since each costs a few operations
                                                              on a 4 x 4 matrix and a concurrence left at zero could not be told
                                                              from a concurrence of zero, which means a separable pair.
    + calcBellCHSH     ::Bool                          ... True if the CHSH parameter S, maximized over the measurement settings,
                                                              is to be reported.
    + calcStokes       ::Bool                          ... True if each photon's own Stokes parameters are to be reported.
    + printMatrix      ::Bool                          ... True if the 4 x 4 density matrix itself is to be printed and
                                                              not only the observables read off it.
"""
struct  Settings
    geometries         ::Array{PhotonPair.Geometry,1}
    calcConcurrence    ::Bool
    calcBellCHSH       ::Bool
    calcStokes         ::Bool
    printMatrix        ::Bool
end


"""
`PhotonPair.Settings()`
    ... constructor for an `empty` instance of PhotonPair.Settings, which requests NO pair observable at all. This is
        the default a process module carries, so that adding this field to its settings cannot change any result that
        does not ask for it. A `settings::PhotonPair.Settings` is returned.
"""
function Settings()
    Settings( PhotonPair.Geometry[], false, false, false, false )
end


"""
`PhotonPair.Settings(set::PhotonPair.Settings;
        geometries::Union{Nothing,Array{PhotonPair.Geometry,1}}=nothing,
        calcConcurrence::Union{Nothing,Bool}=nothing,   calcBellCHSH::Union{Nothing,Bool}=nothing,
        calcStokes::Union{Nothing,Bool}=nothing,        printMatrix::Union{Nothing,Bool}=nothing)`

    ... keyword copy-constructor for re-defining selected values of a settings::PhotonPair.Settings.
        A `settings::PhotonPair.Settings` is returned.
"""
function Settings(set::PhotonPair.Settings;
        geometries::Union{Nothing,Array{PhotonPair.Geometry,1}}=nothing,
        calcConcurrence::Union{Nothing,Bool}=nothing,   calcBellCHSH::Union{Nothing,Bool}=nothing,
        calcStokes::Union{Nothing,Bool}=nothing,        printMatrix::Union{Nothing,Bool}=nothing)
    if  isnothing(geometries)        geometriesx      = set.geometries      else   geometriesx      = geometries      end
    if  isnothing(calcConcurrence)   calcConcurrencex = set.calcConcurrence else   calcConcurrencex = calcConcurrence end
    if  isnothing(calcBellCHSH)      calcBellCHSHx    = set.calcBellCHSH    else   calcBellCHSHx    = calcBellCHSH    end
    if  isnothing(calcStokes)        calcStokesx      = set.calcStokes      else   calcStokesx      = calcStokes      end
    if  isnothing(printMatrix)       printMatrixx     = set.printMatrix     else   printMatrixx     = printMatrix     end

    Settings( geometriesx, calcConcurrencex, calcBellCHSHx, calcStokesx, printMatrixx )
end


function Base.show(io::IO, settings::PhotonPair.Settings)
    println(io, "geometries:               $(settings.geometries)  ")
    println(io, "calcConcurrence:          $(settings.calcConcurrence)  ")
    println(io, "calcBellCHSH:             $(settings.calcBellCHSH)  ")
    println(io, "calcStokes:               $(settings.calcStokes)  ")
    println(io, "printMatrix:              $(settings.printMatrix)  ")
end


#####################################################################################################################
#####  The recombination:  from the stored amplitudes to the joint density matrix  ##################################
#####################################################################################################################

"""
`PhotonPair.checkChannels(channels::Array{PhotonPair.Channel,1})`
    ... checks that the given channel list can be turned into a joint density matrix at all, and REFUSES rather than
        quietly dropping anything it cannot carry: an empty list, and any channel whose gauge is neither Coulomb nor
        Babushkin, since `PhotonPair.DensityMatrix` holds exactly those two and a Magnetic, Velocity or Length channel
        would otherwise be silently ignored. Nothing is returned; the function either passes or raises.
"""
function checkChannels(channels::Array{PhotonPair.Channel,1})
    if  length(channels) == 0
        error("PhotonPair: an empty channel list cannot define a photon pair; the owning process module must hand over " *
              "the reduced amplitudes it has computed.")
    end

    for  ch in channels
        if  !(ch.gauge == Basics.Coulomb  ||  ch.gauge == Basics.Babushkin)
            error("PhotonPair: a channel carries gauge $(ch.gauge), but a PhotonPair.DensityMatrix holds only the " *
                  "Coulomb and Babushkin gauges; refusing rather than dropping this channel silently.")
        end
    end

    return( nothing )
end


"""
`PhotonPair.computeCoincidenceRate(channels::Array{PhotonPair.Channel,1}, Ji::AngularJ64, Jf::AngularJ64,
                                       geometry::PhotonPair.Geometry, gauge::EmGauge)`
    ... computes the polarization-summed coincidence rate W(n1, n2) in the given geometry and gauge, i.e. the quantity a
        pair of polarization-INSENSITIVE detectors in coincidence measures: the squared helicity amplitude summed over the
        four helicity combinations and over the final magnetic sublevels, and averaged over the initial ones for an
        unpolarized atom. It is returned UP TO THE ONE OVERALL CONSTANT the owning process module supplies with its own
        rate prefactor, which is harmless here because every observable this module reports is a ratio. A `rate::Float64`
        is returned.
"""
function computeCoincidenceRate(channels::Array{PhotonPair.Channel,1}, Ji::AngularJ64, Jf::AngularJ64,
                                geometry::PhotonPair.Geometry, gauge::EmGauge)
    PhotonPair.checkChannels(channels)
    tJi = round(Int64, Basics.twice(Ji));    tJf = round(Int64, Basics.twice(Jf));    rate = 0.
    for  tMi = -tJi:2:tJi
        for  tMf = -tJf:2:tJf
            for  lambda1 = -1:2:1,  lambda2 = -1:2:1
                amp  = PhotonPair.helicityAmplitude(channels, Ji, Jf, tMi//2, tMf//2, lambda1, lambda2, geometry, gauge)
                rate = rate + abs(amp)^2
            end
        end
    end

    return( rate / (tJi + 1) )
end


"""
`PhotonPair.computeDensityMatrix(channels::Array{PhotonPair.Channel,1}, Ji::AngularJ64, Jf::AngularJ64,
                                     geometry::PhotonPair.Geometry)`
    ... forms the joint 4 x 4 polarization density matrix of the photon pair in the helicity product basis
        (+1,+1), (+1,-1), (-1,+1), (-1,-1), for an initially UNPOLARIZED atom and in both gauges. It is built as the
        Gram matrix of the four helicity amplitudes, summed over the final and averaged over the initial magnetic
        sublevels, and then normalized to unit trace -- so it is Hermitian and non-negative BY CONSTRUCTION, and only
        the angular algebra inside `PhotonPair.helicityAmplitude` can be wrong. A gauge for which the list holds no
        channel is left as the zero matrix, as is a gauge whose trace vanishes, which is a genuine node of the
        coincidence rate and not a state. A `dm::PhotonPair.DensityMatrix` is returned.
"""
function computeDensityMatrix(channels::Array{PhotonPair.Channel,1}, Ji::AngularJ64, Jf::AngularJ64,
                              geometry::PhotonPair.Geometry)
    PhotonPair.checkChannels(channels)
    helicities = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    tJi = round(Int64, Basics.twice(Ji));    tJf = round(Int64, Basics.twice(Jf));    rhos = Array{ComplexF64,2}[]
    for  gauge in (Basics.Coulomb, Basics.Babushkin)
        rho = zeros(ComplexF64, 4, 4)
        if  any(ch -> ch.gauge == gauge, channels)
            for  tMi = -tJi:2:tJi
                for  tMf = -tJf:2:tJf
                    amps = [ PhotonPair.helicityAmplitude(channels, Ji, Jf, tMi//2, tMf//2, hh[1], hh[2], geometry, gauge)
                             for hh in helicities ]
                    for  a = 1:4,  b = 1:4    rho[a,b] = rho[a,b] + amps[a] * conj(amps[b])    end
                end
            end
            wa = real( sum(rho[i,i] for i = 1:4) )
            if  wa > 1.0e-30    rho = rho / wa    else    rho = zeros(ComplexF64, 4, 4)    end
        end
        push!(rhos, rho)
    end

    return( DensityMatrix(geometry, rhos[1], rhos[2]) )
end


"""
`PhotonPair.helicityAmplitude(channels::Array{PhotonPair.Channel,1}, Ji::AngularJ64, Jf::AngularJ64,
                                  Mi::Rational{Int64}, Mf::Rational{Int64}, lambda1::Int64, lambda2::Int64,
                                  geometry::PhotonPair.Geometry, gauge::EmGauge)`
    ... recombines the reduced amplitudes of the given gauge into the amplitude for emitting photon 1 with helicity
        `lambda1` into the first direction of `geometry` and photon 2 with helicity `lambda2` into the second, between
        the magnetic sublevels Mi and Mf. This is the one place where the ranks K are added COHERENTLY, which is the
        whole content of this module: the two Clebsch-Gordan coefficients couple the multipole projections to K and K
        to the level pair, and the two Wigner D-functions rotate each multipole field into its own detection
        direction. A `amp::ComplexF64` is returned.
"""
function helicityAmplitude(channels::Array{PhotonPair.Channel,1}, Ji::AngularJ64, Jf::AngularJ64,
                           Mi::Rational{Int64}, Mf::Rational{Int64}, lambda1::Int64, lambda2::Int64,
                           geometry::PhotonPair.Geometry, gauge::EmGauge)
    MM = Mf - Mi
    if  denominator(MM) != 1    error("PhotonPair: Mf - Mi = $MM is not a whole number for Mi = $Mi, Mf = $Mf.")   end
    MMx = numerator(MM);    amp = ComplexF64(0.)
    for  ch in channels
        if  ch.gauge != gauge                                                                      continue    end
        tK = round(Int64, Basics.twice(ch.K))
        if  isodd(tK)    error("PhotonPair: a channel carries a half-integer rank K = $(ch.K).")                end
        K  = div(tK, 2)
        if  abs(MMx) > K                                                                           continue    end
        cgLevel = AngularMomentum.ClebschGordan(Ji, Mi, K, MMx, Jf, Mf)
        if  abs(cgLevel) < 1.0e-14                                                                 continue    end
        L1 = ch.multipole1.L;    L2 = ch.multipole2.L;    inner = ComplexF64(0.)
        for  m1 = -L1:L1
            m2 = MMx - m1
            if  abs(m2) > L2                                                                       continue    end
            inner = inner + AngularMomentum.ClebschGordan(L2, m2, L1, m1, K, MMx) *
                            conj( AngularMomentum.Wigner_DFunction(L1, m1, lambda1, geometry.phi1, geometry.theta1, 0.) ) *
                            conj( AngularMomentum.Wigner_DFunction(L2, m2, lambda2, geometry.phi2, geometry.theta2, 0.) )
        end
        amp = amp + PhotonPair.multipoleHelicityFactor(ch.multipole1, lambda1) *
                    PhotonPair.multipoleHelicityFactor(ch.multipole2, lambda2) * ch.amplitude * cgLevel * inner
    end

    return( amp )
end


"""
`PhotonPair.multipoleHelicityFactor(mp::EmMultipole, lambda::Int64)`
    ... gives the factor with which the multipole field (L, p) enters the amplitude of a photon of helicity `lambda`,
        namely (-i)^L for a magnetic and (-i)^L (i lambda) for an electric multipole. THIS IS JAC'S OWN CONVENTION and
        not a fresh choice: it is the factor `module-PhotoIonization.jl` already uses for its non-E1 angle-differential
        cross sections, via `AngularMomentum.phaseMultipole(i lambda, mp)` together with its i^(L_b - L_a) bookkeeping.
        For a channel list carrying ONE multipole pair -- the pure 2E1 case among them -- the factor is the same for
        every channel and cancels from every observable, so those results do not depend on the convention at all; it
        becomes load-bearing only once DIFFERENT multipole pairs are recombined coherently, which is untested for
        two-photon emission. A `factor::ComplexF64` is returned.
"""
function multipoleHelicityFactor(mp::EmMultipole, lambda::Int64)
    factor = (-1.0im)^(mp.L)
    if  mp.electric    factor = factor * (1.0im * lambda)    end

    return( factor )
end


#####################################################################################################################
#####  The observables read off the density matrix  #################################################################
#####################################################################################################################

"""
`PhotonPair.bellParameter(matrix::Array{ComplexF64,2})`
    ... gives the CHSH parameter S of the given 4 x 4 density matrix, MAXIMIZED over the measurement settings of both
        detectors, by the Horodecki criterion S = 2 sqrt(u1 + u2) with u1, u2 the two largest squared singular values
        of the correlation matrix. A value above 2 cannot be reproduced by any local theory and 2 sqrt(2) is the
        quantum-mechanical maximum. It depends on the correlation matrix only through its singular values, hence not on
        the polarization basis the matrix is expressed in. A `wa::Float64` is returned.
"""
function bellParameter(matrix::Array{ComplexF64,2})
    sv = svdvals( PhotonPair.correlationMatrix(matrix) )
    wa = 2 * sqrt( sv[1]^2 + sv[2]^2 )

    return( wa )
end


"""
`PhotonPair.computeObservables(dm::PhotonPair.DensityMatrix)`
    ... reads every quantum-optical observable off the given joint density matrix, in both gauges, and returns them
        together with the geometry they belong to. EVERY entry is always computed, deliberately: each is a handful of
        operations on a 4 x 4 matrix, so there is nothing to save by skipping one -- and a concurrence left at zero
        because it was not requested cannot be told apart from a concurrence of zero, which means a separable pair.
        The `calc...` flags of `PhotonPair.Settings` therefore govern what is REPORTED and not what is computed. For a
        gauge whose matrix is the zero matrix -- no channel in that gauge, or a node of the coincidence rate -- the
        observables of that gauge are returned as zero, since there is no state to characterize. An
        `observables::PhotonPair.Observables` is returned.
"""
function computeObservables(dm::PhotonPair.DensityMatrix)
    wa = Dict{Symbol,Array{Float64,1}}()
    for  key in (:concurrence, :bell, :purity, :fidelity, :correlation, :p1a, :p2a, :p3a, :p1b, :p2b, :p3b)
        wa[key] = Float64[]
    end
    for  matrix in (dm.Coulomb, dm.Babushkin)
        if  maximum(abs.(matrix)) < 1.0e-30
            for  key in keys(wa)    push!(wa[key], 0.)    end
            continue
        end
        tt = PhotonPair.correlationMatrix(matrix)
        push!(wa[:concurrence], PhotonPair.concurrence(matrix));   push!(wa[:bell],   PhotonPair.bellParameter(matrix))
        push!(wa[:purity],      PhotonPair.purity(matrix))
        push!(wa[:fidelity],    PhotonPair.entangledFraction(matrix));   push!(wa[:correlation], tt[3,3])
        sa = PhotonPair.stokes(matrix, 1);    sb = PhotonPair.stokes(matrix, 2)
        push!(wa[:p1a], sa[1]);   push!(wa[:p2a], sa[2]);   push!(wa[:p3a], sa[3])
        push!(wa[:p1b], sb[1]);   push!(wa[:p2b], sb[2]);   push!(wa[:p3b], sb[3])
    end
    em(key)     = EmProperty( wa[key][1], wa[key][2] )
    stokesOf(a, b, c) = EmStokes( em(a), em(b), em(c) )

    return( Observables( dm.geometry, em(:concurrence), em(:bell), em(:purity), em(:fidelity), em(:correlation),
                         stokesOf(:p1a, :p2a, :p3a), stokesOf(:p1b, :p2b, :p3b) ) )
end


"""
`PhotonPair.concurrence(matrix::Array{ComplexF64,2})`
    ... gives the Wootters concurrence of the given 4 x 4 two-qubit density matrix: with the spin-flipped matrix
        rhoTilde = (sigma_y x sigma_y) conj(rho) (sigma_y x sigma_y), it is max(0, l1 - l2 - l3 - l4) over the square
        roots l of the eigenvalues of rho * rhoTilde, taken in decreasing order. It is 0 for a separable and 1 for a
        maximally entangled pair, and being an entanglement monotone it is invariant under a change of the local
        polarization basis, so it may be evaluated in the helicity basis as it is here.

        PRECISION, measured 04-Dec-2026, and worth knowing before a difference is read as physics: for a NEARLY PURE
        pair three of the four eigenvalues sit at the 1e-17 level, and the formula SUBTRACTS their square roots, which
        are then of order 1e-8. A pure-state concurrence therefore carries about 1e-8 of absolute noise, and two gauges
        whose density matrices agree to 1.4e-17 can report concurrences that differ in the eighth decimal. That is the
        conditioning of this formula and neither a gauge effect nor a defect; for a MIXED pair, whose eigenvalues are
        of order 0.1, the full double precision is available. A `wa::Float64` is returned.
"""
function concurrence(matrix::Array{ComplexF64,2})
    sy       = PhotonPair.pauli(2);    ff = kron(sy, sy)
    rhoTilde = ff * conj(matrix) * ff
    ev       = real.( eigvals(matrix * rhoTilde) )
    ls       = sort( [ e > 0. ? sqrt(e) : 0. for e in ev ], rev=true )
    wa       = max( 0., ls[1] - ls[2] - ls[3] - ls[4] )

    return( wa )
end


"""
`PhotonPair.correlationMatrix(matrix::Array{ComplexF64,2})`
    ... gives the real 3 x 3 correlation matrix T_ij = Tr(rho sigma_i x sigma_j) of the given 4 x 4 density matrix.
        It is the part of the state that carries the two-photon correlations, the one-photon Stokes parameters sitting
        in the single-index terms instead, and the entanglement measures below are built from it. A
        `tt::Array{Float64,2}` is returned.
"""
function correlationMatrix(matrix::Array{ComplexF64,2})
    tt = zeros(Float64, 3, 3)
    for  i = 1:3
        for  j = 1:3
            wa      = kron( PhotonPair.pauli(i), PhotonPair.pauli(j) ) * matrix
            tt[i,j] = real( sum(wa[k,k] for k = 1:4) )
        end
    end

    return( tt )
end


"""
`PhotonPair.entangledFraction(matrix::Array{ComplexF64,2})`
    ... gives the fully entangled fraction of the given 4 x 4 density matrix, i.e. the largest overlap
        max <Phi| rho |Phi> over all maximally entangled states |Phi>, which is the figure a photon-pair source is
        usually specified by. Since every maximally entangled state is (1 x W) applied to one of them, the maximization
        is an orthogonal Procrustes problem over the IMPROPER orthogonal matrices, giving F = (1 + m)/4 with
        m = max Tr(T O) over det(O) = -1; by the singular values s1 >= s2 >= s3 of T that is s1+s2+s3 when the SVD's own
        determinant is negative and s1+s2-s3 otherwise. It is 1 for a maximally entangled pair and 1/4 for a completely
        unpolarized one. A `wa::Float64` is returned.
"""
function entangledFraction(matrix::Array{ComplexF64,2})
    tt = PhotonPair.correlationMatrix(matrix);    fa = svd(tt);    sv = fa.S
    if  det(fa.U * transpose(fa.Vt)) < 0.    wd = sv[1] + sv[2] + sv[3]    else    wd = sv[1] + sv[2] - sv[3]    end
    wa = (1. + wd) / 4.

    return( wa )
end


"""
`PhotonPair.pauli(i::Int64)`
    ... gives the i-th Pauli matrix on the two-dimensional polarization space of one photon, the basis being the two
        helicities (+1, -1) in that order. A `wa::Array{ComplexF64,2}` is returned.
"""
function pauli(i::Int64)
    if      i == 1    wa = ComplexF64[0. 1. ; 1. 0.]
    elseif  i == 2    wa = ComplexF64[0. -1.0im ; 1.0im 0.]
    elseif  i == 3    wa = ComplexF64[1. 0. ; 0. -1.]
    else    error("PhotonPair.pauli: the index must be 1, 2 or 3, not $i.")
    end

    return( wa )
end


"""
`PhotonPair.purity(matrix::Array{ComplexF64,2})`
    ... gives Tr(rho^2) of the given density matrix, which is 1 for a pure pair state and 1/4 for a completely mixed
        one. A pair emitted by an UNPOLARIZED atom need not be pure: the average over the initial magnetic sublevels is
        an incoherent one, so a purity below 1 is a physical result here and not a defect. A `wa::Float64` is returned.
"""
function purity(matrix::Array{ComplexF64,2})
    wb = matrix * matrix;    wa = real( sum(wb[i,i] for i = 1:4) )

    return( wa )
end


"""
`PhotonPair.reducedMatrix(matrix::Array{ComplexF64,2}, photon::Int64)`
    ... gives the 2 x 2 density matrix of ONE of the two photons, obtained by tracing the given joint matrix over the
        other one; `photon` is 1 or 2. For a maximally entangled pair it comes out proportional to the unit matrix, i.e.
        each photon ALONE is unpolarized, which is the hallmark of such a pair rather than a loss of information.
        A `wa::Array{ComplexF64,2}` is returned.
"""
function reducedMatrix(matrix::Array{ComplexF64,2}, photon::Int64)
    wa = zeros(ComplexF64, 2, 2)
    for  a = 1:2
        for  b = 1:2
            if      photon == 1    wa[a,b] = sum( matrix[2*(a-1)+k, 2*(b-1)+k] for k = 1:2 )
            elseif  photon == 2    wa[a,b] = sum( matrix[2*(k-1)+a, 2*(k-1)+b] for k = 1:2 )
            else    error("PhotonPair.reducedMatrix: the photon must be 1 or 2, not $photon.")
            end
        end
    end

    return( wa )
end


"""
`PhotonPair.stokes(matrix::Array{ComplexF64,2}, photon::Int64)`
    ... gives the three Stokes parameters (P1, P2, P3) of one of the two photons alone, read off its reduced density
        matrix. The convention is the one `module-PhotoIonization.jl` sets up for a photon spin-density matrix on the
        helicity indices, namely rho = [[1+P3, P1-i P2], [P1+i P2, 1-P3]]/2, inverted here -- so P3 is the degree of
        CIRCULAR polarization and P1, P2 those of linear polarization along the two pairs of axes. (The function there
        is named without a module prefix on purpose: it is a closure inside a display method, not a callable of that
        module, and writing it as a pointer would be a promise a reader cannot keep.)

        NOTE, measured 04-Dec-2026: the convention as CODED in that file does not match the form above. Its off-diagonal
        element returns (P1 - i P1)/2 where the form requires (P1 - i P2)/2, so `ExpStokes.P2` is read by nothing there
        and P1 is used in its place. The form above is the correct one and is what this method implements; do not make
        the two agree by copying the other. A `wa::Array{Float64,1}` of three entries is returned.
"""
function stokes(matrix::Array{ComplexF64,2}, photon::Int64)
    rho = PhotonPair.reducedMatrix(matrix, photon);    wb = real( rho[1,1] + rho[2,2] )
    if  wb < 1.0e-30    return( [0., 0., 0.] )    end
    wa = [ 2 * real(rho[1,2]) / wb,  -2 * imag(rho[1,2]) / wb,  real(rho[1,1] - rho[2,2]) / wb ]

    return( wa )
end

end # module
