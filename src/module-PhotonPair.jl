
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

    STATUS, 04-Dec-2026: new module, and only its FIRST step is in place -- the data types, their constructors and
        their `Base.show` methods. NO PHYSICS IS COMPUTED YET: there is deliberately no method that forms a density
        matrix or an observable, so that the types can be agreed before any amplitude is touched. Nothing in `src/`
        is changed by this file and no computed number anywhere in JAC can move because of it. The two steps that
        follow are the geometrical recombination (with its own acceptance tests, three of which need no literature:
        a Hermitian unit-trace non-negative matrix, agreement with the already-validated total rate after tracing and
        integrating, and invariance under an arbitrary rescaling of all amplitudes) and then the wiring, by which
        `MultiPhotonTransition.Settings` gains ONE field of type `PhotonPair.Settings` and calls in here.

        THE DEPENDENCY RUNS ONE WAY ON PURPOSE. This module does not `using` any process module, and it must not:
        the process modules call in here. That is why `PhotonPair.Channel` below carries the amplitude in its own
        primitive form rather than accepting a process module's channel type -- which has the second, intended
        benefit that a two-step cascade, which has no two-photon channel object at all, feeds the same machinery.
"""
module  PhotonPair


using   Printf, ..AngularMomentum, ..Basics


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
    + correlation    ::EmProperty            ... The polarization correlation function in this geometry, i.e. the
                                                   coincidence probability for a pair of polarization-sensitive
                                                   detectors.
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
    + calcConcurrence  ::Bool                          ... True if the concurrence and the fidelity to the nearest
                                                              maximally entangled state are to be computed.
    + calcBellCHSH     ::Bool                          ... True if the CHSH parameter S, maximized over the measurement
                                                              settings, is to be computed.
    + calcStokes       ::Bool                          ... True if each photon's own Stokes parameters are to be computed
                                                              from the reduced one-photon states.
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

end # module
