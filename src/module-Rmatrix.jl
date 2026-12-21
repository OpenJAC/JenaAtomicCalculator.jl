
"""
`module  JAC.Rmatrix`
    ... a submodel of JAC that builds the (N+1)-electron INNER-REGION basis of the B-spline R-matrix method --
        a shared, PROCESS-AGNOSTIC engine that couples a set of target ASF levels to a scattering electron's
        partial waves inside a sphere of radius `a`, adds the Bloch surface operator that makes the resulting
        Hamiltonian Hermitian for an arbitrary boundary logarithmic derivative, and diagonalizes it to give the
        channel-coupled eigenstates and their surface amplitudes at `r = a`.

        THIS MODULE KNOWS NOTHING ABOUT ANY PARTICULAR OBSERVABLE. A photoionization driver
        (`PhotoIonizationRmatrix`, not yet started) consumes its eigenstates through a dipole operator onto a
        bound initial state; an electron-impact-excitation driver, if one is ever built, would instead hand the
        same eigenstates to an outer-region propagator for a K/S-matrix. This split mirrors how RMATRX, DARC and
        BSR themselves keep one inner-region stage shared by both kinds of calculation -- it is the field's own
        architecture, not a JAC invention.

        STATUS, 21-Dec-2026 -- UNDER CONSTRUCTION, STAGES R-1/R-2a/R-2b (data model, channel determination,
        channel-CSF generation) IN PLACE. Argued, planned and recorded in `internal/maintainance/b26.11` before
        a single line of this file was written. WHAT EXISTS: `Rmatrix.Channel`/`Rmatrix.Settings` (Stage R-1);
        `Rmatrix.determineChannels` (Stage R-2a), which applies the angular-momentum triangle/parity rule to
        decide which (targetLevel,kappa) pairs reach a given total symmetry and assigns each survivor a
        placeholder continuum subshell; `Rmatrix.generateChannelCsfs` (Stage R-2b), which extends EVERY unique
        configuration of each channel's own target (not only its dominant CSF) by one electron in that channel's
        placeholder subshell, giving the combined (N+1)-electron CSF list channel-type configurations
        contribute. BOUND-TYPE (N+1)-electron correlation CSFs are NOT part of this -- see `b26.11`. WHAT DOES
        NOT EXIST YET, AND MUST NOT BE ASSUMED TO: the Bloch surface-term matrix, diagonalization, and any
        `InnerSolution`/basis-building function -- calling anything beyond the functions and types above raises
        `UndefVarError`, not a silently wrong result.

        SCOPE, STATED SO IT IS NOT MISREAD LATER: this module and its planned companion
        `PhotoIonizationRmatrix` are bounded to PHOTOIONIZATION rate coefficients. Electron-impact excitation,
        electron-impact ionization, and the outer-region propagator (`RmatrixOuter`, see b26.11 section 4)
        are explicitly DEFERRED, not merely unbuilt -- do not extend this module toward them without asking
        first.
"""
module Rmatrix


using  ..AngularMomentum, ..Basics, ..ManyElectron


"""
`struct  Rmatrix.Channel`
    ... defines a type for one scattering channel of the inner-region basis: a target ASF level coupled to one
        partial wave of the free (N+1)-th electron, inside the boundary radius `a`.

    + targetLevel           ::Level        ... The (N)-electron target level this channel is built on.
    + kappa                 ::Int64        ... Relativistic angular quantum number of the free electron in this channel.
    + continuumSubshell      ::Subshell     ... Placeholder subshell label for the free electron's own B-spline expansion
                                                inside `a`, following the same `Subshell(1000+k, kappa)` convention
                                                `PhotoIonizationPseudostates` already uses for its own pseudostate ladder.
    + thresholdEnergy          ::Float64      ... Energy of `targetLevel` [a.u.] -- the energy above which this channel is open.
"""
struct  Channel
    targetLevel              ::Level
    kappa                    ::Int64
    continuumSubshell        ::Subshell
    thresholdEnergy          ::Float64
end


"""
`Rmatrix.Channel()`
    ... constructor for an `empty` instance of Rmatrix.Channel; a channel::Channel is returned.
"""
function Channel()
    Channel( Level(), 0, Subshell(1000, -1), 0. )
end


# `Base.show(io::IO, channel::Rmatrix.Channel)`  ... prepares a proper printout of channel.
function Base.show(io::IO, channel::Rmatrix.Channel)
    println(io, "targetLevel:         $(channel.targetLevel)  ")
    println(io, "kappa:               $(channel.kappa)  ")
    println(io, "continuumSubshell:   $(channel.continuumSubshell)  ")
    println(io, "thresholdEnergy:     $(channel.thresholdEnergy)  ")
end


"""
`struct  Rmatrix.Settings`
    ... defines a type for the numerical settings of the inner-region R-matrix basis -- the boundary radius,
        the partial waves of the free electron to include as channels, and the Bloch surface-operator constant.

    + boundaryRadius        ::Union{Nothing,Float64}   ... The R-matrix radius `a` [a.u.]; `nothing` leaves it to be
                                                            derived automatically from the target orbitals, following
                                                            the same Rule-12 box-matching reasoning JAC already applies
                                                            to an ordinary continuum box -- NOT YET IMPLEMENTED.
    + kappaList              ::Array{Int64,1}           ... Partial waves of the free electron to build channels for.
    + blochConstant          ::Float64                  ... The fixed logarithmic-derivative constant `b` the Bloch
                                                            operator enforces at `r = a`; the standard R-matrix choice
                                                            is `b = 0`.
    + printBefore            ::Bool                     ... True, if a summary is to be printed before the computation starts.
"""
struct  Settings
    boundaryRadius           ::Union{Nothing,Float64}
    kappaList                ::Array{Int64,1}
    blochConstant             ::Float64
    printBefore               ::Bool
end


"""
`Rmatrix.Settings()`
    ... constructor for an `empty` instance of Rmatrix.Settings; a settings::Settings is returned.
"""
function Settings()
    Settings( nothing, Int64[-1, 1], 0., false )
end


"""
`Rmatrix.Settings(set::Rmatrix.Settings;
                   boundaryRadius::Union{Nothing,Float64}=nothing,   kappaList::Union{Nothing,Array{Int64,1}}=nothing,
                   blochConstant::Union{Nothing,Float64}=nothing,    printBefore::Union{Nothing,Bool}=nothing)`

        boundaryRadius=..,   kappaList=..,   blochConstant=..,   printBefore=..)

    ... keyword copy-constructor for re-defining selected values of a settings::Rmatrix.Settings; a settings::Settings
        is returned.
"""
function Settings(set::Rmatrix.Settings;
    boundaryRadius::Union{Nothing,Float64}=nothing,       kappaList::Union{Nothing,Array{Int64,1}}=nothing,
    blochConstant::Union{Nothing,Float64}=nothing,         printBefore::Union{Nothing,Bool}=nothing)

    if  isnothing(boundaryRadius)   boundaryRadiusx = set.boundaryRadius   else   boundaryRadiusx = boundaryRadius   end
    if  isnothing(kappaList)        kappaListx      = set.kappaList        else   kappaListx      = kappaList        end
    if  isnothing(blochConstant)    blochConstantx  = set.blochConstant    else   blochConstantx  = blochConstant    end
    if  isnothing(printBefore)      printBeforex    = set.printBefore      else   printBeforex    = printBefore      end

    Settings( boundaryRadiusx, kappaListx, blochConstantx, printBeforex )
end


# `Base.show(io::IO, settings::Rmatrix.Settings)`  ... prepares a proper printout of settings.
function Base.show(io::IO, settings::Rmatrix.Settings)
    println(io, "boundaryRadius:      $(settings.boundaryRadius)  ")
    println(io, "kappaList:           $(settings.kappaList)  ")
    println(io, "blochConstant:       $(settings.blochConstant)  ")
    println(io, "printBefore:         $(settings.printBefore)  ")
end

include("module-Rmatrix-inc-channels.jl")

end # module
