
"""
`module  JAC.CloseCoupling`
    ... a submodel of JAC that contains all structs and methods for close-coupling computations, in which a free electron and MANY levels of
        the target ion form one coupled system. Such computations include autoionizing resonances and the coupling of the ionization
        channels from the beginning, in contrast to an `Atomic.Computation`, which combines separately generated initial and final levels.

        A `CloseCoupling.Computation` keeps three questions apart:

            + scheme       ... WHICH process is considered; cf. `CloseCoupling.AbstractCloseCouplingScheme`.
            + approach     ... HOW the coupled equations are solved; cf. `CloseCoupling.AbstractCouplingApproach`.
            + the target   ... configurations, nucleus, grid and AsfSettings, which are the same for all schemes and approaches.

        All orbitals, the target levels, the initial level and the polarization of the core are derived from this one set of data, so that
        they always belong together.

        STATUS, 30-Dec-2026 -- UNDER CONSTRUCTION.  There is one scheme, `PhotoIonizationScheme`, and one approach, `RmatrixApproach`,
        which applies the modules `Rmatrix` and `PhotoIonizationRmatrix`. The scheme for photorecombination and those for the excitation and
        ionization by electron impact are intended but do not exist; the latter two need the outer region of the R-matrix method.
"""
module CloseCoupling


using  Printf, ..AngularMomentum, ..Basics, ..Bsplines, ..Defaults, ..Hamiltonian, ..InteractionStrength, ..ManyElectron, ..Nuclear,
       ..PhotoIonizationRmatrix, ..Radial, ..Rmatrix, ..SelfConsistent, ..TableStrings


"""
`abstract type CloseCoupling.AbstractCloseCouplingScheme`
    ... defines an abstract and a number of concrete types for the processes that can be considered in a close-coupling computation:

    + struct PhotoIonizationScheme       ... to compute the photoionization cross sections of an atom or ion, including resonances.
"""
abstract type  AbstractCloseCouplingScheme       end


"""
`abstract type CloseCoupling.AbstractCouplingApproach`
    ... defines an abstract and a number of concrete types for the methods by which the coupled equations are solved:

    + struct RmatrixApproach             ... to apply the relativistic R-matrix method with a B-spline basis.
"""
abstract type  AbstractCouplingApproach          end


"""
`struct  CloseCoupling.InitialLevel`   ... the key for the initial level in the results of `perform(comp; output=true)`.
"""
struct  InitialLevel       <:  Basics.AbstractResultKey     end


"""
`struct  CloseCoupling.TargetLevels`   ... the key for the target levels in the results of `perform(comp; output=true)`.
"""
struct  TargetLevels       <:  Basics.AbstractResultKey     end


"""
`struct  CloseCoupling.RmatrixApproach  <:  CloseCoupling.AbstractCouplingApproach`
    ... defines the parameters of the R-matrix method. The boundary of the inner region is the outer edge of the radial grid; all target
        orbitals and the initial level must have vanished there.

    + kappaList                ::Array{Int64,1}      ... Partial waves of the free electron. An empty list (the default) includes all
                                                         partial waves that couple a target level to one of the total symmetries.
    + continuumEnergyCutoff    ::Float64             ... Upper energy [Hartree] of the basis functions of the free electron; the results
                                                         must be converged with regard to it, and 0. means all functions.
    + compactOrbitals          ::Int64               ... Number of further orbitals for each partial wave, which describe the correlation
                                                         of the outer electrons at short distances. They are the lowest states of the
                                                         bare nucleus that are orthogonal to all target orbitals and replace one
                                                         electron of the compactShells in all target configurations.
    + compactShells            ::Array{Shell,1}      ... Shells whose electrons may be replaced by compact orbitals. An empty list (the
                                                         default) includes all shells that are not closed in all target configurations.
    + ionCorrelation           ::Array{Configuration,1}  ... Those target configurations in which also TWO electrons are replaced by
                                                         compact orbitals. This describes the pair correlation of the ion, without which
                                                         the ionization energy becomes too large. An empty list (the default) means none.
                                                         The ionization energy depends on the chosen configurations by several tenths of an
                                                         eV, so that results should be compared for different choices.
    + correlationCutoff        ::Float64             ... For targets with one electron only: include all pairs of orbitals whose energies
                                                         sum up to at most this value [Hartree]; 0. means no such pairs.
    + correlationMaxL          ::Int64               ... Largest orbital angular momentum of the compact orbitals or in these pairs; it does
                                                         not restrict the partial waves of the free electron.
"""
struct  RmatrixApproach    <:  AbstractCouplingApproach
    kappaList                  ::Array{Int64,1}
    continuumEnergyCutoff      ::Float64
    compactOrbitals            ::Int64
    compactShells              ::Array{Shell,1}
    ionCorrelation             ::Array{Configuration,1}
    correlationCutoff          ::Float64
    correlationMaxL            ::Int64
end


"""
`CloseCoupling.RmatrixApproach()`
    ... constructor for the default values of the R-matrix approach. An `approach::CloseCoupling.RmatrixApproach` is returned.
"""
function RmatrixApproach()
    RmatrixApproach( Int64[], 4.0, 0, Shell[], Configuration[], 0., 2 )
end


"""
`CloseCoupling.RmatrixApproach(app::CloseCoupling.RmatrixApproach;
            kappaList::Union{Nothing,Array{Int64,1}}=nothing,       continuumEnergyCutoff::Union{Nothing,Float64}=nothing,
            compactOrbitals::Union{Nothing,Int64}=nothing,          compactShells::Union{Nothing,Array{Shell,1}}=nothing,
            ionCorrelation::Union{Nothing,Array{Configuration,1}}=nothing,
            correlationCutoff::Union{Nothing,Float64}=nothing,      correlationMaxL::Union{Nothing,Int64}=nothing)`

    ... constructor for modifying the given approach by 'overwriting' the previously selected parameters. An
        `approach::CloseCoupling.RmatrixApproach` is returned.
"""
function RmatrixApproach(app::CloseCoupling.RmatrixApproach;
    kappaList::Union{Nothing,Array{Int64,1}}=nothing,               continuumEnergyCutoff::Union{Nothing,Float64}=nothing,
    compactOrbitals::Union{Nothing,Int64}=nothing,                  compactShells::Union{Nothing,Array{Shell,1}}=nothing,
    ionCorrelation::Union{Nothing,Array{Configuration,1}}=nothing,
    correlationCutoff::Union{Nothing,Float64}=nothing,              correlationMaxL::Union{Nothing,Int64}=nothing)

    if  isnothing(kappaList)               kappaListx              = app.kappaList               else   kappaListx              = kappaList               end
    if  isnothing(continuumEnergyCutoff)   continuumEnergyCutoffx  = app.continuumEnergyCutoff   else   continuumEnergyCutoffx  = continuumEnergyCutoff   end
    if  isnothing(compactOrbitals)         compactOrbitalsx        = app.compactOrbitals         else   compactOrbitalsx        = compactOrbitals         end
    if  isnothing(compactShells)           compactShellsx          = app.compactShells           else   compactShellsx          = compactShells           end
    if  isnothing(ionCorrelation)          ionCorrelationx         = app.ionCorrelation          else   ionCorrelationx         = ionCorrelation          end
    if  isnothing(correlationCutoff)       correlationCutoffx      = app.correlationCutoff       else   correlationCutoffx      = correlationCutoff       end
    if  isnothing(correlationMaxL)         correlationMaxLx        = app.correlationMaxL         else   correlationMaxLx        = correlationMaxL         end

    RmatrixApproach( kappaListx, continuumEnergyCutoffx, compactOrbitalsx, compactShellsx, ionCorrelationx, correlationCutoffx,
                     correlationMaxLx )
end


# `Base.show(io::IO, approach::CloseCoupling.RmatrixApproach)`  ... prepares a proper printout of the approach.
function Base.show(io::IO, approach::CloseCoupling.RmatrixApproach)
    println(io, "R-matrix approach:")
    println(io, "    kappaList:               $(approach.kappaList)  ")
    println(io, "    continuumEnergyCutoff:   $(approach.continuumEnergyCutoff)  ")
    println(io, "    compactOrbitals:         $(approach.compactOrbitals)  ")
    println(io, "    compactShells:           $(approach.compactShells)  ")
    println(io, "    ionCorrelation:          $(approach.ionCorrelation)  ")
    println(io, "    correlationCutoff:       $(approach.correlationCutoff)  ")
    println(io, "    correlationMaxL:         $(approach.correlationMaxL)  ")
end


include("module-CloseCoupling-inc-structs.jl")
include("module-CloseCoupling-inc-targets.jl")
include("module-CloseCoupling-inc-photoionization.jl")


"""
`Basics.perform(comp::CloseCoupling.Computation; output::Bool=false)`
    ... performs a close-coupling computation for the process of comp.scheme and prints the results to screen and, if open, to the summary
        file. If output = true, a results::Dict{Any,Any} is returned with the keys CloseCoupling.TargetLevels and further ones that are
        explained with `CloseCoupling.perform` for the given scheme; otherwise, nothing is returned.
"""
function Basics.perform(comp::CloseCoupling.Computation; output::Bool=false)
    CloseCoupling.checkComputation(comp)

    return( CloseCoupling.perform(comp.scheme, comp; output=output) )
end

end # module
