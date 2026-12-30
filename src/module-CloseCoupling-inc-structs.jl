
#####################################################################################################################
#####  Schemes and the computation  #################################################################################
#####################################################################################################################

"""
`struct  CloseCoupling.PhotoIonizationScheme  <:  CloseCoupling.AbstractCloseCouplingScheme`
    ... defines the parameters for the photoionization of an atom or ion from its lowest level of a given symmetry. The energies may be
        given as photon or as electron energies; if both are given, the cross sections are computed for all of them.

    + multipole            ::EmMultipole              ... Multipole of the incident photons.
    + initialSymmetry      ::LevelSymmetry            ... Symmetry of the initial level; its lowest level is ionized.
    + finalSymmetries      ::Array{LevelSymmetry,1}   ... Total symmetries of ion + electron. An empty list (the default) includes all
                                                          that can be reached by the multipole.
    + photonEnergies       ::Array{Float64,1}         ... Photon energies [in user-selected units].
    + electronEnergies     ::Array{Float64,1}         ... Energies of the electron above the lowest ionization threshold [in user-selected
                                                          units].
"""
struct  PhotoIonizationScheme    <:  AbstractCloseCouplingScheme
    multipole              ::EmMultipole
    initialSymmetry        ::LevelSymmetry
    finalSymmetries        ::Array{LevelSymmetry,1}
    photonEnergies         ::Array{Float64,1}
    electronEnergies       ::Array{Float64,1}
end


"""
`CloseCoupling.PhotoIonizationScheme()`
    ... constructor for the default values of the photoionization scheme. A `scheme::CloseCoupling.PhotoIonizationScheme` is returned.
"""
function PhotoIonizationScheme()
    PhotoIonizationScheme( E1, LevelSymmetry(AngularJ64(0), Basics.plus), LevelSymmetry[], Float64[], Float64[] )
end


"""
`CloseCoupling.PhotoIonizationScheme(scheme::CloseCoupling.PhotoIonizationScheme;
            multipole::Union{Nothing,EmMultipole}=nothing,          initialSymmetry::Union{Nothing,LevelSymmetry}=nothing,
            finalSymmetries::Union{Nothing,Array{LevelSymmetry,1}}=nothing,
            photonEnergies::Union{Nothing,Array{Float64,1}}=nothing,
            electronEnergies::Union{Nothing,Array{Float64,1}}=nothing)`

    ... constructor for modifying the given scheme by 'overwriting' the previously selected parameters. A
        `scheme::CloseCoupling.PhotoIonizationScheme` is returned.
"""
function PhotoIonizationScheme(scheme::CloseCoupling.PhotoIonizationScheme;
    multipole::Union{Nothing,EmMultipole}=nothing,                  initialSymmetry::Union{Nothing,LevelSymmetry}=nothing,
    finalSymmetries::Union{Nothing,Array{LevelSymmetry,1}}=nothing,
    photonEnergies::Union{Nothing,Array{Float64,1}}=nothing,
    electronEnergies::Union{Nothing,Array{Float64,1}}=nothing)

    if  isnothing(multipole)            multipolex           = scheme.multipole             else   multipolex           = multipole             end
    if  isnothing(initialSymmetry)      initialSymmetryx     = scheme.initialSymmetry       else   initialSymmetryx     = initialSymmetry       end
    if  isnothing(finalSymmetries)      finalSymmetriesx     = scheme.finalSymmetries       else   finalSymmetriesx     = finalSymmetries       end
    if  isnothing(photonEnergies)       photonEnergiesx      = scheme.photonEnergies        else   photonEnergiesx      = photonEnergies        end
    if  isnothing(electronEnergies)     electronEnergiesx    = scheme.electronEnergies      else   electronEnergiesx    = electronEnergies      end

    PhotoIonizationScheme( multipolex, initialSymmetryx, finalSymmetriesx, photonEnergiesx, electronEnergiesx )
end


# `Base.show(io::IO, scheme::CloseCoupling.PhotoIonizationScheme)`  ... prepares a proper printout of the scheme.
function Base.show(io::IO, scheme::CloseCoupling.PhotoIonizationScheme)
    println(io, "Photoionization scheme:")
    println(io, "    multipole:               $(scheme.multipole)  ")
    println(io, "    initialSymmetry:         $(scheme.initialSymmetry)  ")
    println(io, "    finalSymmetries:         $(scheme.finalSymmetries)  ")
    println(io, "    photonEnergies:          $(scheme.photonEnergies)  ")
    println(io, "    electronEnergies:        $(scheme.electronEnergies)  ")
end


"""
`struct  CloseCoupling.Computation`
    ... defines a type for a close-coupling computation.

    + name               ::String                          ... A name associated with the computation.
    + scheme             ::AbstractCloseCouplingScheme     ... The process to be considered.
    + approach           ::AbstractCouplingApproach        ... The method by which the coupled equations are solved.
    + nuclearModel       ::Nuclear.Model                   ... Model, charge and parameters of the nucleus.
    + grid               ::Radial.Grid                     ... The radial grid; its outer edge is the boundary of the inner region.
    + targetConfigs      ::Array{Configuration,1}          ... Configurations of the target, i.e. of the ion WITHOUT the free electron.
                                                               Their levels form the channels, open or closed; those with energies above
                                                               the range of interest describe a part of the correlation.
    + asfSettings        ::AsfSettings                     ... Settings for the orbitals and energies of the target, including the
                                                               polarization of its core, which is used throughout the computation.
"""
struct  Computation
    name                 ::String
    scheme               ::AbstractCloseCouplingScheme
    approach             ::AbstractCouplingApproach
    nuclearModel         ::Nuclear.Model
    grid                 ::Radial.Grid
    targetConfigs        ::Array{Configuration,1}
    asfSettings          ::AsfSettings
end


"""
`CloseCoupling.Computation()`
    ... constructor for an 'empty' instance::CloseCoupling.Computation. Its asfSettings request the average-level field, since the target
        orbitals must include the exact exchange with the core. A `computation::CloseCoupling.Computation` is returned.
"""
function Computation()
    Computation( "", PhotoIonizationScheme(), RmatrixApproach(), Nuclear.Model(1.), Radial.Grid(), Configuration[],
                 AsfSettings(AsfSettings(), scField=Basics.ALField()) )
end


"""
`CloseCoupling.Computation(comp::CloseCoupling.Computation;
            name::Union{Nothing,String}=nothing,                    scheme::Union{Nothing,AbstractCloseCouplingScheme}=nothing,
            approach::Union{Nothing,AbstractCouplingApproach}=nothing,
            nuclearModel::Union{Nothing,Nuclear.Model}=nothing,     grid::Union{Nothing,Radial.Grid}=nothing,
            targetConfigs::Union{Nothing,Array{Configuration,1}}=nothing,
            asfSettings::Union{Nothing,AsfSettings}=nothing)`

    ... constructor for modifying the given computation by 'overwriting' the previously selected parameters. A
        `computation::CloseCoupling.Computation` is returned.
"""
function Computation(comp::CloseCoupling.Computation;
    name::Union{Nothing,String}=nothing,                            scheme::Union{Nothing,AbstractCloseCouplingScheme}=nothing,
    approach::Union{Nothing,AbstractCouplingApproach}=nothing,
    nuclearModel::Union{Nothing,Nuclear.Model}=nothing,             grid::Union{Nothing,Radial.Grid}=nothing,
    targetConfigs::Union{Nothing,Array{Configuration,1}}=nothing,
    asfSettings::Union{Nothing,AsfSettings}=nothing)

    if  isnothing(name)              namex             = comp.name              else   namex             = name              end
    if  isnothing(scheme)            schemex           = comp.scheme            else   schemex           = scheme            end
    if  isnothing(approach)          approachx         = comp.approach          else   approachx         = approach          end
    if  isnothing(nuclearModel)      nuclearModelx     = comp.nuclearModel      else   nuclearModelx     = nuclearModel      end
    if  isnothing(grid)              gridx             = comp.grid              else   gridx             = grid              end
    if  isnothing(targetConfigs)     targetConfigsx    = comp.targetConfigs     else   targetConfigsx    = targetConfigs     end
    if  isnothing(asfSettings)       asfSettingsx      = comp.asfSettings       else   asfSettingsx      = asfSettings       end

    Computation( namex, schemex, approachx, nuclearModelx, gridx, targetConfigsx, asfSettingsx )
end


# `Base.show(io::IO, comp::CloseCoupling.Computation)`  ... prepares a proper printout of the computation.
function Base.show(io::IO, comp::CloseCoupling.Computation)
    println(io, "Close-coupling computation  $(comp.name)  for Z = $(comp.nuclearModel.Z):")
    print(io,   "scheme:                $(comp.scheme)")
    print(io,   "approach:              $(comp.approach)")
    println(io, "nuclearModel:          $(comp.nuclearModel)  ")
    println(io, "grid:                  $(comp.grid)  ")
    println(io, "targetConfigs:         $(comp.targetConfigs)  ")
    println(io, "asfSettings:           $(comp.asfSettings)  ")
end


"""
`struct  CloseCoupling.PhotoCrossSection`
    ... defines a type for the photoionization cross section at one energy.

    + photonEnergy       ::Float64                                   ... Photon energy [Hartree].
    + electronEnergy     ::Float64                                   ... Energy above the lowest ionization threshold [Hartree].
    + crossSection       ::EmProperty                                ... Total cross section [a.u.] in Coulomb and Babushkin gauge.
    + partialCs          ::Array{Tuple{LevelSymmetry,EmProperty},1}  ... Contributions of the individual final symmetries [a.u.].
"""
struct  PhotoCrossSection
    photonEnergy         ::Float64
    electronEnergy       ::Float64
    crossSection         ::EmProperty
    partialCs            ::Array{Tuple{LevelSymmetry,EmProperty},1}
end
