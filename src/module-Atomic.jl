
"""
`module  JAC.Atomic`  
	... a submodel of JAC that contains all methods to set-up and process (simple) atomic and SCF computations as well as 
	    atomic representations.
"""
module Atomic


# using Interact
using   ..Basics, ..Defaults, ..LSjj, ..Radial, ..ManyElectron, ..Nuclear, ..PhotoEmission, ..SelfConsistent
export  perform



"""
`struct  Computation`  
    ... defines a type for defining  (the model of simple) atomic computation of a single multiplet, 
        including the SCF and CI as well as level properties and transition property calculations.

    + name                           ::String                          ... A name associated to the computation.
    + nuclearModel                   ::Nuclear.Model                   ... Model, charge and parameters of the nucleus.
    + grid                           ::Radial.Grid                     ... The radial grid to be used for the computation.
    + propertySettings               ::Array{Basics.AbstractPropertySettings,1}  ... List of atomic properties to be calculated.
    + configs                        ::Array{Configuration,1}          ... A list of non-relativistic configurations.
    + asfSettings                    ::AsfSettings                     
        ... Provides the settings for the SCF process and for the CI and QED calculations.
    + initialConfigs                 ::Array{Configuration,1}        
        ... A list of initial-state configurations for some transition property calculation, such as radiative transition, Auger, etc. 
    + initialAsfSettings             ::AsfSettings                     ... Provides the SCF and CI settings for the initial-state multiplet.
    + intermediateConfigs            ::Array{Configuration,1}          ... A list of initial-state configurations.
    + intermediateAsfSettings        ::AsfSettings                     ... Provides the SCF settings for the intermediate-state multiplet.
    + finalConfigs                   ::Array{Configuration,1}          ... A list of final-state configurations.
    + finalAsfSettings               ::AsfSettings                     ... Provides the SCF and CI settings for the final-state multiplet.
    + orbitalSource                  ::Basics.AbstractOrbitalSource    ... Says WHICH one-electron orbital set the initial, intermediate and
                                                                           final
                                                                           multiplets are built on. `SeparateOrbitals()` is the default and
                                                                           is what JAC
                                                                           has always done -- every multiplet from its own SCF. The
                                                                           alternatives exist
                                                                           because an explicit SECOND-ORDER amplitude is valid only on ONE
                                                                           orthonormal
                                                                           set: `ManyElectron.matrixElement_HminusE` drops the overlap term
                                                                           `-E <r|s>`,
                                                                           which vanishes identically only then. See
                                                                           `Basics.AbstractOrbitalSource`.
    + processSettings                ::Basics.AbstractProcessSettings  ... Provides the settings for the selected process.
"""
struct  Computation
    name                           ::String
    nuclearModel                   ::Nuclear.Model
    grid                           ::Radial.Grid
    propertySettings               ::Array{Basics.AbstractPropertySettings,1}
    configs                        ::Array{Configuration,1}
    asfSettings                    ::AsfSettings
    initialConfigs                 ::Array{Configuration,1} 
    initialAsfSettings             ::AsfSettings
    intermediateConfigs            ::Array{Configuration,1} 
    intermediateAsfSettings        ::AsfSettings
    finalConfigs                   ::Array{Configuration,1}
    finalAsfSettings               ::AsfSettings
    orbitalSource                  ::Basics.AbstractOrbitalSource
    processSettings                ::Basics.AbstractProcessSettings
end 


"""
`Atomic.Computation()`  ... constructor for an 'empty' instance::Atomic.Computation.
        A `computation::Atomic.Computation` is returned.
"""
function Computation()
    Computation("", Nuclear.Model(1.), Radial.Grid(), Basics.AbstractPropertySettings[], 
                Configuration[], AsfSettings(),
                Configuration[], AsfSettings(),
                Configuration[], AsfSettings(),
                Configuration[], AsfSettings(), Basics.SeparateOrbitals(), PhotoEmission.Settings() )
end


"""
`Atomic.Computation(comp::Atomic.Computation;
    name::Union{Nothing,String}=nothing,                                        nuclearModel::Union{Nothing,Nuclear.Model}=nothing,
    grid::Union{Nothing,Radial.Grid}=nothing, propertySettings::Union{Nothing,Array{Basics.AbstractPropertySettings,1},Any}=nothing,
    configs::Union{Nothing,Array{Configuration,1}}=nothing,                     asfSettings::Union{Nothing,AsfSettings}=nothing, 
    initialConfigs::Union{Nothing,Array{Configuration,1}}=nothing,              initialAsfSettings::Union{Nothing,AsfSettings}=nothing, 
    intermediateConfigs::Union{Nothing,Array{Configuration,1}}=nothing, intermediateAsfSettings::Union{Nothing,AsfSettings}=nothing,
    finalConfigs::Union{Nothing,Array{Configuration,1}}=nothing,                finalAsfSettings::Union{Nothing,AsfSettings}=nothing, 
    orbitalSource::Union{Nothing,Basics.AbstractOrbitalSource}=nothing,
    processSettings::Union{Nothing,Any}=nothing,            
    printout::Bool=false)`

    ... constructor for modifying the given Atomic.Computation by 'overwriting' the previously selected parameters.
        A `computation::Atomic.Computation` is returned.
"""
function Computation(comp::Atomic.Computation;
    name::Union{Nothing,String}=nothing,                                        nuclearModel::Union{Nothing,Nuclear.Model}=nothing,
    grid::Union{Nothing,Radial.Grid}=nothing,                                   propertySettings::Union{Nothing,Array{Basics.AbstractPropertySettings,1},Any}=nothing,   
    configs::Union{Nothing,Array{Configuration,1}}=nothing,                     asfSettings::Union{Nothing,AsfSettings}=nothing, 
    initialConfigs::Union{Nothing,Array{Configuration,1}}=nothing,              initialAsfSettings::Union{Nothing,AsfSettings}=nothing, 
    intermediateConfigs::Union{Nothing,Array{Configuration,1}}=nothing,         intermediateAsfSettings::Union{Nothing,AsfSettings}=nothing, 
    finalConfigs::Union{Nothing,Array{Configuration,1}}=nothing,                finalAsfSettings::Union{Nothing,AsfSettings}=nothing, 
    orbitalSource::Union{Nothing,Basics.AbstractOrbitalSource}=nothing,
    processSettings::Union{Nothing,Any}=nothing,            
    printout::Bool=false)
    
    if  isnothing(name)                     namex                    = comp.name                    else  namex                    = name                     end 
    if  isnothing(nuclearModel)             nuclearModelx            = comp.nuclearModel            else  nuclearModelx            = nuclearModel             end 
    if  isnothing(grid)                     gridx                    = comp.grid                    else  gridx                    = grid                     end 
    if  isnothing(propertySettings)         propertySettingsx        = comp.propertySettings        else  propertySettingsx        = propertySettings         end 
    if  isnothing(configs)                  configsx                 = comp.configs                 else  configsx                 = configs                  end 
    if  isnothing(asfSettings)              asfSettingsx             = comp.asfSettings             else  asfSettingsx             = asfSettings              end 
    if  isnothing(initialConfigs)           initialConfigsx          = comp.initialConfigs          else  initialConfigsx          = initialConfigs           end 
    if  isnothing(initialAsfSettings)       initialAsfSettingsx      = comp.initialAsfSettings      else  initialAsfSettingsx      = initialAsfSettings       end 
    if  isnothing(intermediateConfigs)      intermediateConfigsx     = comp.intermediateConfigs     else  intermediateConfigsx     = intermediateConfigs      end 
    if  isnothing(intermediateAsfSettings)  intermediateAsfSettingsx = comp.intermediateAsfSettings else  intermediateAsfSettingsx = intermediateAsfSettings  end 
    if  isnothing(finalConfigs)             finalConfigsx            = comp.finalConfigs            else  finalConfigsx            = finalConfigs             end 
    if  isnothing(finalAsfSettings)         finalAsfSettingsx        = comp.finalAsfSettings        else  finalAsfSettingsx        = finalAsfSettings         end 
    if  isnothing(orbitalSource)            orbitalSourcex           = comp.orbitalSource           else  orbitalSourcex           = orbitalSource            end 
    if  isnothing(processSettings)          prsx                     = comp.processSettings         else  prsx                     = processSettings          end 
    
    
    Atomic.checkPropertySettings(propertySettingsx)

    cp = Computation(namex, nuclearModelx, gridx, propertySettingsx, configsx, asfSettingsx, initialConfigsx, initialAsfSettingsx,     
                        intermediateConfigsx,  intermediateAsfSettingsx, finalConfigsx, finalAsfSettingsx, orbitalSourcex,        
                        prsx) 
                        
    if printout  Base.show(cp)      end
    return( cp )
end


"""
`Atomic.Computation(wa::Bool)`  
    ... to return a default computation::Atomic.Computation, which the keyword copy-constructor above then modifies;  the
        argument wa is not read.  The two examples below show the typical use.

  Example for SCF computations:

        grid     = Radial.Grid(true)
        nuclearM = Nuclear.Model(18., FermiNucleus())
        settings = AsfSettings(AsfSettings(), selectLevelsCI = true, selectedLevelsCI = [1,2, 4,5, 7,8], jjLS = LSjjSettings(false) )
        configs  = [Configuration("[Ne] 3s^2 3p^5"), Configuration("[Ne] 3s 3p^6")]
        Atomic.Computation(Atomic.Computation(), name="Example", grid=grid, nuclearModel=nuclearM, configs=configs, asfSettings=settings )

  Example for the computation of one atomic process:

        grid           = Radial.Grid(true)
        initialConfigs = [Configuration("[Ne] 3s 3p^6"), Configuration("[Ne] 3s^2 3p^4 3d")]
        finalConfigs   = [Configuration("[Ne] 3s^2 3p^5")] 
        photoSettings  = PhotoEmission.Settings(PhotoEmission.Settings(), multipoles=[E1, M1], gauges=[UseCoulomb], printBefore=true)
        Atomic.Computation(Atomic.Computation(), name="Example", grid=grid, nuclearModel=nuclearM;
                            initialConfigs=initialConfigs, finalConfigs=finalConfigs, 
                            process = Radiative(), processSettings=photoSettings ); 
    
    Either example is adapted by overwriting the parameters that matter for the case at hand.
"""
function Computation(wa::Bool)    
    Atomic.Computation()    
end


function Base.string(comp::Atomic.Computation)
    # As in Basics.perform(), configs decide whether atomic properties or an atomic process are to be computed.
    configString(confs) = join([string(config)  for config in confs], ",  ")
    sa = "Atomic computation:    $(comp.name) for Z = $(comp.nuclearModel.Z), "
    if  length(comp.configs) == 0
        sa = sa * "for the process $(nameof(parentmodule(typeof(comp.processSettings)))) and with the "
        sa = sa * "\n\ninitial configurations:       " * configString(comp.initialConfigs)
        if  length(comp.intermediateConfigs) > 0
            sa = sa * "\nintermediate configurations:  " * configString(comp.intermediateConfigs)
        end
        sa = sa * "\nfinal configurations:         " * configString(comp.finalConfigs)
    else
        sa = sa * "for the properties [" * join([nameof(parentmodule(typeof(set)))  for set in comp.propertySettings], ", ") * "] and with the "
        sa = sa * "\n\nconfigurations:               " * configString(comp.configs)
    end
    return( sa )
end


function Base.show(io::IO, comp::Atomic.Computation)
    sa = Base.string(comp);             print(io, sa, "\n\n")
    println(io, "nuclearModel:          $(comp.nuclearModel)  ")
    println(io, "grid:                  $(comp.grid)  ")

    if  length(comp.configs) == 0
        # For the computation of some given atomic process
        println(io, "processSettings:              \n$(comp.processSettings)  ")
        if  comp.initialAsfSettings != AsfSettings()
            println(io, "initialAsfSettings:           \n$(comp.initialAsfSettings)  ")         end
        if  comp.intermediateAsfSettings != AsfSettings()
            println(io, "intermediateAsfSettings:      \n$(comp.intermediateAsfSettings)  ")    end
        if  comp.finalAsfSettings != AsfSettings()
            println(io, "finalAsfSettings:             \n$(comp.finalAsfSettings)  ")           end
        if  comp.orbitalSource != Basics.SeparateOrbitals()
            println(io, "orbitalSource:                $(comp.orbitalSource)  ")                end
    else
        # For the computation of no or several atomic properties
        for  settings  in  comp.propertySettings
            println(io, "propertySettings:             \n$settings  ")                          end
        if  comp.asfSettings != AsfSettings()
            println(io, "asfSettings:                  \n$(comp.asfSettings)  ")                end
    end
end


"""
`Atomic.checkPropertySettings(propertySettings)`
    ... refuses a `propertySettings` list that carries TWO settings OF THE SAME TYPE. Nothing is returned; the
        offending case raises.

        **THE ARGUMENT IS DELIBERATELY UNTYPED**, and the first version of this guard got it wrong in exactly
        the way item 84 did: `[s1, s2]` written with two settings of ONE type has the concrete type
        `Vector{NuclearShielding.Settings}`, not `Array{Basics.AbstractPropertySettings,1}`, so a signature
        naming the abstract element type does not match the very case the guard exists for -- it raised a
        `MethodError` instead of the explanation. Anything that is not an array is passed over silently, since
        the keyword itself admits `Any`.

        **A `Computation` RUNS ONE COMPUTATION, FOR ONE PROPERTY OR ONE PROCESS, and higher complexity is not
        built on top of it** -- the maintainer's decision, 21-Oct-2026. A scan, a convergence study or a
        comparison of models is a SCRIPT: one `perform` does the structure, and the loop or the arithmetic sits
        around the terms it stored. The economics agree, measured on Th4+ [Rn] the same day: the
        self-consistent field costs 65.1 s and one shielding property on it 0.6 s, so the structure is 99 % of
        the work and six `Computation`s cost 5.8x what one field and a loop cost, for no physics.

        **IT RAISES RATHER THAN WARNS, AND THAT IS THE POINT.** Until this guard existed the duplicate was
        accepted and the result was LOST: every property branch of `Basics.perform` stores its outcome under a
        constant string key, so the second write replaced the first and `Base.merge` said nothing -- measured,
        two `NuclearShielding.Settings` differing only in `nVirtualMax` went in and ONE outcome came back, the
        second. There is no use for which that is the wanted behaviour, so a warning would leave a wrong number
        in circulation; this stops at construction, where the mistake is, rather than deep inside `perform`
        where only the symptom shows.

    + propertySettings  ::Array{Basics.AbstractPropertySettings,1}   ... the list as given to the Computation.
"""
function checkPropertySettings(propertySettings)
    isa(propertySettings, AbstractArray)  ||  return( nothing )
    seen = DataType[]
    for  settings  in  propertySettings
        T = typeof(settings)
        if  T in seen
            error("Atomic.Computation(): propertySettings carries TWO settings of the type $T, and a "        *
                  "Computation runs ONE computation for one property -- the second would silently replace "   *
                  "the first, since every property stores its result under one key.  A scan over settings "   *
                  "(a convergence study, several field models, a frequency series) belongs in a SCRIPT: do "  *
                  "ONE perform for the structure and then loop the property over the terms it stored, which " *
                  "is also far cheaper -- the self-consistent field is the bulk of the work.")
        end
        push!( seen, T )
    end

    return( nothing )
end


"""
`Atomic.checkCorePolarization(comp::Atomic.Computation)`
    ... raises an error if core polarization is requested for the levels of the given computation, but would be missing in the
        amplitudes. AsfSettings.corePolarization changes the energies and orbitals only, while the dipole moment that is induced in the core
        changes the interaction with an electric field as well. Without this part, the rates of the Mg^+ 3s - 3p lines are too large by 5 %.

        For a process, PhotoEmission is supported if the initial and final AsfSettings and the PhotoEmission.Settings contain the same core
        polarization; all other processes are refused, since their amplitudes or continuum orbitals do not include it. For the levels from
        comp.configs, the energies and those properties are supported that do not depend on an electric multipole operator, such as
        hyperfine or Lande factors; for these, the core polarization enters by the orbitals only. Nothing is returned.
"""
function checkCorePolarization(comp::Atomic.Computation)
    sa = "Atomic.checkCorePolarization(): "
    if  length(comp.configs) != 0
        comp.asfSettings.corePolarization.doApply   ||   return( nothing )
        for  settings in comp.propertySettings
            name = string( nameof(parentmodule(typeof(settings))) )
            if  name in ["DecayYield", "DispersionCoefficient", "Einstein", "MultipolePolarizibility", "StarkShift",
                         "WeakInteractionEnhancement"]   ||   (name in ["HfsPaschenBack", "StarkZeeman"]   &&   settings.includeEField)
                error(sa * "asfSettings.corePolarization is not supported for the property $name, since its electric-dipole amplitudes " *
                      "do not include the dipole moment that is induced in the core. Compute the levels alone or, for transition rates, use " *
                      "initialConfigs and finalConfigs with PhotoEmission.Settings.")
            end
        end
    else
        initialPol = comp.initialAsfSettings.corePolarization;    finalPol = comp.finalAsfSettings.corePolarization
        process    = comp.processSettings
        isEmission = process isa PhotoEmission.Settings
        requested  = [initialPol, finalPol, comp.intermediateAsfSettings.corePolarization]
        isEmission   &&   push!(requested, process.corePolarization)
        any( cp -> cp.doApply, requested )   ||   return( nothing )

        isEmission   ||
            error(sa * "the core polarization of the initial, intermediate or final AsfSettings is not supported for the process " *
                  "$(nameof(parentmodule(typeof(process)))), since its amplitudes do not include it. It is available for " *
                  "PhotoEmission and, by the R-matrix method, for the photoionization in a CloseCoupling.Computation.")
        isEqual(cpa, cpb) = all( name -> getfield(cpa, name) == getfield(cpb, name), fieldnames(CorePolarization) )
        if  !isEqual(initialPol, finalPol)   ||   !isEqual(initialPol, process.corePolarization)
            error(sa * "the same core polarization is needed in initialAsfSettings, finalAsfSettings and PhotoEmission.Settings, because " *
                  "it changes the levels as well as the E1 amplitudes. Found:\n    initialAsfSettings:      $initialPol" *
                  "\n    finalAsfSettings:        $finalPol\n    PhotoEmission.Settings:  $(process.corePolarization)")
        end
    end

    return( nothing )
end


"""
`Atomic.warnAboutUnusedSettings(comp::Atomic.Computation)`
    ... warns about every AsfSettings field of the given computation that the path it will actually take can NEVER
        read, and whose value differs from the default. An Atomic.Computation carries FOUR such fields -- asfSettings
        for the `configs` path, and initialAsfSettings / intermediateAsfSettings / finalAsfSettings for the
        initial/final path -- deliberately, so that each multiplet may carry its own correlation model. Only the
        fields of the chosen path are consulted, and a value placed in one of the others is silently ignored: someone
        who sets eeInteractionCI = CoulombBreit(...) in `asfSettings` while giving initialConfigs gets a Coulomb-only
        CI with no indication why.

        THE COMPARISON AGAINST THE DEFAULT IS WHAT MAKES THIS USABLE. Every computation carries all four fields
        whether or not the user touched them, so a check that merely asked "is this path reading the field" would
        fire on every run and be ignored within a week. AsfSettings defines Base.:(==), so `!= AsfSettings()`
        separates "the user set this" from "untouched".

        IT IS A WARNING AND NEVER AN ERROR: one Computation may legitimately be built once and reused across paths.
        And it catches only a field that is NEVER consulted -- it cannot catch someone who fills initialAsfSettings
        where finalAsfSettings was meant, since both are read. Nothing is returned.

        A core polarization is no matter for a warning, since it would give wrong rates; `Atomic.checkCorePolarization` is therefore called
        first and may raise an error.
"""
function warnAboutUnusedSettings(comp::Atomic.Computation)
    Atomic.checkCorePolarization(comp)

    usesConfigs = length(comp.configs) != 0
    unused      = usesConfigs ? [ ("initialAsfSettings",      comp.initialAsfSettings),
                                  ("intermediateAsfSettings", comp.intermediateAsfSettings),
                                  ("finalAsfSettings",        comp.finalAsfSettings) ] :
                                [ ("asfSettings",             comp.asfSettings) ]
    named       = usesConfigs ? "configs"       : "initialConfigs/finalConfigs"
    reads       = usesConfigs ? "asfSettings"   : "initialAsfSettings, intermediateAsfSettings and finalAsfSettings"
    for  (name, set)  in  unused
        if  set != AsfSettings()
            println(">> WARNING: this computation is built from $named, so it reads $reads;  the $name you gave " *
                    "is NOT used and its contents -- an eeInteractionCI or scfRoute set there, for instance -- " *
                    "will not reach the calculation.")
        end
    end

    return( nothing )
end

end # module
