
"""
`module  JAC.ManyElectron`  
... a submodel of JAC that contains all structs and methods for many-electron CSF, basis and levels.
"""
module ManyElectron


using   ..Basics, ..Defaults,  ..Radial
export  AsfSettings, CsfR, Basis, Level, Multiplet, 
        AbstractQedModel, NoneQed, QedPetersburg, QedSydney, LSjjSettings



"""
`abstract type ManyElectron.AbstractQedModel` 
    ... defines an abstract and a number of singleton types for dealing with QED estimates in the many-electron
        computations.

    + struct QedPetersburg         
    ... to estimate the QED corrections due to the model Hamiltonian by Shabaev and coworkers (2013).
        
    + struct QedSydney
    ... to estimate the QED corrections by means of the radiative potential by Flambaum and Ginges (2004),
        completed with Kozioł's Rci-Q per-shell A(Z,n) re-fit for the s-orbital electric self-energy term
        (arXiv:2512.01515). Empirically verified sign-correct and Z-stable for 1s over Z=30-100 (see
        example-Ae.jl); the magnitude ratio to QedPetersburg's self-energy declines smoothly from ~0.9
        (Z=30) to ~0.4 (Z=100) -- an expected, understood residual gap between two independent approximate
        models, not an instability. p/d/f orbitals still use Flambaum-Ginges' original, less accurate,
        generic fit (not yet re-derived from Rci-Q's tables) -- treat results for those orbitals, and for
        Z<20 (outside Rci-Q's stated fit range), with more caution than 1s in the verified range.

    + struct NoneQed               
    ... No QED estimates are included into the computations.
"""
abstract type  AbstractQedModel                      end
struct         QedPetersburg  <:  AbstractQedModel   end
struct         QedSydney      <:  AbstractQedModel   end
struct         NoneQed        <:  AbstractQedModel   end

@doc "... to estimate the QED corrections from the model Hamiltonian of Shabaev and coworkers (2013)."                                   QedPetersburg
@doc "... to estimate the QED corrections from the radiative potential of Flambaum and Ginges (2004), " *
     "completed with Kozioł's Rci-Q per-shell A(Z,n) re-fit of the s-orbital electric self-energy."   QedSydney
@doc "... no QED estimates are included into the computations."                                                                                NoneQed


"""
`abstract type ManyElectron.AbstractStartOrbitals` 
    ... defines an abstract and a number of singleton types to determine the orbitals from which the SCF computations start.

    + struct StartFromHydrogenic   ... to start the SCF procedure from hydrogenic orbitals.        
    + struct StartFromThomasFermi  ... to start the SCF procedure from orbitals in a Thomas-Fermi potential.
    + struct StartFromPrevious     ... to start the SCF procedure from previously calculated orbitals.        

        StartFromHydrogenic ignores the other electrons entirely, so for a many-electron atom its outer
        orbitals start far too tightly bound.  StartFromThomasFermi screens the nucleus with a statistical
        model of the electron cloud before any orbital exists, which costs nothing and starts the iteration
        much closer to the answer; see Basics.ThomasFermiField.
"""
abstract type  AbstractStartOrbitals                          end
struct     StartFromHydrogenic    <:  AbstractStartOrbitals   end
struct     StartFromThomasFermi   <:  AbstractStartOrbitals   end

@doc "... to start the SCF procedure from hydrogenic orbitals; this ignores the other electrons entirely, " *
     "so the outer orbitals of a many-electron atom start far too tightly bound."   StartFromHydrogenic
@doc "... to start the SCF procedure from orbitals in a Thomas-Fermi potential, which screens the nucleus " *
     "with a statistical model of the electron cloud before any orbital exists; see Basics.ThomasFermiField."   StartFromThomasFermi

export  AbstractStartOrbitals, StartFromHydrogenic, StartFromPrevious, StartFromThomasFermi


"""
`struct  ManyElectron.StartFromPrevious  <: ManyElectron.AbstractStartOrbitals`   ... to start from a set of previously calculated orbitals.

    + orbitals      ::Dict{Subshell, Orbital}  ... set of previously-calculated orbitals. 
"""
struct   StartFromPrevious  <: ManyElectron.AbstractStartOrbitals
    orbitals        ::Dict{Subshell, Orbital}
end


function Base.string(from::ManyElectron.StartFromPrevious)
    sa = " "
    for  (sh,v) in from.orbitals  sa = sa * "  " * string(sh)   end
    return( sa )
end


function Base.show(io::IO, from::ManyElectron.StartFromPrevious)
    sa = "Start from previously-calculated orbitals for shells:\n" * string(from);       print(io, sa, "\n")
end


"""
`struct  ManyElectron.LSjjSettings`  ... defines a type for the details and parameters for performing jj-LS expansions.

    + makeIt         ::Bool            ... True, if the jj-LS expansion is to be made and false otherwise.
    + printWeight    ::Float64         ... minimum weight of a nonrelativistic CSF to be printed out in the 
                                            final expansion.
    + levelSelection ::LevelSelection  ... Specifies the selected levels, if any.
"""
struct LSjjSettings 
    makeIt          ::Bool
    printWeight     ::Float64  
    levelSelection  ::LevelSelection
end 


"""
`ManyElectron.LSjjSettings(makeIt::Bool)`  ... constructor for the default values of jj-LS transformations.
        A `lSjjSettings::ManyElectron.LSjjSettings` is returned.
"""
function LSjjSettings(makeIt::Bool)
    LSjjSettings(makeIt, 0.1, LevelSelection() )
end


"""
`ManyElectron.LSjjSettings(makeIt::Bool, minWeight::Float64, printWeight::Float64, levelSelection::LevelSelection)`
    ... constructor that ACCEPTS the retired second argument, so that the call sites written against the four-field
        struct keep working.  A `lSjjSettings::ManyElectron.LSjjSettings` is returned.
"""
function LSjjSettings(makeIt::Bool, minWeight::Float64, printWeight::Float64, levelSelection::LevelSelection)
    # minWeight was REMOVED as a field:  NOTHING in src/ read it.  Only printWeight is honoured, in LSjj.displayLevels,
    # where it is the fraction below which an LS component is left out of the printed table;  no relativistic CSF is
    # ever dropped from the expansion itself, which is what minWeight promised.  Every call site passed the 0.05
    # default, so this refusal cannot fire on code that worked before.  The two fields sat side by side and did
    # nearly the same kind of thing, which is exactly the shape that hides a field nothing reads.
    if  minWeight != 0.05
        error("ManyElectron.LSjjSettings no longer carries minWeight, and giving it a value never had an effect:  no " *
              "relativistic CSF was dropped from the jj-LS expansion on its account.  To control what the expansion "  *
              "PRINTS, use printWeight;  there is no setting that truncates the expansion itself.  Pass 0.05 (or use "  *
              "the three-argument form) to keep the previous behaviour.")
    end

    LSjjSettings(makeIt, printWeight, levelSelection)
end


"""
`Base.:(==)(seta::LSjjSettings, setb::LSjjSettings)`
    ... compares the contents of two settings for the jj-LS transformation. A value::Bool is returned.
"""
function  Base.:(==)(seta::LSjjSettings, setb::LSjjSettings)
    return( seta.makeIt == setb.makeIt   &&   seta.printWeight == setb.printWeight   &&   seta.levelSelection == setb.levelSelection )
end


"""
`Base.hash(settings::LSjjSettings, h::UInt)`
    ... hashes the contents of the settings, so that equal settings also have an equal hash. A value::UInt is returned.
"""
function  Base.hash(settings::LSjjSettings, h::UInt)
    return( hash(settings.levelSelection, hash(settings.printWeight, hash(settings.makeIt, hash(:LSjjSettings, h)))) )
end


function Base.show(io::IO, settings::LSjjSettings) 
    println(io, "makeIt:            $(settings.makeIt)  ")
    println(io, "printWeight:       $(settings.printWeight)  ")
    println(io, "levelSelection:    $(settings.levelSelection)  ")
end


"""
`struct  ManyElectron.AsfSettings`  
    ... a struct for defining the settings for the atomic state functions, i.e. the self-consistent-field (SCF) 
        and CI computations

    + eeInteraction        ::AbstractEeInteraction  ... Specify the e-e interaction to be included into the SCF 
                                                        computations. Only CoulombInteraction() is supported and everything
                                                        else is refused, cf. ManyElectron.checkEeInteractionIsHonoured;
                                                        use eeInteractionCI to include the Breit interaction into the levels.
    + scField              ::AbstractScField        ... Specify the self-consistent field, for instance, 
                                                        Basics.ALField(), etc.
    + startScfFrom         ::AbstractStartOrbitals  ... Specify the orbitals to start the SCF computations
    + scfRoute             ::AbstractScfRoute       ... Specify HOW the orbitals of the given scField are found, and with
                                                        what iteration budget; cf. Basics.AbstractScfRoute. The routes form a
                                                        hierarchy by cost, so that a computation which does not converge on a
                                                        fast route can be repeated on a dependable one. A route that does
                                                        not belong to the given scField is refused.
    + accuracyScf          ::Float64                ... convergence criterion for the SCF field.
    + shellSequenceScf     ::Array{Subshell,1}      ... Sequence of subshells to be optimized.
    + frozenSubshells      ::Array{Subshell,1}      ... Sequence of subshells to be kept frozen.
    + gridAccuracy         ::Float64                ... accuracy to which the radial grid must represent every
                                                        subshell in the pure (point-nucleus) Dirac spectrum;
                                                        cf. Bsplines.checkGridRepresentation.
    + gridStopper          ::Bool                   ... True, if a grid that fails gridAccuracy shall raise an
                                                        error, and false if it shall only warn.
    
    + eeInteractionCI      ::AbstractEeInteraction  ... Specify the e-e interaction to be included into the 
                                                        CI computations.
    + qedModel             ::AbstractQedModel       ... model for estimating QED corrections {NoneQed(), 
                                                        QedPetersburg(), QedSydney()}.
    + corePolarization     ::CorePolarization       ... polarization of the closed core by the valence electrons in the CI
                                                        computations and in the potential of the valence orbitals, given by
                                                        the polarizability of the core and a cutoff radius;
                                                        cf. InteractionStrength.corePolarization. It requires the ALField().
    + jjLS                 ::LSjjSettings           ... settings to control a jj-LS transformation of atomic 
                                                        level, if requested. It is made by perform(::Atomic.Computation)
                                                        only, but neither by SelfConsistent.performSCF nor by a cascade.
    + levelSelectionCI     ::LevelSelection         ... Specifies the selected levels, if any.
"""
struct  AsfSettings
    eeInteraction          ::AbstractEeInteraction 
    scField                ::AbstractScField 
    startScfFrom           ::AbstractStartOrbitals
    scfRoute               ::Basics.AbstractScfRoute
    accuracyScf            ::Float64   
    shellSequenceScf       ::Array{Subshell,1}
    frozenSubshells        ::Array{Subshell,1}
    gridAccuracy           ::Float64
    gridStopper            ::Bool

    eeInteractionCI        ::AbstractEeInteraction
    qedModel               ::AbstractQedModel 	
    corePolarization       ::CorePolarization
    jjLS                   ::LSjjSettings 
    levelSelectionCI       ::LevelSelection
    end


"""
`ManyElectron.AsfSettings()`  ... constructor for setting the default values.
        A `asfSettings::ManyElectron.AsfSettings` is returned.
"""
function AsfSettings()
    AsfSettings(CoulombInteraction(), Basics.DFSField(), StartFromHydrogenic(), Basics.AutomaticRoute(), 1.0e-6, Subshell[], Subshell[],  
                1.0e-3, true, CoulombInteraction(), NoneQed(), CorePolarization(), LSjjSettings(false), LevelSelection() )
end


"""
`ManyElectron.AsfSettings(eeInteraction::AbstractEeInteraction, scField::AbstractScField, startScfFrom::AbstractStartOrbitals,
                          scfRoute::Basics.AbstractScfRoute, accuracyScf::Float64, shellSequenceScf::Array{Subshell,1},
                          frozenSubshells::Array{Subshell,1}, gridAccuracy::Float64, gridStopper::Bool,
                          eeInteractionCI::AbstractEeInteraction, qedModel::AbstractQedModel, jjLS::LSjjSettings,
                          levelSelectionCI::LevelSelection)`
    ... constructor for all fields but corePolarization, i.e. without a polarization of the core. A `asfSettings::ManyElectron.AsfSettings`
        is returned.
"""
function AsfSettings(eeInteraction::AbstractEeInteraction, scField::AbstractScField, startScfFrom::AbstractStartOrbitals,
                     scfRoute::Basics.AbstractScfRoute, accuracyScf::Float64, shellSequenceScf::Array{Subshell,1},
                     frozenSubshells::Array{Subshell,1}, gridAccuracy::Float64, gridStopper::Bool,
                     eeInteractionCI::AbstractEeInteraction, qedModel::AbstractQedModel, jjLS::LSjjSettings,
                     levelSelectionCI::LevelSelection)
    AsfSettings(eeInteraction, scField, startScfFrom, scfRoute, accuracyScf, shellSequenceScf, frozenSubshells, gridAccuracy, gridStopper,
                eeInteractionCI, qedModel, CorePolarization(), jjLS, levelSelectionCI)
end


"""
`ManyElectron.AsfSettings(settings::AsfSettings;
    generateScf::Union{Nothing,Bool}=nothing,                       eeInteraction::Union{Nothing,AbstractEeInteraction}=nothing,         
    scField::Union{Nothing,AbstractScField}=nothing,                startScfFrom::Union{Nothing,AbstractStartOrbitals}=nothing,
    scfRoute::Union{Nothing,Basics.AbstractScfRoute}=nothing,       accuracyScf::Union{Nothing,Float64}=nothing,     
    shellSequenceScf::Union{Nothing,Array{Subshell,1}}=nothing,     frozenSubshells::Union{Nothing,Array{Subshell,1}}=nothing, 
    gridAccuracy::Union{Nothing,Float64}=nothing,                   gridStopper::Union{Nothing,Bool}=nothing,
    eeInteractionCI::Union{Nothing,AbstractEeInteraction}=nothing,  qedModel::Union{Nothing,AbstractQedModel}=nothing,              
    corePolarization::Union{Nothing,CorePolarization}=nothing,      jjLS::Union{Nothing,LSjjSettings}=nothing,
    levelSelectionCI::Union{Nothing,LevelSelection}=nothing,        printout::Bool=false,
    maxIterationsScf::Union{Nothing,Int64}=nothing)`

    ... constructor for re-defining a settings::AsfSettings.
        A `asfSettings::ManyElectron.AsfSettings` is returned.
"""
function AsfSettings(settings::AsfSettings; 
    generateScf::Union{Nothing,Bool}=nothing,                       eeInteraction::Union{Nothing,AbstractEeInteraction}=nothing,         
    scField::Union{Nothing,AbstractScField}=nothing,                startScfFrom::Union{Nothing,AbstractStartOrbitals}=nothing,
    scfRoute::Union{Nothing,Basics.AbstractScfRoute}=nothing,       accuracyScf::Union{Nothing,Float64}=nothing,     
    shellSequenceScf::Union{Nothing,Array{Subshell,1}}=nothing,     frozenSubshells::Union{Nothing,Array{Subshell,1}}=nothing, 
    gridAccuracy::Union{Nothing,Float64}=nothing,                   gridStopper::Union{Nothing,Bool}=nothing,
    eeInteractionCI::Union{Nothing,AbstractEeInteraction}=nothing,  qedModel::Union{Nothing,AbstractQedModel}=nothing,              
    corePolarization::Union{Nothing,CorePolarization}=nothing,      jjLS::Union{Nothing,LSjjSettings}=nothing,
    levelSelectionCI::Union{Nothing,LevelSelection}=nothing,        printout::Bool=false,
    maxIterationsScf::Union{Nothing,Int64}=nothing)
    # generateScf was REMOVED as a field: NOTHING in src/ read it.  Its promise -- false for a CI on frozen orbitals in
    # place of a fresh SCF -- is kept by Basics.AbstractOrbitalSource on the Computation rather than by a flag on these
    # settings;  cf. the orbitalSource branch of Basics.perform.  A true is still accepted, because it asserts what happens
    # anyway;  only a false was ever a lie, and it is refused here so that the change announces itself.
    if  generateScf === false
        error("AsfSettings no longer carries generateScf, and setting it false never had an effect: a self-consistent " *
              "field was generated regardless.  To build a multiplet on FROZEN orbitals, say so on the Computation -- "  *
              "orbitalSource = Basics.InitialStateOrbitals(), Basics.FinalStateOrbitals() or "                           *
              "Basics.GivenOrbitals(orbitals);  cf. Basics.AbstractOrbitalSource.  For a single configuration list "     *
              "whose orbitals you already hold, call Hamiltonian.performCIwithFrozenOrbitals(configs, orbitals, "        *
              "nucModel, grid, asfSettings) directly.")
    end

    # maxIterationsScf was REMOVED as a field: four solvers read it, and their natural budgets differ by two orders of
    # magnitude -- a mean field converges in a handful of iterations where the rotation route needs thousands.  The budget
    # now belongs to the route.  Accepted here only so that the change announces itself instead of being ignored.
    if  !isnothing(maxIterationsScf)
        error("AsfSettings no longer carries maxIterationsScf; the iteration budget belongs to the scf route.  Write, " *
              "for instance, scfRoute = Basics.RotationRoute($maxIterationsScf) for an optimized level by orbital " *
              "rotation, Basics.FockRoute($maxIterationsScf) for the Fock route, or Basics.MeanFieldRoute($maxIterationsScf) " *
              "for a DFS or Hartree-Slater field;  cf. Basics.AbstractScfRoute.")
    end

    if  isnothing(eeInteraction)         eeInteractionx        = settings.eeInteraction         else   eeInteractionx        = eeInteraction        end 
    if  isnothing(scField)               scFieldx              = settings.scField               else   scFieldx              = scField              end 
    if  isnothing(startScfFrom)          startScfFromx         = settings.startScfFrom          else   startScfFromx         = startScfFrom         end 
    if  isnothing(scfRoute)              scfRoutex             = settings.scfRoute              else   scfRoutex             = scfRoute             end 
    if  isnothing(accuracyScf)           accuracyScfx          = settings.accuracyScf           else   accuracyScfx          = accuracyScf          end 
    if  isnothing(shellSequenceScf)      shellSequenceScfx     = settings.shellSequenceScf      else   shellSequenceScfx     = shellSequenceScf     end 
    if  isnothing(frozenSubshells)       frozenSubshellsx      = settings.frozenSubshells       else   frozenSubshellsx      = frozenSubshells      end 
    if  isnothing(gridAccuracy)          gridAccuracyx         = settings.gridAccuracy          else   gridAccuracyx         = gridAccuracy         end 
    if  isnothing(gridStopper)           gridStopperx          = settings.gridStopper           else   gridStopperx          = gridStopper          end 
    if  isnothing(eeInteractionCI)       eeInteractionCIx      = settings.eeInteractionCI       else   eeInteractionCIx      = eeInteractionCI      end 
    if  isnothing(qedModel)              qedModelx             = settings.qedModel              else   qedModelx             = qedModel             end 
    if  isnothing(corePolarization)      corePolarizationx     = settings.corePolarization      else   corePolarizationx     = corePolarization     end
    if  isnothing(jjLS)                  jjLSx                 = settings.jjLS                  else   jjLSx                 = jjLS                 end 
    if  isnothing(levelSelectionCI)      levelSelectionCIx     = settings.levelSelectionCI      else   levelSelectionCIx     = levelSelectionCI     end 
    
    AsfSettings(eeInteractionx, scFieldx, startScfFromx, scfRoutex, accuracyScfx, 
                shellSequenceScfx, frozenSubshellsx, gridAccuracyx, gridStopperx, 
                eeInteractionCIx, qedModelx, corePolarizationx, jjLSx, levelSelectionCIx)
end


function Base.show(io::IO, settings::AsfSettings)
        println(io, "eeInteraction:        $(settings.eeInteraction)  ")
        println(io, "scField:              $(settings.scField)  ")
        println(io, "startScfFrom:         $(settings.startScfFrom)  ")
        println(io, "scfRoute:             $(settings.scfRoute)  ")
        println(io, "accuracyScf:          $(settings.accuracyScf)  ")
        println(io, "shellSequenceScf:     $(settings.shellSequenceScf)  ")
        println(io, "frozenSubshells:      $(settings.frozenSubshells)  ")
        println(io, "gridAccuracy:         $(settings.gridAccuracy)  ")
        println(io, "gridStopper:          $(settings.gridStopper)  ")

        println(io, "eeInteractionCI:      $(settings.eeInteractionCI)  ")
        println(io, "qedModel :            $(settings.qedModel)  ")
        println(io, "corePolarization:     $(settings.corePolarization)  ")
        println(io, "jjLS:                 $(settings.jjLS.makeIt)  ")
        println(io, "levelSelectionCI:     $(settings.levelSelectionCI)  ")
end


function Base.string(settings::AsfSettings)
        error("Not yet implemented.")
        sa = "Asf settings: scf route = $(settings.scfRoute), accuracy = (settings.accuracyScf)"
        return( sa )
end


"""
`Base.:(==)(seta::AsfSettings, setb::AsfSettings)`  
    ... compares two instances of AsfSettings and returns true if all fields are equal, and false otherwise. The comparison runs over all
        fields of the struct, so that a field added later cannot be forgotten: five of them had been missing until 31-Dec-2026, and
        Atomic.warnAboutUnusedSettings remained silent if just one of these five was set. A value::Bool is returned.
"""
function  Base.:(==)(seta::AsfSettings, setb::AsfSettings)
    for  name in fieldnames(AsfSettings)
        name == :corePolarization   &&   continue
        if  getfield(seta, name)  !=  getfield(setb, name)        return( false )    end
    end
    cpa = seta.corePolarization;    cpb = setb.corePolarization
    if  (cpa.doApply, cpa.coreAlpha, cpa.coreRadius)  !=  (cpb.doApply, cpb.coreAlpha, cpb.coreRadius)   ||
        cpa.coreShells        !=  cpb.coreShells   ||   cpa.coreRadii  !=  cpb.coreRadii                     return( false )    end

    return( true )
end


"""
`ManyElectron.checkEeInteractionIsHonoured(settings::AsfSettings, caller::String)`
    ... raises an error if settings.eeInteraction is anything else than CoulombInteraction(), since the orbitals are always generated with
        the Coulomb interaction alone. A Breit interaction requested by this field was ignored until 31-Dec-2026, and the levels were
        obtained without it. The caller is named in the error message. Nothing is returned.
"""
function checkEeInteractionIsHonoured(settings::AsfSettings, caller::String)
    settings.eeInteraction isa CoulombInteraction   &&   return( nothing )
    error("\n\n$caller: AsfSettings.eeInteraction = $(settings.eeInteraction) is not supported.\n"                               *
          ">>> The orbitals are always generated with the Coulomb interaction alone, and this value would have no effect.\n"      *
          ">>> To include this interaction into the Hamiltonian matrix and, thus, into the level energies and mixing\n"           *
          "    coefficients, give the same value to  eeInteractionCI  and omit eeInteraction.\n")
end


"""
`struct  ManyElectron.CsfR`  
    ... defines a type for a relativistic configuration state function (CSF) in terms of its orbitals (sequence of orbitals), 
        their occupation as well as the angular momenta, seniority and the coupling of the corresponding antisymmetric subshell states.

    + useStandardSubshells ::Bool                 ... Determines whether the subshell list has to be obtained from some outer structure
                                                        given by the subshells field below. 
    + J                    ::AngularJ64           ... Total angular momentum J.
    + parity               ::Parity               ... Total parity.
    + occupation           ::Array{Int64,1}       ... occupation of the orbitals with regard to the specified orbital list.
    + seniorityNr          ::Array{Int64,1}       ... list of seniority or Nr values of the antisymmetric subshell states
    + subshellJ            ::Array{AngularJ64,1}  ... list of J-values of the antisymmetric subshell states.
    + subshellX            ::Array{AngularJ64,1}  ... intermediate X-values in the coupling of the antisymmetric subshell states.
    + subshells            ::Array{Subshell,1}    ... Explicitly given subshell list if useStandardSubshells == false.
"""
struct  CsfR
    useStandardSubshells   ::Bool 
    J		               ::AngularJ64
    parity  	           ::Parity
    occupation	           ::Array{Int64,1}
    seniorityNr	           ::Array{Int64,1}
    subshellJ	           ::Array{AngularJ64,1}
    subshellX	           ::Array{AngularJ64,1}
    subshells	           ::Array{Subshell,1}
end


"""
`ManyElectron.CsfR(J::AngularJ64, parity::Parity)`  
    ... simple constructor for given J and parity, and where standardOrbitals is set to false.
        A `csfR::ManyElectron.CsfR` is returned.
"""
function CsfR(J::AngularJ64, parity::Parity)
        CsfR(false, J, parity, Int64[], Int64[], AngularJ64[], AngularJ64[], Subshell[] )
end


"""
`ManyElectron.CsfR(sa::String)`  
    ... simple constructor for given closed-shell occupation (such as "[Ne]"), and where standardOrbitals is set to true.
        A `csfR::ManyElectron.CsfR` is returned.
"""
function CsfR(sa::String)
        wa = Basics.extractFromConfiguration(Basics.ClosedSubshells(), sa)

        occupation = Int64[];	  subshellJ = AngularJ64[];	subshellX  = AngularJ64[]
        subshells  = Subshell[];  seniorityNr = Int64[]
    
    for  sb  in  wa
            #x wb = Basics.SubshellQuantumNumbers(string(sb));   kappa = wb[2];   occ = wb[4] + 1
            occ = Basics.subshell_2j(sb) + 1
            occupation   = push!(occupation, occ)
            seniorityNr  = push!(seniorityNr,    0) 
            subshellJ    = push!(subshellJ, AngularJ64(0) ) 
            subshellX    = push!(subshellX, AngularJ64(0) ) 
            subshells    = push!(subshells, sb ) 
        end
        J = AngularJ64(0);    parity = plus

        CsfR(false, J, parity, occupation, seniorityNr, subshellJ, subshellX, subshells)
end


function Base.show(io::IO, csf::CsfR) 
        print(io, string(csf) ) 
end


"""
`Base.string(csf::CsfR)`  
    ... returns a String for the given CSF, whose subshells are named from the session-global `Defaults.GBL_STANDARD_SUBSHELL_LIST`
        where `csf.useStandardSubshells`, and from the CSF's own `subshells` where it is false.
"""
function Base.string(csf::CsfR) 
    # The standard subshell list is re-defined by 39 sites in 20 src/ files as a computation runs, and its correspondence to a CSF
    # is POSITIONAL, so a CSF printed after that list has moved on is named wrongly.  Measured 09-Dec-2026 (priority item 5): two
    # ordinary Atomic.Computation + perform calls over equally long but DIFFERENT subshell sets made the SAME CsfR object print
    # two different labels, the second of them wrong and perfectly plausible, with nothing hand-set in between.
    #
    # THE LENGTH CHECK BELOW SEES ONLY THE LOUD HALF OF THAT, and the sentence is owed rather than optional: an equal-length list
    # of different subshells cannot be detected here at all, a CsfR carrying no subshell list of its own.  What removes the silent
    # case is the two-argument method, which Base.show(io, basis::Basis) uses with basis.subshells.  See
    # TestFrames.testMethod_CsfRLabelling.
    if    csf.useStandardSubshells
        if  length(Defaults.GBL_STANDARD_SUBSHELL_LIST) != length(csf.occupation)
            error("ManyElectron: this CSF is defined over $(length(csf.occupation)) subshells, while the standard subshell list "    *
                  "currently holds $(length(Defaults.GBL_STANDARD_SUBSHELL_LIST)):  $(Defaults.GBL_STANDARD_SUBSHELL_LIST).  That "  *
                  "list has been re-defined since this CSF was built, and the correspondence to a CSF is POSITIONAL, so it can no "  *
                  "longer name these subshells.  Print the CSF with  string(csf, basis.subshells)  of the basis it belongs to.")
        end
        return( string(csf, Defaults.GBL_STANDARD_SUBSHELL_LIST) )
    else
        return( string(csf, csf.subshells) )
    end
end


"""
`Base.string(csf::CsfR, subshells::Array{Subshell,1})`  
    ... returns the same String as the one-argument method, but names the subshells from the EXPLICITLY given subshells rather than
        from the session-global standard list.  The correspondence is positional -- `csf.occupation[i]` belongs to `subshells[i]` --
        and a list whose length disagrees raises instead of indexing.  This is the form to use wherever the proper list is at hand,
        `basis.subshells` of the basis the CSF belongs to being the usual one;  it is the only form that cannot mislabel a CSF.
"""
function Base.string(csf::CsfR, subshells::Array{Subshell,1})
    if  length(subshells) != length(csf.occupation)
        error("ManyElectron: a CSF defined over $(length(csf.occupation)) subshells cannot be named by a subshell list of length "   *
              "$(length(subshells)):  $(subshells).  The correspondence is positional, so the two lengths must agree.")
    end
    
    sa = "\n   CSF: "
    for  i in 1:length(csf.occupation)
        sa = sa * Basics.subshellStateString(string(subshells[i]), csf.occupation[i], csf.seniorityNr[i], 
                                                csf.subshellJ[i], csf.subshellX[i])
        sa = sa * ", "
    end
    sa = sa * ": J=" * string(csf.J) * string(csf.parity)
    
    return( sa )
end


"""
`Base.:(==)(csfa::CsfR, csfb::CsfR)`  
    ... compares (recursively) two relativistic CSFs and return true if all subfields are equal, 
        and false otherwise
        A value::Bool is returned.
"""
function  Base.:(==)(csfa::CsfR, csfb::CsfR)
    # Stop the comparison with an error message if the CSF are not defined w.r.t a common subshell list.
    if   !(csfa.useStandardSubshells)   ||   !(csfb.useStandardSubshells)	# ||   length(csfa.occupation) != length(csfb.occupation)
        error("To determine the equivalence of two CSF requires that both are defined on a common subshell list.")
    end

    if  length(csfa.occupation) != length(csfb.occupation)      return( false )    end
    if  csfa.J  !=  csfb.J  ||  csfa.parity  !=  csfb.parity	return( false )    end
    if  csfa.occupation      !=  csfb.occupation			    return( false )    end
    if  csfa.seniorityNr       !=  csfb.seniorityNr			        return( false )    end
    if  csfa.subshellJ       !=  csfb.subshellJ			        return( false )    end
    if  csfa.subshellX       !=  csfb.subshellX			        return( false )    end
    
        return( true )
end




"""
`ManyElectron.CsfRGrasp92(subshells::Array{Subshell,1}, coreSubshells::Array{Subshell,1}, sa::String, sb::String, sc::String)`  
    ... to construct a CsfR from 3 Grasp-Strings and the given list of subshells and core subshells.
        A `csf::ManyElectron.CsfR` is returned.
"""
function CsfRGrasp92(subshells::Array{Subshell,1}, coreSubshells::Array{Subshell,1}, sa::String, sb::String, sc::String)
    occupation = Int64[];	 seniorityNr = Int64[];	 subshellJ = AngularJ64[];    subshellX = AngularJ64[];    subshellsx = Subshell[]

    # Define the occupation and quantum numbers of the closed shells
    for i in 1:length(coreSubshells)
        push!(occupation, Basics.subshell_2j( coreSubshells[i] ) +1);    
        push!(seniorityNr, 0);     push!(subshellJ, AngularJ64(0));	 push!(subshellX, AngularJ64(0)) 
    end

    scc = sc * "	  ";   scx = " "
    i  = -1;   ishell = length(coreSubshells)
    while true
        i = i + 1;    
        sax = sa[9i+1:9i+9];   
        #println("sax : ", sax)  
        if length(sb) < 9i+9
            sbx = ""
        else
            sbx = sb[9i+1:9i+9]
        end 
        #println("sbx : ", sbx)  
        scx = strip( scc[9i+6:9i+14] )
        #println("scx : ", scx)  

        sh = strip( sax[1:5] );    sh = Basics.subshellGrasp(sh);    occ = parse( Int64, sax[7:8] )
        #search(sbx, ',') > 0    &&    error("stop a: missing seniorityNr; sb = $sb")   # Include seniorityNr more properly if it occurs
        #subJx = parse( sbx )
        subJx = parseA( sbx )
        #println(subJx)
        if      typeof(subJx) == Nothing     subJ = AngularJ64(0)
        elseif  typeof(subJx) == Int64    subJ = AngularJ64(subJx)
        elseif  typeof(subJx) == Expr     subJ = AngularJ64( subJx.args[2]// subJx.args[3] )
        else    error("ManyElectron.CsfRGrasp92(): while reading a GRASP92 CSL file, the sub-shell J of shell $ishell parsed "  *
                    "as $(typeof(subJx)), which is neither an integer nor a rational. The line may be malformed.")
        end

        if   length(scx) > 0  &&  scx[end:end] in ["+", "-"]    scx = scx[1:end-1]   end
        subXx = parseA( scx )
        if      ishell == 0  &&  typeof(subXx)     == Nothing                                       subX = subJ
        elseif  ishell >= 1  &&  subshellX[ishell] == AngularJ64(0)  && typeof(subXx) == Nothing    subX = subJ
        elseif  ishell >= 1  &&  typeof(subXx)     == Nothing                                       subX = subshellX[ishell]
        elseif  typeof(subXx) == Nothing                     subX = subshellX[ishell-1]
        elseif  typeof(subXx) == Int64                    subX = AngularJ64(subXx)
        elseif  typeof(subXx) == Expr                     subX = AngularJ64( subXx.args[2]// subXx.args[3] )
        else    error("ManyElectron.CsfRGrasp92(): while reading a GRASP92 CSL file, the intermediate coupling X of shell "  *
                                                       "$ishell parsed as $(typeof(subXx)), which is neither an integer nor a rational.")
        end

        # Fill the arrays due to the pre-defined sequence of subshells
        while  true
        ishell = ishell + 1
        if  subshells[ishell] == sh
            wa = ManyElectron.provideSubshellStates(sh, occ);    nu = -1
            for  a in wa
            if   AngularJ64( a.Jsub2//2 ) == subJ	 nu = a.nu;    break   end
            end
            nu < 0    &&    error("ManyElectron.CsfRGrasp92(): no seniority could be assigned to sub-shell J = $subJ of shell $ishell; "  *
                              "the shell/J combination is not in the seniority table.")
            push!(occupation, occ);    push!(seniorityNr, nu);	 push!(subshellJ, subJ);    push!(subshellX, subX) 
            break
        else
            push!(occupation, 0);      
            push!(seniorityNr, 0);	 
            push!(subshellJ, AngularJ64(0));    
            push!(subshellX, subshellX[ishell-1]) 
            #println(subshellX, ishell)
            #push!(subshellX, AngularJ64(0)) 
        end
        end

        ishell > length(subshells)    &&	error("ManyElectron.CsfRGrasp92(): the CSL file names more shells "  *
                                                "than the subshell list has ($ishell > "  *
                                                "$(length(subshells))); file and subshell list disagree.")

        # Terminate if all subshells are read
        if  9i + 10 >  length(sa)	 break    end
    end

    while  ishell < length(subshells)
        ishell = ishell + 1
        push!(occupation, 0);    
        push!(seniorityNr, 0);	 
        push!(subshellJ, AngularJ64(0));    
        push!(subshellX, subshellX[ishell-1]) 
    end

    # Fill the remaining subshells

    J = subshellX[end];    scx = strip(sc)
    if	  scx[end:end] == "+"  parity = Parity("+")
    elseif  scx[end:end] == "-"  parity = Parity("-")
    else	  error("ManyElectron.CsfRGrasp92(): the coupling line of this CSF ends with '$(scx[end:end])' where a parity "  *
                        "'+' or '-' was expected; the GRASP92 file may be malformed.")
    end

    wa = CsfR(true, J, parity, occupation, seniorityNr, subshellJ, subshellX, subshellsx)
end


"""
`ManyElectron.parseA(x::AbstractString)`
    ... helper function for `ManyElectron.CsfRGrasp92`
        Either `nothing` for an empty string, a `value::Int64` for one or two characters, or an `Expr` holding a rational for three, is
        returned.
"""
function parseA(x::AbstractString)
    y = strip(x)
    if length(y) == 0 
        return nothing
    elseif length(y) <= 2
        return parse(Int64, y)
    elseif length(y) == 3
        a = parse(Int64, y[1]); b = parse(Int64, y[3])
        return :( $a//$b )
    end
end


"""
`ManyElectron.CsfRTransformToStandardSubshells(csf::CsfR, subshells::Array{Subshell,1})`  
    ... constructor to re-define a CSF with regard to the given list of subshells. It incorporates 'empty' subshell state 
        and their coupling (if necessary) but does not support a re-arrangement of the subshell order. This constructor 
        is used to 'combine' individual CsfR into a common list (such as in a Basis) and, thus, use StandardSubshells = true 
        is set. This method terminates with an error message if the given subshell list requires a re-coupling of the CSF.
        A `csf::ManyElectron.CsfR` is returned.
"""
function CsfRTransformToStandardSubshells(csf::CsfR, subshells::Array{Subshell,1})
    J = csf.J;    parity = csf.parity; 
    occupation = Int64[];	 seniorityNr = Int64[];	  subshellJ = AngularJ64[];	subshellX = AngularJ64[]
    
    ish = 0
    for  subsh in subshells
        push!(subshells, subsh)
        found = false
        for  i in 1:length(csf.subshells)
        if     subsh == csf.subshells[i]  &&   i >   ish    i = ish;  found = true;   break    
        elseif subsh == csf.subshells[i]  &&   i <=  ish    error("CSF requires recoupling; this is not supported.")
        end
        end
        if  found
        push!(occupation, csf.occupation[ish]);    push!(seniorityNr, csf.seniorityNr[ish])   
        push!(subshellJ,  csf.subshellJ[ish]);     push!(subshellX, csf.subshellX[ish])   
        else
        push!(occupation, 0);	 push!(seniorityNr, 0);	 push!(subshellJ,  0)
        if    ish == 0    push!(subshellX, AngularJ64(0) )   
        else		  push!(subshellX, subshellX[end])  
        end 
        end
    end

    CsfR(true, J, parity, occupation, seniorityNr, subshellJ, subshellX, Subshell[] )
end


"""
`struct  ManyElectron.Basis`  
    ... defines a type for a relativistic atomic basis, including the (full) specification of the configuration space 
        and radial orbitals.

    + isDefined      ::Bool                      ... Determines whether this atomic basis 'points' to some a well-defined basis
                                                        or to an empty instance, otherwise.
    + NoElectrons    ::Int64                     ... No. of electrons.
    + subshells      ::Array{Subshell,1}         ... Explicitly given subshell list for this basis.
    + csfs           ::Array{CsfR,1}             ... List of CSF.	    
    + coreSubshells  ::Array{Subshell,1}         ... List of (one-electron) core orbitals.
    + orbitals       ::AbstractDict{Subshell, Orbital}   ... Dictionary of (one-electron) orbitals -- widened
                                                   from the concrete Dict 08-Nov-2026 so that a caller with a
                                                   genuinely large orbital set (PhotoIonizationPseudostates'
                                                   pooled pseudostate ladders, priority item 14) can supply an
                                                   AbstractDict that materializes an Orbital on getindex rather
                                                   than holding every one resident at once; every existing
                                                   caller still passes a plain Dict, which remains a valid
                                                   AbstractDict, so nothing about an ordinary Basis changes.
"""
struct  Basis
    isDefined	       ::Bool
        NoElectrons	 ::Int64
    subshells	       ::Array{Subshell,1}
    csfs             ::Array{CsfR,1}
        coreSubshells	 ::Array{Subshell,1}
        orbitals	       ::AbstractDict{Subshell, Orbital}
end


"""
`ManyElectron.Basis()`  ... constructor for an 'empty' instance::Basis with isDefined == false.
        A `basis::ManyElectron.Basis` is returned.
"""
function Basis()
        Basis(false, 0, Subshell[], CsfR[], Subshell[], Dict{Subshell, Orbital}() )
end


"""
`ManyElectron.Basis(basis::Basis, subshells::Array{Subshell,1})`  
    ... constructor to re-expand a given basis with regard to an extended subshell list; this expansion does not change
        the CSF basis but makes sure that the occupation and other quantum numbers are properly expanded. 
        An error message is issued if the sequence of the subshells does not allow such a simple re-expansion.
        A newBasis::Basis is returned.
"""
function Basis(basis::Basis, subshells::Array{Subshell,1})
    if basis.subshells == subshells   return( basis )   end
    # Check that the subshells allow such an re-expansion
    oldSubshells = basis.subshells
    newSubshells = Subshell[]
    for  subsh in subshells
        if subsh in oldSubshells   push!(newSubshells, subsh)   end
    end
    if  oldSubshells != newSubshells         error("Improper subshell order: $oldSubshells != $newSubshells")        end
    if  !basis.csfs[1].useStandardSubshells  error("Re-expansion of basis only if useStandardSubshells == true.")    end
    
    # Define the newCoreSubshells
    nx = length(basis.coreSubshells);   newCoreSubshells = Subshell[];   ny = 0
    for  ny = nx:-1:1
        if basis.coreSubshells[1:ny] == subshells[1:ny]     newCoreSubshells = copy(subshells[1:ny]);   break   end
    end
    # Define the new CSF basis
    newCsfs = CsfR[]
    for  csf in basis.csfs
        noccupation = Int64[];   nseniorityNr = Int64[];   nsubshellJ = AngularJ64[];   nsubshellX = AngularJ64[]
        for  subsh  in  subshells
            if  subsh in oldSubshells  
                # Determine the index in oldSubshells
                ii = 0;     for i = 1:length(oldSubshells)   if  subsh == oldSubshells[i]   ii = i; break   end     end
                push!(noccupation,  csf.occupation[ii])
                push!(nseniorityNr, csf.seniorityNr[ii])
                push!(nsubshellJ,   csf.subshellJ[ii]) 
                push!(nsubshellX,   csf.subshellX[ii])
            elseif   length(nsubshellX) == 0
                # Extend quantum numbers properly
                push!(noccupation,  0)
                push!(nseniorityNr, 0)
                push!(nsubshellJ,   AngularJ64(0)) 
                push!(nsubshellX,   AngularJ64(0))
            else
                # Extend quantum numbers properly
                push!(noccupation,  0)
                push!(nseniorityNr, 0)
                push!(nsubshellJ,   AngularJ64(0)) 
                push!(nsubshellX,   nsubshellX[end])
            end
        end
        newcsf = CsfR(csf.useStandardSubshells, csf.J, csf.parity, noccupation, nseniorityNr, nsubshellJ, nsubshellX, csf.subshells)
        push!(newCsfs, newcsf)
    end
    
    Basis(basis.isDefined, basis.NoElectrons, subshells, newCsfs, newCoreSubshells, basis.orbitals)
end


"""
`ManyElectron.Basis(sa::String, cslFilename::String, rwfFilename::String)`  
    ... to construct an instance::Basis from the Grasp92/Grasp2013 .csl and .rwf files.
        A `basis::ManyElectron.Basis` is returned.
"""
function Basis(sa::String, cslFilename::String, rwfFilename::String)
    if  sa == "from Grasp2013"
        isDefined = true 

        println("ManyElectron.Basis-aa: warning ... The standard grid is set; make an interactive request if not appropriate.") 
        grid     = Radial.Grid(true)
        basis    = Basics.read(ReadCslFileGrasp92(), cslFilename)
        orbitals = Basics.readOrbitalFileGrasp92(rwfFilename, grid)
    else  error("ManyElectron.Basis(): this constructor reads a GRASP92 pair of files and needs BOTH a .csl and a .rwf "  *
              "name; one of them is missing or of an unexpected kind.")
    end

        Basis( isDefined, basis.NoElectrons, basis.subshells, basis.csfs, basis.coreSubshells, orbitals) 
end


"""
`Base.show(io::IO, basis::Basis)`  ... prepares a proper printout of the variable basis::Basis.
        nothing is returned.
"""
function Base.show(io::IO, basis::Basis) 
    print(io, string(basis), "\n")
        if  basis.isDefined
        println(io, "isDefined:          $(basis.isDefined)  ")
        println(io, "NoElectrons:        $(basis.NoElectrons)  ")
        println(io, "subshells:          $(basis.subshells)  ")
        println(io, "csfs:               " * join(string(csf, basis.subshells)  for csf in basis.csfs) * "  ")
        println(io, "coreSubshells:      $(basis.coreSubshells)  ")
        println(io, "orbitals:           $(basis.orbitals)  ")
        end 
end


function Base.string(basis::Basis) 
    if  basis.isDefined
        sa = "Atomic basis:  $(length(basis.csfs)) CSF defined for $(basis.NoElectrons) elecrons."
    else
        sa = "Atomic basis:  Undefined."
    end
    return(sa)
end


"""
`struct  ManyElectron.Level`  
    ... defines a type for an atomic level in terms of its quantum number, energy and with regard to a relativistic basis.

    + J            ::AngularJ64       ... Total angular momentum J.
    + M            ::AngularM64       ... Total projection M, only defined if a particular sublevel is referred to.
    + parity       ::Parity           ... Parity of the level.
    + index        ::Int64            ... Index of this level in its original multiplet, or 0.
    + energy       ::Float64          ... energy
    + relativeOcc  ::Float64          ... Relative occupation of this level, if involved in the evolution of a cascade.
    + hasStateRep  ::Bool             ... Determines whether this level 'point' to a physical representation of an state
                                            (i.e. an basis and corresponding mixing coefficient vector), or just to empty instances,
                                            otherwise.
    + basis        ::Basis            ... relativistic atomic basis
    + mc           ::Vector{Float64}  ... Vector of mixing coefficients w.r.t basis.
"""
struct  Level
    J		       ::AngularJ64
    M		       ::AngularM64
    parity  	   ::Parity
    index  	       ::Int64
    energy  	   ::Float64
    relativeOcc    ::Float64
    hasStateRep    ::Bool
    basis	       ::Basis
    mc		       ::Vector{Float64}
end 


"""
`ManyElectron.Level()`  ... constructor an empty level without useful data.
        A `level::ManyElectron.Level` is returned.
"""
function Level()
    Level( AngularJ64(0),  AngularM64(0), Parity("+"), 0, 0., 0., false, Basis(), Vector{Float64}[] )
end


"""
`ManyElectron.Level(J::AngularJ64, parity::Parity, energy::Float64, relativeOcc::Float64)`  
    ... constructor an atomic level without a state representation: hasStateRep == false.
        A `level::ManyElectron.Level` is returned.
"""
function Level(J::AngularJ64, parity::Parity, energy::Float64, relativeOcc::Float64)
    Level(J, J, parity, 0, energy, relativeOcc, false, Basis(), Vector{Float64}[] )
end


"""
`ManyElectron.Level(level::Level, subshells::Array{Subshell,1})`  
    ... constructor to re-expand a given level with regard to an extended subshell list; this expansion does not change
        the CSF basis nor the mixing coeffients but makes sure that the occupation and other quantum numbers are properly
        expanded. An error message is issued if the sequence of the subshells does not allow such a simple re-expansion.
        A newLevel::Level is returned.
"""
function Level(level::Level, subshells::Array{Subshell,1})
    basis = Basis(level.basis, subshells)
    Level(level.J, level.M, level.parity, level.index, level.energy, level.relativeOcc, level.hasStateRep, basis, level.mc)
end


function Base.show(io::IO, level::Level) 
    println(io, "Level: J = $(level.J), M = $(level.M), parity = $(level.parity), index = $(level.index) ")
    println(io, "energy:         $(level.energy)  ")
    println(io, "relativeOcc:    $(level.relativeOcc)  ")
    println(io, "hasStateRep:    $(level.hasStateRep)  ")
    println(io, "basis:           (level.basis)  ")
    println(io, "mc:             $(level.mc)  ")
end


"""
`struct  ManyElectron.Multiplet`  
    ... defines a type for an ordered list of atomic levels; has only the default constructor.

    + name  	 ::String	        ... A name associated to the multiplet.
    + levels	 ::Array{Level,1}   ... A list of levels (pointers).
"""
struct  Multiplet
    name         ::String
    levels  	 ::Array{Level,1}
end 


"""
    `ManyElectron.Multiplet()`  ... constructor for providing an 'empty' instance of this struct.
        A `multiplet::ManyElectron.Multiplet` is returned.
"""
function Multiplet()
    Multiplet("", Level[] )
end


"""
`ManyElectron.Multiplet(sa::String, cslFilename::String, rwfFilename::String, mixFilename::String)`  
    ... to construct an instance::Multiplet from the Grasp92/Ratip2012 .csl, .rwf and .mix files.  Some consistency 
        checks are made and the method terminates with an error message if the files don't fit together. 
    
        A `multiplet::ManyElectron.Multiplet` is returned.
"""
function Multiplet(sa::String, cslFilename::String, rwfFilename::String, mixFilename::String)
    if  sa == "from Ratip2012"
        name      = "from "*cslFilename[1:end-4] 
        basis     = ManyElectron.Basis("from Grasp2013", cslFilename, rwfFilename)
        multiplet = Basics.readMixFileRelci(mixFilename, basis)
    else  error("Unrecognized keystrings:  $sa")
    end

    return( multiplet ) 
end


"""
`ManyElectron.Multiplet(multiplet::Multiplet, subshells::Array{Subshell,1})`  
    ... constructor to re-expand a given Multiplet with regard to an extended subshell list; this expansion does not change
        the CSF basis nor the mixing coeffients but makes sure that the occupation and other quantum numbers are properly
        expanded. An error message is issued if the sequence of the subshells does not allow such a simple re-expansion.
        A newMultiplet::Multiplet is returned.
"""
function Multiplet(multiplet::Multiplet, subshells::Array{Subshell,1})
    basis = Basis(multiplet.levels[1].basis, subshells)
    newLevels = Level[]
    for  level  in  multiplet.levels
        push!( newLevels, Level(level.J, level.M, level.parity, level.index, level.energy, 
                                level.relativeOcc, level.hasStateRep, basis, level.mc) )
    end

    Multiplet(multiplet.name, newLevels) 
end


function Base.show(io::IO, multiplet::Multiplet) 
    println(io, "name:        $(multiplet.name)  ")
    println(io, "levels:      $(multiplet.levels)  ")
end


# Functions/methods that are later added to the module ManyElectron
function matrixElement_HminusE                                  end
function matrixElement_Mab                                      end
function matrixElement_Vee                                      end
function provideSubshellStates                                  end

end # module


