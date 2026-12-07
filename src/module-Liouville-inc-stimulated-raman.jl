
using  ..Basics,  ..Defaults, ..Pulse


"""
`struct  Liouville.RamanLevel`  
    ... defines a struct to comprise the level information for a Liouville time evolution in the stimulated-Raman scheme.

    + leadingConfig    ::Configuration       ... leading configuration of the level.
    + leadingNotation  ::String              ... leading notation, need to be added manually.
    + level            ::Level               ... atomic level as calculated self-consistently.
"""
struct RamanLevel 
    leadingConfig      ::Configuration 
    leadingNotation    ::String  
    level              ::Level  
end 


#######################################################################################################################
#######################################################################################################################
#######################################################################################################################


"""
`Liouville.RamanLevel()`  ... constructor for the default values of Liouville.RamanLevel set
        A `ramanLevel::Liouville.RamanLevel` is returned.
"""
function RamanLevel()
    RamanLevel( Configuration(), "xx", Level() )
end


function Base.show(io::IO, data::Liouville.RamanLevel) 
    println(io, "leadingConfig:          $(lioulevel.leadingConfig)  ")
    println(io, "leadingNotation:        $(lioulevel.leadingNotation)  ")
    println(io, "level:                  $(lioulevel.level)  ")
end


"""
`Liouville.pulseEnvelope(pulse::Pulse.GaussianSimplified, t::Float64)`
    ... gives the peak ELECTRIC field envelope E0(t) of one computational pulse at the given time t, at the (central)
        position of the atom or atomic cloud. An `envelope::Float64` is returned, in atomic units, and it is the SLOWLY
        VARYING amplitude: the carrier cos(omega t) is not in it, because the rotating frame removes it (see
        `Liouville.buildRotatingFrame`). The pulse is truncated beyond 5 fwhm, where the Gaussian has fallen to 8e-31.

        IT IS THE ELECTRIC FIELD AND NOT THE VECTOR POTENTIAL, which is the first of three things corrected here on
        08-Dec-2026. `Pulse.GaussianSimplified.A0` is a vector-potential amplitude, so the field a -d*E coupling needs is
        E0 = omega * A0, and that factor was applied nowhere between the pulse and the Hamiltonian.

        THE ENVELOPE PEAKS AT E0 AND CARRIES THE FWHM IT WAS GIVEN, which are the other two. The expression here used to
        divide by sigma*sqrt(2pi) -- the normalisation of a probability density, which is not what a pulse envelope is --
        so the peak field came out A0/(sigma*sqrt(2pi)), a factor of 440 low at the fwhm of 351 a.u. that
        `examples/example-La.jl` uses. And its exponent was t^2/(2 sigma)^2 with sigma = fwhm/2, which is a Gaussian of
        FWHM 4 sigma sqrt(ln 2) = 1.665 fwhm rather than fwhm. Both are now exp(-4 ln2 (t/fwhm)^2), which is 1 at the peak
        and 1/2 at t = fwhm/2 by construction.
"""
function pulseEnvelope(pulse::Pulse.GaussianSimplified, t::Float64)
    abs(t - pulse.timeDelay) < 5 * pulse.fwhm  ||  return( 0. )

    return( pulse.omega * pulse.A0 * exp( -4 * log(2.) * ((t - pulse.timeDelay) / pulse.fwhm)^2 ) )
end


"""
`Liouville.determineLightField(pulses::Vector{Pulse.AbstractPulse}, t::Float64)`  
    ... determines the total ELECTRIC field envelope E0(t) at the given time t at the (central) position of the atom or
        atomic cloud, as the sum of `Liouville.pulseEnvelope` over the given pulses. All pulses must be of computational
        type. A `fieldAmplitude::Float64` is returned, in atomic units.

        SUMMING THE ENVELOPES IS RIGHT ONLY FOR PULSES OF THE SAME COLOUR, and that is why the rotating-frame
        Hamiltonian does not use this method. Two pulses at different frequencies drive DIFFERENT pairs of states, each
        in its own rotating frame, so their envelopes may not be added into one number: `Liouville.pairEnvelopes` keeps
        them apart, one envelope per coupled pair. What remains here is the lab-frame quantity -- the field an atom
        actually sees -- which is what a field-regime table or a quasi-static run wants.
"""
function determineLightField(pulses::Vector{Pulse.AbstractPulse}, t::Float64)
    fieldA = 0.
    for  pulse  in  pulses
        if    typeof(pulse) == Pulse.GaussianSimplified     fieldA = fieldA + Liouville.pulseEnvelope(pulse, t)
        else  error("Liouville.determineLightField(): the pulse $pulse is not of a computational type this method "  *
                    "knows. Pulse.GaussianSimplified is the only shape implemented; Pulse.convertPulse turns an "     *
                    "experimental Pulse.FelPulse into one.")
        end
    end

    return( fieldA )
end


"""
`Liouville.displayDensityMatrix(stream, liouvilleLevels::Array{Liouville.RamanLevel,1}, densityM::Matrix{ComplexF64})`  
    ... Display the current density matrix together with the ; nothing is returned.
"""
function displayDensityMatrix(stream, liouvilleLevels::Array{Liouville.RamanLevel,1}, densityM::Matrix{ComplexF64})

    println(stream, " ")
    println(stream, "  Selected Liouville Raman levels and current density matrix:")
    println(stream, " ")
    for  (idx, liouLevel)  in  enumerate(liouvilleLevels)
        sa = "       " * string(idx) * ")  ";   sa = sa[end-10:end]
        sa = sa * string(liouLevel.leadingConfig)    * "   "
        sa = sa * string(liouLevel.leadingNotation)  * "                          "
        sa = sa[1:70]
        row = densityM[idx, :]
        for z in row   sa = sa * @sprintf("%8.3f %+8.3fim  ", real(z), imag(z))    end
        println(sa)
    end 
    println(stream, " ")
    
    return( nothing )
end

    
"""
`Liouville.displayGenericHamiltonian(stream, liouvilleLevels::Array{Liouville.RamanLevel,1}, atomicHM::Matrix{ComplexF64},
                                     couplingHM::Array{Function, 2})`  
    ... Display the current density matrix together with the ; nothing is returned.
"""
function displayGenericHamiltonian(stream, liouvilleLevels::Array{Liouville.RamanLevel,1}, atomicHM::Matrix{ComplexF64},
                                   couplingHM::Array{Function, 2})

    # Add the two hamiltonian matrix first
    noLevels         = length(liouvilleLevels)
    totalHamiltonian = [ t -> couplingHM[i,j](t) + atomicHM[i,j]  for i in 1:noLevels, j in 1:noLevels ]
        
    t = 0.1
    totalH = [f(t) for f in totalHamiltonian]
        
    
    println(stream, " ")
    println(stream, "  Selected Liouville Raman levels and generic Hamiltonian matrix, evaluated for t=0.1:")
    println(stream, " ")
    for  (idx, liouLevel)  in  enumerate(liouvilleLevels)
        sa = "       " * string(idx) * ")  ";   sa = sa[end-10:end]
        sa = sa * string(liouLevel.leadingConfig)    * "   "
        sa = sa * string(liouLevel.leadingNotation)  * "                          "
        sa = sa[1:70]
        row = totalH[idx, :]
        for z in row   sa = sa * @sprintf("%8.3f %+8.3fim  ", real(z), imag(z))    end
        println(sa)
    end 
    println(stream, " ")
    
    return( nothing )
end


"""
`Liouville.displayLevels(stream, liouvilleLevels::Array{Liouville.RamanLevel,1})`  
    ... Displays the list of Liouville Raman levels in a near format; nothing is returned.
"""
function displayLevels(stream, liouvilleLevels::Array{Liouville.RamanLevel,1})

    println(stream, " ")
    println(stream, "  Selected Liouville Raman levels:")
    println(stream, " ")
    for  (idx, liouLevel)  in  enumerate(liouvilleLevels)
        sa = "       " * string(idx) * ")  ";   sa = sa[end-10:end]
        sa = sa * string(liouLevel.leadingConfig)    * "   "
        sa = sa * string(liouLevel.leadingNotation)  * "   "
        println(sa)
    end 
    println(stream, " ")
    
    return( nothing )
end


"""
`Liouville.initializeLevels(scheme::Liouville.StimulatedRamanScheme, multiplet::Multiplet)`  
    ... initialize the levels::Vector{Liouville.RamanLevel} on which the Liouville time evolution is based on.
        A list levels::Vector{Liouville.RamanLevel}
"""
function initializeLevels(scheme::Liouville.StimulatedRamanScheme, multiplet::Multiplet)
    liouvilleLevels = Liouville.RamanLevel[];   noLevels = length(scheme.levelSelection.indices);   foundIndices = falses(noLevels)
    
    # Proper level notations must be provided via the scheme
    if  length(scheme.levelNotations) - 1 != noLevels  
        error("Expect $noLevels strings for level notations, got $(scheme.levelNotations) ")
    end 
        
    for  (idx, index)  in  enumerate(scheme.levelSelection.indices)
        for  level in multiplet.levels
            if  index == level.index   foundIndices[idx] = true  
                leadingConf = Basics.extractConfiguration(Basics.LeadingConfiguration(), level)
                liouvLevel  = Liouville.RamanLevel(leadingConf, scheme.levelNotations[idx], level);  
                push!(liouvilleLevels, liouvLevel)
            end
        end 
    end
    if  all(foundIndices) == false  error("Not all level indices are found in multiplet; foundIndices = $foundIndices ")    end
    
    # Add a autoionizing/decay level to model the loss from the system
    push!(liouvilleLevels, Liouville.RamanLevel(Configuration("[He]"), scheme.levelNotations[end], Level() ) )
    
    Liouville.displayLevels(stdout, liouvilleLevels)
    
    return( liouvilleLevels )
end


"""
`Liouville.initializeDensityMatrix(liouvilleLevels::Array{Liouville.RamanLevel,1})`  
    ... initialize the density matrix that applies before the light-field start to act upon the atom.
        A dm::Matrix{Float64} is returned
"""
function initializeDensityMatrix(liouvilleLevels::Array{Liouville.RamanLevel,1})
    noLevels = length(liouvilleLevels);     energies = Float64[]
    densityM = zeros(ComplexF64, noLevels,noLevels)
    
    # Determine level with lowest energy and set population to 1.
    for  lioulevel  in  liouvilleLevels   push!(energies, lioulevel.level.energy)   end
    lowestEn = minimum(energies);         idx = findfirst(==(lowestEn), energies)
    densityM[idx, idx] = 1.0
    
    return ( densityM )
end


"""
`Liouville.initializeAtomicHamiltonianMatrix(scheme::Liouville.StimulatedRamanScheme, liouvilleLevels::Array{Liouville.RamanLevel,1})`  
    ... initialize the Hamiltonian matrix ... in such a form that it can later be readily "updated"
        for some given light field. A hamiltonian::... is returned. A hamiltonian::Matrix{ComplexF64} is returned
"""
function initializeAtomicHamiltonianMatrix(scheme::Liouville.StimulatedRamanScheme, liouvilleLevels::Array{Liouville.RamanLevel,1})
    noLevels    = length(liouvilleLevels);     energies = Float64[]
    hamiltonian = zeros(ComplexF64, noLevels,noLevels)
    
    # Determine level with lowest energy and set diagonal matrix elements to the excitation energie
    for  lioulevel  in  liouvilleLevels   push!(energies, lioulevel.level.energy)   end
    lowestEn = minimum(energies);         
    for n = 1:noLevels   hamiltonian[n,n] = energies[n] - lowestEn   end
    
    return ( hamiltonian )
end


"""
`Liouville.initializeCouplingHamiltonianMatrix(scheme::Liouville.StimulatedRamanScheme, liouvilleLevels::Array{Liouville.RamanLevel,1})`  
    ... initialize the Hamiltonian matrix ... in such a form that it can later be readily "updated"
        for some given light field. A hamiltonian::... is returned. A hamiltonian::Matrix{Function} is returned
"""
function initializeCouplingHamiltonianMatrix(scheme::Liouville.StimulatedRamanScheme, liouvilleLevels::Array{Liouville.RamanLevel,1})
    println("==> initializeCouplingHamiltonianMatrix() ... not yet implemented properly.")
    noLevels    = length(liouvilleLevels)
    hamiltonian = Matrix{Function}(undef, noLevels, noLevels)
    for  i in 1:noLevels,  j in 1:noLevels   hamiltonian[i,j] = t -> 0.0   end        # Assign a function f(t) = 0. to all matrix elements 
    
    @warn("Interaction matrix elements must be set manually at present.")
    
    # Assign manually the individual matrix elements
    hamiltonian[1,2]  =  hamiltonian[2,1]  =  t -> sin(t)
       
    return ( hamiltonian )
end


"""
`Liouville.evaluateHamiltonianMatrix(scheme::Liouville.StimulatedRamanScheme, t::Float64, pulses::Vector{Pulse.AbstractPulse})`  
    ... to evaluate the Hamiltonian matrix for the light field at the given time t.
        NOT YET IMPLEMENTED, and NOT CALLABLE AS IT STANDS:  the body refers to an atomic and a coupling Hamiltonian matrix
        that the signature does not carry and nothing defines, so a call raises an UndefVarError.  Both matrices have to be
        passed in, or built here from scheme and pulses, before this method can do its work.
"""
function evaluateHamiltonianMatrix(scheme::Liouville.StimulatedRamanScheme, t::Float64, pulses::Vector{Pulse.AbstractPulse})
    println("==> Liouville.evaluateHamiltonianMatrix() ... not yet implemented properly.")

    # Add the two hamiltonian matrix first
    noLevels         = size(atomicHM,1)
    totalHamiltonian = [ t -> couplingHM[i,j](t) + atomicHM[i,j]  for i in 1:noLevels, j in 1:noLevels ]
        
    t = 0.1
    totalH = [f(t) for f in totalHamiltonian]

    
    return ( totalH )
end


"""
`Liouville.evolveDensityMatrix(scheme::Liouville.StimulatedRamanScheme, approach::Liouville.AbstractEvolutionApproach,
                               densityM::Array{Float64,2}, hamiltonianM::Array{Float64,2}, lightField::Float64)`  
    ... to evolve the density matrix over one time interval, for the given density matrix and a generic Hamiltonian matrix.
        NOT YET IMPLEMENTED:  the method prints a notice and returns a dm::Array{Float64,2} of zeros.
"""
function evolveDensityMatrix(scheme::Liouville.StimulatedRamanScheme, approach::Liouville.AbstractEvolutionApproach, 
                             densityM::Array{Float64,2}, hamiltonianM::Array{Float64,2}, lightField::Float64)
    println("Liouville.evolveDensityMatrix() ... not yet implemented properly.")
    dm = zeros(5,5)
    
    return ( dm )
end


"""
`Liouville.analyzeDensityMatrix(scheme::Liouville.StimulatedRamanScheme, comp::Liouville.Computation)`  
    ... to display the density matrix 
"""
function analyzeDensityMatrix(scheme::Liouville.StimulatedRamanScheme, comp::Liouville.Computation)
    println("Liouville.analyzeDensityMatrix() ... not yet implemented properly.")
    dm = zeros(5,5)
    
    return ( dm )
end



"""
`Liouville.perform(scheme::Liouville.StimulatedRamanScheme, computation::Liouville.Computation; output::Bool=true)`  
    ... to perform a Liouville time-evolution computation for a stimulated Raman scheme. For output=true, a dictionary 
        is returned from which the relevant results can be can easily accessed by proper keys.
"""
function  perform(scheme::Liouville.StimulatedRamanScheme, computation::Liouville.Computation; output::Bool=true)
    if  output    results = Dict{String, Any}()    else    results = nothing    end
    
    println("")
    printstyled("Liouville.perform(): The Liouville computation of stimulated Raman scattering starts now ... \n", color=:light_green)
    printstyled("-------------------------------------------------------------------------------------------- \n", color=:light_green)
    
    # Convert the pulses into a computational useful form
    pulses = Pulse.AbstractPulse[]
    for  pulse in computation.pulses
        if      typeof(pulse) == Pulse.GaussianSimplified     push!(pulses, pulse)
        elseif  typeof(pulse) == Pulse.FelPulse               push!(pulses, Pulse.convertPulse(pulse) )
        else    error("Unknown pulse = $pulse ")
        end
    end

    # Compute the level structure for all reference configurations
    multiplet = SelfConsistent.performSCF(computation.refConfigs, computation.nuclearModel, computation.grid, computation.asfSettings)

    # Initialize the Liouville levels as well as the density and Hamiltonian matrix
    levels      = Liouville.initializeLevels(scheme, multiplet)
    densityM    = Liouville.initializeDensityMatrix(levels)
    atomicHM    = Liouville.initializeAtomicHamiltonianMatrix(scheme, levels)
    couplingHM  = Liouville.initializeCouplingHamiltonianMatrix(scheme, levels)
    
    if  computation.settings.printBefore
        Liouville.displayDensityMatrix(stdout, levels, densityM)
        Liouville.displayGenericHamiltonian(stdout, levels, atomicHM, couplingHM)
    end 
    
    # Generate the (complete) light field due to the chosen pulse sequence
    lightField = Liouville.determineLightField(pulses, -10.)
    
    # Evolve the density matrix for the given light field and by using the proper evolution approach
    # Where do we need to evaluate the Hamiltonian with the parameters of the field: Liouville.evaluateHamiltonian(.. with current parameters)
    # finalDM = Liouville.evolveDensityMatrix(scheme, computation.approach, densityM, hamiltonianM, lightField)
    
    # Analyze the final density matrix for its stimulated-Raman spectrum
    # Liouville.analyzeDensityMatrix()
        
    # Return results if required   ... collect all relevant information into this dictionary
    if  output   
        results["pulses:"]  = computation.pulses               
    end
    println(" ")

    
    println("\n> Stimulated Raman scattering computation complete ...")
    
    Defaults.warn(PrintWarnings())
    Defaults.warn(ResetWarnings())
    
    return( results isa Dict{String,Any} ? Basics.PerformResults(results) : results )
end
