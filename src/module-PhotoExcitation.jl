
"""
`module  JAC.PhotoExcitation`  
... a submodel of JAC that contains all methods for computing photo-excitation properties between some initial 
    and final-state multiplets.
"""
module PhotoExcitation

using Printf, ..AngularMomentum, ..Basics,  ..BiOrthogonal, ..Defaults, ..ManyElectron, ..Radial, ..PhotoEmission, ..Statistical, ..TableStrings

"""
`struct  PhotoExcitation.Settings  <:  AbstractProcessSettings`  
    ... defines a type for the details and parameters of computing photo-excitation lines.

    + multipoles              ::Array{EmMultipole,1}    ... Specifies the multipoles of the radiation field that are to be included.
    + gauges                  ::Array{UseGauge,1}       ... Specifies the gauges to be included into the computations.
    + calcForStokes           ::Bool                    ... True, if the excitation cross sections are to be calculated (and false
                                                            otherwise)
                                                            for given Stokes parameter of the incident plane-wave photons.
    + calcPhotonDm            ::Bool                    ... True, if the photon density matrix of a subsequently emitted fluorescence photon
                                                            is to be calculated and false otherwise. 
    + calcTensors             ::Bool                    ... True, if statistical tensors of the excited atom are to be calculated, false
                                                            otherwise.
    + calcBiorthogonal        ::Bool                    ... True, if the initial- and final-state multiplets are first
                                                            brought into a bi-orthogonal representation
                                                            (`BiOrthogonal.computeTransformation`) before the transition
                                                            amplitudes are evaluated, and false (the default) if the
                                                            two multiplets are used as they are.
    + printBefore             ::Bool                    ... True, if all energies and lines are printed before their evaluation.
    + lineSelection           ::LineSelection           ... Specifies the selected levels, if any.
    + photonEnergyShift       ::Float64                 ... An overall energy shift for all photon energies.
    + mimimumPhotonEnergy     ::Float64                 ... minimum transition energy for which (photon) transitions are included into the
                                                            computation.
    + maximumPhotonEnergy     ::Float64                 ... maximum transition energy for which (photon) transitions are included.
    + stokes                  ::ExpStokes               ... Stokes parameters of the incident radiation.
"""
struct Settings  <:  AbstractProcessSettings 
    multipoles                ::Array{EmMultipole,1}
    gauges                    ::Array{UseGauge,1}
    calcForStokes             ::Bool
    calcPhotonDm              ::Bool  
    calcTensors               ::Bool
    calcBiorthogonal          ::Bool
    printBefore               ::Bool
    lineSelection             ::LineSelection
    photonEnergyShift         ::Float64
    mimimumPhotonEnergy       ::Float64   
    maximumPhotonEnergy       ::Float64     
    stokes                    ::ExpStokes 
end 


"""
`PhotoExcitation.Settings()`  ... 'empty' constructor for the default values of photo-excitation line computations
        A `settings::PhotoExcitation.Settings` is returned.
"""
function Settings()
    Settings(EmMultipole[], UseGauge[], false, false, false, false, false, LineSelection(), 0., 0., 1.0e6, Basics.ExpStokes())
end


"""
`PhotoExcitation.Settings(set::PhotoExcitation.Settings;
    multipoles::Union{Nothing,Array{EmMultipole,1}}=nothing,        gauges::Union{Nothing,Array{UseGauge,1}}=nothing,  
    calcForStokes::Union{Nothing,Bool}=nothing,                     calcPhotonDm::Union{Nothing,Bool}=nothing,    
    calcTensors::Union{Nothing,Bool}=nothing,                       calcBiorthogonal::Union{Nothing,Bool}=nothing,
    printBefore::Union{Nothing,Bool}=nothing,
    lineSelection::Union{Nothing,LineSelection}=nothing,
    photonEnergyShift::Union{Nothing,Float64}=nothing,              mimimumPhotonEnergy::Union{Nothing,Float64}=nothing,     
    maximumPhotonEnergy::Union{Nothing,Float64}=nothing,            stokes::Union{Nothing,ExpStokes}=nothing)`

    ... constructor for modifying the given PhotoExcitation.Settings by 'overwriting' the previously selected parameters.
        A `settings::PhotoExcitation.Settings` is returned.
"""
function Settings(set::PhotoExcitation.Settings;    
    multipoles::Union{Nothing,Array{EmMultipole,1}}=nothing,        gauges::Union{Nothing,Array{UseGauge,1}}=nothing,  
    calcForStokes::Union{Nothing,Bool}=nothing,                     calcPhotonDm::Union{Nothing,Bool}=nothing,    
    calcTensors::Union{Nothing,Bool}=nothing,                       calcBiorthogonal::Union{Nothing,Bool}=nothing,
    printBefore::Union{Nothing,Bool}=nothing,
    lineSelection::Union{Nothing,LineSelection}=nothing,
    photonEnergyShift::Union{Nothing,Float64}=nothing,              mimimumPhotonEnergy::Union{Nothing,Float64}=nothing,     
    maximumPhotonEnergy::Union{Nothing,Float64}=nothing,            stokes::Union{Nothing,ExpStokes}=nothing)  
    
    if  isnothing(multipoles)            multipolesx          = set.multipoles              else  multipolesx          = multipoles            end 
    if  isnothing(gauges)                gaugesx              = set.gauges                  else  gaugesx              = gauges                end 
    if  isnothing(calcForStokes)         calcForStokesx       = set.calcForStokes           else  calcForStokesx       = calcForStokes         end 
    if  isnothing(calcPhotonDm)          calcPhotonDmx        = set.calcPhotonDm            else  calcPhotonDmx        = calcPhotonDm          end 
    if  isnothing(calcTensors)           calcTensorsx         = set.calcTensors             else  calcTensorsx         = calcTensors           end
    if  isnothing(calcBiorthogonal)      calcBiorthogonalx    = set.calcBiorthogonal        else  calcBiorthogonalx    = calcBiorthogonal      end
    if  isnothing(printBefore)           printBeforex         = set.printBefore             else  printBeforex         = printBefore           end
    if  isnothing(lineSelection)         lineSelectionx       = set.lineSelection           else  lineSelectionx       = lineSelection         end 
    if  isnothing(photonEnergyShift)     photonEnergyShiftx   = set.photonEnergyShift       else  photonEnergyShiftx   = photonEnergyShift     end 
    if  isnothing(mimimumPhotonEnergy)   mimimumPhotonEnergyx = set.mimimumPhotonEnergy     else  mimimumPhotonEnergyx = mimimumPhotonEnergy   end 
    if  isnothing(maximumPhotonEnergy)   maximumPhotonEnergyx = set.maximumPhotonEnergy     else  maximumPhotonEnergyx = maximumPhotonEnergy   end 
    if  isnothing(stokes)                stokesx              = set.stokes                  else  stokesx              = stokes                end 
    
    Settings( multipolesx, gaugesx, calcForStokesx, calcPhotonDmx, calcTensorsx, calcBiorthogonalx, printBeforex, lineSelectionx,
                photonEnergyShiftx, mimimumPhotonEnergyx, maximumPhotonEnergyx, stokesx)
end


function Base.show(io::IO, settings::PhotoExcitation.Settings) 
    println(io, "multipoles:               $(settings.multipoles)  ")
    println(io, "use-gauges:               $(settings.gauges)  ")
    println(io, "calcForStokes:            $(settings.calcForStokes)  ")
    println(io, "calcPhotonDm:             $(settings.calcPhotonDm)  ")
    println(io, "calcTensors:              $(settings.calcTensors)  ")
    println(io, "calcBiorthogonal:         $(settings.calcBiorthogonal)  ")
    println(io, "printBefore:              $(settings.printBefore)  ")
    println(io, "lineSelection:            $(settings.lineSelection)  ")
    println(io, "photonEnergyShift:        $(settings.photonEnergyShift)  ")
    println(io, "mimimumPhotonEnergy:      $(settings.mimimumPhotonEnergy)  ")
    println(io, "maximumPhotonEnergy:      $(settings.maximumPhotonEnergy)  ")
    println(io, "stokes:                   $(settings.stokes)  ")
end


"""
`struct  PhotoExcitation.Line`  
    ... defines a type for a photo-excitation line that may include the definition of sublines and their 
        corresponding amplitudes.

    + initialLevel   ::Level                       ... initial-(state) level
    + finalLevel     ::Level                       ... final-(state) level
    + omega          ::Float64                     ... Transition frequency of this line; can be shifted w.r.t. the level energies.
    + oscStrength    ::EmProperty                  ... Absorption oscillator strength
    + crossSection   ::EmProperty                  ... Total cross section of this line.
    + staTensor      ::Array{TensorComp,1}         ... Array of statistical tensor components rho_kq
    + hasSublines    ::Bool                        ... Determines whether the individual sublines are defined in terms of their 
                                                        multipolarity, amplitude, or not
    + channels       ::Array{MultipoleAmplitude,1}     ... one entry per multipole, each carrying BOTH gauges
"""
struct  Line
    initialLevel     ::Level
    finalLevel       ::Level
    omega            ::Float64
    oscStrength      ::EmProperty
    crossSection     ::EmProperty
    staTensor        ::Array{TensorComp,1}
    hasSublines      ::Bool
    channels         ::Array{MultipoleAmplitude,1}
end 


"""
`PhotoExcitation.Line(initialLevel::Level, finalLevel::Level, omega::Float64, crossSection::EmProperty)`  
    ... constructor an photo-excitation line between a specified initial and final level.
        A `line::PhotoExcitation.Line` is returned.
"""
function Line(initialLevel::Level, finalLevel::Level, omega::Float64, crossSection::EmProperty)
    Line(initialLevel, finalLevel, omega, EmProperty(0., 0.), crossSection, false, MultipoleAmplitude[])
end


function Base.show(io::IO, line::PhotoExcitation.Line) 
    println(io, "initialLevel:         $(line.initialLevel)  ")
    println(io, "finalLevel:           $(line.finalLevel)  ")
    println(io, "omega:                $(line.omega)  ")
    println(io, "oscStrength:          $(line.oscStrength)  ")
    println(io, "crossSection:         $(line.crossSection)  ")
    println(io, "staTensor:            $(line.staTensor)  ")
    println(io, "hasSublines:          $(line.hasSublines)  ")
    println(io, "channels:             $(line.channels)  ")
end


"""
`PhotoExcitation.computeAmplitudesProperties(line::PhotoExcitation.Line, grid::Radial.Grid,
                                            settings::PhotoExcitation.Settings; printout::Bool=true)`
    ... to compute all amplitudes and properties of the given line; a line::PhotoExcitation.Line is returned for which 
        the amplitudes and properties have now been evaluated.
"""
function  computeAmplitudesProperties(line::PhotoExcitation.Line, grid::Radial.Grid, settings::PhotoExcitation.Settings; printout::Bool=true)
    newChannels = MultipoleAmplitude[];    Ji2 = Basics.twice(line.initialLevel.J);    Jf2 = Basics.twice(line.finalLevel.J)
    for  ma  in  line.channels
        mp = ma.multipole
        if  string(mp)[1] == 'E'
            ampC = PhotoEmission.amplitude(Absorption(), mp, Basics.Coulomb,   line.omega,
                                            line.finalLevel, line.initialLevel, grid, printout=printout)
            ampB = PhotoEmission.amplitude(Absorption(), mp, Basics.Babushkin, line.omega,
                                            line.finalLevel, line.initialLevel, grid, printout=printout)
            amp  = EmPropertyC(ampC, ampB)
        else
            ampM = PhotoEmission.amplitude(Absorption(), mp, Basics.Magnetic,  line.omega,
                                            line.finalLevel, line.initialLevel, grid, printout=printout)
            amp  = EmPropertyC(ampM)
        end
        push!( newChannels, MultipoleAmplitude(mp, amp) )
    end
    # Calculate the absorption oscillator strength
    # The three-way gauge branch is gone: abs2 of an EmPropertyC is an EmProperty, and a magnetic amplitude
    # has equal components, so it enters BOTH sums by itself -- which is exactly what the Magnetic branch
    # used to say in two lines.
    osc = EmProperty(0., 0.);   omega = line.omega;   alpha = Defaults.getDefaults("alpha")
    for  ma  in  newChannels
        wa  = 8pi * alpha * line.omega / (Ji2 + 1) * (Jf2 + 1) / 2.
        osc = osc + wa * abs2(ma.amplitude)
    end
    oscCoulomb = osc.Coulomb;    oscBabushkin = osc.Babushkin
    # The absorption oscillator strength must carry the statistical weight 1/(2J_i+1) of the INITIAL level.
    # The factor wa above already supplies (2J_f+1)/(2(2J_i+1)); an earlier oscFactor of
    # (Ji2+1)/(Jf2+1)/2 * c^3/omega^2 cancelled both weights again and left f without any J-dependence,
    # so that f came out too large by (2J_i+1)/2.  This was found by checking f_ik of this module against
    # the Einstein A_ki of PhotoEmission for the same pair of multiplets, where
    #     A_ki = 2 alpha^3 omega^2 (g_i/g_k) f_ik
    # is an identity: the ratio came out as exactly 2/(2J_i+1) for every line and every J_i.
    oscFactor    = Defaults.getDefaults("speed of light: c")^3 / (line.omega^2 * (Jf2 + 1))
    oscStrength  = EmProperty(oscFactor*oscCoulomb, oscFactor*oscBabushkin)
    # The INTEGRATED cross section  int sigma dE = 2 pi^2 alpha f_ik  (in atomic units of area * energy).
    # This -- and not a peak value -- is what can be given without a line profile; the former expression
    # 2 pi^3 alpha / (omega (2J_i+1)) * sum |A|^2 was a fixed multiple of f_ik with no omega dependence
    # at all, and hence no cross section in any measurable sense.
    csFactor     = 2 * pi^2 * alpha
    crossSection = EmProperty(csFactor*oscStrength.Coulomb, csFactor*oscStrength.Babushkin)
    staTensor    = TensorComp[]
    if  settings.calcTensors    push!(staTensor, TensorComp(0, 0, 1.))      end
    
    newLine = PhotoExcitation.Line( line.initialLevel, line.finalLevel, line.omega, oscStrength, crossSection, staTensor, true, newChannels)
    return( newLine )
end


"""
`PhotoExcitation.computeCrossSection(line::PhotoExcitation.Line, stokes::ExpStokes)`  
    ... to compute the excitation cross section for the excitation of unpolarized atoms by plane-wave photons, whose polarization 
        is described by the given (experimental) Stokes parameters. A cs::EmProperty is returned.
"""
function  computeCrossSection(line::PhotoExcitation.Line, stokes::ExpStokes)
    csCoulomb = -2.;    csBabushkin = -2.
    cs = EmProperty( csCoulomb, csBabushkin )
    return( cs )
end


"""
`PhotoExcitation.computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, grid::Radial.Grid, 
                                    settings::PhotoExcitation.Settings; output=true)`  
    ... to compute the photo-excitation amplitudes and all properties as requested by the given settings. A list 
        of lines::Array{PhotoExcitation.Lines} is returned.
"""
function  computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, grid::Radial.Grid,
                        settings::PhotoExcitation.Settings; output=true)
    if  settings.calcBiorthogonal
        initialMultiplet, finalMultiplet = BiOrthogonal.computeTransformation(BiOrthogonal.BoundStatePair(),
                                                                                initialMultiplet, finalMultiplet, grid)
    end
    println("")
    printstyled("PhotoExcitation.computeLines(): The computation of the excitation cross sections, etc. starts now ... \n", color=:light_green)
    printstyled("----------------------------------------------------------------------------------------------------- \n", color=:light_green)
    println("")
    lines = PhotoExcitation.determineLines(finalMultiplet, initialMultiplet, settings)
    # Display all selected lines before the computations start
    if  settings.printBefore    PhotoExcitation.displayLines(stdout, lines)    end
    # Calculate all amplitudes and requested properties
    newLines = PhotoExcitation.Line[]
    for  line in lines
        newLine = PhotoExcitation.computeAmplitudesProperties(line, grid, settings) 
        push!( newLines, newLine)
    end
    # Print all results to screen
    PhotoExcitation.displayCrossSections(stdout, newLines, settings)
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary    PhotoExcitation.displayCrossSections(iostream, newLines, settings)   end

    # Return newLines, not lines:  the latter are the lines as set up by determineLines(), i.e. before any
    # amplitude has been evaluated, and carry oscStrength = crossSection = EmProperty(0., 0.).  The printed
    # tables were always correct, but every caller -- Basics.perform() for an Atomic.Computation with a
    # PhotoExc() process among them -- silently received zeros.
    if    output    return( newLines )
    else            return( nothing )
    end
end


"""
`PhotoExcitation.computeLinesCascade(finalMultiplet::Multiplet, initialMultiplet::Multiplet, grid::Radial.Grid, 
                                     settings::PhotoExcitation.Settings, initialLevelSelection::LevelSelection; 
                                     output::Bool=true, printout::Bool=true)`  
    ... to compute the excitation (absorption) transition amplitudes and all properties as requested by the given settings. 
        The computations and printout is adapted for larger cascade computations by including only lines with at least one channel 
        and by sending all printout to a summary file only. A list of lines::Array{PhotoExcitation.Lines} is returned.
"""
function  computeLinesCascade(finalMultiplet::Multiplet, initialMultiplet::Multiplet, grid::Radial.Grid, 
                              settings::PhotoExcitation.Settings, initialLevelSelection::LevelSelection; output::Bool=true, printout::Bool=true) 
    # Define a common subshell list for both multiplets
    subshellList = Basics.generate(OrderedSubshellList(), finalMultiplet.levels[1].basis, initialMultiplet.levels[1].basis)
    Defaults.setDefaults("relativistic subshell list", subshellList; printout=false)
    lines = PhotoExcitation.determineLines(finalMultiplet, initialMultiplet, settings)
    # Display all selected lines before the computations start
    # if  settings.printBefore    PhotoExcitation.displayLines(stdout, lines)    end
    # Calculate all amplitudes and requested properties
    newLines = PhotoExcitation.Line[]
    for  (i,line)  in  enumerate(lines)
        if  rem(i,200) == 0    println("> Excitation line $i:")   end
        if  !Basics.selectLevel(line.initialLevel, initialLevelSelection)     continue    
        end
        newLine = PhotoExcitation.computeAmplitudesProperties(line, grid, settings, printout=printout) 

        # Don't add this line if it does not contribute to the decay
        # abs2 of an EmPropertyC is an EmProperty, so the sum is gauge-paired; either component answers the
        # question "did this line contribute at all".
        wa = EmProperty(0., 0.)
        for  ma in newLine.channels   wa = wa + abs2(ma.amplitude)    end
        if   wa.Coulomb == 0.  &&  wa.Babushkin == 0.    continue    end
        push!( newLines, newLine)
    end
    # Print all results to a summary file, if requested
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary   PhotoExcitation.displayCrossSections(iostream, newLines, settings)    end

    if    output    return( newLines )
    else            return( nothing )
    end
end


"""
`PhotoExcitation.computeExcitedLevelTensors(kmax::Int64, Ji::AngularJ64, fKey::LevelKey,`
                            `channels::Array{MultipoleAmplitude,1}, stokes::ExpStokes, gauge::Basics.EmGauge;`
                            `axis::Basics.AbstractQuantizationAxis=Basics.DefaultQuantizationAxis())`  
    ... computes the statistical tensors of a level that has been EXCITED FROM AN UNPOLARIZED LEVEL Ji by plane-wave
        photons whose polarization is given by the Stokes parameters, with the photon beam as the quantization axis.
        The sublevel density matrix is formed directly from the Wigner-Eckart decomposition,

            rho(M_f,M_f')  =  1/((2J_i+1) (2J_f+1)) SUM_(M_i) SUM_(lambda,lambda') rho^gamma_(lambda lambda')
                              SUM_(L,L')  sqrt( (2L+1) (2L'+1) )  <J_i M_i, L lambda | J_f M_f> <J_i M_i, L' lambda' | J_f M_f'>
                              i^(L-L'+p-p') lambda^p lambda'^p'  A_L conj(A_L')

        and passed to `Statistical.computeTensors`, which owns the definition of rho_kq for the whole code. Summing over M_i, M_f and M_f'
        explicitly costs nothing at these angular momenta and avoids a Racah reduction whose 6j phases cannot be checked independently.
        The factor sqrt(2L+1) belongs to each multipole of the plane wave. The trace of rho is 2/(2J_i+1) SUM_L |A_L|^2, i.e. the total
        population of the excited level is proportional to its excitation probability, and different multipoles interfere only in the
        tensors with k > 0.

        THE PHOTON DENSITY MATRIX FOLLOWS THE CONVENTION ALREADY IN USE in `PhotoIonization`: in the helicity basis
        rho^gamma_(lambda lambda) = 1 + lambda P3 and rho^gamma_(lambda != lambda') = P1 - i lambda P2, with the factor
        lambda^p on each amplitude and p = 1 for an electric multipole.  What that means for P1 and P2 was MEASURED,
        not assumed: linearly polarized light on J_i = 0 -> J_f = 1 must leave a pure M = 0 state about the
        polarization direction, for which A_20 = -sqrt(2), and rotating the computed tensor there reproduces that to
        2e-16 at beta = pi/2 with alpha = 0 for P1 and alpha = pi/4 for P2.  So P1 is linear along x and P2 linear at
        45 degrees.  A `tensors::Array{Statistical.Tensor,1}` is returned.

        IT LIVES HERE RATHER THAN IN `Statistical` because it is the physics of ONE process: the photon density matrix,
        the multipole phase and the Wigner-Eckart decomposition all belong to photoexcitation, while `Statistical`
        holds only what any process needs.  A second process that begins with an excitation -- fluorescence after
        excitation, say -- should reach for it across the module boundary rather than copy it, since such a process
        IS this excitation followed by something else.
"""
function  computeExcitedLevelTensors(kmax::Int64, Ji::AngularJ64, fKey::LevelKey,
                            channels::Array{MultipoleAmplitude,1}, stokes::ExpStokes, gauge::Basics.EmGauge;
                            axis::Basics.AbstractQuantizationAxis=Basics.DefaultQuantizationAxis())
    Jf  = fKey.sym.J
    Jix = AngularMomentum.oneJ(Ji);               Jfx = AngularMomentum.oneJ(Jf)
    MiList = AngularMomentum.m_values(Ji);        MfList = AngularMomentum.m_values(Jf)
    rhoGamma(l::Int64, lp::Int64) = l == lp ? ComplexF64(1.0 + l*stokes.P3, 0.) : ComplexF64(stokes.P1, -l*stokes.P2)
    amp(ma::MultipoleAmplitude) = gauge == Basics.Babushkin ? ma.amplitude.Babushkin : ma.amplitude.Coulomb
    wgt = 1.0 / ( (Basics.twice(Ji) + 1) * (Basics.twice(Jf) + 1) )

    dm = Dict{Tuple{AngularM64,AngularM64},ComplexF64}()
    for  Mf in MfList
        for  Mfp in MfList
            wa = ComplexF64(0.)
            for  Mi in MiList
                for  lambda in [-1, 1]
                    for  lambdap in [-1, 1]
                        rg = rhoGamma(lambda, lambdap);    if  abs(rg) == 0.    continue    end
                        for  cha in channels
                            L = cha.multipole.L;    p = cha.multipole.electric ? 1 : 0
                            cg1 = AngularMomentum.ClebschGordan(Jix, AngularMomentum.oneM(Mi), 1.0*L, 1.0*lambda,
                                                                Jfx, AngularMomentum.oneM(Mf))
                            if  cg1 == 0.    continue    end
                            for  chp in channels
                                Lp = chp.multipole.L;    pp = chp.multipole.electric ? 1 : 0
                                cg2 = AngularMomentum.ClebschGordan(Jix, AngularMomentum.oneM(Mi), 1.0*Lp, 1.0*lambdap,
                                                                    Jfx, AngularMomentum.oneM(Mfp))
                                if  cg2 == 0.    continue    end
                                wa = wa + (1.0im)^(L - Lp + p - pp) * lambda^p * lambdap^pp * cg1 * cg2 * rg * wgt *
                                          sqrt( (2L+1) * (2Lp+1) ) * amp(cha) * conj(amp(chp))
                            end
                        end
                    end
                end
            end
            if  abs(wa) > 0.    dm[(Mf,Mfp)] = wa    end
        end
    end

    return( Statistical.computeTensors(kmax, dm, fKey; axis=axis) )
end


"""
`PhotoExcitation.computeStatisticalTensor(k::Int64, q::Int64, line::PhotoExcitation.Line, stokes::ExpStokes)`  
    ... computes the statistical tensor component rho_kq of the EXCITED level for the excitation of unpolarized atoms by
        plane-wave photons whose polarization is given by the (experimental) Stokes parameters; the quantization axis is
        the photon beam.  A `rho::EmPropertyC` is returned, holding both gauges, and it is COMPLEX: for linearly
        polarized light the excited ensemble carries coherence between sublevels differing by two units, so the q = +-2
        components are genuinely complex whenever P2 does not vanish.

        THE WORK IS DONE BY `PhotoExcitation.computeExcitedLevelTensors`, which builds the sublevel density matrix of a
        level excited from an unpolarized one and hands it to `Statistical`, so that any further process beginning with
        this excitation shares one implementation of it and cannot drift apart from this module.

        THE PHOTON DENSITY MATRIX FOLLOWS THE CONVENTION ALREADY IN USE in `PhotoIonization`: in the helicity basis
        rho^gamma_(lambda lambda) = 1 + lambda P3 and rho^gamma_(lambda != lambda') = P1 - i lambda P2, with the factor
        lambda^p attached to each amplitude and p = 1 for an electric multipole.  Using the same convention as the one
        module that already computes this quantity is the point: the two are meant to be comparable.

        WHAT THAT CONVENTION MEANS FOR P1 AND P2 was measured rather than assumed.  Linearly polarized light exciting
        J_i = 0 -> J_f = 1 must leave a PURE M = 0 state about the polarization direction, for which A_20 = -sqrt(2);
        rotating the computed tensor there reproduces that number to 2e-16 at beta = pi/2 with alpha = 0 for P1 and
        alpha = pi/4 for P2.  So P1 is linear polarization along x and P2 linear at 45 degrees, and the geometry
        forces the check to fail if the photon density matrix, the multipole phase or the rotation is wrong.
"""
function  computeStatisticalTensor(k::Int64, q::Int64, line::PhotoExcitation.Line, stokes::ExpStokes)
    fKey = Basics.LevelKey( LevelSymmetry(line.finalLevel.J, line.finalLevel.parity), line.finalLevel.index,
                            line.finalLevel.energy, 1.)
    tsC  = PhotoExcitation.computeExcitedLevelTensors(k, line.initialLevel.J, fKey, line.channels, stokes, Basics.Coulomb)
    tsB  = PhotoExcitation.computeExcitedLevelTensors(k, line.initialLevel.J, fKey, line.channels, stokes, Basics.Babushkin)
    rhoC = Statistical.tensorValue(k, q, tsC; withZeros=true)
    rhoB = Statistical.tensorValue(k, q, tsB; withZeros=true)

    return( EmPropertyC(rhoC, rhoB) )
end


"""
`PhotoExcitation.determineChannels(finalLevel::Level, initialLevel::Level, settings::PhotoExcitation.Settings)`  
    ... to determine a list of PhotoExcitation.Channel for a transitions from the initial to final level and by taking 
        into account the particular settings of for this computation; an Array{PhotoExcitation.Channel,1} is returned.
"""
function determineChannels(finalLevel::Level, initialLevel::Level, settings::PhotoExcitation.Settings)
    channels = MultipoleAmplitude[];   
    symi = LevelSymmetry(initialLevel.J, initialLevel.parity);    symf = LevelSymmetry(finalLevel.J, finalLevel.parity) 
    # The gauge loop and its hasMagnetic flag are gone: one entry per multipole, carrying both gauges.  The
    # flag existed only to stop a magnetic multipole being emitted once per requested gauge, and there is no
    # gauge loop left for it to guard.
    for  mp in settings.multipoles
        if   AngularMomentum.isAllowedMultipole(symi, mp, symf)
            push!(channels, MultipoleAmplitude(mp, EmPropertyC(Complex(0.), Complex(0.))))
        end
    end
    return( channels )  
end


"""
`PhotoExcitation.determineLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::PhotoExcitation.Settings)`  
    ... to determine a list of photo-excitation Line's for transitions between the levels from the given initial- and 
        final-state multiplets and by taking into account the particular selections and settings for this computation; 
        an Array{PhotoExcitation.Line,1} is returned. Apart from the level specification, all physical properties are set to 
        zero during the initialization process.  
"""
function  determineLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::PhotoExcitation.Settings)
    lines = PhotoExcitation.Line[]
    for  iLevel  in  initialMultiplet.levels
        for  fLevel  in  finalMultiplet.levels
            if  Basics.selectLevelPair(iLevel, fLevel, settings.lineSelection)
                omega    = fLevel.energy - iLevel.energy + settings.photonEnergyShift
                if   omega == 0.  ||  omega < settings.mimimumPhotonEnergy  ||  omega > settings.maximumPhotonEnergy    continue   end  
                channels = PhotoExcitation.determineChannels(fLevel, iLevel, settings)
                if   length(channels) == 0   continue   end
                push!( lines, PhotoExcitation.Line(iLevel, fLevel, omega, EmProperty(0., 0.), EmProperty(0., 0.), TensorComp[], true, channels) )
            end
        end
    end
    return( lines )
end


"""
`PhotoExcitation.displayLineData(stream::IO, lines::Array{PhotoExcitation.Line,1})`  
    ... to display the calculated data, ordered by the initial levels and the photon energies involved.
        Neat tables of all initial levels and photon energies as well as all associated total cross sections are printed
        but nothing is returned otherwise.
"""
function  displayLineData(stream::IO, lines::Array{PhotoExcitation.Line,1})
    # Extract and display all initial levels by their total energy and symmetry
    energies = Float64[]
    for  line  in  lines    push!(energies, line.initialLevel.energy)  end     
    energies = unique(energies);    energies = sort(energies)
    println(stream, "\n  Initial levels, available in the given photoexcitation line data:")
    println(stream, "\n  ", TableStrings.hLine(42))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(10, "Level"; na=2);                              sb = sb * TableStrings.hBlank(12)
    sa = sa * TableStrings.center(10, "J^P";   na=4);                              sb = sb * TableStrings.hBlank(14)
    sa = sa * TableStrings.center(12, "Level energy"   ; na=3);               
    sb = sb * TableStrings.center(12,TableStrings.inUnits("energy"); na=3)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(42))
    for  energy in energies
        isNew = true
        for  line in lines
            if  line.initialLevel.energy == energy  &&  isNew
                sa  = "  ";    sym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity )
                sa = sa * TableStrings.center(10, TableStrings.level(line.initialLevel.index); na=2)
                sa = sa * TableStrings.center(10, string(sym); na=4)
                sa = sa * @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", line.initialLevel.energy)) * "    "
                println(stream, sa);   isNew = false
            end
        end
    end

    # Extract and display photon energies for which line data are available
    omegas = Float64[]
    for  line  in  lines    push!(omegas, line.omega)   end;    
    omegas = unique(omegas);    omegas = sort(omegas)
    sa  = "    ";   
    for   omega in omegas  sa = sa * @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", omega)) * "   "      end

    println(stream, "\n  Photon energies $(TableStrings.inUnits("energy")) for which given photoexcitation line data are given:")
    println(stream, "\n" * sa)

    # Extract and display total cross sections, ordered by the initial levels and photon energies, for which line data are available
    println(stream, "\n  Initial level, photon energies and total cross sections for given photoexcitation line data: \n")
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(10, "Level"; na=2);                              sb = sb * TableStrings.hBlank(12)
    sa = sa * TableStrings.center(10, "J^P";   na=4);                              sb = sb * TableStrings.hBlank(14)
    sa = sa * TableStrings.center(12, "Omega"   ; na=3);               
    sb = sb * TableStrings.center(12,TableStrings.inUnits("energy"); na=3)
    sa = sa * TableStrings.center(26, "Cou--Total CS--Bab"   ; na=5);               
    sb = sb * TableStrings.center(26,TableStrings.inUnits("cross section"); na=5)
    sa = sa * TableStrings.center(20, "Shell excitations"; na=3);               
    sb = sb * TableStrings.center(20, "from  ==>  to";  na=5)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(75))

    if  length(lines) == 0    println("  >>> No photoexcitation data in lines here ... return ");    return(nothing)    end 

    wLine = lines[1]
    for  energy in energies
        for  omega in omegas
            cs = Basics.EmProperty(0.)
            for  line in lines
                if  line.initialLevel.energy == energy  &&   line.omega == omega     cs = cs + line.crossSection
                    wLine = line   end
            end
            sa  = "  ";    sym = LevelSymmetry( wLine.initialLevel.J, wLine.initialLevel.parity )
            sa = sa * TableStrings.center(10, TableStrings.level(wLine.initialLevel.index); na=2)
            sa = sa * TableStrings.center(10, string(sym); na=4)
            sa = sa * @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", omega)) * "    "
            sa = sa * @sprintf("%.6e", Defaults.convertUnits("cross section: from atomic", cs.Coulomb))   * "  " *
                        @sprintf("%.6e", Defaults.convertUnits("cross section: from atomic", cs.Babushkin)) * "     "
            println(stream, sa)
        end
    end
    
    
    return( nothing )
end


"""
`PhotoExcitation.displayLines(stream::IO, lines::Array{PhotoExcitation.Line,1})`  
    ... to display a list of lines and channels that have been selected due to the prior settings. A neat table of all 
        selected transitions and energies is printed but nothing is returned otherwise.
"""
function  displayLines(stream::IO, lines::Array{PhotoExcitation.Line,1})
    nx = 120
    println(stream, " ")
    println(stream, "  Selected photo-excitation lines:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.center(14, "Energy"; na=4);              
    sb = sb * TableStrings.center(14, TableStrings.inUnits("energy"); na=4)
    sa = sa * TableStrings.flushleft(30, "List of multipoles"; na=4);             sb = sb * TableStrings.hBlank(34)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";    isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4)
        sa = sa * @sprintf("%.8e", Defaults.convertUnits("energy: from atomic", line.omega)) * "    "
        # One entry per (multipole, GAUGE): an electric multipole is one amplitude holding two gauges, a
        # magnetic one has no gauge freedom.  The gauge belongs to this table, not to the amplitude.
        mpGaugeList = Tuple{Basics.EmMultipole,Basics.EmGauge}[]
        for  ma in line.channels
            if  string(ma.multipole)[1] == 'E'
                push!( mpGaugeList, (ma.multipole, Basics.Coulomb) );   push!( mpGaugeList, (ma.multipole, Basics.Babushkin) )
            else
                push!( mpGaugeList, (ma.multipole, Basics.Magnetic) )
            end
        end
        sa = sa * TableStrings.multipoleGaugeTupels(50, mpGaugeList)
        println(stream, sa )
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`PhotoExcitation.displayCrossSections(stream::IO, lines::Array{PhotoExcitation.Line,1}, settings::PhotoExcitation.Settings)`  
    ... to list all results, energies, cross sections, etc. of the selected lines. A neat table is printed but nothing 
        is returned otherwise.
"""
function  displayCrossSections(stream::IO, lines::Array{PhotoExcitation.Line,1}, settings::PhotoExcitation.Settings)

    # Photoexcitation resonance strength as derived from oscillator strength
    nx = 122
    println(stream, " ")
    println(stream, "  Photoexcitation resonance strength as derived from oscillator strength:")
    println(stream, " ")
    println(stream, "    f_ik is the PLAIN absorption oscillator strength, i.e. it carries the statistical weight")
    println(stream, "    1/(2J_i+1) of the initial level;  multiply by (2J_i+1) to obtain the weighted g*f.")
    println(stream, "    S = int sigma dE = 2 pi^2 alpha f_ik  is the integrated (resonance) strength.")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.center(14, "Energy"   ; na=3);               
    sb = sb * TableStrings.center(14,TableStrings.inUnits("energy"); na=3)
    sa = sa * TableStrings.center(10, "Multipoles"; na=3);                        sb = sb * TableStrings.hBlank(13)
    sa = sa * TableStrings.center(24, "Cou -- f_ik -- Bab"; na=1);                        
    sb = sb * TableStrings.center(24, "     absorption   "; na=2)
    sa = sa * TableStrings.center(24, "Cou -- S -- Bab"; na=3);                        
    sb = sb * TableStrings.center(24, "   [Mb eV]     "; na=3)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";    isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4)
        sa = sa * @sprintf("%.8e", Defaults.convertUnits("energy: from atomic", line.omega)) * "    "
        multipoles = EmMultipole[]
        for  ch in line.channels
            multipoles = push!( multipoles, ch.multipole)
        end
        multipoles = unique(multipoles);   mpString = TableStrings.multipoleList(multipoles) * "          "
        sa = sa * TableStrings.flushleft(11, mpString[1:10];  na=3)
        sa = sa * @sprintf("%.4e", line.oscStrength.Coulomb)   * "   "
        sa = sa * @sprintf("%.4e", line.oscStrength.Babushkin) * "    "
        sa = sa * @sprintf("%.4e", line.oscStrength.Coulomb   * 109.761)   * "   "
        sa = sa * @sprintf("%.4e", line.oscStrength.Babushkin * 109.761)   * "    "
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))


    # Photoexcitation integrated cross sections from the oscillator strength
    nx = 111
    println(stream, " ")
    println(stream, "  Photoexcitation integrated cross sections  int sigma dE = 2 pi^2 alpha f_ik :")
    println(stream, " ")
    println(stream, "    A bound-bound excitation has no cross section without a line profile, so the INTEGRATED")
    println(stream, "    cross section is quoted; it is the same quantity as the column S above, in cross-section")
    println(stream, "    times energy units.  For a Lorentzian resonance of total width Gamma (radiative plus")
    println(stream, "    Auger) of the upper level, the peak cross section follows as")
    println(stream, "        sigma_peak = 2 / (pi Gamma) * int sigma dE .")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.center(14, "Energy"   ; na=3);               
    sb = sb * TableStrings.center(14,TableStrings.inUnits("energy"); na=3)
    sa = sa * TableStrings.center(10, "Multipoles"; na=2);                        sb = sb * TableStrings.hBlank(14)
    sa = sa * TableStrings.center(36, "Cou -- int sigma dE -- Bab"; na=0);
    sb = sb * TableStrings.center(36, TableStrings.inUnits("cross section")*" "*TableStrings.inUnits("energy")*"    "*
                                        TableStrings.inUnits("cross section")*" "*TableStrings.inUnits("energy"); na=1)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";    isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4)
        sa = sa * @sprintf("%.8e", Defaults.convertUnits("energy: from atomic", line.omega)) * "    "
        multipoles = EmMultipole[]
        for  ch in line.channels
            multipoles = push!( multipoles, ch.multipole)
        end
        multipoles = unique(multipoles);   mpString = TableStrings.multipoleList(multipoles) * "          "
        sa = sa * TableStrings.flushleft(11, mpString[1:10];  na=5)
        # crossSection is an area * energy, so BOTH unit conversions have to be applied
        wcs = Defaults.convertUnits("energy: from atomic", 1.0)
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("cross section: from atomic", line.crossSection.Coulomb)   * wcs) * "        "
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("cross section: from atomic", line.crossSection.Babushkin) * wcs) * "    "
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))


    if  settings.calcForStokes
        stokes = settings.stokes
        println(stream, " ")
        println(stream, "  Photoexcitation cross sections for incident plane-wave photons with given $stokes (still under development):")
        println(stream, " ")
        println(stream, "  ", TableStrings.hLine(nx))
        sa = "  ";   sb = "  "
        sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
        sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
        sa = sa * TableStrings.center(14, "Energy"   ; na=3);               
        sb = sb * TableStrings.center(14,TableStrings.inUnits("energy"); na=3)
        sa = sa * TableStrings.center(10, "Multipoles"; na=3);                        sb = sb * TableStrings.hBlank(14)
        sa = sa * TableStrings.center(30, "Cou -- Cross section -- Bab"; na=2);       
        sb = sb * TableStrings.center(30, TableStrings.inUnits("cross section")*"          "*
                                                TableStrings.inUnits("cross section"); na=2)
        println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 
        for  line in lines
            sa  = "";    isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                            fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
            sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
            sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4)
            sa = sa * @sprintf("%.8e", Defaults.convertUnits("energy: from atomic", line.omega)) * "    "
            multipoles = EmMultipole[]
            for  ch in line.channels
                multipoles = push!( multipoles, ch.multipole)
            end
            multipoles = unique(multipoles);   mpString = TableStrings.multipoleList(multipoles) * "          "
            sa = sa * TableStrings.flushleft(11, mpString[1:10];  na=3)
            crossSection = PhotoExcitation.computeCrossSection(line, stokes)
            sa = sa * @sprintf("%.6e", Defaults.convertUnits("cross section: from atomic", crossSection.Coulomb))     * "    "
            sa = sa * @sprintf("%.6e", Defaults.convertUnits("cross section: from atomic", crossSection.Babushkin))   * "    "
            println(stream, sa)
        end
        println(stream, "  ", TableStrings.hLine(nx))
    end


    if  settings.calcTensors
        nx = 195
        stokes = settings.stokes
        println(stream, " ")
        println(stream, "  Statistical tensors rho_kq  and alignment parameters A_kq for the excitation by incident plane-wave photons")
        println(stream, "  with given $stokes:")
        println(stream, " ")
        println(stream, "  ", TableStrings.hLine(nx))
        sa = "  ";   sb = "  "
        sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
        sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
        sa = sa * TableStrings.center(14, "Energy"   ; na=3);               
        sb = sb * TableStrings.center(14,TableStrings.inUnits("energy"); na=3)
        sa = sa * TableStrings.center(10, "Multipoles"; na=1);                        sb = sb * TableStrings.hBlank(12)
        sa = sa * TableStrings.center(12, "     k    q    "; na=0);                   sb = sb * TableStrings.hBlank(14)
        sa = sa * TableStrings.center(48, "Cou -- rho_kq (re, im) -- Bab"; na=5);    sb = sb * TableStrings.hBlank(14)   
        sa = sa * TableStrings.center(48, "Cou --  A_kq  (re, im) -- Bab"; na=2);    sb = sb * TableStrings.hBlank(14)   
        println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 
        for  line in lines
            sa  = "";    isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                            fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
            sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
            sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4)
            sa = sa * @sprintf("%.8e", Defaults.convertUnits("energy: from atomic", line.omega)) * "    "
            multipoles = EmMultipole[]
            for  ch in line.channels
                multipoles = push!( multipoles, ch.multipole)
            end
            multipoles = unique(multipoles);   mpString = TableStrings.multipoleList(multipoles) * "          "
            sa = sa * TableStrings.flushleft(11, mpString[1:10];  na=3)
            println(stream, sa);   sc = TableStrings.hBlank( length(sa)-1 )
            tc00   = PhotoExcitation.computeStatisticalTensor(0, 0, line, stokes)
            for  k = 1:2
                for  q = -k:k
                    tc = PhotoExcitation.computeStatisticalTensor(k, q, line, stokes)
                    if  abs(tc.Coulomb) == abs(tc.Babushkin) == 0.    continue    end
                    # The components are complex in general, since linearly polarized light leaves the excited
                    # ensemble with coherence between sublevels two units apart; both parts are printed.
                    if  abs(tc00.Coulomb) == 0.  ||  abs(tc00.Babushkin) == 0.
                        aCoulomb = ComplexF64(0.);   aBabushkin = ComplexF64(0.)
                    else
                        aCoulomb = tc.Coulomb / tc00.Coulomb;    aBabushkin = tc.Babushkin / tc00.Babushkin
                    end
                    sd = sc * TableStrings.level(k) * TableStrings.level(q) * "   "
                    sd = sd * @sprintf("%.4e %+.4e", real(tc.Coulomb),   imag(tc.Coulomb))     * "  "
                    sd = sd * @sprintf("%.4e %+.4e", real(tc.Babushkin), imag(tc.Babushkin))   * "    "
                    sd = sd * @sprintf("%.4e %+.4e", real(aCoulomb),     imag(aCoulomb))       * "  "
                    sd = sd * @sprintf("%.4e %+.4e", real(aBabushkin),   imag(aBabushkin))     * "    "
                    println(stream, sd)
                end
            end
        end
        println(stream, "  ", TableStrings.hLine(nx))
    end


    if  settings.calcTensors   &&   settings.calcPhotonDm
        stokes = settings.stokes
        println(stream, " ")
        println(stream, "  Reduced density matrix of the fluorescence photons at selected solid angles for the prior excitation by incident plane-wave photons")
        println(stream, "  with given $stokes:")
        println(stream, " ")
        println(stream, "  Not yet implemented !!")
    end

    # HOW FAR THE TWO GAUGES AGREE, printed beside the results they qualify;  the same measure and thresholds
    # PhotoEmission applies, through Basics.gaugeConsistency.  The indicator is free here: the quantity is
    # already held in both gauges, so this only reads what has been computed.
    rows = Tuple{String,Float64,EmProperty}[]
    for  line  in  lines
        label = TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index) * "  " *
                TableStrings.symmetries_if(LevelSymmetry(line.initialLevel.J, line.initialLevel.parity),
                                           LevelSymmetry(line.finalLevel.J, line.finalLevel.parity))
        push!( rows, (label, Defaults.convertUnits("energy: from atomic", line.omega), line.crossSection) )
    end
    Basics.displayGaugeConsistency(stream, rows; caption="photoexcitation cross sections")

    return( nothing )
end


"""
`PhotoExcitation.estimateCrossSection(lines::Array{PhotoExcitation.Line,1}, omega::Float64, gamma::Float64, initialLevel::Level)`
    ... to estimate from lines the total PE cross section for any omega and for initial level. 
        The procedure assumes a Gaussian line shape for each PhotoExcitation.Line with widths gamma and distributes
        the (total cross section according to the line shape within [E_r - 10*gamma, E_r + 10*gamma].
        Other line shapes can be readily implemented; a cross section cs::EmProperty is returned.
"""
function  estimateCrossSection(lines::Array{PhotoExcitation.Line,1}, omega::Float64, gamma::Float64, initialLevel::Level)
    function gaussianDistribution(omega::Float64, Er::Float64, gamma::Float64, gf::Basics.EmProperty)
        # Return zero if outside of interval
        if abs(Er - omega) > 10 * gamma    return(Basics.EmProperty(0.))   end
        # Bring the integrated strength 109.7617 f [Mb eV] back to atomic units.  BOTH conversions have to
        # MULTIPLY: the second one divided instead, which inflated every simulated resonance by exactly
        # 1/(1 eV in a.u.)^2 = 27.2114^2 = 740.46.  The corrected factor equals 2 pi^2 alpha = 0.1440440 to
        # five digits, which is the same constant that underlies the 109.761 Mb eV column of
        # PhotoExcitation.displayCrossSections.
        factor = 109.7617 * Defaults.convertUnits("cross section: from barn to atomic unit", 1.0e6) *
                            Defaults.convertUnits("energy: from eV to atomic", 1.0)
        wa = (Er - omega)^2  +  gamma^2/4
        wa = factor * gamma / (2pi) / wa
        return( wa * gf )
    end
        
    cs = Basics.EmProperty(0.)
    for  line  in  lines
        if  line.initialLevel.index == initialLevel.index  &&  line.initialLevel.energy == initialLevel.energy  
            cs = cs + gaussianDistribution(omega, line.omega, gamma, line.oscStrength)   
        end  
    end
    
    
    return( cs )
end


end # module

