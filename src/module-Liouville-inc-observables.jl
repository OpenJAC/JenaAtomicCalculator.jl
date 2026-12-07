
"""
`Liouville.trapezoid(x::Array{Float64,1}, y::Array{Float64,1})`
    ... integrates the tabulated function y(x) by the trapezoidal rule. A `value::Float64` is returned.

        IT IS THE TRAPEZOIDAL RULE AND NOT SOMETHING BETTER ON PURPOSE. Every integrand in this file is a density-matrix
        element that the propagator produced at ITS own step and that `storeEvery` then thinned, so the sampling is set by
        the evolution rather than by the quadrature. A higher-order rule would claim an accuracy the samples do not carry,
        and the honest check is not a better rule but `Liouville.checkChannelBalance`, which compares one of these
        integrals against a quantity the evolution tracked independently.
"""
function trapezoid(x::Array{Float64,1}, y::Array{Float64,1})
    length(x) == length(y)  ||  error("Liouville.trapezoid(): x has $(length(x)) points and y has $(length(y)).")
    length(x) < 2  &&  return( 0. )
    wa = 0.
    for  i = 1:length(x)-1   wa = wa + 0.5 * (y[i+1] + y[i]) * (x[i+1] - x[i])   end

    return( wa )
end


"""
`Liouville.meanAtomicEnergy(space::Liouville.LevelSpace, rho::Array{ComplexF64,2})`
    ... gives the mean atomic energy Tr(rho H_atom) of the ensemble in Hartree, measured from the lowest atomic state of
        the space as `Liouville.relativeEnergies` measures it. An `energy::Float64` is returned.

        THE LOSS STATE ENTERS AT ZERO ENERGY, which is a bookkeeping choice and not a physical statement. Population that
        has reached the loss state has left the described system -- by autoionization, by photoionization, or by decay to a
        level outside the selection -- and the energy it carried with it is not tracked here. So this quantity is the
        energy of what REMAINS, and the energy that went out through the loss channel appears in the incoherent power of
        `Liouville.absorbedPower` lumped together with the energy radiated spontaneously. Where the two must be separated,
        the loss channel has to be resolved into states that carry their own levels.
"""
function meanAtomicEnergy(space::Liouville.LevelSpace, rho::Array{ComplexF64,2})
    energies = Liouville.relativeEnergies(space)

    return( sum( energies[i] * real(rho[i,i])  for i = 1:length(energies) ) )
end


"""
`Liouville.coherentRhs(rho::Array{ComplexF64,2}, hm::Array{ComplexF64,2})`
    ... gives the coherent part -i[H, rho] of the right-hand side alone, without the incoherent terms that
        `Liouville.lindbladRhs` adds to it. A `drho::Array{ComplexF64,2}` is returned.

        IT EXISTS SO THAT THE TWO HALVES OF THE POWER CAN BE SEPARATED WITHOUT RESTATING THE LINDBLAD ALGEBRA. The
        incoherent part is then obtained as the difference of `lindbladRhs` and this method rather than written out a
        second time, so there is exactly one place where relaxation is implemented and no chance of the two drifting apart.
"""
function coherentRhs(rho::Array{ComplexF64,2}, hm::Array{ComplexF64,2})

    return( -im * (hm * rho - rho * hm) )
end


"""
`Liouville.absorbedPower(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                         rho::Array{ComplexF64,2}, fieldAmplitude::Float64)`
    ... gives the rate at which the mean atomic energy changes at one instant, split into the part driven by the light
        field and the part carried away by relaxation. A `(coherent, incoherent)::Tuple{Float64,Float64}` is returned, both
        in Hartree per atomic unit of time.

        THE SIGN IS THE OBSERVABLE AND IT NEEDS NO CONVENTION. `coherent` is the coherent contribution to d/dt Tr(rho
        H_atom): POSITIVE means the atom is taking energy out of the field, i.e. net absorption, and NEGATIVE means it is
        giving energy to the field, i.e. net STIMULATED EMISSION. Nothing here had to be normalised or calibrated to make
        that true -- it follows from the Hamiltonian and the density matrix alone, which is why this is the route to the
        stimulated signal rather than a rate coefficient fitted to a limit.

        AND IT IS THE COHERENCES THAT CARRY IT, WHICH IS THE WHOLE POINT. Only the off-diagonal part of H contributes:
        Tr([H_atom, rho] H_atom) vanishes identically by cyclic invariance, so the full H may be used here and the diagonal
        drops out of its own accord. What is left is a sum over pairs of the product of a coupling and a COHERENCE, and it
        changes sign with the phase of that coherence relative to the field. A rate equation, having eliminated the
        coherences, cannot represent either the sign change or the oscillation -- which is exactly the regime
        `Liouville.reportFieldRegime` warns about.

        AND IT IS AN OBSERVABLE OF THE MODEL AS BUILT, WHICH TODAY HAS NO CARRIER FREQUENCY IN IT. `Liouville.hamiltonian`
        carries the bare relative energies on its diagonal and a slowly varying envelope off it, so the field it describes
        is quasi-static and what this method returns is the energy exchanged with a quasi-static field -- correct for that
        model, but NOT the near-resonant stimulated exchange, which is the case a soft-X-ray FEL presents. Until a carrier
        is present, read the sign, the shape and the internal checks of this quantity and do not quote its magnitude as a
        stimulated emission yield. See the open points listed at `Liouville.propagate`.

        `incoherent` is the remainder, d/dt Tr(rho H_atom) minus `coherent`. It is the energy leaving the ensemble through
        spontaneous decay and through the loss channel together; see `Liouville.meanAtomicEnergy` for why those two cannot
        be separated while the loss channel carries no level of its own.
"""
function absorbedPower(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                       rho::Array{ComplexF64,2}, fieldAmplitude::Float64)

    return( Liouville.absorbedPower(space, relax, Liouville.hamiltonian(space, cm, fieldAmplitude), rho) )
end


"""
`Liouville.absorbedPower(space::Liouville.LevelSpace, relax::Liouville.Relaxation, hm::Array{ComplexF64,2},
                         rho::Array{ComplexF64,2})`
    ... as the field-amplitude method of the same name, but taking the Hamiltonian itself rather than building a
        lab-frame one. A `(coherent, incoherent)::Tuple{Float64,Float64}` pair is returned, in Hartree per atomic unit of
        time.

        THIS IS THE PRIMARY METHOD AND THE REASON IS A FRAME, NOT A CONVENIENCE. A rotating-frame evolution produces a
        density matrix whose coherences carry frame phases, and pairing it with a LAB-frame Hamiltonian -- which is what
        the field-amplitude method builds -- gives a wrong power with nothing to show it. Taking the Hamiltonian as an
        argument means the caller cannot pair the two from different frames by accident: whatever H drove the evolution
        is the H that computes its power. `Liouville.hamiltonianHistory` forms the series for a rotating-frame run.
"""
function absorbedPower(space::Liouville.LevelSpace, relax::Liouville.Relaxation, hm::Array{ComplexF64,2},
                       rho::Array{ComplexF64,2})
    energies = Liouville.relativeEnergies(space)
    dCoh     = Liouville.coherentRhs(rho, hm)
    dTot     = Liouville.lindbladRhs(rho, hm, space, relax)
    pCoh     = sum( energies[i] * real(dCoh[i,i])              for i = 1:length(energies) )
    pTot     = sum( energies[i] * real(dTot[i,i])              for i = 1:length(energies) )

    return( (pCoh, pTot - pCoh) )
end


"""
`Liouville.hamiltonianHistory(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                              cm::Liouville.CouplingMatrix, frame::Liouville.RotatingFrame,
                              pulses::Vector{Pulse.AbstractPulse})`
    ... gives the rotating-frame Hamiltonian at every stored time of the evolution, rebuilt from the same frame and
        pulses the propagation used. An `hms::Array{Array{ComplexF64,2},1}` is returned, aligned with `result.times`.
"""
function hamiltonianHistory(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                            cm::Liouville.CouplingMatrix, frame::Liouville.RotatingFrame,
                            pulses::Vector{Pulse.AbstractPulse})

    return( [ Liouville.hamiltonian(space, cm, frame, Liouville.pairEnvelopes(space, frame, pulses, t))
              for t in result.times ] )
end


"""
`Liouville.absorbedPowerHistory(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                                relax::Liouville.Relaxation, hms::Array{Array{ComplexF64,2},1})`
    ... evaluates `Liouville.absorbedPower` at every stored time, pairing each density matrix with the Hamiltonian that
        drove it. A `(coherent, incoherent)::Tuple{Array{Float64,1},Array{Float64,1}}` pair of time series is returned.
        It is the method to use after a ROTATING-FRAME propagation.
"""
function absorbedPowerHistory(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                              relax::Liouville.Relaxation, hms::Array{Array{ComplexF64,2},1})
    nt = length(result.times)
    length(hms) == nt  ||
        error("Liouville.absorbedPowerHistory(): $(length(hms)) Hamiltonian(s) for $nt stored time(s).")
    pCoh = zeros(nt);    pInc = zeros(nt)
    for  i = 1:nt
        pCoh[i], pInc[i] = Liouville.absorbedPower(space, relax, hms[i], result.matrices[i])
    end

    return( (pCoh, pInc) )
end


"""
`Liouville.checkEnergyBalance(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                              relax::Liouville.Relaxation, hms::Array{Array{ComplexF64,2},1})`
    ... as the field-series method of the same name, pairing each density matrix with the Hamiltonian that drove it, so
        that the exact identity is tested in whichever frame the evolution ran. A `deviation::Float64` is returned.
"""
function checkEnergyBalance(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                            relax::Liouville.Relaxation, hms::Array{Array{ComplexF64,2},1})
    length(result.times) < 2  &&  return( 0. )
    pCoh, pInc = Liouville.absorbedPowerHistory(result, space, relax, hms)
    integrated = Liouville.trapezoid(result.times, pCoh .+ pInc)
    direct     = Liouville.meanAtomicEnergy(space, result.matrices[end]) -
                 Liouville.meanAtomicEnergy(space, result.matrices[1])
    sloshed = Liouville.trapezoid(result.times, abs.(pCoh .+ pInc))
    scale   = max(abs(integrated), abs(direct), sloshed)
    scale == 0.  &&  return( 0. )

    return( abs(integrated - direct) / scale )
end


"""
`Liouville.photonFlux(space::Liouville.LevelSpace, frame::Liouville.RotatingFrame, hm::Array{ComplexF64,2},
                      rho::Array{ComplexF64,2}, nPulses::Int64)`
    ... gives the rate at which photons are taken OUT of each pulse at one instant, one entry per pulse, by summing the
        net upward population current over the pairs that pulse drives. A `flux::Array{Float64,1}` of length `nPulses`
        is returned, in photons per atom per atomic unit of time; a negative entry means net stimulated EMISSION into
        that pulse.

        IN A ROTATING FRAME THE PHOTON COUNT IS THE RIGHT OBSERVABLE AND THE ENERGY IS NOT, which is why this sits beside
        `Liouville.absorbedPower` rather than inside it. One upward transition on a driven pair removes exactly one
        photon of the DRIVING frequency from that pulse, whatever the pair's own transition energy is -- so off resonance
        the atom's energy changes by E_u - E_l while the field loses omega, and the two are simply different quantities.
        With several pulses they are not even the same count: a two-colour scheme gains photons in one colour and loses
        them in the other, which a single energy figure averages into one number and destroys.

        THE CURRENT IS 2 Im(H_ul rho_lu) AND IT IS THE COHERENCE THAT CARRIES IT. That expression is the diagonal of
        -i[H, rho] restricted to one pair, i.e. exactly the population current the coherent evolution drives, so this
        method and the evolution cannot disagree about where population goes. It also inherits its sign from the phase of
        the coherence, which is what makes emission and absorption two directions of one coupling rather than two
        processes.
"""
function photonFlux(space::Liouville.LevelSpace, frame::Liouville.RotatingFrame, hm::Array{ComplexF64,2},
                    rho::Array{ComplexF64,2}, nPulses::Int64)
    nPulses >= 1  ||  error("Liouville.photonFlux(): nPulses = $nPulses; at least one pulse is needed.")
    dim      = Liouville.dimension(space);    flux = zeros(nPulses)
    energies = Liouville.relativeEnergies(space)
    for  i = 1:dim,  j = 1:dim
        i < j  &&  frame.drivenBy[i,j] != 0  ||  continue
        up, lo = energies[i] > energies[j] ? (i, j) : (j, i)
        p      = frame.drivenBy[i,j]
        p <= nPulses  ||  error("Liouville.photonFlux(): the frame names pulse $p but only $nPulses were given.")
        flux[p] = flux[p] + 2 * imag( hm[up,lo] * rho[lo,up] )
    end

    return( flux )
end


"""
`Liouville.photonYield(result::Liouville.EvolutionResult, space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix,
                       frame::Liouville.RotatingFrame, pulses::Vector{Pulse.AbstractPulse})`
    ... gives the net number of photons each pulse has GAINED over the whole stored evolution, one entry per pulse, as
        minus the time integral of `Liouville.photonFlux`. A `yields::Array{Float64,1}` is returned, per atom.

        POSITIVE IS NET STIMULATED EMISSION INTO THAT PULSE -- GAIN -- AND NEGATIVE IS NET ABSORPTION FROM IT. For a
        two-colour scheme the two entries are the observable: a stimulated Raman process takes a photon from the pump and
        puts one into the probe, so the yields come out with opposite signs and comparable magnitude, and their SUM is
        close to zero while neither of them is. That is a fact about the process that no single energy figure carries.

        THE INTEGRAL RUNS OVER THE STORED TIMES ONLY, so a run thinned by a large `storeEvery` integrates a coarsely
        sampled oscillation; keep it at 1 when this quantity is wanted. In the rotating frame the thing being sampled is
        the Rabi oscillation rather than the optical carrier, which is what makes the record affordable at all.
"""
function photonYield(result::Liouville.EvolutionResult, space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix,
                     frame::Liouville.RotatingFrame, pulses::Vector{Pulse.AbstractPulse})
    hms  = Liouville.hamiltonianHistory(result, space, cm, frame, pulses)
    np   = length(pulses)
    flux = zeros(length(result.times), np)
    for  k = 1:length(result.times)
        flux[k, :] = Liouville.photonFlux(space, frame, hms[k], result.matrices[k], np)
    end

    return( [ -Liouville.trapezoid(result.times, flux[:, p])  for p = 1:np ] )
end


"""
`Liouville.fieldHistory(result::Liouville.EvolutionResult, pulses::Vector{Pulse.AbstractPulse})`
    ... gives the field amplitude at every stored time of the evolution, as `Liouville.determineLightField` forms it from
        the given pulses. A `fields::Array{Float64,1}` is returned, aligned with `result.times`.

        THE FIELD IS RECOMPUTED RATHER THAN STORED, through the same call the propagator used, so the two cannot disagree
        and `Liouville.EvolutionResult` stays what it is: the density matrix and its invariants, with nothing in it that
        depends on how the field was described. It is a method of its own so that every observable below can take a FIELD
        SERIES and none of them has to know what a pulse is -- which is what lets a constant field, the only case with
        closed-form solutions to test against, be handed in directly.
"""
function fieldHistory(result::Liouville.EvolutionResult, pulses::Vector{Pulse.AbstractPulse})

    return( [ Liouville.determineLightField(pulses, t)  for t in result.times ] )
end


"""
`Liouville.absorbedPowerHistory(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                                cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                                fields::Array{Float64,1})`
    ... evaluates `Liouville.absorbedPower` at every stored time of the evolution, at the field given there. A
        `(coherent, incoherent)::Tuple{Array{Float64,1},Array{Float64,1}}` pair of time series is returned, aligned with
        `result.times`.
"""
function absorbedPowerHistory(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                              cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                              fields::Array{Float64,1})
    nt = length(result.times)
    length(fields) == nt  ||
        error("Liouville.absorbedPowerHistory(): $(length(fields)) field value(s) for $nt stored time(s). One field per "  *
              "stored time is needed; Liouville.fieldHistory forms them from a pulse sequence.")
    pCoh = zeros(nt);    pInc = zeros(nt)
    for  i = 1:nt
        pCoh[i], pInc[i] = Liouville.absorbedPower(space, cm, relax, result.matrices[i], fields[i])
    end

    return( (pCoh, pInc) )
end


"""
`Liouville.absorbedPowerHistory(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                                cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                                pulses::Vector{Pulse.AbstractPulse})`
    ... evaluates `Liouville.absorbedPower` at every stored time of the evolution, at the field that the given pulse
        sequence produces there. A `(coherent, incoherent)::Tuple{Array{Float64,1},Array{Float64,1}}` pair of time series
        is returned, aligned with `result.times`. It is `Liouville.fieldHistory` followed by the field-series method of the
        same name, and exists so that a pulse-driven run needs no intermediate variable.
"""
function absorbedPowerHistory(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                              cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                              pulses::Vector{Pulse.AbstractPulse})

    return( Liouville.absorbedPowerHistory(result, space, cm, relax, Liouville.fieldHistory(result, pulses)) )
end


"""
`Liouville.stimulatedPhotonYield(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                                 cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                                 fields::Array{Float64,1}, omega::Float64)`
    ... gives the net number of photons that the atom has added to the driving mode over the whole stored evolution, i.e.
        minus the time integral of the coherent power divided by the photon energy. A `yield::Float64` is returned, per
        atom.

        POSITIVE IS NET STIMULATED EMISSION -- GAIN -- AND NEGATIVE IS NET ABSORPTION. The sign is inherited from
        `Liouville.absorbedPower` and inverted once here, because the quantity a stimulated-emission problem asks for is
        what the FIELD gained rather than what the atom gained.

        `omega` IS AN ARGUMENT AND NOT TAKEN FROM THE PULSE, DELIBERATELY. Dividing an energy by a photon energy is only a
        photon count if every quantum exchanged had that energy. With one near-resonant pulse and one coupled pair that is
        true to the detuning; with two pulses, or with several pairs driven at once, the division is an approximation whose
        quality the caller is in a position to judge and this method is not. Passing the frequency explicitly is what makes
        that assumption visible at the call site.

        THE INTEGRAL RUNS OVER THE STORED TIMES ONLY. A run thinned by a large `storeEvery` integrates a coarsely sampled
        oscillation, and in the strong-field regime the coherent power oscillates at the Rabi frequency -- so a yield
        computed from a sparse record can be wrong by more than its own magnitude without anything looking amiss. Keep
        `storeEvery` at 1 when this quantity is wanted.
"""
function stimulatedPhotonYield(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                               cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                               fields::Array{Float64,1}, omega::Float64)
    omega > 0.  ||  error("Liouville.stimulatedPhotonYield(): a positive photon energy is required, got omega = $omega.")
    pCoh, pInc = Liouville.absorbedPowerHistory(result, space, cm, relax, fields)

    return( -Liouville.trapezoid(result.times, pCoh) / omega )
end


"""
`Liouville.stimulatedPhotonYield(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                                 cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                                 pulses::Vector{Pulse.AbstractPulse}, omega::Float64)`
    ... as the field-series method of the same name, for a run driven by a pulse sequence rather than by a field series
        supplied directly. A `yield::Float64` is returned, positive for net stimulated emission.
"""
function stimulatedPhotonYield(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                               cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                               pulses::Vector{Pulse.AbstractPulse}, omega::Float64)

    return( Liouville.stimulatedPhotonYield(result, space, cm, relax,
                                            Liouville.fieldHistory(result, pulses), omega) )
end


"""
`Liouville.fluorescenceYield(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                             relax::Liouville.Relaxation, upper::Int64, lower::Int64)`
    ... gives the number of photons per atom emitted SPONTANEOUSLY on the given channel over the stored evolution, i.e. the
        time integral of A(upper -> lower) times the population of the upper state. A `yield::Float64` is returned.

        THIS ONE REALLY IS A RATE TIMES A POPULATION, AND THE CONTRAST WITH `Liouville.stimulatedPhotonYield` IS THE
        PHYSICS. Spontaneous emission is driven by the vacuum field, which is weak by construction and cannot be saturated,
        so the coherence it would build is negligible and the population alone determines the yield. The stimulated channel
        is the opposite case: there the field is strong, the coherence is the observable, and no rate exists. The two
        methods therefore look nothing alike on purpose, and a reader who finds that surprising has found the point.
"""
function fluorescenceYield(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                           relax::Liouville.Relaxation, upper::Int64, lower::Int64)
    a = relax.spontaneous[upper, lower]
    a == 0.  &&  return( 0. )
    pops = [ real(m[upper,upper])  for m in result.matrices ]

    return( a * Liouville.trapezoid(result.times, pops) )
end


"""
`Liouville.lossYield(result::Liouville.EvolutionResult, space::Liouville.LevelSpace)`
    ... gives the fraction of the ensemble that has left the working level space by the last stored time, i.e. the
        population of the loss state. A `yield::Float64` is returned, and 0 if the space carries no loss state.
"""
function lossYield(result::Liouville.EvolutionResult, space::Liouville.LevelSpace)
    space.lossIndex > 0  ||  return( 0. )
    isempty(result.matrices)  &&  return( 0. )

    return( real(result.matrices[end][space.lossIndex, space.lossIndex]) )
end


"""
`Liouville.channelYields(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                         relax::Liouville.Relaxation)`
    ... collects every yield the evolution produced: one entry per spontaneous channel inside the space, one for the loss
        channel, and one for the population left in each atomic state at the last stored time. A
        `(labels, yields)::Tuple{Array{String,1},Array{Float64,1}}` pair is returned, in that order.

        THE LEFTOVER POPULATIONS ARE INCLUDED BECAUSE THE YIELDS ALONE DO NOT CLOSE. A run stopped while population is
        still in an excited state has photons that were never emitted, and a table of channels that omits what is still
        there invites a reader to normalise the yields to one -- which is right only for an evolution carried to
        completion. Listing both makes the question visible instead of answering it wrongly.
"""
function channelYields(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                       relax::Liouville.Relaxation)
    labels = String[];    yields = Float64[]
    dim    = Liouville.dimension(space)
    for  i = 1:dim,  j = 1:dim
        relax.spontaneous[i,j] == 0.  &&  continue
        push!( labels, "A( " * space.states[i].notation * " -> " * space.states[j].notation * " )" )
        push!( yields, Liouville.fluorescenceYield(result, space, relax, i, j) )
    end
    if  space.lossIndex > 0
        push!( labels, "loss channel" );    push!( yields, Liouville.lossYield(result, space) )
    end
    for  st  in  space.states
        st.isLoss  &&  continue
        push!( labels, "left in " * st.notation )
        push!( yields, isempty(result.matrices) ? 0. : real(result.matrices[end][st.index, st.index]) )
    end

    return( (labels, yields) )
end


"""
`Liouville.checkChannelBalance(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                               relax::Liouville.Relaxation)`
    ... compares the population of the loss state at the last stored time with the time integral of the loss flux into it,
        and gives their difference relative to the larger of the two. A `deviation::Float64` is returned, or 0 if the space
        carries no loss state or no loss rate.

        THIS IS THE ONE CHECK IN THIS FILE THAT CAN ACTUALLY FAIL, AND THAT IS WHY IT IS HERE. The yields above are
        quadratures over a record the propagator thinned, so nothing about them is self-validating; the loss population, by
        contrast, was accumulated by the integrator step by step at its OWN step size. The two compute the same number by
        different routes, so a disagreement localises the fault: it means the stored record is too sparse for the
        quadratures -- raise `storeEvery` to 1 -- or that the step itself is too large, which `result.worstTrace` would
        also show.

        WHAT IT WOULD MISS: it tests the SAMPLING of the integrals, not their formulae. A wrong Einstein A in
        `relax.spontaneous` would move `Liouville.fluorescenceYield` and leave this check at zero, since the loss channel
        does not read the spontaneous rates at all. For that, the branching ratio against A/(A+loss) is the test, and it is
        the third of the analytic checks that `examples/example-La.jl` branch (c) already carries.
"""
function checkChannelBalance(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                             relax::Liouville.Relaxation)
    space.lossIndex > 0  ||  return( 0. )
    dim  = Liouville.dimension(space)
    flux = zeros(length(result.times))
    for  i = 1:dim
        relax.loss[i] == 0.  &&  continue
        for  k = 1:length(result.times)   flux[k] = flux[k] + relax.loss[i] * real(result.matrices[k][i,i])   end
    end
    all(iszero, flux)  &&  return( 0. )
    integrated = Liouville.trapezoid(result.times, flux)
    accumulated = Liouville.lossYield(result, space)
    scale = max(abs(integrated), abs(accumulated))
    scale == 0.  &&  return( 0. )

    return( abs(integrated - accumulated) / scale )
end


"""
`Liouville.checkEnergyBalance(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                              cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                              fields::Array{Float64,1})`
    ... compares the change of the mean atomic energy between the first and the last stored time with the time integral of
        the total power, coherent plus incoherent, and gives their difference relative to the larger of the two. A
        `deviation::Float64` is returned.

        IT TESTS THE POWER EXPRESSIONS AND THE INTEGRATOR TOGETHER, which is what makes it worth having. d/dt Tr(rho
        H_atom) = Tr(drho/dt H_atom) is an exact identity for a constant H_atom, whatever the Hamiltonian and whatever the
        relaxation, so no physics input can make it fail: a non-zero deviation means either that the split into coherent
        and incoherent power in `Liouville.absorbedPower` does not add up to the full right-hand side, or that the record
        is too sparse to integrate. It is therefore a direct test of the quantity the stimulated yield is built on.

        THE DEVIATION IS NORMALISED BY THE ENERGY THAT MOVED, NOT BY THE ENERGY THAT NET CHANGED, and that matters more
        than it sounds. A closed system driven over a whole number of Rabi periods returns to where it started, so both
        sides of the identity are legitimately ZERO -- and a quotient taken against them reports a large relative error
        for a perfectly healthy run. Measured on Li 2s-2p over 20 Rabi periods, the earlier normalisation gave 2.4e-05
        where the quadrature was in fact accurate to one part in 1e9 of the energy actually exchanged. So the scale used
        here is the time integral of |power|, which vanishes only when nothing happened at all.

        WHAT IT WOULD MISS: it is insensitive to an error SHARED by the power and the evolution. Both read the same
        `Liouville.hamiltonian`, so a wrong coupling matrix or a wrong field amplitude moves the two sides together and
        this check stays at zero. The magnitude of the coupling is fixed elsewhere -- by the line strength, and ultimately
        by the weak-field comparison against the Einstein B that JAC's own A implies, which is not yet run.
"""
function checkEnergyBalance(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                            cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                            fields::Array{Float64,1})
    length(result.times) < 2  &&  return( 0. )
    pCoh, pInc = Liouville.absorbedPowerHistory(result, space, cm, relax, fields)
    integrated = Liouville.trapezoid(result.times, pCoh .+ pInc)
    direct     = Liouville.meanAtomicEnergy(space, result.matrices[end]) -
                 Liouville.meanAtomicEnergy(space, result.matrices[1])
    sloshed = Liouville.trapezoid(result.times, abs.(pCoh .+ pInc))
    scale   = max(abs(integrated), abs(direct), sloshed)
    scale == 0.  &&  return( 0. )

    return( abs(integrated - direct) / scale )
end


"""
`Liouville.checkEnergyBalance(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                              cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                              pulses::Vector{Pulse.AbstractPulse})`
    ... as the field-series method of the same name, for a run driven by a pulse sequence. A `deviation::Float64` is
        returned.
"""
function checkEnergyBalance(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                            cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                            pulses::Vector{Pulse.AbstractPulse})

    return( Liouville.checkEnergyBalance(result, space, cm, relax, Liouville.fieldHistory(result, pulses)) )
end


"""
`Liouville.inducedDipole(result::Liouville.EvolutionResult, cm::Liouville.CouplingMatrix)`
    ... gives the expectation value of the dipole operator, Tr(rho d), at every stored time. A
        `dipole::Array{Float64,1}` is returned, in atomic units and aligned with `result.times`.

        IT IS REAL BY CONSTRUCTION AND NOT BY ROUNDING. The effective dipole matrix is real and symmetric and rho is
        hermitian, so Tr(rho d) is real exactly; the imaginary part is discarded here without a tolerance because it is
        identically zero for any admissible rho. Should it ever not be, `Liouville.checkDensityMatrix`'s hermiticity figure
        is where that shows, and it is measured at every step of the evolution rather than here.

        THIS IS THE RADIATING QUANTITY, and it is the off-diagonal part of rho that produces it: a population by itself has
        no dipole, so a stationary ensemble does not radiate however excited it is. The time series returned here is
        therefore the source term of any emission or absorption spectrum, which `Liouville.dipoleSpectrum` forms from it.
"""
function inducedDipole(result::Liouville.EvolutionResult, cm::Liouville.CouplingMatrix)
    nt = length(result.times);    dip = zeros(nt)
    for  k = 1:nt
        dip[k] = real( sum( cm.dipoles[i,j] * result.matrices[k][j,i]  for i = 1:size(cm.dipoles,1),
                                                                           j = 1:size(cm.dipoles,2) ) )
    end

    return( dip )
end


"""
`Liouville.dipoleSpectrum(result::Liouville.EvolutionResult, space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix)`
    ... forms the discrete Fourier transform of the induced dipole over the stored record, i.e. the spectral content of
        what the ensemble radiates and absorbs. A `(frequencies, amplitudes)::Tuple{Array{Float64,1},Array{ComplexF64,1}}`
        pair is returned, the frequencies in Hartree and running from 0 to the Nyquist frequency.

        THE TRANSFORM IS AN O(N^2) SUM AND NOT AN FFT, deliberately: the stored record of an evolution is a few thousand
        points at most, the sum is milliseconds, and adding an FFT dependency to JAC for it would not be repaid. If a
        record ever grows large enough for this to matter, that is a sign that `storeEvery` is being used as a substitute
        for a longer step.

        TWO THINGS DECIDE WHETHER THE RESULT MEANS ANYTHING, AND THEY ARE TREATED DIFFERENTLY ON PURPOSE. The sampling
        interval must resolve the fastest oscillation in the space, or the spectrum is ALIASED -- a line appears at a
        frequency nothing in the system has -- and that is not a judgement a caller can make afterwards, so a record whose
        Nyquist frequency falls below the largest transition energy is REFUSED here. The length of the record, by contrast,
        sets the frequency resolution: a window shorter than the slowest coherence decay broadens every line by its own
        inverse, which is a loss of resolution rather than a wrong answer, so it is reported by
        `Liouville.reportObservables` and left to the caller.

        WHAT THE ALIASING GUARD WOULD MISS, since a guard that cannot fail in the interesting case is decoration: it
        tests the LEVEL SPLITTINGS, which are field-independent and known here, and the dipole does not oscillate at a
        splitting but at the generalised Rabi frequency sqrt(Delta^2 + 4V^2). At a field strong enough for V to exceed
        Delta that is the larger quantity -- measured on Li 2s-2p at E0 = 0.5 a.u. it is 1.7599 Ha against a splitting of
        0.0691, a factor of 25 -- and a record that passes this guard can still alias the line it was taken for. The
        field is not an argument here, so the caller carries that one: resolve 2pi/sqrt(Delta^2 + 4V^2), which
        `Liouville.suggestTimeStep` already does from the field it is given.

        AND THE RECORD MUST BE UNIFORMLY SAMPLED, which `Liouville.propagate` does not guarantee: its last step is
        shortened to land exactly on tStop. A non-uniform record is refused rather than interpolated, since interpolating
        a sampled oscillation is how an artefact gets introduced at precisely the frequency being measured.
"""
function dipoleSpectrum(result::Liouville.EvolutionResult, space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix)
    nt = length(result.times)
    nt > 3  ||  error("Liouville.dipoleSpectrum(): $nt stored time(s) is not a record a transform can be taken of.")
    dt   = result.times[2] - result.times[1]
    devs = [ abs((result.times[k+1] - result.times[k]) - dt)  for k = 1:nt-1 ]
    maximum(devs) <= 1.0e-8 * dt  ||
        error("Liouville.dipoleSpectrum(): the stored times are not uniformly spaced (worst departure "            *
              "$(maximum(devs)) against a step of $dt). Liouville.propagate shortens its LAST step to land on "    *
              "tStop, so choose tStop as tStart plus a whole multiple of dt*storeEvery, or drop the last stored "  *
              "point. The record is not interpolated here, because interpolating a sampled oscillation introduces "  *
              "an artefact at the frequency being measured.")

    nyquist  = pi / dt
    energies = Liouville.relativeEnergies(space)
    maxSplit = 0.
    for  i = 1:length(energies),  j = 1:length(energies)
        i < j  ||  continue
        maxSplit = max(maxSplit, abs(energies[i] - energies[j]))
    end
    maxSplit <= nyquist  ||
        error("Liouville.dipoleSpectrum(): the record is ALIASED. Its Nyquist frequency is $nyquist Ha while the level "    *
              "space carries a splitting of $maxSplit Ha, so an oscillation the ensemble really has would appear in the "  *
              "transform at a frequency nothing in the system possesses. Reduce dt by a factor of at least "               *
              "$(ceil(maxSplit/nyquist)), or storeEvery by the same, and propagate again.")
    dip = Liouville.inducedDipole(result, cm)
    nf  = div(nt, 2) + 1
    freq = [ 2pi * (k-1) / (nt * dt)  for k = 1:nf ]
    amps = zeros(ComplexF64, nf)
    for  k = 1:nf,  n = 1:nt
        amps[k] = amps[k] + dip[n] * exp(-im * freq[k] * result.times[n])
    end
    amps = amps * dt

    return( (freq, amps) )
end


"""
`Liouville.requireMResolution(space::Liouville.LevelSpace, observable::String)`
    ... refuses the named observable when the level space is only J-resolved, and otherwise returns nothing. Every angular
        or polarization observable must call it before computing anything.

        IT IS A GUARD AND NOT A FORMALITY, BECAUSE THE WRONG ANSWER HERE LOOKS ENTIRELY HEALTHY. In a J-resolved space one
        state is one level and the magnetic sublevels are summed over from the start, so an alignment parameter, an angular
        distribution, a Stokes parameter or the interference between Raman pathways of different M are not approximated
        badly -- the information they are made of is absent. A method that averaged over M and returned a number would
        return an isotropic distribution and a vanishing alignment for every case, which is a plausible-looking result and
        indistinguishable from a physical one. So those observables raise here until the space is m-resolved, and
        `Liouville.LevelSpace.isJResolved` is the flag they test.
"""
function requireMResolution(space::Liouville.LevelSpace, observable::String)
    space.isJResolved  &&
        error("Liouville.requireMResolution(): '$observable' cannot be formed from a J-RESOLVED level space. One state "   *
              "here is one atomic level, with the magnetic sublevels summed over, so the angular information this "        *
              "observable is made of is not present -- an M-average would return an isotropic distribution and a zero "    *
              "alignment for every case, which is why this raises instead of returning a number. An m-resolved level "     *
              "space is needed; see Liouville.buildLevelSpace.")

    return( nothing )
end


"""
`Liouville.reportObservables(stream::IO, result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                             cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                             pulses::Vector{Pulse.AbstractPulse}, omega::Float64)`
    ... prints what one evolution produced: the yields channel by channel, the net stimulated photon yield with its sign
        spelled out, the two internal consistency checks, and the spectral resolution the record supports. Nothing is
        returned.

        IT PRINTS THE CHECKS BESIDE THE RESULTS RATHER THAN BELOW THEM, so that a yield cannot be read without the figure
        that says whether the record it came from was sampled well enough to carry it.
"""
function reportObservables(stream::IO, result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                           cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                           pulses::Vector{Pulse.AbstractPulse}, omega::Float64)
    nx = 96
    println(stream, " ")
    println(stream, "  Observables of the Liouville evolution over t = $(result.times[1]) ... $(result.times[end]) a.u., "  *
                    "$(length(result.times)) stored point(s):")
    println(stream, " ")
    labels, yields = Liouville.channelYields(result, space, relax)
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(46, "channel or state"; na=2) * TableStrings.center(22, "yield per atom"; na=2)
    println(stream, sa);    println(stream, "  ", TableStrings.hLine(nx))
    for  k = 1:length(labels)
        println(stream, "  " * TableStrings.center(46, labels[k]; na=2) *
                               TableStrings.center(22, @sprintf("%.6e", yields[k]); na=2))
    end
    println(stream, "  ", TableStrings.hLine(nx))

    stim = Liouville.stimulatedPhotonYield(result, space, cm, relax, pulses, omega)
    pCoh, pInc = Liouville.absorbedPowerHistory(result, space, cm, relax, pulses)
    println(stream, " ")
    @printf(stream, "  net photons added to the driving mode   = %+.6e per atom   (positive = stimulated EMISSION/gain,\n", stim)
    println(stream, "                                                                        negative = net absorption)")
    @printf(stream, "  energy taken from the field             = %+.6e Ha per atom\n", -stim * omega)
    @printf(stream, "  largest |coherent power| along the run  =  %.6e Ha/a.u.\n", maximum(abs, pCoh))
    @printf(stream, "  largest |incoherent power| along the run=  %.6e Ha/a.u.\n", maximum(abs, pInc))
    println(stream, " ")
    @printf(stream, "  CHECK  energy balance, relative         =  %.2e   (exact identity; power split and sampling)\n",
            Liouville.checkEnergyBalance(result, space, cm, relax, pulses))
    @printf(stream, "  CHECK  loss channel, relative           =  %.2e   (quadrature vs the integrator's own sum)\n",
            Liouville.checkChannelBalance(result, space, relax))
    @printf(stream, "  worst |Tr rho - 1| during the run       =  %.2e\n", result.worstTrace)
    if  length(result.times) > 3
        dt = result.times[2] - result.times[1]
        @printf(stream, "\n  spectral resolution of this record      =  %.4e Ha   over a window of %.4e a.u.\n",
                2pi / (result.times[end] - result.times[1]), result.times[end] - result.times[1])
        @printf(stream, "  Nyquist frequency of this record        =  %.4e Ha   (a transition above this would alias)\n",
                pi / dt)
    end
    println(stream, " ")
    println(stream, "  NOT AVAILABLE from a J-resolved space:  alignment, angular distributions, Stokes parameters, and")
    println(stream, "  any interference between pathways of different M.  Liouville.requireMResolution refuses them.")
    println(stream, " ")
    println(stream, "  AND THE FIELD MODEL HAS NO CARRIER FREQUENCY YET:  the diagonal carries bare level energies and the")
    println(stream, "  coupling a slowly varying envelope, so the exchange above is with a QUASI-STATIC field.  Read its")
    println(stream, "  sign, shape and checks;  do not quote its magnitude as a near-resonant stimulated yield.  The open")
    println(stream, "  points, and the choice between an explicit carrier and a rotating frame, are listed at propagate().")

    return( nothing )
end
