#
println("Ba) Apply & test the dipole, em multipole and momentum-transfer amplitudes.")

if  true
    # Last visit:  25-Dec-2026 (RAISED AS DESIGNED -- stops at FormFactor.amplitude, which refuses on purpose)
    # Last visit:  11-Dec-2026 (RAISED AS DESIGNED -- stops at FormFactor.amplitude, which refuses on purpose)
    # Last reproduced:  11-Dec-2026 (4 of 4 numbers on the claim line below)
    # Last visit:  08-Nov-2026 (RAISED AS DESIGNED -- the module is parked under Rule 13)
    # Last visit:  20-Oct-2026 (RAISED AS DESIGNED -- the module is parked under Rule 13)
    # Last successful:  28-Aug-2026 for the PhotoEmission section, which is what this file is used to check.
    #   REPAIRED TODAY: `PhotoEmission.amplitude` dispatches on a TYPE, not a string, and this file still passed
    #   "absorption". It had therefore been dead with `MethodError: no method matching amplitude(::String, ...)`.
    #   Now `Basics.Absorption()`; note the qualification is needed, the type is not exported into Main.
    #   WHAT IT SHOWS, and it is the reason this file is a good PhotoEmission check: the E1 and M1 amplitudes obey
    #   the parity selection rule EXACTLY, pair by pair. E1 is non-zero only between OPPOSITE parities and M1 only
    #   between the SAME parity, with the other identically 0.0 -- e.g. level 6 (3/2-) <- 1 (1/2+) gives
    #   E1 = -4.2323e-4 with M1 = 0, while 6 (3/2-) <- 2 (1/2-) gives M1 = -1.1860e-6 with E1 = 0.
    #   WHERE THE FILE STOPS CHANGED ON 11-Dec-2026, and it now stops for an honest reason.
    #   `MultipoleMoment.transitionAmplitude` was RETIRED -- parked since 28-Aug-2026, it had never returned a number
    #   (see that module's STATUS block) -- and its section here went with it. So did the
    #   `MultipoleMoment.amplitude(mp, gauge, omega, ...)` section: running the file showed that method did nothing
    #   but DELEGATE to the retired one, so it had never been callable either, and a caller count had wrongly put it
    #   among the live functions. The momentum-transfer `FormFactor.amplitude` section is therefore REACHED for the
    #   first time -- and it REFUSES, by design and correctly, that amplitude being unimplemented where it formerly
    #   returned the constant 4.0 + 5.0im behind a warning. Everything before it runs, so the class of this branch
    #   is RAISED AS DESIGNED rather than a failure.
    # Previously: unknown ...
    # Compute 
    grid = Radial.Grid(true)
    wa = Atomic.Computation(Atomic.Computation(), name="xx", grid=grid, nuclearModel=Nuclear.Model(26.), 
                            configs=[Configuration("1s 2s^2"), Configuration("1s 2s 2p"), Configuration("1s 2p^2")] )

    wxa  = perform(wa; output=true)
    wma  = wxa[ResultKeys.Multiplet]

    flow = 6;    fup = 8;   ilow = 1;   iup = 3
    println("\n\nDipole amplitudes:\n")
    for  finalLevel in wma.levels
        for  initialLevel in wma.levels
            if  flow <= finalLevel.index <= fup   &&    ilow <= initialLevel.index <= iup
                MultipoleMoment.dipoleAmplitude(finalLevel, initialLevel, grid; display=true)
            end
        end
    end


    println("\n\nElectromagnetic multipole-transition (absorption) amplitudes from PhotoEmission.amplitude(..):\n")
    for  finalLevel in wma.levels
        for  initialLevel in wma.levels
            if  flow <= finalLevel.index <= fup   &&    ilow <= initialLevel.index <= iup
                PhotoEmission.amplitude(Basics.Absorption(), E1, Basics.Coulomb,  1.0, finalLevel, initialLevel, grid; display=true)
                PhotoEmission.amplitude(Basics.Absorption(), M1, Basics.Magnetic, 1.0, finalLevel, initialLevel, grid; display=true)
            end
        end
    end


    println("\n\nMomentum transfer amplitudes:\n")
    for  finalLevel in wma.levels
        for  initialLevel in wma.levels
            if  flow <= finalLevel.index <= fup   &&    ilow <= initialLevel.index <= iup
                FormFactor.amplitude(1.0, finalLevel, initialLevel, grid; display=true)
            end
        end
    end
    #
end

