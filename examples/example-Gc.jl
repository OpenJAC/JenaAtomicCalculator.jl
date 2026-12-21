#
println("Gc) Symbolic simplification of recoupling coefficients by means of sum rules.")


using SymEngine
j1  = Basic(:j1);    j2  = Basic(:j2);    j3  = Basic(:j3);    j4  = Basic(:j4);    j5  = Basic(:j5)
j6  = Basic(:j6);    j7  = Basic(:j7);    j8  = Basic(:j8);    j9  = Basic(:j9);    j10 = Basic(:j10)
j11 = Basic(:j11);   j12 = Basic(:j12);   j13 = Basic(:j13);   j14 = Basic(:j14);   j15 = Basic(:j15)
j16 = Basic(:j16);   j17 = Basic(:j17);   j18 = Basic(:j18);   j19 = Basic(:j19);   j20 = Basic(:j20)
j21 = Basic(:j21);   j22 = Basic(:j22);   j23 = Basic(:j23);   j24 = Basic(:j24);   j25 = Basic(:j25)

L1  = Basic(:L1);    L2  = Basic(:L2);    L3  = Basic(:L3);    L12 = Basic(:L12);    L123 = Basic(:L123);   
S1  = Basic(:S1);    S2  = Basic(:S2);    S3  = Basic(:S3);    S12 = Basic(:S12);    S123 = Basic(:S123);
T1  = Basic(:T1);    T2  = Basic(:T2);    T3  = Basic(:T3);    T12 = Basic(:T12)
Jm1 = Basic(:Jm1);   Jp1 = Basic(:Jp1);   J1  = Basic(:J1);    Jm2 = Basic(:Jm2);   Jp2 = Basic(:Jp2);   J2  = Basic(:J2)
Jm3 = Basic(:Jm3);   Jp3 = Basic(:Jp3);   J3  = Basic(:J3);    J12 = Basic(:J12)
Xp1 = Basic(:Xp1);   Xm2 = Basic(:Xm2);   Xp2 = Basic(:Xp2);   Xm3 = Basic(:Xm3);   Xp3 = Basic(:Xp3);
J   = Basic(:J)

if  false
    # Last visit:  07-Nov-2026
    # Last visit:  16-Oct-2026
    # Last visit:  21-Dec-2026
    # Last successful:  21-Dec-2026   -- a tree recoupled with ITSELF returns delta(j1, j2, j3) alone -- weight 1, phase 0, no Wigner symbol
    #                                    and no summation left: unity on the triangle, zero off it
    # Compute 
    leftCsq  = RacahAlgebra.Csq( j1, j2, j3)
    wa       = RacahAlgebra.evaluate(leftCsq, leftCsq)   
    #
elseif false
    # Last visit:  21-Dec-2026
    # Last successful:  21-Dec-2026   -- the textbook (j1 j2) j3 <-> j1 (j2 j3): agrees with a Clebsch-Gordan brute force on 3 of 3
    #                                    couplings
    # Compute 
    leftCsq  = RacahAlgebra.Csq( RacahAlgebra.Csq( j1, j2, j12), j3, J)
    rightCsq = RacahAlgebra.Csq( j1, RacahAlgebra.Csq( j2, j3, j23), J)
    wa       = RacahAlgebra.evaluate(leftCsq, rightCsq)    
    #
elseif false
    # Last visit:  16-Oct-2026
    # Last visit:  21-Dec-2026
    # Last successful:  21-Dec-2026   -- LS <-> jj for two open shells: agrees with a Clebsch-Gordan brute force on 2 of 2 couplings
    # LSJ-recoupling, two open shells
    leftCsq  = RacahAlgebra.Csq( RacahAlgebra.Csq( L1, L2, L12), RacahAlgebra.Csq( S1, S2, S12), J)
    rightCsq = RacahAlgebra.Csq( RacahAlgebra.Csq( L1, S1, T1),  RacahAlgebra.Csq( L2, S2, T2),  J)
    @time  wa       = RacahAlgebra.evaluate(leftCsq, rightCsq)    
    #
elseif false
    # Last visit:  21-Dec-2026
    # Last successful:  21-Dec-2026   -- jjJ for two open shells, two different trees: agrees with a Clebsch-Gordan brute force on 2 of 2
    #                                    couplings
    # jjJ-recoupling, two open shells
    leftCsq  = RacahAlgebra.Csq( RacahAlgebra.Csq( Jm1, Jp1, J1),   RacahAlgebra.Csq( Jm2, Jp2, J2), J)
    rightCsq = RacahAlgebra.Csq( RacahAlgebra.Csq( RacahAlgebra.Csq( Jm1, Jp1, Xp1), Jm2, Xm2), Jp2, J)
    wa       = RacahAlgebra.evaluate(leftCsq, rightCsq) 
    #
elseif false
    # Last visit:  16-Oct-2026
    # Last visit:  21-Dec-2026
    # Last successful:  21-Dec-2026   -- LSJ for THREE open shells: agrees with a Clebsch-Gordan brute force on 2 of 2 couplings here and on
    #                                    60 of 60 assignments in a dedicated sweep;  repaired this day, it had been wrong by -10.39 to
    #                                    +25.30 with the sign varying
    # LSJ-recoupling, three open shells
    leftCsq  = RacahAlgebra.Csq( RacahAlgebra.Csq( RacahAlgebra.Csq( L1, L2, L12), L3, L123), 
                                 RacahAlgebra.Csq( RacahAlgebra.Csq( S1, S2, S12), S3, S123), J)
    rightCsq = RacahAlgebra.Csq( RacahAlgebra.Csq( RacahAlgebra.Csq( L1, S1, T1),  RacahAlgebra.Csq( L2, S2, T2), T12),
                                                   RacahAlgebra.Csq( L3, S3, T3),   J) 
    wa       = RacahAlgebra.evaluate(leftCsq, rightCsq)    
    #
elseif true
    # Last visit:  16-Oct-2026
    # Last visit:  21-Dec-2026
    # Last successful:  21-Dec-2026   -- jjJ for THREE open shells: agrees with a Clebsch-Gordan brute force on 1 of 1 coupling here and on
    #                                    120 of 120 assignments in a dedicated sweep, worst 8.9e-16;  repaired this day, it had been too
    #                                    large by 6.00, 6.55 and 8.37 at three different momenta
    # jjJ-recoupling, three open shells
    leftCsq  = RacahAlgebra.Csq( RacahAlgebra.Csq( RacahAlgebra.Csq( Jm1, Jp1, J1),   RacahAlgebra.Csq( Jm2, Jp2, J2), J12),
                                                   RacahAlgebra.Csq( Jm3, Jp3, J3), J)  
    rightCsq = RacahAlgebra.Csq( RacahAlgebra.Csq( RacahAlgebra.Csq( RacahAlgebra.Csq( 
                                 RacahAlgebra.Csq( Jm1, Jp1, Xp1), Jm2, Xm2), Jp2, Xp2), Jm3, Xm3), Jp3, J)
    wa       = RacahAlgebra.evaluate(leftCsq, rightCsq)   
    #
elseif true
    # Last visit:  20-Oct-2026
    # Last visit:  21-Dec-2026
    # Last successful:  21-Dec-2026   -- four momenta, two different trees: agrees with a Clebsch-Gordan brute force on 2 of 2 couplings
    # Compute 
    leftCsq  = RacahAlgebra.Csq( RacahAlgebra.Csq(j1,j2,j5), RacahAlgebra.Csq(j3,j4,j6), j7 )
    rightCsq = RacahAlgebra.Csq( j1, RacahAlgebra.Csq( RacahAlgebra.Csq(j2,j3,j8), j4, j9), j7 )
    wa       = RacahAlgebra.evaluate(leftCsq, rightCsq)
    #
elseif true
    # Last visit:  08-Nov-2026 (TIMED OUT at 500 s, zero output -- RacahAlgebra.evaluate() prints nothing
    #                            until it returns, consistent with a long symbolic recoupling, not a hang)
    # Last visit:  18-Oct-2026 (TIMED OUT at 500 s)
    # Last successful:  unknown ...
    # Compute
    leftCsq  = RacahAlgebra.Csq( RacahAlgebra.Csq( RacahAlgebra.Csq(j1,j2,j9),j3,j10), 
                                 RacahAlgebra.Csq( RacahAlgebra.Csq( RacahAlgebra.Csq(j4,j5,j11),j6,j12), RacahAlgebra.Csq(j7,j8,j13),j14), j15)
    rightCsq = RacahAlgebra.Csq( RacahAlgebra.Csq( RacahAlgebra.Csq(j1,j4,j16), j7, j17), 
                                 RacahAlgebra.Csq( RacahAlgebra.Csq( RacahAlgebra.Csq(j2,j5,j18), RacahAlgebra.Csq(j8,j3,j19), j20), j6,j21), j15)
    wa       = RacahAlgebra.evaluate(leftCsq, rightCsq)
    #
end
