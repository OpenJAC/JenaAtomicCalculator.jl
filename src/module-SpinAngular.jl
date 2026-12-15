
"""
`module  JAC.SpinAngular`
... the spin-angular coefficients of JAC. This module was written as an independent re-implementation and TOOK THE
    NAME `SpinAngular` on 28-Aug-2026 (`1d57acd`); the implementation it replaced is parked as `SpinAngularGaigalas`,
    and every mention of "`SpinAngular`" in the two numbered points below refers to THAT older module, which is what
    they were written against. It exists to settle two defects of it that could not be repaired in place without
    touching its eighteen callers at once.

    **(1) One normalization for every rank.** `SpinAngular` applies a factor `sqrt(2j_a+1)` inside the coefficient for
    rank > 0 (the line marked "GRASP like") and has the identical line COMMENTED OUT for rank 0. Neither is wrong on its
    own -- `Hamiltonian` and `IsotopeShift` re-apply the factor at the call site, `Hfs` divides it back out -- but the same
    physics is expressed two opposite ways and every caller must know which. Four modules have already guessed wrong, and
    one of those guesses shipped a hyperfine constant too large by sqrt(2). This module uses GRASP's convention, with
    `sqrt(2j_a+1)` INSIDE the coefficient, at EVERY rank. The rank-0 diagonal coefficient is then the plain occupation
    number, which is a value a reader can check by eye and a test can assert exactly.

    **(2) Zeros decided by selection rules, not by thresholds.** `SpinAngular` guards its recursion with `abs(wa) >= 2.0e-10`,
    which answers "is this number small?" where the question is "do the selection rules permit this at all?". Triangle
    conditions, parity and occupation are combinatorial facts about quantum numbers, decidable in integer arithmetic before
    any float exists. Deciding them up front removes the arbitrary cut-off and skips the work rather than doing it and
    discarding the result -- and it suppresses coefficients that should never have been emitted (see
    `SpinAngular.isAllowed1p`).

    **What the coefficient must be multiplied by depends on the rank, and that is irreducible.** A rank-0 coefficient
    multiplies the ORDINARY one-electron integral `<a| o |b>`; a rank-k coefficient multiplies the REDUCED
    `<a|| o^(k) ||b>`. A scalar and a rank-k operator are different objects, so this asymmetry cannot be normalized away --
    only declared. It is therefore carried in the TYPE, as `Coefficient1p{OrdinaryKind}` or `Coefficient1p{ReducedKind}`,
    and `SpinAngular.contract` exists only for a coefficient and a one-electron matrix element of the SAME kind. Pairing
    the wrong two raises a `MethodError` naming both, instead of returning a number that is wrong by `sqrt(2j_a+1)`.

    The phantom parameter costs nothing measurable: it carries no data, both element types are concrete, and a two-million
    coefficient contraction was byte-identical in allocation and within run-to-run noise in time.

    STATUS, 23-Aug-2026:  UNDER DEVELOPMENT. The ONE-PARTICLE problem is complete; the two-particle one is not.
    **AMENDED 13-Dec-2026: THE TWO-PARTICLE PROBLEM IS ALSO COMPLETE, AND HAS BEEN SINCE 25-Aug-2026 -- the
    paragraph above was never updated after the work that closed it, and the sentence "Pairs that MOVE electrons
    between subshells still raise" below is WRONG and has been for nearly four months.** Commits `44fd6a21` through
    `b90fc581` (24-25-Aug-2026) gave every occupation-changing topology its own assembly, and `computeCoefficients`
    in `module-SpinAngular-inc-twoparticle.jl` dispatches to all of them; nothing in that chain raises for an
    occupation pattern a two-body operator can actually connect. Two of its five classes (two electrons moved with
    one subshell doubled, and with both doubled) had been verified only by scratch work at the time and never
    received a permanent regression branch -- `examples/example-Aq.jl` branches q and r now cover them, re-run
    13-Dec-2026 together with the three that already had branches (l/m, n, o+p): 2272+40 further pairs, 0 missing,
    0 extra, worst ratio 1.000000000000 on top of the pre-existing 301,003-coefficient inventory. See branches q
    and r there for the physics of each, and `module-SpinAngular-inc-twoparticle.jl`'s own `computeCoefficients`
    docstring, corrected the same day.

    RANK 0 -- the diagonal case, and a single-electron substitution between subshells of the same kappa.
    RANK > 0 -- ANY number of open subshells, each holding ANY number of electrons, for CSF pairs of equal occupation
    AND for pairs that differ by a single-electron SUBSTITUTION between two subshells, adjacent or not.
    The shell matrix element comes from the coefficients of fractional parentage (`shellReducedW`) and its place in the
    coupling tree from a chain recoupling (`chainRecoupling`); one method, `nonScalarGeneral`, covers every case and
    replaced the two special-case methods that preceded it rather than sitting beside them. Verified against GRASP2018
    on 78 coefficients: 15 for two singly-occupied subshells, 16 for a single subshell with N = 2 (twelve of them at
    j = 5/2 with seniority 2), 17 for two open subshells one of which holds N = 2, and 30 substitutions -- 16 between
    adjacent subshells and 14 between subshells separated by two others, where the Jordan-Wigner string spans three
    subshells and so is actually tested.

    TWO-PARTICLE (electron-electron) -- EVERY OCCUPATION PATTERN A TWO-BODY OPERATOR CAN CONNECT IS COVERED, not only
    equal occupation. EQUAL-OCCUPATION pairs: 1836 coefficients over 407 CSF pairs and nine configurations, matched
    1836, missing 0, extra 0, worst ratio 1.000000000000. Three terms, each settled and verified separately: the
    direct and exchange terms between two distinct subshells at any occupations, and the same-subshell term. Checked
    against `SpinAngular` on 1744 coefficients over nine configurations, term for term, with NOTHING missing and
    NOTHING extra on either side and a worst ratio of 1.000000000000. OCCUPATION-CHANGING pairs -- one electron moved,
    two moved with one or both subshells doubled, and two moved between four distinct subshells -- together 301,003
    coefficients over sixteen configuration sets, 0 differing, 0 missing, 0 extra (25-Aug-2026), re-confirmed on the
    two previously bare-regression classes 13-Dec-2026 (see the AMENDED note above). Nothing in the two-particle
    dispatch raises for a reachable occupation pattern any more.

    Also part of the groundwork, and worth having on its own: the `Coefficient2p{K}` type, which encodes a hazard
    discovered the hard way -- JAC's coefficient multiplies the effective strength X^L, and the SAME coefficient serves Coulomb, Breit and
    Gaunt because the structure distinguishing them lives in X^L; GRASP's COULOMB coefficient instead multiplies the
    plain Slater integral R^k, while its Breit coefficients multiply one of six integral kinds chosen by a type tag, so
    that convention does not generalise -- plus `toGraspCoulomb`, a numerical bridge built here (NOT a relation either
    code states) so the oracle comparison can be expressed, verified on six direct terms. A first closed-form attempt at the diagonal case
    was WITHDRAWN: its
    exchange term was fitted on closed-shell data and misses a coupling dependence that only open subshells reveal.

    For a single open subshell ONE EXPRESSION covers every rank, which is what goal (1) asked for:
    T^(k)(a,a) = -<j^N v J||W^(k)||j^N v' J'> sqrt(2j+1) / (sqrt(2k+1) sqrt(2J_bra+1)), and at k = 0 the shell element is
    -N sqrt((2J+1)/(2j+1)), the roots cancel, and it collapses to exactly the occupation number N.

    Everything else RAISES. That distinction is deliberate and is the module's main safety property: an occupation pattern
    a one-body operator cannot produce returns an EMPTY LIST, because it is an exact zero, while a pattern that is merely
    NOT YET IMPLEMENTED raises -- since returning an empty list there would be a silent wrong answer, which is precisely
    the failure mode this module exists to remove. Two-or-more electrons in an open subshell need the coefficients of
    fractional parentage and are not yet re-implemented.

    This module IS included from `JenaAtomicCalculator.jl` and reaches `SpinAngular` through the `using ..SpinAngularTables`
    clause above, like every other JAC module. It began outside the package, included directly by
    `examples/example-Aq.jl` so that a broken intermediate state could not break the build, and while that was so it
    named the package absolutely -- `JenaAtomicCalculator.SpinAngular`. That name does not resolve from INSIDE the
    package, so every rank > 0 and every two-particle call raised `UndefVarError` for as long as both states overlapped.

    ## THE MIGRATION INVENTORY, verified 25-Aug-2026 -- read this before swapping the modules

    Adopting this module means adopting GRASP's convention, `sqrt(2j_a+1)` INSIDE the coefficient at every rank. The
    callers of `SpinAngular` compensate for the present convention in TWO opposite directions, and EVERY one of them has
    to change IN THE SAME COMMIT as the swap. A missed site is a silently wrong number, not an error.

    RANK 0 -- these MULTIPLY by sqrt(2j+1) and must lose the factor (12 sites, 5 modules):
        module-BasicsAZ-inc-compute.jl   115, 214, 364, 435, 509
        module-Hamiltonian.jl            277, 467
        module-IsotopeShift.jl           175, 309, 341
        module-BiOrthogonal.jl           215
        module-ReducedDensityMatrix.jl   306

    RANK > 0 -- these DIVIDE by sqrt(2j+1) and must lose the division (6 sites, 4 modules):
        module-Hfs.jl                    412, 778, 800, 822
        module-CrystalField.jl           374
        module-InternalConversion.jl     386

    **AMENDED 15-Dec-2026: the five `module-Hfs.jl`/`module-CrystalField.jl` sites above are now ONE function,
    `SpinAngular.contractNonScalar` (see its own docstring just above `isAllowed1p`), rather than five hand-written
    divisions -- `module-InternalConversion.jl:386` is untouched and still divides by hand.** Found while
    extracting that shared builder: `nonScalarGeneral`/`nonScalarSubstitution` type their output
    `Coefficient1p{ReducedKind}` while the VALUE still carries the extra `sqrt(2j_a+1)` these five sites divide
    back out -- so the type alone does not yet mean "ready for `SpinAngular.contract`", and a caller that
    trusted the tag and called `contract` directly here would get a silently wrong answer with no `MethodError`
    to catch it. `contractNonScalar` is the one place that knows this; do not call `contract` on
    `computeCoefficientsNonScalar`'s raw output.

    THE COMPENSATION IS NOT ALWAYS AT THE CALL SITE, and this is the trap that would break a careful migration.
    `module-LandeZeeman.jl:227` uses `coeff.T` BARE with a rank-1 operator and is nonetheless CORRECT, because
    `InteractionStrength.zeeman_n1` carries the 1/sqrt(2j_a+1) inside the integral itself -- "the former
    CL_reduced_me_rb convention". Editing only the sites with a visible `sqrt` would leave that one wrong. A further
    twenty-one uses of `coeff.T` carry no visible factor and must each be checked the same way, by reading what the
    integral beside them returns rather than what the line looks like. `module-Hfs.jl:739` is another such: its division
    is folded into a longer expression.

    ## THE CACHES ARE PROCESS-WIDE STATE

    `SHELL_A_CACHE`, `SHELL_W_CACHE` and `PARTNER_CACHE` are unbounded and live as long as the session. They are pure
    memoisation on complete keys and change no result -- every verification in `examples/example-Aq.jl` was re-run after
    they were added -- but memory grows with the number of distinct subshell terms encountered.

    **THREAD-SAFE SINCE item 21, 17-Nov-2026.** The risk this section used to name as open -- "if JAC is ever
    threaded over CSF pairs these must be made task-local or locked" -- fired for real on 15-Nov-2026: a `-t 8`
    run of `example-Ar.jl` branch (i) crashed with `AssertionError: Multiple concurrent writes to Dict detected!`
    inside `shellReducedW`, reached from `Hamiltonian.setupMatrix`'s own threaded CI-matrix construction. LOCKED,
    not made task-local: unlike `InteractionStrength.XLCache` (basis-dependent, so each thread needs its own),
    the values here are pure angular-momentum quantities, identical in every basis and every calculation, so
    sharing one memo across all threads is exactly what is wanted -- it only needed to be made safe. Each cache
    now has its own `ReentrantLock` (`SHELL_W_LOCK`/`SHELL_A_LOCK`/`PARTNER_LOCK`), held only around the `Dict`
    read and, separately, the `Dict` write -- never around the expensive uncached computation itself, so a raced
    miss costs a harmless duplicate computation rather than serializing the hot path. `SpinAngular.clearCaches()`
    empties all three, each under its own lock, and returns how many entries were held.
"""
module SpinAngular

using  Printf, ..AngularMomentum, ..Basics, ..ManyElectron, ..SpinAngularTables


"""
`abstract type SpinAngular.AbstractOneElectronKind`
    ... defines an abstract type to distinguish WHICH one-electron matrix element a spin-angular coefficient is to be
        multiplied by. The distinction is a property of the operator rank and cannot be normalized away, so it is carried
        in the type of the coefficient rather than left to a comment.

    + OrdinaryKind    ... the coefficient multiplies the ordinary matrix element <a| o |b>       (rank 0).
    + ReducedKind     ... the coefficient multiplies the reduced matrix element <a|| o^(k) ||b>  (rank > 0).
"""
abstract type  AbstractOneElectronKind                                  end
struct         OrdinaryKind   <:  AbstractOneElectronKind               end
struct         ReducedKind    <:  AbstractOneElectronKind               end


"""
`SpinAngular.oneElectronKind(rank::Int64)`
    ... to decide, in the single place where this decision is made, which one-electron matrix element a coefficient of the
        given rank must be multiplied by; a kind::AbstractOneElectronKind is returned.
"""
function oneElectronKind(rank::Int64)
    if  rank == 0   return( OrdinaryKind() )   else   return( ReducedKind() )   end
end


"""
`struct  SpinAngular.OneParticleOperator`
    ... a struct for defining a (reduced) one-particle operator of given rank and parity.

    + rank     ::Int64      ... Rank (k) of the one-particle operator.
    + parity   ::Parity     ... Parity of the operator, plus or minus.
"""
struct  OneParticleOperator
    rank       ::Int64
    parity     ::Parity
end


"""
`SpinAngular.OneParticleOperator()`  ... constructor for a scalar, parity-even one-particle operator.
        A `oneParticleOperator::SpinAngular.OneParticleOperator` is returned.
"""
function OneParticleOperator()
    OneParticleOperator( 0, Basics.plus )
end


function Base.show(io::IO, op::SpinAngular.OneParticleOperator)
    print(io, "one-particle operator O^($(op.rank)) [$(string(op.parity))]")
end


"""
`struct  SpinAngular.TwoParticleOperator`
    ... a struct for defining a (scalar) two-particle operator, i.e. the electron-electron interaction.

    + rank     ::Int64      ... Rank of the two-particle operator; only 0 is defined.
    + parity   ::Parity     ... Parity of the operator, plus or minus.
"""
struct  TwoParticleOperator
    rank       ::Int64
    parity     ::Parity
end


"""
`SpinAngular.TwoParticleOperator()`  ... constructor for the scalar, parity-even two-particle operator.
        A `twoParticleOperator::SpinAngular.TwoParticleOperator` is returned.
"""
function TwoParticleOperator()
    TwoParticleOperator( 0, Basics.plus )
end


"""
`struct  SpinAngular.Coefficient1p{K<:AbstractOneElectronKind}`
    ... a struct for a single spin-angular coefficient of a one-particle matrix element. The type parameter K records which
        one-electron matrix element the coefficient is to be multiplied by, so that the wrong pairing has no method rather
        than a wrong value.

    + nu       ::Int64      ... Rank (k) of the one-particle operator.
    + a        ::Subshell   ... Left-hand subshell (orbital).
    + b        ::Subshell   ... Right-hand subshell (orbital).
    + T        ::Float64    ... (Value of) the spin-angular coefficient, in GRASP convention.
"""
struct  Coefficient1p{K<:AbstractOneElectronKind}
    nu         ::Int64
    a          ::Subshell
    b          ::Subshell
    T          ::Float64
end


function Base.show(io::IO, coeff::SpinAngular.Coefficient1p{K})  where K<:AbstractOneElectronKind
    print(io, "   T^$(coeff.nu) [$(coeff.a), $(coeff.b)] = $(coeff.T)   ($(K.name.name))")
end


"""
`struct  SpinAngular.OneElectronMe{K<:AbstractOneElectronKind, F}`
    ... a struct that tags a caller's one-electron matrix element with the kind it returns, so that it can only be combined
        with coefficients of the same kind. F is kept concrete so that the wrapped call inlines and costs nothing.

    + f        ::F          ... A callable (a::Subshell, b::Subshell) -> Float64.
"""
struct  OneElectronMe{K<:AbstractOneElectronKind, F}
    f          ::F
end


"""
`SpinAngular.OrdinaryMe(f)`
    ... to tag a callable `f(a,b)` as returning the ORDINARY one-electron matrix element <a| o |b>, as a rank-0 coefficient
        requires; a me::OneElectronMe{OrdinaryKind} is returned.
"""
OrdinaryMe(f) = OneElectronMe{OrdinaryKind, typeof(f)}(f)


"""
`SpinAngular.ReducedMe(f)`
    ... to tag a callable `f(a,b)` as returning the REDUCED one-electron matrix element <a|| o^(k) ||b>, as a rank-k
        coefficient requires; a me::OneElectronMe{ReducedKind} is returned.
"""
ReducedMe(f)  = OneElectronMe{ReducedKind,  typeof(f)}(f)


"""
`SpinAngular.contract(coeffs::Array{Coefficient1p{K},1}, me::OneElectronMe{K})`
    ... to combine a list of spin-angular coefficients with the one-electron matrix elements they belong to, and so to form
        the many-electron matrix element. This method exists ONLY where the two kinds agree; a mismatched pair has no
        applicable method and raises a `MethodError` naming both types, which is the whole purpose of the type parameter.
        A value::Float64 is returned.
"""
function contract(coeffs::Array{Coefficient1p{K},1}, me::OneElectronMe{K})  where K<:AbstractOneElectronKind
    wa = 0.0
    for  c in coeffs    wa = wa + c.T * me.f(c.a, c.b)    end

    return( wa )
end


"""
`SpinAngular.contractNonScalar(coeffs::Array{Coefficient1p{ReducedKind},1}, me::OneElectronMe{ReducedKind,F})  where F`
    ... combines the coefficients `computeCoefficientsNonScalar` (rank k > 0) returns with the REDUCED one-electron
        matrix elements `me` belongs to, completing a conversion those particular coefficients still need: each
        `coeff.T` there carries an extra `sqrt(2*j_a+1)` from the shell-level formula `nonScalarGeneral`/
        `nonScalarSubstitution` use (see `nonScalarGeneral`'s own docstring and the migration inventory above).
        Plain `SpinAngular.contract` assumes NO further factor once both sides agree on `ReducedKind`, so calling
        it directly on this particular output would be silently wrong by `sqrt(2*j_a+1)` -- the type alone does
        not catch it, since both sides already agree on the SAME kind. This is the division `module-Hfs.jl` and
        `module-CrystalField.jl` used to perform by hand at five separate call sites; written once here instead
        (consolidated 15-Dec-2026). A value::Float64 is returned.
"""
function contractNonScalar(coeffs::Array{Coefficient1p{ReducedKind},1}, me::OneElectronMe{ReducedKind,F})  where F
    wa = 0.0
    for  c in coeffs    wa = wa + c.T / sqrt(Basics.subshell_2j(c.a) + 1) * me.f(c.a, c.b)    end

    return( wa )
end


"""
`SpinAngular.isAllowed1p(op::SpinAngular.OneParticleOperator, a::Subshell, b::Subshell)`
    ... to decide from the SELECTION RULES ALONE, in integer arithmetic and before any floating-point work is done, whether
        a one-particle operator of the given rank and parity can connect the two subshells at all. This replaces the
        `abs(wa) >= 2.0e-10` magnitude guards of `SpinAngular`: a coefficient is zero because the quantum numbers forbid it,
        not because it came out small.

        Two conditions are tested. The triangle condition |j_a - j_b| <= k <= j_a + j_b, and the parity of the operator
        against the parity (-1)^(l_a+l_b) of the subshell pair. For k = 0 the triangle condition alone already enforces
        j_a = j_b, and the parity rule then enforces l_a = l_b, i.e. kappa_a = kappa_b -- which is why a scalar operator
        cannot connect 2s to 2p_1/2. `SpinAngular` emits such a coefficient; GRASP2018 does not. A Bool is returned.
"""
function isAllowed1p(op::SpinAngular.OneParticleOperator, a::Subshell, b::Subshell)
    ja2 = Basics.subshell_2j(a);        jb2 = Basics.subshell_2j(b)
    la  = Basics.subshell_l(a);         lb  = Basics.subshell_l(b)
    # Triangle condition, in twice-j integers throughout to avoid any half-integer arithmetic
    if  2*op.rank < abs(ja2 - jb2)   ||   2*op.rank > ja2 + jb2      return( false )   end
    # Parity of the operator against the parity of the subshell pair
    opParity  = (op.parity == Basics.plus)  ?  1  :  -1
    pairParity = iseven(la + lb)  ?  1  :  -1
    if  opParity != pairParity                                       return( false )   end

    return( true )
end


"""
`SpinAngular.computeCoefficients(op::SpinAngular.OneParticleOperator, leftCsf::CsfR, rightCsf::CsfR, subshells::Array{Subshell,1})`
    ... to compute the spin-angular coefficients of the one-particle matrix element <leftCsf || O^(k) || rightCsf> for the
        given subshell list, in GRASP convention, i.e. with the factor sqrt(2j_a+1) carried INSIDE the coefficient at every
        rank. A list coeffs::Array{Coefficient1p{K},1} is returned, whose kind K follows from the rank.

        STAGE 1a: only rank 0 is implemented, and only for a diagonal pair of CSFs or for a single-electron substitution
        between two subshells of the same kappa with all other subshells in identical coupling. Everything else raises,
        following `ReducedDensityMatrix.compute1pRDMDirect`, rather than returning a number nobody has checked.
"""
function computeCoefficients(op::SpinAngular.OneParticleOperator, leftCsf::CsfR, rightCsf::CsfR,
                             subshells::Array{Subshell,1})
    if  op.rank <  0     error("SpinAngular.computeCoefficients: negative rank $(op.rank).")            end
    if  op.rank == 0     return( computeCoefficientsScalar(op, leftCsf, rightCsf, subshells) )              end

    return( computeCoefficientsNonScalar(op, leftCsf, rightCsf, subshells) )
end


"""
`SpinAngular.computeCoefficientsScalar(op::SpinAngular.OneParticleOperator, leftCsf::CsfR, rightCsf::CsfR, subshells::Array{Subshell,1})`
    ... to compute the spin-angular coefficients of a SCALAR (rank-0) one-particle operator, in GRASP convention. For a
        diagonal pair of CSFs the coefficient of each subshell is exactly its occupation number, since
        <Psi| sum_i f(i) |Psi> = sum_a N_a <a| f |a> holds for any coupling; that identity is what
        `SpinAngular.checkOccupationIdentity` asserts. A list coeffs::Array{Coefficient1p{OrdinaryKind},1} is returned.
"""
function computeCoefficientsScalar(op::SpinAngular.OneParticleOperator, leftCsf::CsfR, rightCsf::CsfR,
                                   subshells::Array{Subshell,1})
    coeffs = Coefficient1p{OrdinaryKind}[]
    nw     = length(subshells)

    # RANK 0 FIXES J, BUT NOT PARITY -- THE OPERATOR'S OWN PARITY DOES. A rank-0 operator connects only states of
    # equal J, always. Whether it connects equal or OPPOSITE parities depends on the operator: the one-body
    # Hamiltonian is parity-EVEN and so needs leftCsf.parity == rightCsf.parity, but the nuclear weak charge is a
    # rank-0 P-ODD operator and needs exactly the opposite. Requiring equal parity unconditionally, as this line did
    # until 28-Aug-2026, returned an EMPTY list for every P-odd rank-0 call and so silently zeroed every amplitude
    # built on one -- measured: `WeakInteractionMoment.weakChargeAmplitude` gave -0.0 - 0.0im for 1s^2 2p_1/2 <-
    # 1s^2 2s in Li-like Ca, and with it the whole PNC E1 amplitude of `example-Cn.jl` branch f, which had been
    # non-zero when that branch was last run on 22-Aug. The old SpinAngularGaigalas returned 2 coefficients there.
    if  leftCsf.J != rightCsf.J                                               return( coeffs )   end
    if  (op.parity == Basics.plus)  !=  (leftCsf.parity == rightCsf.parity)   return( coeffs )   end

    diffs = Int64[]
    for  i = 1:nw
        if  leftCsf.occupation[i] != rightCsf.occupation[i]    push!(diffs, i)    end
    end

    # A ONE-BODY operator changes the occupation of at most TWO subshells, by exactly one electron each. Any other
    # occupation pattern gives an EXACT ZERO -- it would take a two-body operator to produce it -- so an empty list is
    # the right answer and not an unsupported case. Getting this wrong is easy: a pair such as 2p^2 <-> (2p-)^2 differs
    # in two subshells by two electrons each, and must return nothing rather than raise.
    if       length(diffs) >  2                                            return( coeffs )
    elseif   length(diffs) == 1                                            return( coeffs )
    elseif   length(diffs) == 2
        if  abs(leftCsf.occupation[diffs[1]] - rightCsf.occupation[diffs[1]]) != 1  ||
            abs(leftCsf.occupation[diffs[2]] - rightCsf.occupation[diffs[2]]) != 1  return( coeffs )   end
        coeffs = scalarSingleSubstitution(op, leftCsf, rightCsf, subshells, diffs)
    else                                coeffs = scalarDiagonal(op, leftCsf, rightCsf, subshells)
    end

    return( coeffs )
end


"""
`SpinAngular.scalarDiagonal(op::SpinAngular.OneParticleOperator, leftCsf::CsfR, rightCsf::CsfR, subshells::Array{Subshell,1})`
    ... to compute the coefficients of a scalar one-particle operator between two CSFs of identical occupation. Every
        coefficient is the occupation number of its subshell, exactly and independently of the coupling. A list
        coeffs::Array{Coefficient1p{OrdinaryKind},1} is returned.
"""
function scalarDiagonal(op::SpinAngular.OneParticleOperator, leftCsf::CsfR, rightCsf::CsfR,
                        subshells::Array{Subshell,1})
    coeffs = Coefficient1p{OrdinaryKind}[]

    # The occupations agree by construction; the couplings must agree too, or the two CSFs are orthogonal.
    for  i = 1:length(subshells)
        if  leftCsf.subshellJ[i] != rightCsf.subshellJ[i]  ||  leftCsf.subshellX[i] != rightCsf.subshellX[i]  ||
            leftCsf.seniorityNr[i] != rightCsf.seniorityNr[i]
            return( coeffs )
        end
    end

    for  (i, sh) in enumerate(subshells)
        occ = leftCsf.occupation[i]
        if  occ == 0                            continue    end
        if  !isAllowed1p(op, sh, sh)            continue    end
        push!( coeffs, Coefficient1p{OrdinaryKind}(op.rank, sh, sh, Float64(occ)) )
    end

    return( coeffs )
end


"""
`SpinAngular.scalarSingleSubstitution(op::SpinAngular.OneParticleOperator, leftCsf::CsfR, rightCsf::CsfR, subshells::Array{Subshell,1},
                                      diffs::Array{Int64,1})`
    ... to compute the coefficient of a scalar one-particle operator between two CSFs that differ by moving one electron
        between the two subshells named in `diffs`. A scalar operator cannot change j or l, so the two subshells must share
        the same kappa; `SpinAngular.isAllowed1p` decides this, and a pair such as (2s, 2p_1/2) is rejected here rather
        than being emitted with a value that only a vanishing radial integral would suppress. A list
        coeffs::Array{Coefficient1p{OrdinaryKind},1} is returned.
"""
function scalarSingleSubstitution(op::SpinAngular.OneParticleOperator, leftCsf::CsfR, rightCsf::CsfR,
                                  subshells::Array{Subshell,1}, diffs::Array{Int64,1})
    if  abs(leftCsf.occupation[diffs[1]] - rightCsf.occupation[diffs[1]]) != 1  ||
        abs(leftCsf.occupation[diffs[2]] - rightCsf.occupation[diffs[2]]) != 1
        error("\n\nSpinAngular.scalarSingleSubstitution: the two CSFs differ by more than one electron in a subshell.\n" *
              ">>> A single-electron substitution is required here.\n")
    end

    # The work is done by the general one-particle machinery, called at rank 0, and NOT by a closed form.
    # A closed form was used here until 27-Aug-2026 and was wrong: it demanded that every spectator subshell carry an
    # identical running coupling subshellX, and returned an EMPTY LIST when one did not. For a substitution between
    # subshells ia < ib, the running X of every spectator BETWEEN them necessarily differs, since it accumulates the
    # occupation of ia -- so the coefficient was dropped for exactly the cases that need a recoupling factor, silently,
    # which is the one behaviour this module exists to rule out. It was invisible for l = 0 only because two s subshells
    # of different n have no subshell between them in the standard ordering.
    coeffs  = Coefficient1p{OrdinaryKind}[]
    reduced = computeCoefficientsNonScalar(op, leftCsf, rightCsf, subshells)
    for  c in reduced
        push!( coeffs, Coefficient1p{OrdinaryKind}(c.nu, c.a, c.b, c.T) )
    end

    return( coeffs )
end


"""
`SpinAngular.checkOccupationIdentity(coeffs::Array{Coefficient1p{OrdinaryKind},1}, csf::CsfR, subshells::Array{Subshell,1})`
    ... to test the one exact identity a scalar one-particle operator must satisfy on a diagonal matrix element, namely that
        the coefficient of each subshell is its occupation number, since <Psi| sum_i f(i) |Psi> = sum_a N_a <a| f |a> holds
        for any coupling. This is an identity and not a tolerance: the deviation must be zero to rounding, and a non-zero
        value is a defect. It is available on every diagonal call and costs nothing, which matters in a module whose
        predecessor has no direct test coverage at all. A deviation::Float64 is returned.
"""
function checkOccupationIdentity(coeffs::Array{Coefficient1p{OrdinaryKind},1}, csf::CsfR, subshells::Array{Subshell,1})
    deviation = 0.0
    for  (i, sh) in enumerate(subshells)
        occ = Float64( csf.occupation[i] )
        wa  = 0.0
        for  c in coeffs    if  c.a == sh  &&  c.b == sh    wa = wa + c.T    end    end
        deviation = max( deviation, abs(wa - occ) )
    end

    return( deviation )
end

include("module-SpinAngular-inc-recoupling.jl")
include("module-SpinAngular-inc-twoparticle.jl")

end # module
