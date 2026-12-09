
"""
`module  JAC.Levin`
... a submodule of JAC that evaluates highly oscillatory integrals int_a^b f(t) e^{i S(t)} dt by Levin's
    method (D. Levin, J. Comput. Appl. Math. 78 (1997) 131): rather than resolving the oscillation of the
    integrand by sampling it, the method solves the non-oscillatory ODE p'(t) + i S'(t) p(t) = f(t) for a
    SMOOTH function p(t), by spectral (Chebyshev) collocation, and reads the integral off the two endpoints
    alone: int_a^b f(t) e^{iS(t)} dt = p(b) e^{iS(b)} - p(a) e^{iS(a)}. This needs S(t) only at the two
    endpoints of each subinterval and S'(t) -- typically available in closed form, with no quadrature of its
    own, in every physical application this was built for -- at the (few) interior collocation points; the
    number of points needed does NOT grow with the oscillation frequency, unlike ordinary adaptive
    quadrature of the oscillating integrand itself.

    THE ADAPTIVE, STATIONARY-POINT-ROBUST VARIANT, not the textbook one. The plain collocation system becomes
    ill-conditioned whenever S'(t) has (or nearly has) a zero inside [a,b] -- a stationary point, physically
    a classical turning/return point -- because the operator D + i*diag(S') then has a near-null direction.
    Rather than excluding such points (the classical Levin method's own restriction) or hunting for them
    explicitly (the route a saddle-point/stationary-phase treatment takes, and the one this module exists to
    avoid), `levinSolveInterval` regularizes the collocation solve with a truncated-SVD pseudo-inverse
    (`LinearAlgebra.pinv`'s own `rtol` cutoff), which suppresses exactly the near-null, spuriously
    fast-oscillating solution branch a stationary point introduces while keeping the smooth, physical one --
    the mechanism described by Chen, Serkh & Bremer (arXiv:2211.13400) for their adaptive Levin method.
    `integrate` then wraps this in the usual doubling-and-bisecting adaptive control: too large a change
    between two point counts on one subinterval triggers a bisection, not a failure.

    THIS MODULE IS GENERIC NUMERICAL INFRASTRUCTURE, NOT STRONG-FIELD-SPECIFIC -- the maintainer's own
    instruction, 09-Dec-2026, after a derivation gap in `StrongField`'s own rescattering amplitude (see
    `internal/maintainance/b26.05-strongfield-hati-derivation-claude.txt`, section 10) raised the question of
    how to evaluate that amplitude's time integrals without a saddle-point search. `f`, `S` and `S'` are
    plain `Function` arguments; this module knows nothing about Volkov phases, pulses or photoelectrons. The
    strong-field-specific wrapper that calls this with `StrongField.volkovPhase`-shaped functions is
    deliberately NOT part of this module and is future work -- see this module's own STATUS block.

    STATUS, 09-Dec-2026: the solver (`levinSolveInterval`, `integrate`) is implemented and verified against
    closed-form oscillatory integrals (both with and without an interior stationary point) and against the
    existing, already-trusted `StrongField.pulseShapeIntegral1` -- see the session record for the specific
    numbers. NOT YET DONE: wiring this into `StrongField`/`HighHarmonics` to replace their own nested-QuadGK
    time integrals, and the genuinely new question this module was built to make possible -- whether a
    bivariate/trivariate Levin method can evaluate the rescattering amplitude's full intermediate-momentum
    integral directly, sidestepping the partial-wave collapse found questionable in section 10 of the note
    above. Both are deliberately left for a later, separate task.
"""
module  Levin

using  LinearAlgebra


"""
`Levin.chebyshevDifferentiationMatrix(nPoints::Int64, a::Float64, b::Float64)`
    ... the spectral differentiation matrix D and the Chebyshev-Gauss-Lobatto collocation points t on [a,b],
        following Trefethen's standard construction (`Spectral Methods in MATLAB`, function `cheb`): for a
        function g sampled at `t`, `D*g.(t)` approximates `g'.(t)` to spectral (faster than any power-law)
        accuracy in `nPoints`. The points are returned in DESCENDING order, `t[1] == b` and `t[end] == a` --
        the Chebyshev-Gauss-Lobatto set includes both endpoints exactly, which is what lets `levinSolveInterval`
        read p(a) and p(b) directly off the solution vector with no separate interpolation step. A tuple
        (D::Array{Float64,2}, t::Array{Float64,1}) is returned.
"""
function chebyshevDifferentiationMatrix(nPoints::Int64, a::Float64, b::Float64)
    nPoints == 1   &&   return( zeros(1,1), [ (a+b)/2 ] )

    N = nPoints - 1
    x = [ cos(pi*k/N)                                     for k = 0:N ]
    c = [ (k == 0 || k == N) ? 2.0*(-1.0)^k : (-1.0)^k     for k = 0:N ]

    D = zeros(Float64, nPoints, nPoints)
    for  i = 1:nPoints,  j = 1:nPoints
        i != j   &&   ( D[i,j] = (c[i]/c[j]) / (x[i]-x[j]) )
    end
    for  i = 1:nPoints
        D[i,i] = -sum(D[i,:])
    end

    t = (b-a)/2 .* x .+ (a+b)/2

    return( D .* (2.0/(b-a)), t )
end


"""
`Levin.levinSolveInterval(f::Function, Sfun::Function, Sprime::Function, a::Float64, b::Float64,
                                        nPoints::Int64; tsvdRtol::Float64=1.0e-12)`
    ... the Levin collocation solve of p'(t) + i S'(t) p(t) = f(t) on the single interval [a,b], at `nPoints`
        Chebyshev-Gauss-Lobatto points, returning the interval's contribution p(b) e^{iS(b)} - p(a) e^{iS(a)}
        to int_a^b f(t) e^{iS(t)} dt. `f` and `Sprime` are evaluated at the `nPoints` interior collocation
        points; `Sfun` (the phase ITSELF, which may need its own quadrature if no closed form exists, unlike
        `Sprime`) is evaluated ONLY at the two endpoints a, b. The collocation system is solved by
        `LinearAlgebra.pinv`'s truncated-SVD pseudo-inverse (cutoff `tsvdRtol`, relative to the largest
        singular value) rather than a plain linear solve -- see this module's own docstring for why: near an
        interior stationary point of S (S'(t) = 0 for some t in (a,b)), the collocation matrix D + i diag(S')
        develops a near-null direction, and the truncated SVD discards exactly that spurious direction while
        keeping the smooth, physical solution. A value::ComplexF64 is returned.
"""
function levinSolveInterval(f::Function, Sfun::Function, Sprime::Function, a::Float64, b::Float64,
                                        nPoints::Int64; tsvdRtol::Float64=1.0e-12)
    D, t = chebyshevDifferentiationMatrix(nPoints, a, b)
    M    = D + im*LinearAlgebra.diagm(Sprime.(t))
    rhs  = ComplexF64.(f.(t))
    pvec = LinearAlgebra.pinv(M; rtol=tsvdRtol) * rhs

    return( pvec[1]*cis(Sfun(b)) - pvec[end]*cis(Sfun(a)) )
end


"""
`Levin.integrate(f::Function, Sfun::Function, Sprime::Function, a::Float64, b::Float64;
                                        nBase::Int64=16, rtol::Float64=1.0e-10, atol::Float64=1.0e-13,
                                        maxDepth::Int64=25)`
    ... the adaptive driver around `levinSolveInterval`: solves a subinterval at `nBase` and at `2*nBase`
        collocation points and accepts the finer result once the two agree to `atol + rtol*abs(result)`;
        otherwise bisects the subinterval and recurses on each half, summing the two halves' contributions.
        `maxDepth` bounds the bisection recursion (RAISES an `ErrorException` naming the offending subinterval
        if exceeded, rather than returning a silently unconverged number). `a > b` is handled by integrating
        [b,a] and negating, matching the usual convention for a reversed interval; `a == b` returns 0.0 + 0.0im
        with no further work. A value::ComplexF64 is returned.
"""
function integrate(f::Function, Sfun::Function, Sprime::Function, a::Float64, b::Float64;
                                        nBase::Int64=16, rtol::Float64=1.0e-10, atol::Float64=1.0e-13,
                                        maxDepth::Int64=25)
    a > b   &&   return( -integrate(f, Sfun, Sprime, b, a; nBase=nBase, rtol=rtol, atol=atol, maxDepth=maxDepth) )
    a == b  &&   return( 0.0 + 0.0im )

    return( integrateRecursive(f, Sfun, Sprime, a, b, nBase, rtol, atol, maxDepth, 0) )
end


"""
`Levin.integrateRecursive(f::Function, Sfun::Function, Sprime::Function, a::Float64, b::Float64,
                                        nBase::Int64, rtol::Float64, atol::Float64, maxDepth::Int64, depth::Int64)`
    ... the bisection recursion behind `integrate`; see that function's own docstring for the convergence
        criterion and the role of `maxDepth`. A value::ComplexF64 is returned.
"""
function integrateRecursive(f::Function, Sfun::Function, Sprime::Function, a::Float64, b::Float64,
                                        nBase::Int64, rtol::Float64, atol::Float64, maxDepth::Int64, depth::Int64)
    depth > maxDepth   &&
        error("Levin.integrate(): maximum bisection depth $(maxDepth) exceeded on subinterval [$a, $b]; " *
              "the integrand did not converge under repeated bisection -- raise maxDepth or check f/S/S' " *
              "for a genuine singularity rather than silently returning an unconverged value.")

    I1 = levinSolveInterval(f, Sfun, Sprime, a, b, nBase)
    I2 = levinSolveInterval(f, Sfun, Sprime, a, b, 2*nBase)

    abs(I1-I2) < atol + rtol*abs(I2)   &&   return( I2 )

    m = (a+b)/2
    return( integrateRecursive(f, Sfun, Sprime, a, m, nBase, rtol, atol, maxDepth, depth+1) +
            integrateRecursive(f, Sfun, Sprime, m, b, nBase, rtol, atol, maxDepth, depth+1) )
end

end # module
