using LinearAlgebra: BlasInt, I, SingularException, ldiv!, lu!

@testset "Engine reductions" begin
    Engine = LineCableModels.Engine
    # A dense complex matrix, diagonally dominant so that every diagonal block is regular.
    M = [complex(sin(i + 2j), cos(3i - j)) for i in 1:5, j in 1:5] + 6I
    kept = [4, 1, 3]
    eliminated = [5, 2]
    schur(A, k, e) = A[k, k] - A[k, e] * inv(A[e, e]) * A[e, k]
    kron = Engine.KronReduction{Float64}(kept, eliminated)
    original = copy(M)
    @test isapprox(Engine.evaluate!(kron, M), schur(M, kept, eliminated); rtol = 1e-13)
    @test M == original
    # Without an eliminated row, the reduction orders the kept block by `kept`.
    @test Engine.evaluate!(Engine.KronReduction{Float64}(kept, Int[]), M) ==
          M[kept, kept]
    # The bundle of the conductors 1, 3 and 4 is at one voltage, and its current is the sum of
    # theirs. The reduced admittance is then that of the incidence C of the conductors on the
    # bundle and on the conductors 2 and 5.
    bundle = Engine.BundleReduction{Float64}([7, 2, 7, 7, 1], ["a", "b", "c", "d", "e"])
    C = [1 0 0; 0 1 0; 1 0 0; 1 0 0; 0 0 1]
    reduced = Engine.evaluate!(bundle, copy(M))
    @test isapprox(reduced, inv(transpose(C) * inv(M) * C); rtol = 1e-13)
    @test bundle.terminals == ["a+c+d", "b", "e"]
    # After the first call above, the reduction does not allocate. The LU decomposition of an
    # elimination writes into the pivots of its reduction.
    # The function and its arguments pass through an anonymous function, where their types are
    # concrete, and the reduced matrix is copied into a destination, as in a computation.
    target = copy(M)
    copyto!(similar(M, 3, 3), Engine.evaluate!(bundle, target))
    bytes = only(map((f, R, b, A) -> @allocated(copyto!(R, f(b, A))),
        (Engine.evaluate!,), (similar(M, 3, 3),), (bundle,), (target,)))
    @test bytes == 0
end

@testset "factorize! by the element type" begin
    Engine = LineCableModels.Engine
    pivots = Vector{BlasInt}(undef, 12)
    # Complex matrices of orders 2 to 12 with a zero first entry, so that the factorization
    # interchanges rows. On a BLAS element type the factors, the interchanges and the solves
    # are those of `lu!`, bit for bit.
    @testset "order $n" for n in 2:12
        A = [complex(sin(i + 2j), cos(3i - j)) for i in 1:n, j in 1:n] + n * I
        A[1, 1] = 0
        B = [complex(cos(i - j), sin(i * j)) for i in 1:n, j in 1:3]
        expected = lu!(copy(A))
        factors = Engine.factorize!(copy(A), pivots)
        @test reinterpret(UInt64, factors.factors) == reinterpret(UInt64, expected.factors)
        @test factors.ipiv == expected.ipiv
        @test reinterpret(UInt64, ldiv!(factors, copy(B))) ==
              reinterpret(UInt64, ldiv!(expected, copy(B)))
    end
    # After a first call, the factorization of a BLAS element type and the solve with it
    # allocate 0 bytes. The function and its arguments pass through an anonymous
    # function, where their types are concrete.
    A = [complex(sin(i + 2j), cos(3i - j)) for i in 1:6, j in 1:6] + 6I
    B = [complex(cos(i - j), sin(i * j)) for i in 1:6, j in 1:3]
    ldiv!(Engine.factorize!(copy(A), pivots), copy(B))
    bytes = only(map((f, a, p, b) -> @allocated(ldiv!(f(a, p), b)),
        (Engine.factorize!,), (copy(A),), (pivots,), (copy(B),)))
    @test bytes == 0
    # Any other element type takes the generic LU of `lu!`.
    dual = map(z -> complex(ForwardDiff.Dual(real(z), 1.0), ForwardDiff.Dual(imag(z), 0.0)), A)
    @test Engine.factorize!(copy(dual), pivots).factors == lu!(copy(dual)).factors
    uncertain = map(z -> complex(measurement(real(z), 1e-3), measurement(imag(z), 1e-3)), A)
    @test Engine.factorize!(copy(uncertain), pivots).factors == lu!(copy(uncertain)).factors
    # `factorize!` refuses an exactly singular matrix by the same exception as `lu!`.
    @test_throws SingularException(1) Engine.factorize!(zeros(ComplexF64, 3, 3), pivots)
end
