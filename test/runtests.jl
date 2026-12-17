using MixedSubdivisions
const MS = MixedSubdivisions
import MultivariatePolynomials
const MP = MultivariatePolynomials
import PolynomialTestSystems: equations, cyclic, ipp2, cyclooctane
using Random
using Test

@testset "MixedSubdivisions" begin
    @testset "Basic" begin
        A₁ = [0 0 1 1; 0 2 0 1]
        A₂ = [0 0 1 2; 0 1 1 0]

        A = MS.cayley(A₁, A₂)

        @test A == [
            0 0 1 1 0 0 1 2
            0 2 0 1 0 1 1 0
            1 1 1 1 0 0 0 0
            0 0 0 0 1 1 1 1
        ]

        @test_throws ErrorException MS.cayley([1 0; 0 1], [1 0; 0 0; 0 2])

        w₁ = [0, 0, 0, -2]
        w₂ = [0, -3, -4, -8]
        w = [w₁; w₂]

        v₁ = [0, 0, 0, -1]
        v₂ = copy(w₂)
        v = [v₁; v₂]


        mixed_cell_indices = [(2, 3), (1, 3)]
        indexing = MS.CayleyIndexing(size.((A₁, A₂), 2))
        ord = MS.DotOrdering(Int32.(w))
        cell = MS.MixedCellTable(mixed_cell_indices, A, indexing)
        @test cell.volume == 3
        @test cell.circuit_table == [1 2; 3 0; 0 0; 1 -1; 0 3; 1 2; 0 0; -2 -1]
        for I in cell.indexing
            MS.is_valid_inquality(cell, I) || continue
            @test MS.inequality_dot(cell, I, ord.w) == MS.inequality(cell, I)' * ord.w
        end
        ineq = MS.first_violated_inequality(cell, v, ord, typemax(Int32))
        @test ineq.config_index == 1
        @test ineq.col_index == 4

        @test MS.exchange_column(cell, MS.exchange_first, ineq, 8) == MS.MixedCellTable(
            [(4, 3), (1, 3)],
            A,
            indexing
        )
        @test MS.exchange_column(cell, MS.exchange_second, ineq, 8) == MS.MixedCellTable(
            [(2, 4), (1, 3)],
            A,
            indexing,
        )

        ind_back = MS.reverse_index(ineq, cell, MS.exchange_second)
        cell2 = MS.exchange_column(cell, MS.exchange_second, ineq, 8)
        @test cell2.volume == 2
        @test cell == MS.exchange_column(cell2, MS.exchange_second, ind_back, 8)

        ind_back = MS.reverse_index(ineq, cell, MS.exchange_first)
        cell2 = MS.exchange_column(cell, MS.exchange_first, ineq, 8)
        @test cell2.volume == 1
        @test cell == MS.exchange_column(cell2, MS.exchange_first, ind_back, 8)
    end

    @testset "Mixed Volume" begin
        @test mixed_volume(equations(cyclic(5))) == 70
        @test mixed_volume(equations(cyclic(7))) == 924
        @test mixed_volume(equations(cyclic(10))) == 35940
        @test mixed_volume(equations(cyclic(11))) == 184756
        @test mixed_volume(equations(ipp2())) == 288

        @test mixed_volume(equations(cyclic(5)), algorithm = :total_degree) == 70
        @test mixed_volume(equations(ipp2()), algorithm = :total_degree) == 288
    end

    @testset "Mixed Cells" begin
        A₁ = [0 0 1 1; 0 2 0 1]
        A₂ = [0 0 1 2; 0 1 1 0]

        A = [A₁, A₂]

        w₁ = [0, 0, 0, 2]
        w₂ = [0, 3, 4, 8]
        w = [w₁, w₂]

        v₁ = [0, 0, 0, 1]
        v₂ = copy(w₂)
        v = [v₁, v₂]

        cells_v = mixed_cells(A, v)
        @test length(cells_v) == 3
        @test sum(volume, cells_v) == 4
        @test sort(volume.(cells_v)) == [1, 1, 2]
        @test all(cells_v) do c
            all(sort.(map(A_i -> A_i' * normal(c), A) .+ v)) do r
                isapprox(r[1], r[2], atol = 1e-12)
            end
        end

        cells_w = mixed_cells(A, w)
        @test length(cells_w) == 2
        @test sum(volume, cells_w) == 4
        @test sort(volume.(cells_w)) == [1, 3]
        @test sum(c -> volume(c), MixedCellIterator(A, w; algorithm = :total_degree)) == 4
        @test all(cells_w) do c
            all(sort.(map(A_i -> A_i' * normal(c), A) .+ w)) do r
                isapprox(r[1], r[2], atol = 1e-12)
            end
        end
    end

    @testset "MixedCellIterator" begin
        A = support(equations(cyclic(5)))
        lift = map(Ai -> rand(-Int32(2^15):Int32(2^15), size(Ai, 2)), A)
        expected = sort(indices.(mixed_cells(A, lift)))
        iter = MixedCellIterator(A, lift)
        # each iteration returns its own cell
        @test sort(indices.(collect(iter))) == expected
        # a new iteration after stopping early starts from scratch
        first(iter)
        @test sort(indices.(collect(iter))) == expected
        @test sum(volume, MixedCellIterator(A, lift; algorithm = :total_degree)) == 70
    end

    @testset "is_fine and extreme liftings" begin
        # A lifted point lies 1 above the face of a cell: all cells are fine,
        # but a floating point check reported one as not fine
        A = [[6 0 4 8; 7 0 3 8], [3 10 5 1; 5 6 5 4]]
        lift = [[862884, 393514, -929749, 1038738], [355334, -832450, -991389, -804171]]
        cells = mixed_cells(A, lift)
        @test sum(volume, cells) == 56
        @test all(is_fine, cells)

        # typemin(Int32) and 64-bit liftings work in Int64; typemin(Int64) overflows on negation
        A = [[0 0 1 1; 0 2 0 1], [0 0 1 2; 0 1 1 0]]
        @test sum(volume, mixed_cells(A, [[0, 0, 0, typemin(Int32)], [0, 3, 4, 8]])) == 4
        lift64 = [Int64[0, 0, 0, Int64(2)^40], Int64[0, 3 * Int64(2)^35, 4 * Int64(2)^35, 8 * Int64(2)^35]]
        @test sum(volume, mixed_cells(A, lift64)) == 4
        @test_throws OverflowError mixed_cells(A, [Int64[0, 0, 0, typemin(Int64)], Int64[0, 3, 4, 8]])
    end

    @testset "Fine refinement" begin
        f = equations(cyclic(7))
        A = support(f)
        key(c) = (map(p -> minmax(p...), indices(c)), volume(c))
        for w in (
            map(Ai -> rand(-1:1, size(Ai, 2)), A), # ties
            map(Ai -> zeros(Int, size(Ai, 2)), A),
            map(Ai -> rand(-2^15:2^15, size(Ai, 2)), A), # generic
        ), threads in (false, true)
            cells, lifting = fine_refinement(A, w; threads = threads)
            @test sum(volume, cells) == 924
            @test all(is_fine, cells)
            # the lifting induces exactly these cells
            @test sort(key.(mixed_cells(A, lifting))) == sort(key.(cells))
            # cells which are already fine for w stay
            @test Set(key.(filter(is_fine, mixed_cells(A, w)))) ⊆ Set(key.(cells))
            @test all(c -> all(sort.(map(A_i -> A_i' * normal(c), A) .+ lifting)) do s
                isapprox(s[1], s[2], rtol = 1e-10, atol = 1e-10 * (1 + maximum(abs, normal(c))))
            end, cells)
        end
        w = map(Ai -> rand(-1:1, size(Ai, 2)), A)
        @test sum(volume, first(fine_refinement(f, w))) == 924

        # r = 0 has a tie wherever w has one, the next sample is used
        w = map(Ai -> zeros(Int, size(Ai, 2)), A)
        tied_first(n, attempt) =
            attempt == 1 ? zeros(Int32, n) : MS.uniform_lifting_sampler(n, attempt)
        for threads in (false, true)
            cells, lifting = fine_refinement(A, w, tied_first; threads = threads)
            @test sum(volume, cells) == 924
            @test sort(key.(mixed_cells(A, lifting))) == sort(key.(cells))
            @test fine_refinement(A, w, tied_first; max_tries = 1, threads = threads) === nothing
        end

        # M * w + r exceeding Int32 widens cleanly to Vector{Vector{Int64}} and round-trips
        w_big = map(Ai -> Int64[k == 1 ? Int64(0) : Int64(10)^10 * k for k = 1:size(Ai, 2)], A)
        cells64, lift64 = fine_refinement(A, w_big; rng = MersenneTwister(42))
        @test lift64 isa Vector{Vector{Int64}}
        @test maximum(l -> maximum(abs, l), lift64) > Int64(typemax(Int32))
        @test sum(volume, cells64) == 924
        @test sort(key.(mixed_cells(A, lift64))) == sort(key.(cells64))

        # Seeded rng reproducibility
        w_ties = map(Ai -> Int[mod(k, 3) - 1 for k = 1:size(Ai, 2)], A)
        c_rng1, l_rng1 = fine_refinement(A, w_ties; rng = MersenneTwister(2026))
        c_rng2, l_rng2 = fine_refinement(A, w_ties; rng = MersenneTwister(2026))
        @test l_rng1 == l_rng2
        @test key.(c_rng1) == key.(c_rng2)

        # balance = true lowers spiked non-vertex columns while preserving the exact subdivision
        A_int = [
            [0 3 0 1; 0 0 3 1], # (1, 1) is strictly interior to conv{(0,0),(3,0),(0,3)}
            [0 2 0 1; 0 0 2 1], # (1, 1) lies on hypotenuse
        ]
        w_spike = [Int64[0, 0, 0, Int64(10)^12], Int64[0, 0, 0, Int64(10)^12]]
        cells_unbal, lift_unbal = @inferred Nothing fine_refinement(A_int, w_spike; rng = MersenneTwister(7), balance = false)
        cells_bal, lift_bal = @inferred Nothing fine_refinement(A_int, w_spike; rng = MersenneTwister(7), balance = true)
        @test lift_unbal isa Vector{Vector{Int64}}
        @test lift_bal isa Vector{Vector{Int64}}
        @test lift_bal[1][4] < 100_000
        @test sum(volume, cells_bal) == 6
        @test sort(key.(cells_bal)) == sort(key.(cells_unbal))
        @test sort(key.(mixed_cells(A_int, lift_bal))) == sort(key.(cells_bal))
        @test (@inferred mixed_volume(A_int; show_progress = false)) == 6
        @test length(@inferred mixed_cells(A_int, lift_bal)) == length(cells_bal)

        # Overflow / SingularException contract: return nothing consistently like fine_mixed_cells
        # Construct a multiscale w where refine_traverse succeeds with large M, so M * w + r exceeds Int64
        A_sq = [Int32[0 1 0 1; 0 0 1 1], Int32[0 1 0 1; 0 0 1 1]]
        w_overflow = [Int64[0, 0, 0, 1], Int64[0, 0, 0, Int64(10)^18]]
        overflow_r(rng, n, attempt) = Int64[rand(rng, -20:20), rand(rng, -20:20), rand(rng, -20:20), -1000]
        r_check = [overflow_r(MersenneTwister(1), 4, 1), overflow_r(MersenneTwister(2), 4, 1)]
        tr_res, tr_exc = MS.refine_traverse(A_sq, w_overflow, r_check)
        @test !tr_exc && tr_res !== nothing && tr_res[2] > 100
        for threads in (false, 2)
            @test fine_refinement(A_sq, w_overflow, overflow_r; rng = MersenneTwister(1), threads = threads) === nothing
        end
        # Also test Int128 overflow in M * w + r and typemin(Int64) / >Int64 w inputs
        w_typemin = [Int64[0, 0, 0, typemin(Int64)], Int64[0, 3, 4, 8]]
        @test fine_refinement(A_int, w_typemin) === nothing
        w_i128_ov = [Int128[0, 0, 0, Int128(typemax(Int64)) + 1], Int128[0, 1, 2, 3]]
        @test fine_refinement(A_int, w_i128_ov) === nothing
        singular_sampler(n, attempt) = throw(MS.LinearAlgebra.SingularException(1))
        @test fine_refinement(A_int, w_spike, singular_sampler) === nothing
        bad_ref_sampler(n, attempt) = throw(DomainError(attempt, "sampler bug"))
        @test_throws DomainError fine_refinement(A_int, w_spike, bad_ref_sampler)

        # show_progress accepted on fine_refinement
        for show_progress in (false, true), threads in (false, 2)
            c_sp, l_sp = @inferred Nothing fine_refinement(
                A_int,
                w_spike;
                rng = MersenneTwister(7),
                show_progress = show_progress,
                threads = threads,
            )
            @test sum(volume, c_sp) == 6
            @test all(is_fine, c_sp)
        end
    end

    @testset "Fine mixed cells" begin
        f = equations(cyclic(7))
        cells, lift = @inferred Nothing fine_mixed_cells(f)
        @test sum(c -> c.volume, cells) == 924
        @test lift isa Vector{Vector{Int64}}

        @test isnothing(fine_mixed_cells(f, max_tries = 0))

        # Deterministic rng, 1-arg deprecated sampler, and non-swallowing error propagation
        c1, l1 = fine_mixed_cells(f; rng = MersenneTwister(99), show_progress = false)
        c2, l2 = fine_mixed_cells(f; rng = MersenneTwister(99), show_progress = false)
        @test l1 == l2
        @test indices.(c1) == indices.(c2)
        c_gauss, l_gauss = fine_mixed_cells(f, MS.gaussian_lifting_sampler;
            rng = MersenneTwister(99), show_progress = false, balance = true)
        @test sum(volume, c_gauss) == 924
        @test sort(indices.(mixed_cells(support(f), l_gauss))) == sort(indices.(c_gauss))

        rng_1arg = MersenneTwister(5)
        one_arg_sampler(n) = MS.uniform_lifting_sampler(rng_1arg, n, 1)
        c_dep, _ = fine_mixed_cells(f, one_arg_sampler; show_progress = false)
        @test sum(volume, c_dep) == 924

        bad_sampler(n, attempt) = throw(DomainError(attempt, "sampler bug"))
        @test_throws DomainError fine_mixed_cells(f, bad_sampler; show_progress = false)
    end

    @testset "Overflow error messages" begin
        f = equations(cyclooctane())
        @test_throws ArgumentError MS.mixed_volume(f)
        F = [f; randn(2, 18) * [MP.variables(f); 1]]
        A = support(F)
        lifting = map(Ai -> rand(-Int32(2^20):Int32(2^20), size(Ai, 2)), A)
        cells = mixed_cells(A, lifting)
        @test_deprecated is_fully_mixed_cell(first(cells), A, lifting)
        @test all(is_fine, cells)
        @test sum(volume, cells) == 32768
        @test sum(volume, first(fine_mixed_cells(F))) == 32768
    end

    @testset "Bugfix#1" begin
        lift = Array{Int32,1}[
            [-312, 347, 823, 901],
            [-1021, -296, -421, -491, -9, 168, -905, -79, -610, -898],
            [489, 385, -540, 612, 792, -986, 697, 695, 842, -731],
            [-126, 677, -699, 96, -270, 186, 263, 75, -765, 68],
            [-230, 173, 142, 531, 218, 668, -305, 177, -710, -94],
            [283, -967, 530, 226, -452, -557, 501, -828],
            [-656, -75, -709, -588],
            [407, 920, 330, 265],
            [157, 2, 524, 417, -449, -897, -19, -603, -209, 257],
            [-683, 763, 1023, 983, -863, -727, 211, -466, 998, -644],
            [-916, 661, 401, 808, 979, -793, -815, 155, -1018, -409],
            [1015, -274, -71, 955, 100, 433, 249, -552],
            [-523, -225, 997, -784, -884],
            [457, -579, 749],
            [624, -74, -563, 861, 86],
            [
             -428,
             75,
             274,
             283,
             691,
             -782,
             513,
             -915,
             -189,
             279,
             793,
             624,
             -741,
             -698,
             -94,
             945,
             -58,
             -164,
            ],
            [
             533,
             -156,
             -488,
             539,
             718,
             724,
             -32,
             -845,
             441,
             -273,
             137,
             511,
             -1005,
             -856,
             -788,
             824,
             279,
             -12,
            ],
        ]
        f = equations(cyclooctane())
        F = [f; randn(2, 18) * [MP.variables(f); 1]]
        A = support(F)
        cells = mixed_cells(A, lift)
        @test !isempty(cells)
        @test sum(volume, cells) == 32768
    end
    @testset "Bugfix#30" begin
        As = Matrix{Int64}[
            [1 0 1 0 1 1 0; 0 1 1 0 1 1 0; 0 0 0 1 -1 0 0],
            [1 1 0; 1 1 0; -1 0 0],
            [0 1 0; 1 1 0; 0 0 0]
        ]
        weights = [
            [2, 4, 1, 4, 5, 4, 3],
            [1, 4, 3],
            [5, 5, 2]
        ]
        @test mixed_volume(As, algorithm=:regeneration) == 3
        @test mixed_volume(As, algorithm=:total_degree) == 3
        cells = mixed_cells(As, weights)
        @test length(cells) == 3
        @test volume.(cells) == [1, 1, 1]
        @test sort(normal.(cells)) == [[-4.0, 1.0, -3.0], [2.0, -3.0, -4.0], [3.0, -3.0, -2.0]]
    end

    @testset "Overflow bounds" begin
        # Underestimated bounds let the Int32 fast paths wrap around silently.
        # Expected values verified by brute-force enumeration of all cells.
        A = [
            [0 24 12 9 4 9; 1 5 2 0 12 11; 15 6 26 24 2 23],
            [0 25 22 0; 9 23 24 24; 14 25 11 7],
            [16 20 18 18; 12 24 20 15; 6 28 0 30],
        ]
        lift = [
            [786261, 716467, 533220, -891724, 877712, 124907],
            [-69575, 347349, 297421, -368259],
            [-187312, -460139, -867041, 868538],
        ]
        cells = mixed_cells(A, lift)
        @test length(cells) == 11
        @test sum(volume, cells) == 21123

        A = [
            [8 1 6 8 5 7 4 5 7; 1 7 10 8 6 5 9 10 7; 8 2 10 1 8 5 2 10 10; 4 5 6 8 6 10 7 8 7; 6 7 5 6 2 3 8 4 9],
            [0 1 5 1 2 10 0 2 2; 9 3 9 9 8 1 0 0 6; 10 9 1 8 10 6 10 3 4; 9 5 4 9 9 3 6 7 8; 0 10 2 2 4 9 5 0 3],
            [2 6 0 6 8 6; 5 1 1 9 9 6; 8 7 10 2 4 4; 10 2 2 10 6 9; 7 3 6 7 10 10],
            [0 2 8 0 1 6 1 5 4; 10 0 10 0 8 0 4 6 9; 6 1 1 4 0 7 5 9 4; 1 2 5 5 9 3 5 7 8; 4 0 5 10 0 8 8 4 9],
            [5 2 8 7 10 6 7; 4 2 9 0 10 10 9; 3 6 7 0 7 1 2; 5 0 3 8 8 10 1; 4 7 4 3 10 7 1],
        ]
        @test mixed_volume(A, algorithm = :regeneration) == 1119513
        @test mixed_volume(A, algorithm = :total_degree) == 1119513
    end

    @testset "Int64 circuit tables" begin
        # These need circuit tables beyond Int32, which used to throw an OverflowError.
        # Expected values verified by brute-force enumeration of all cells.
        A = [
            [28 34 27 80 59 98; 41 28 45 103 66 14; 22 36 117 108 58 11; 40 98 81 99 52 43],
            [75 65 93 91 46 46; 37 1 78 119 88 7; 115 65 68 17 41 67; 70 62 74 118 9 50],
            [106 35 2 39 33 79; 31 89 26 15 59 107; 27 79 76 6 30 16; 38 82 47 38 108 39],
            [84 87 8 33 90 47; 3 11 55 61 26 31; 3 44 104 81 39 17; 41 45 74 111 18 113],
        ]
        @test mixed_volume(A, algorithm = :regeneration) == 404441984
        @test mixed_volume(A, algorithm = :total_degree) == 404441984
        @test mixed_volume(A, threads = true) == 404441984

        # lifting too large for Int32 dot products
        A = [
            [388 91 22 62 332; 273 258 70 105 263; 73 319 87 109 358],
            [98 277 214 204 394; 144 279 124 146 8; 98 318 106 20 15],
            [111 106 283 184 247; 308 76 11 253 381; 241 184 249 282 243],
        ]
        lift = [
            [-191983741, -83874253, -174357837, 178798983, -316331603],
            [417735239, -536306775, -505198336, 355914830, 333007717],
            [-424101032, 158185279, -335004225, -238058356, -183751679],
        ]
        @test sum(volume, mixed_cells(A, lift)) == 62259741
        @test sum(volume, mixed_cells(A, lift; threads = true)) == 62259741
    end

    @testset "Multithreading" begin
        # CI runs the tests with several threads, see run_tests.yml
        f = equations(cyclic(10))
        @test mixed_volume(f; threads = true) == 35940
        @test mixed_volume(support(f); threads = true) == 35940
        @test_throws ArgumentError mixed_volume(f; threads = true, algorithm = :total_degree)

        A = support(equations(cyclic(9)))
        lift = map(Ai -> rand(-Int32(2^15):Int32(2^15), size(Ai, 2)), A)
        key(c) = (c.indices, c.volume, c.normal)
        cells = mixed_cells(A, lift; threads = true)
        @test sort(key.(cells)) == sort(key.(mixed_cells(A, lift)))

        cells_fm10, lift_fm10 = fine_mixed_cells(f; threads = true, show_progress = false)
        @test sum(volume, cells_fm10) == 35940
        @test all(is_fine, cells_fm10)

        # Integer thread counts
        for nt in (1, 2, 4, Int32(2))
            @test (@inferred mixed_volume(f; threads = nt, show_progress = false)) == 35940
            @test (@inferred mixed_volume(support(f); threads = nt, show_progress = false)) == 35940
            cells_nt = @inferred mixed_cells(A, lift; threads = nt)
            @test sort(key.(cells_nt)) == sort(key.(mixed_cells(A, lift)))
        end
        @test (@inferred mixed_volume(f; threads = true)) == 35940
        @test mixed_volume(equations(cyclic(5)); threads = 1, algorithm = :total_degree, show_progress = false) == 70
        @test_throws ArgumentError mixed_volume(f; threads = 2, algorithm = :total_degree)
        for bad_t in (0, -1)
            @test_throws ArgumentError mixed_volume(f; threads = bad_t)
            @test_throws ArgumentError mixed_cells(A, lift; threads = bad_t)
            @test_throws ArgumentError fine_mixed_cells(f; threads = bad_t, show_progress = false)
            @test_throws ArgumentError fine_refinement(A, lift; threads = bad_t)
        end

        f7 = equations(cyclic(7))
        A7 = support(f7)
        w7 = map(Ai -> rand(MersenneTwister(11), -1:1, size(Ai, 2)), A7)
        for nt in (1, 2, 4)
            c_fm, _ = @inferred Nothing fine_mixed_cells(A7; threads = nt, rng = MersenneTwister(3), show_progress = false)
            @test sum(volume, c_fm) == 924
            @test all(is_fine, c_fm)

            c_fr, _ = @inferred Nothing fine_refinement(A7, w7; threads = nt, rng = MersenneTwister(3))
            @test sum(volume, c_fr) == 924
            @test all(is_fine, c_fr)
        end

        # Early abort on non-fine lifting in parallel fine_mixed_cells without breaking mixed_cells
        zero_first(rng, n, attempt) = attempt == 1 ? zeros(Int64, n) : MS.uniform_lifting_sampler(rng, n, attempt)
        for nt in (true, 2)
            @test fine_mixed_cells(A7, zero_first; max_tries = 1, threads = nt, rng = MersenneTwister(13), show_progress = false) === nothing
            c_retry, _ = fine_mixed_cells(A7, zero_first; max_tries = 3, threads = nt, rng = MersenneTwister(13), show_progress = false)
            @test sum(volume, c_retry) == 924
            @test all(is_fine, c_retry)
        end
        # mixed_cells still returns all cells for a non-generic (all-zero) lifting in parallel
        w_zero = map(Ai -> zeros(Int64, size(Ai, 2)), A7)
        @test sum(volume, mixed_cells(A7, w_zero; threads = 2)) == 924
    end

    @testset "max_volume early abort" begin
        f7 = equations(cyclic(7))
        A7 = support(f7) # MV = 924
        w7 = map(Ai -> rand(MersenneTwister(19), -1:1, size(Ai, 2)), A7)

        for threads in (false, true, 1, 2, 4)
            # Exact boundary: MV == max_volume succeeds, MV - 1 aborts
            @test (@inferred Nothing mixed_volume(A7; show_progress = false, threads = threads, max_volume = 924)) == 924
            @test (@inferred Nothing mixed_volume(A7; show_progress = false, threads = threads, max_volume = 923)) === nothing
            @test mixed_volume(A7; show_progress = false, threads = threads, max_volume = 0) === nothing
            @test mixed_volume(A7; show_progress = false, threads = threads, max_volume = -1) === nothing
            @test mixed_volume(A7; show_progress = false, threads = threads, max_volume = big(10)^30) == 924

            res_fm_ok = @inferred Nothing fine_mixed_cells(A7; show_progress = false, threads = threads, rng = MersenneTwister(5), max_volume = 924)
            @test res_fm_ok !== nothing && sum(volume, res_fm_ok[1]) == 924
            @test (@inferred Nothing fine_mixed_cells(A7; show_progress = false, threads = threads, rng = MersenneTwister(5), max_volume = 923)) === nothing
            @test fine_mixed_cells(A7; show_progress = false, threads = threads, rng = MersenneTwister(5), max_volume = 0) === nothing
            @test fine_mixed_cells(A7; show_progress = false, threads = threads, rng = MersenneTwister(5), max_volume = -1) === nothing
            res_fm_big = fine_mixed_cells(A7; show_progress = false, threads = threads, rng = MersenneTwister(5), max_volume = big(10)^30)
            @test res_fm_big !== nothing && sum(volume, res_fm_big[1]) == 924

            res_fr_ok = @inferred Nothing fine_refinement(A7, w7; threads = threads, rng = MersenneTwister(5), max_volume = 924)
            @test res_fr_ok !== nothing && sum(volume, res_fr_ok[1]) == 924
            @test (@inferred Nothing fine_refinement(A7, w7; threads = threads, rng = MersenneTwister(5), max_volume = 923)) === nothing
            @test fine_refinement(A7, w7; threads = threads, rng = MersenneTwister(5), max_volume = 0) === nothing
            @test fine_refinement(A7, w7; threads = threads, rng = MersenneTwister(5), max_volume = -1) === nothing
            res_fr_big = fine_refinement(A7, w7; threads = threads, rng = MersenneTwister(5), max_volume = big(10)^30)
            @test res_fr_big !== nothing && sum(volume, res_fr_big[1]) == 924
        end

        # Also works with :total_degree in mixed_volume
        A5 = support(equations(cyclic(5))) # MV = 70
        @test mixed_volume(A5; algorithm = :total_degree, show_progress = false, max_volume = 70) == 70
        @test mixed_volume(A5; algorithm = :total_degree, show_progress = false, max_volume = 69) === nothing
        @test mixed_volume(A5; algorithm = :total_degree, show_progress = false, max_volume = -1) === nothing

        # Zero mixed volume edge case: max_volume = 0 succeeds, max_volume = -1 aborts
        A_zero = [[0 1; 0 0], [0 1; 0 0]]
        w_zero2 = [[0, 1], [0, 1]]
        for threads in (false, 2)
            @test mixed_volume(A_zero; show_progress = false, threads = threads, max_volume = 0) == 0
            @test mixed_volume(A_zero; show_progress = false, threads = threads, max_volume = -1) === nothing
            res_fm0 = fine_mixed_cells(A_zero; show_progress = false, threads = threads, max_volume = 0)
            @test res_fm0 !== nothing && isempty(res_fm0[1])
            @test fine_mixed_cells(A_zero; show_progress = false, threads = threads, max_volume = -1) === nothing
            res_fr0 = fine_refinement(A_zero, w_zero2; threads = threads, max_volume = 0)
            @test res_fr0 !== nothing && isempty(res_fr0[1])
            @test fine_refinement(A_zero, w_zero2; threads = threads, max_volume = -1) === nothing
        end

        # Early abort on max_volume must NOT retry max_tries times
        for threads in (false, 2)
            attempts_fm = Ref(0)
            counting_fm(rng, n, attempt) = (attempts_fm[] = max(attempts_fm[], attempt); MS.uniform_lifting_sampler(rng, n, attempt))
            @test fine_mixed_cells(A7, counting_fm; show_progress = false, max_tries = 10, threads = threads, max_volume = 10) === nothing
            @test attempts_fm[] == 1

            attempts_fr = Ref(0)
            counting_fr(rng, n, attempt) = (attempts_fr[] = max(attempts_fr[], attempt); MS.uniform_lifting_sampler(rng, n, attempt))
            @test fine_refinement(A7, w7, counting_fr; max_tries = 10, threads = threads, max_volume = 10) === nothing
            @test attempts_fr[] == 1
        end

        # Atomic volume cap helper overflow guard
        tv = Threads.Atomic{Int}(typemax(Int) - 5)
        @test MS._add_volume_exceeds!(tv, 10, typemax(Int))
        @test tv[] == typemax(Int) - 5
        @test !MS._add_volume_exceeds!(tv, 5, typemax(Int))
        @test tv[] == typemax(Int)
    end

    @testset "Pre-release fixes & Int64 interface" begin
        # 1. Primary Int64 interface for support() while working in Int32 internally when feasible
        f5 = equations(cyclic(5))
        S64 = support(f5)
        @test S64 isa Vector{Matrix{Int64}}
        S32 = support(f5, MP.variables(f5), Int32)
        @test S32 isa Vector{Matrix{Int32}}
        @test (@inferred mixed_volume(S64; show_progress = false)) == 70
        @test (@inferred mixed_volume(S32; show_progress = false)) == 70
        # Int64 lifting of magnitude 10^12 still uses Int32 circuit tables internally via limit32
        A_int = [Int64[0 3 0 1; 0 0 3 1], Int64[0 2 0 1; 0 0 2 1]]
        w_12 = [Int64[0, 0, 0, Int64(10)^12], Int64[0, 0, 0, Int64(10)^12]]
        _, target_tr = MS.iterator_traversers(convert(Vector{Matrix{Int32}}, A_int), w_12)
        @test target_tr.allow32
        @test target_tr.limit32 > 0
        @test !target_tr.use64

        # 2. Varargs mixed_volume works for both threads=false and threads=true
        A1 = [0 1 0; 0 0 1]
        A2 = [0 1 0; 0 0 1]
        @test mixed_volume(A1, A2; show_progress = false) == 1
        @test mixed_volume(A1, A2; threads = true, show_progress = false) == 1
        @test mixed_volume(f5...; show_progress = false) == 70
        @test mixed_volume(f5...; threads = true, show_progress = false) == 70

        # 3. Zero-dimensional supports (constants, duplicate points, negative monomials, 0-col) & n=1
        for A_deg in (
            [reshape(Int64[0, 0], 2, 1), Int64[0 1; 0 1]],
            [Int64[0 1; 0 1], reshape(Int64[0, 0], 2, 1)],
            [Int64[0 0; 0 0], Int64[0 1; 0 1]],
            [reshape(Int64[-1, -2], 2, 1), Int64[0 1; 0 1]],
            [zeros(Int64, 2, 0), Int64[0 1; 0 1]],
        )
            @test mixed_volume(A_deg; algorithm = :regeneration, show_progress = false) == 0
            @test mixed_volume(A_deg; algorithm = :total_degree, show_progress = false) == 0
            @test mixed_volume(A_deg; threads = 2, show_progress = false) == 0
            @test mixed_volume(A_deg; show_progress = false, max_volume = 0) == 0
            @test mixed_volume(A_deg; show_progress = false, max_volume = -1) === nothing
            w_deg = [zeros(Int64, size(Ai, 2)) for Ai in A_deg]
            @test isempty(mixed_cells(A_deg, w_deg))
            @test isempty(mixed_cells(A_deg, w_deg; threads = 2))
            @test isempty(collect(MixedCellIterator(A_deg, w_deg)))
            res_fm = fine_mixed_cells(A_deg; show_progress = false)
            @test res_fm !== nothing && isempty(res_fm[1])
            res_fr = fine_refinement(A_deg, w_deg)
            @test res_fr !== nothing && isempty(res_fr[1])
        end
        @test_throws ArgumentError mixed_volume(Matrix{Int64}[]; show_progress = false)
        @test_throws ArgumentError fine_mixed_cells(Matrix{Int64}[]; show_progress = false)
        @test_throws ArgumentError fine_refinement(Matrix{Int64}[], Vector{Int64}[])

        # Univariate n=1
        A_1d = [Int64[0 3]]
        @test mixed_volume(A_1d; show_progress = false) == 3
        @test sum(volume, first(fine_mixed_cells(A_1d; show_progress = false))) == 3
        @test sum(volume, first(fine_refinement(A_1d, [Int64[0, 0]]))) == 3

        # 4. Mismatched lifting / sampler lengths throw ArgumentError instead of @inbounds UB
        @test_throws ArgumentError MixedCellIterator([A1, A2], [[0, 1], [0, 1]])
        @test_throws ArgumentError mixed_cells([A1, A2], [[0, 1, 2]])
        @test_throws ArgumentError mixed_cells([A1, A2], [[0, 1], [0, 1]]; threads = 2)
        @test_throws ArgumentError fine_refinement([A1, A2], [[0, 1], [0, 1]])
        short_sampler(rng, n, attempt) = zeros(Int64, max(0, n - 1))
        @test_throws ArgumentError fine_mixed_cells([A1, A2], short_sampler; show_progress = false)
        @test_throws ArgumentError fine_refinement([A1, A2], [[0, 0, 0], [0, 0, 0]], short_sampler)

        # 5. compute_dot_bound! saturates on Int128 overflow so compute_inequality_dots! throws
        idx10 = MS.CayleyIndexing(fill(3, 10))
        C10 = zeros(Int32, 20, 30)
        cell64 = MS.MixedCellTable{Int64}([(1, 2) for _ = 1:10], C10, idx10; fill_circuit_table = false)
        cell64.volume = Int64(4) * Int64(10)^18
        cell64.table_col_bound .= Int64(4) * Int64(10)^18
        MS.compute_dot_bound!(cell64, Int64(4) * Int64(10)^18)
        @test cell64.dot_bound == typemax(Int128)
        @test_throws OverflowError MS.compute_inequality_dots!(cell64, fill(Int64(4) * Int64(10)^18, 30), Int64(4) * Int64(10)^18)
        # inequality_dot throws OverflowError on Int128 overflow
        cell64.circuit_table .= Int64(4) * Int64(10)^18
        τ_huge = [mod1(k, 3) == 1 ? Int64(4) * Int64(10)^18 : -Int64(4) * Int64(10)^18 for k = 1:30]
        @test_throws OverflowError MS.inequality_dot(cell64, MS.CayleyIndex(1, 3, 0), τ_huge)

        # 6. balance=true does not overflow Int64 or inflate non-vertices below active-vertex floor
        A_ext = [Int64[0 0 100; 0 1 0], Int64[0 1; 0 0]]
        w_ext = [Int64[0, 0, 0], Int64[0, -Int64(10)^18]]
        c_unbal, l_unbal = fine_refinement(A_ext, w_ext; rng = MersenneTwister(1), balance = false)
        c_bal, l_bal = fine_refinement(A_ext, w_ext; rng = MersenneTwister(1), balance = true)
        @test length(c_bal) == 1 && sum(volume, c_bal) == 1
        @test l_bal[1][3] == min(l_unbal[1][3], min(Int64(0), l_bal[1][1], l_bal[1][2]))
        @test indices.(mixed_cells(A_ext, l_bal)) == indices.(c_bal)
        det_sampler(rng, n, attempt) = n == 2 ? Int64[0, 0] : Int64[0, 1, 1000]
        c_det, l_det = fine_refinement(A_ext, w_ext, det_sampler; balance = true)
        @test length(c_det) == 1 && l_det[1][3] == 0
        big_sampler(rng, n, attempt) = n == 2 ? Int64[0, -Int64(10)^18] : Int64[0, 1, 0]
        fm_bal = fine_mixed_cells(A_ext, big_sampler; show_progress = false, balance = true)
        @test fm_bal !== nothing && length(fm_bal[1]) == 1 && fm_bal[2][1][3] == 0

        # 7. compute_normal! avoids Float64 cancellation on large Int64 liftings with small diffs
        w_canc = [Int64[Int64(10)^18, Int64(10)^18 + 1, Int64(10)^18 + 2],
                  Int64[Int64(10)^18, Int64(10)^18 + 3, Int64(10)^18 + 5]]
        cells_canc = mixed_cells([A1, A2], w_canc)
        @test length(cells_canc) == 1
        @test normal(cells_canc[1]) ≈ [-3.0, -4.0]

        # 8. table_update! handles negative d without InexactError
        A_small = [Int32[0 0 1 1; 0 2 0 1], Int32[0 0 1 2; 0 1 1 0]]
        mct = MS.MixedCellTable([(2, 3), (1, 3)], MS.cayley(A_small), MS.CayleyIndexing([4, 4]))
        ineq_neg = MS.CayleyIndex(2, 4, 4)
        @test MS.circuit_first(mct, ineq_neg, 2) < 0
        @test MS.exchange_column(mct, MS.exchange_first, ineq_neg, 10).volume == 1

        # 9. Checked degree and normalize_supports overflow guards
        @test_throws OverflowError MS.degree(Int32[typemax(Int32) 0; 1 0])
        @test_throws OverflowError MS.normalize_supports([Int32[-Int32(2)^30 Int32(2)^30; 0 1]])

        # 10. Lifting samplers clamp cleanly at large attempt numbers
        u60 = MS.uniform_lifting_sampler(MersenneTwister(1), 5, 60)
        g60 = MS.gaussian_lifting_sampler(MersenneTwister(1), 5, 60)
        @test all(x -> abs(Int128(x)) ≤ Int128(typemax(Int64)), u60)
        @test all(x -> abs(Int128(x)) ≤ Int128(typemax(Int64)), g60)
        @test any(!iszero, u60)

        # 11. _ntasks clamps to Threads.nthreads()
        @test MS._ntasks(Threads.nthreads() + 10) == Threads.nthreads()
    end


end