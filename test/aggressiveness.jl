using Test
import RootsAndPoles as RP
using StableRNGs
using StaticArrays

@testset "aggressiveness gate" begin
    f(z) = (z - (0.2 - 0.9995im)) * (z - (-0.4 + 0.3im)) / (z - (0.5 + 0.5im))

    @testset "gate off is reference" begin
        pts = [-1 - 1im, 1 - 1im, -1 + 1im, 1 + 1im]
        r1, p1 = RP.rootsandpoles(f, RP.ComplexMesh(pts; rng=StableRNG(1)))
        r2, p2 = RP.rootsandpoles(f, RP.ComplexMesh(pts; rng=StableRNG(1)),
            RP.FinderParams(aggressiveness = nothing))
        @test r1 == r2 && p1 == p2   # default IS the gate-off path
    end

    @testset "cap arithmetic" begin
        # dict with 5 Candidate, 3 Extreme, 2 Gradient; cap 7 →
        # extremes dropped first (3), then lowest-rank gradient slot.
        E1 = (1, 2); E2 = (1, 3); E3 = (2, 3)              # extremes
        G1 = (1, 100); G2 = (1, 200)                       # gradient, ranked (lowest rank last)
        C = [(1, 4), (2, 4), (3, 4), (5, 6), (5, 7)]       # candidates
        es = Dict{RP.EDGETYPE,RP.SpecialEdge.T}()
        for e in (E1, E2, E3); es[e] = RP.SpecialEdge.Extreme; end
        for e in (G1, G2); es[e] = RP.SpecialEdge.Gradient; end
        for e in C; es[e] = RP.SpecialEdge.Candidate; end
        ga = RP.GradientAnalysis(
            Dict{RP.TRIANGLETYPE,SVector{2,Float64}}(),
            Float64[], Float64[], RP.EDGETYPE[G1, G2])

        ndrop = RP.apply_insertion_cap!(es, ga, 7)
        dext, dgrad, dskn, dcnd = ndrop
        @test (dext, dgrad, dskn, dcnd) == (3, 0, 0, 0)
        @test length(es) == 7
        @test all(!=(E1), keys(es)) && all(!=(E2), keys(es)) && all(!=(E3), keys(es))
        @test all(e -> es[e] == RP.SpecialEdge.Candidate, C)

        # gradient-slot truncation kicks in only after extremes are exhausted
        es2 = Dict{RP.EDGETYPE,RP.SpecialEdge.T}(e => RP.SpecialEdge.Gradient for e in (G1, G2))
        merge!(es2, Dict(e => RP.SpecialEdge.Candidate for e in C))
        ga2 = RP.GradientAnalysis(Dict{RP.TRIANGLETYPE,SVector{2,Float64}}(),
                                  Float64[], Float64[], RP.EDGETYPE[G1, G2])
        d2 = RP.apply_insertion_cap!(es2, ga2, 5)
        @test d2 == (0, 2, 0, 0) && length(es2) == 5

        # candidates only fall as a last resort (hard-cap territory)
        es2 = Dict{RP.EDGETYPE,RP.SpecialEdge.T}(e => RP.SpecialEdge.Candidate for e in C)
        ga2 = RP.GradientAnalysis(Dict{RP.TRIANGLETYPE,SVector{2,Float64}}(),
                                  Float64[], Float64[], RP.EDGETYPE[])
        d2 = RP.apply_insertion_cap!(es2, ga2, 3)
        @test d2 == (0, 0, 0, 2) && length(es2) == 3

        # cap above total: nothing dropped
        es3 = Dict(es)
        ga3 = RP.GradientAnalysis(Dict{RP.TRIANGLETYPE,SVector{2,Float64}}(),
                                  Float64[], Float64[], RP.EDGETYPE[])
        d3 = RP.apply_insertion_cap!(es3, ga3, 100)
        @test d3 == (0, 0, 0, 0) && length(es3) == length(es)
    end

    @testset "median scale" begin
        @test RP._medianlength(Float64[]) == 0.0
        @test RP._medianlength([3.0]) == 3.0
        @test RP._medianlength([1.0, 2.0, 100.0]) == 2.0
        @test RP._medianlength([1.0, 2.0, 3.0, 100.0]) == 2.5
    end

    @testset "medlen indicator drifts less than reference under refinement" begin
        # On a refined rectangular lattice, the reference scale (global
        # minlength) shrinks monotonically toward 0 while the gated scale
        # (median) tracks the bulk edge length. Assert the ratio
        # minlength/median → 0 across refinements, i.e. the two scales
        # diverge — the drift the median removes.
        m = RP.ComplexMesh(RP.rectangulardomain(complex(-3, -1), complex(3, 1), 0.5);
            rng=StableRNG(1))
        lens() = [RP.edge_length(m, e) for e in RP.each_solid_edge(m)]
        l1 = lens()
        med1 = RP._medianlength(l1); min1 = minimum(l1)
        for _ in 1:2
            es2 = Dict{RP.EDGETYPE,RP.SpecialEdge.T}()
            foreach(e -> es2[minmax(e...)] = RP.SpecialEdge.Gradient, collect(RP.each_solid_edge(m)))
            sp = Set{RP.TRIANGLETYPE}()
            RP.midpointcoords!(sp, m, es2, Set(m.coords))
            RP.addpoints!(m)
        end
        l3 = lens()
        med3 = RP._medianlength(l3); min3 = minimum(l3)
        @test min1/med1 > min3/med3   # reference scale drifts; median tracks the pool
        @test med3 ≈ med1/4           # median halves per midpoint refinement
    end

    @testset "shipped config solves the fixture" begin
        pts = [-1 - 1im, 1 - 1im, -1 + 1im, 1 + 1im]
        ag = RP.AggressivenessParams()   # growth_cap_factor = 2.0
        r, p = RP.rootsandpoles(f, RP.ComplexMesh(pts; rng=StableRNG(1)),
            RP.FinderParams(aggressiveness = ag))
        @test approxmatch(r, [0.2 - 0.9995im, -0.4 + 0.3im])
        @test approxmatch(p, [0.5 + 0.5im])
    end
end
