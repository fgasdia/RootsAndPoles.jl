@testset "FinderParams" begin
    @test isconcretetype(FinderParams)

    pa = FinderParams()
    pb = FinderParams(tol=1e-99)

    @test pa != pb
end

@testset "ComplexMesh" begin
    coords = [-1-1im, 1-1im, 1+1im, -1+1im]
    scoords = reim.(float(coords))
    a = @inferred ComplexMesh(coords)
    a.fvals .= 0 + 0im
    b = @inferred ComplexMesh(coords; rng=Random.default_rng())
    c = @inferred ComplexMesh(scoords)

    @test a.coords == b.coords
    @test a.coords == c.coords

    @test num_solid_vertices(a) == DT.num_solid_vertices(a.tri)
    @test length(coords) == length(a.coords)
    @test length(a.coords) == DT.num_solid_vertices(a.tri)
    @test length(a.coords) == length(a.fvals)

    @test lastindex(a) == lastindex(a.coords)
    
    d = copy(a)
    @test d.coords == a.coords
    @test d.fvals == a.fvals
    @test d.tri == a.tri
    @test d.rng == a.rng

    push!(d.coords, (0.0, 0.0))
    @test a.coords != d.coords

    push!(c.coords, (0.0, 0.0))
    @test c.coords == scoords  # modifies scoords in-place

    # `copy` must not alias triangulation internals
    @test d.tri !== a.tri  # distinct objects, not just equal

    neighbors_before = collect(DT.get_neighbours(a.tri, 1))
    DT.add_point!(d.tri, (99.0, 99.0))          # mutate ONLY the copy
    @test collect(DT.get_neighbours(a.tri, 1)) == neighbors_before

    # types
    @test DT.triangle_type(a.tri) == RP.TRIANGLETYPE
    @test DT.edge_type(a.tri) == RP.EDGETYPE
    @test DT.number_type(a.tri) == Float64

    # coord
    c1 = @inferred RP.coord(a, 1)
    c2 = @inferred RP.coord(a, 1, 2)
    coordtype = NTuple{2, Float64}
    @test c1 isa coordtype
    @test c2 isa Tuple{coordtype, coordtype}

    for i in eachindex(coords)
        cai = RP.coord(a,i)
        @test cai == reim(float(coords[i]))
        @test cai == DT.get_point(a.tri, i)
    end

    # fval
    f1 = @inferred RP.fval(a, 1)
    f2 = @inferred RP.fval(a, 1, 2)
    @test f1 isa ComplexF64
    @test f2 isa Tuple{ComplexF64, ComplexF64}

    # quadrant
    q1 = @inferred RP.quadrant(b, 1)
    q2 = @inferred RP.quadrant(b, 1, 2)
    @test length(q1) == 1
    @test length(q2) == 2
    @test q1 == RP.quadrant(RP.fval(b, 1))

    # edge_length
    firstedge = first(each_solid_edge(a.tri))
    e1 = @inferred RP.edge_length(a, firstedge)
    @test e1 == DT.edge_length(a.tri, firstedge)
    @test e1 isa Float64

    # each_solid_...
    @inferred RP.each_solid_edge(a)
    @inferred RP.each_solid_triangle(a)
    
    # get_...
    @inferred RP.get_adjacent(a, firstedge)
    @inferred RP.get_adjacent(a, firstedge[1], firstedge[2])
    @inferred RP.get_neighbours(a, 1)

    # midpoint
    m = @inferred RP.midpoint(a, 1, 2)
    @test m == (0.0, -1.0)  # between (-1, -1) and (1, -1)

    # addpoints
    @test length(scoords) > num_solid_vertices(c)  # we pushed to scoords above
    @inferred RP.addpoints!(c)
    for i in eachindex(scoords)
        @test DT.get_point(c.tri, i) == scoords[i]
    end

    # rng
    rng1 = Random.MersenneTwister()
    rng2 = Random.Xoshiro()
    r1 = ComplexMesh(coords; rng=rng1)
    r2 = ComplexMesh(coords; rng=rng2)
    @test r1.rng == rng1
    @test r2.rng == rng2

    @testset "evalfcn!" begin
        fun = abs2
        @inferred RP.evalfcn!(fun, a, 1)

        @test RP.fval(a, 2) == fun(coords[2])
        @test RP.fval(a, 3) == fun(coords[3])

        @test RP.quadrant(a, 2) == RP.quadrant(fun(coords[2]))
        @test RP.quadrant(a, 3) == RP.quadrant(fun(coords[3]))

        fun2(z) = 3
        RP.evalfcn!(fun2, a, 3)  # only apply fun2 to indices 3 and 4

        @test RP.fval(a, 2) == fun(complex(coords[2]))
        @test RP.fval(a, 3) == fun2(complex(coords[3]))
    end
end

@testset "copy can be refined" begin
    # A copied mesh must refine like the original: its triangulation reads its own coordinates.
    f(z) = (z - 1)*(z + 1im)/(z - 0.5im)
    coords = [(x, y) for x in range(-2, 2, length=12) for y in range(-2, 2, length=12)]
    mesh = ComplexMesh(coords; rng=StableRNG(1))
    snapshot = copy(mesh)
    @test snapshot.coords === DT.get_points(snapshot.tri)
    @test snapshot.coords !== mesh.coords
    z1, p1 = rootsandpoles(f, mesh)
    z2, p2 = rootsandpoles(f, snapshot)
    @test z2 == z1
    @test p2 == p1
    @test approxmatch(z1, [1, -1im])
    @test approxmatch(p1, [0.5im])
end

@testset "GradientAnalysis" begin
    @test isconcretetype(RP.GradientAnalysis)

    ga = RP.GradientAnalysis(
        Dict{RP.TRIANGLETYPE,SVector{2,Float64}}(),
        Vector{Float64}(),
        Vector{Float64}(),
        Vector{RP.EDGETYPE}()
    )
    push!(ga.gradients, 
        (1,2,3)=>SVector(0.0,0.0), (4,5,6)=>SVector(0.0, 1.0), (7,8,9)=>SVector(1.0,1.5)
    )
    push!(ga.indicators, 0.0, 0.1, 0.2, 0.3)
    push!(ga.remainingedgelengths, 1.0, 2.0, 3.0, 4.0)

    @test length(ga.indicators) == 4
    @test length(ga.remainingedgelengths) == 4
    @test length(ga.gradients) == 3

    @inferred empty!(ga)
    for f in fieldnames(typeof(ga))
        @test isempty(getfield(ga, f))
    end
end

@testset "deduplication" begin
    @test RP.toldigits(1e-9) == 8
    @test RP.toldigits(5e-9) == 8
    @test RP.toldigits(1e-3) == 2
    @test RP.toldigits(1) == -1
    @test RP.toldigits(10) == -2

    v = [1.332, 1.331, 1.395, 1.320, 1.301]
    v2 = copy(v)
    RP.dedupe!(v; digits=RP.toldigits(1e-3))
    RP.dedupe!(v2; tol=1e-3)
    @test v == [1.332, 1.395, 1.320, 1.301]
    @test v == v2
end

function test_accuracy_achieved()
    f(z) = (z - (0.2 + 0.3im)) / (z - (-0.5 - 0.5im))
    mesh = ComplexMesh(RP.rectangulardomain(-1-1im, 1+1im, 0.5); rng=RNG)
    it = MeshIterations(mesh)
    tol = 1e-9
    roots, poles = rootsandpoles(f, mesh, FinderParams(tol=tol); refinement_mode=:regular, iterations=it)
    @test it.refinement_mode[end] == :accuracy_achieved
    @test roots ≈ [0.2 + 0.3im] atol = tol
    @test maximum(RP.edge_length(mesh, e) for e in RP.findcandidateedges(mesh)) <= tol
end

function test_aborted_empty_edgestosplit()
    f(z) = (z - (0.2 + 0.3im)) / (z - (-0.5 - 0.5im))
    mesh = ComplexMesh([-1-1im, 1-1im, -1+1im, 1+1im]; rng=RNG)
    it = MeshIterations(mesh)
    tol = 1e-9
    roots, poles = rootsandpoles(f, mesh, FinderParams(tol=tol); refinement_mode=:regular, iterations=it)
    @test it.refinement_mode[end] == :aborted_empty_edgestosplit
    @test isempty(roots)
end

@testset "refinement_mode" begin
    test_accuracy_achieved()
    test_aborted_empty_edgestosplit()
end

@testset "#37: ghost triangles" begin
    # Reproduction from issue #37. Ghost triangles should not be split.
    f(z) = (z - (0.2 - 0.9995im))*(z - (-0.4 + 0.3im))/(z - (0.5 + 0.5im))
    mesh = ComplexMesh([-1-1im, 1-1im, -1+1im, 1+1im]; rng=RNG)
    it = MeshIterations(mesh)
    roots, poles = rootsandpoles(f, mesh,
        FinderParams(tol=1e-9, maxadaptivenodes=100); iterations=it)

    for d in it.splitedges, (e, _) in d
        @test !any(DT.is_ghost_vertex, e)
    end

    # The near-boundary root (Im z = -0.9995) is found accurately, with no
    # spurious root on the domain edge (the failure mode reported in #36).
    @test length(roots) == 2
    sort!(roots, by=z -> (real(z), imag(z)))
    @test roots[1] ≈ -0.4 + 0.3im atol = 1e-6
    @test roots[2] ≈ 0.2 - 0.9995im atol = 1e-6
    @test length(poles) == 1
    @test poles[1] ≈ 0.5 + 0.5im atol = 1e-6

    @test it.refinement_mode[end] == :accuracy_achieved
    @test length(it.mesh) < 100   # loose bound to guard against regressions
end

@testset "#37: findskinnyedges!" begin
    # Ghost triangles should be filtered
    f(z) = (z - (0.2 - 0.9995im))/(z - (0.5 + 0.5im))
    mesh = ComplexMesh([-1-1im, 1-1im, -1+1im, 1+1im]; rng=RNG)
   
    # A hull edge has a ghost triangle on its outside via candidatetriangle.
    huledge = first(e for e in each_solid_edge(mesh.tri) if DT.is_boundary_edge(mesh.tri, e))
    tris = RP.candidatetriangle(mesh, huledge)
    @test count(T -> any(DT.is_ghost_vertex, T), tris) == 1

    gt = only(T for T in tris if any(DT.is_ghost_vertex, T))

    # Pre-fix behavior: the ghost triangle queues a split of its ghost edge.
    # Post-fix: nothing.
    d = Dict{RP.EDGETYPE,RP.SpecialEdge.T}()
    RP.findskinnyedges!(d, (gt,), mesh, BaseHeightRatio())
    @test isempty(d)

    # Solid triangle is scanned normally
    st = only(T for T in tris if !any(DT.is_ghost_vertex, T))
    d2 = Dict{RP.EDGETYPE,RP.SpecialEdge.T}()
    RP.findskinnyedges!(d2, (st,), mesh, BaseHeightRatio())
    @test isempty(d2)
end

function zone_oracle(mesh, candidateedges)
    verts = Set{Int}()
    foreach(e -> push!(verts, e...), candidateedges)
    return Set(DT.sort_triangle(T) for T in RP.each_solid_triangle(mesh)
               if !isdisjoint(T, verts))
    
    return nothing
end

star_oracle(mesh, u) = Set(DT.sort_triangle(T) for T in RP.each_solid_triangle(mesh) if u in T)

@testset "zonetriangles! with fantriangles!" begin
    f(z) = (z - (0.2 - 0.9995im))*(z - (-0.4 + 0.3im))/(z - (0.5 + 0.5im))
    @testset "Consistency with oracle" begin
        for seed in (1, 2, 3)
            mesh = ComplexMesh([-1-1im, 1-1im, -1+1im, 1+1im]; rng=StableRNG(seed))
            it = MeshIterations(mesh)
            rootsandpoles(f, mesh, FinderParams(tol=1e-6, maxadaptivenodes=40); iterations=it)

            triangles = Set{RP.TRIANGLETYPE}()
            verts = Set{RP.VERTEXTYPE}()
            sawhullcandidate = false
            for m in it.mesh[2:end]
                ce = RP.findcandidateedges(m)
                sawhullcandidate |= any(e -> DT.is_boundary_edge(m.tri, e...), ce)

                RP.zonetriangles!(triangles, verts, m, ce)
                expected = zone_oracle(m, ce)

                missingtris = setdiff(expected, triangles)
                extratris = setdiff(triangles, expected)
                @test isempty(missingtris) || missingtris == []
                @test isempty(extratris)
            end
            @test sawhullcandidate
        end
    end

    @testset "fan covers every star from every seed vertex" begin
        mesh = ComplexMesh([-1-1im, 1-1im, -1+1im, 1+1im]; rng=StableRNG(1))
        it = MeshIterations(mesh)
        rootsandpoles(f, mesh, FinderParams(tol=1e-6, maxadaptivenodes=40); iterations=it)

        for m in it.mesh, u in 1:RP.num_solid_vertices(m)
            expected = star_oracle(m, u)
            @test !isempty(expected)
            for v0 in RP.get_neighbours(m, u) # every solid neighbor as seed
                v0 <= 0 && continue
                got = Set{RP.TRIANGLETYPE}()
                RP.fantriangles!(got, m, u, v0)
                @test got == expected
            end
        end
    end
end
