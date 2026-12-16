"""
    RootsAndPoles.jl

`RootsAndPoles` is a Julia implementation of the Global complex Roots and Poles Finding
(GRPF) algorithm and the Self-Adaptive Mesh Generator.

Matlab code is available under MIT license at https://github.com/PioKow/GRPF.

# References

[^1]: P. Kowalczyk, “Global complex roots and poles finding algorithm based on phase
    analysis for propagation and radiation problems,” IEEE Transactions on Antennas and
    Propagation, vol. 66, no. 12, pp. 7198–7205, Dec. 2018, doi: 10.1109/TAP.2018.2869213.
[^2]: S. Dziedziewicz, M. Warecka, R. Lech, and P. Kowalczyk, “Self-Adaptive Mesh Generator
    for Global Complex Roots and Poles Finding Algorithm,” IEEE Trans. Microwave Theory
    Techn., vol. 71, no. 7, pp. 2854–2863, July 2023, doi: 10.1109/TMTT.2023.3238014.
"""
module RootsAndPoles

using Base.Threads
using LinearAlgebra, Random
using StaticArrays, ChunkSplitters
using EnumX
using DelaunayTriangulation
import DelaunayTriangulation as DT

const VERTEXTYPE = Int
const TRIANGLETYPE = NTuple{3,VERTEXTYPE}
const EDGETYPE = NTuple{2,VERTEXTYPE}

"""
    AggressivenessParams

Optional adaptive refinement parameters passed via the `aggressiveness`
field of `FinderParams`. The default (`aggressiveness = nothing`) reproduces
the reference SA-GRPF/GRPF behavior.

# Fields

- `growth_cap_factor::Float64 = 2.0`: per-iteration edge insertion cap. At most
    `floor(growth_cap_factor * N)` edges (with `N` the current solid-node count,
    additionally clamped by `maxnodes - N`) are inserted per iteration; excess
    entries in `edgestosplit` are trimmed in drop order: extreme, then
    lowest-rank gradient slots, then skinny, then candidates. Inert on healthy
    runs where the cap is never hit.

Use of AggressivenessParams is recommended for expensive functions with tightly clustered
roots/poles. It controls how eagerly the mesh is refined toward the phase gradient
structure, letting the solver spend more time on difficult regions and less on already
well-resolved regions.
"""
@kwdef struct AggressivenessParams
    growth_cap_factor::Float64 = 2.0
end

"""
    FinderParams

# Fields

- `tol::Float64 = 1e-9`: maximum edge length of the triangulation before returning.
- `maxiters::Int = 1000`: maximum number of refinement iterations before returning.
- `maxadaptivenodes::Int = 2000`: node budget for the adaptive (SA-GRPF) phase
    before switching to regular GRPF refinement.
- `maxnodes::Int = 20000`: maximum number of nodes in the triangulation before returning.
- `numtasks::Int = 1`: spawn `numtasks` tasks to evaluate the user-provided function
    across the triangulation.
- `aggressiveness::Union{Nothing,AggressivenessParams} = nothing`: `nothing` gives
    reference SA-GRPF/GRPF behavior; `AggressivenessParams(...)` opts into the gated
    refinement mode (see [`AggressivenessParams`](@ref)).
"""
@kwdef struct FinderParams
    tol::Float64 = 1e-9
    maxiters::Int = 1000
    maxadaptivenodes::Int = 2000
    maxnodes::Int = 20000
    numtasks::Int = 1
    aggressiveness::Union{Nothing,AggressivenessParams} = nothing
end

struct GradientAnalysis
    gradients::Dict{TRIANGLETYPE,SVector{2,Float64}}
    indicators::Vector{Float64}
    remainingedgelengths::Vector{Float64}
    selectedgrad::Vector{EDGETYPE}
end
Base.empty!(ga::GradientAnalysis) = foreach(f->empty!(getfield(ga, f)), fieldnames(GradientAnalysis))

"Per-iteration insertion bookkeeping (gated-mode attribution data)."
struct InsertStats
    ncand::Int
    nextreme::Int
    nskinny::Int
    ngrad::Int
    ndrop_ext::Int
    ndrop_grad::Int
    ndrop_skinny::Int
    ndrop_cand::Int
    cap::Int
end

struct ReturnMultiplicity end

abstract type SkinnyMode end

"A triangle is skinny if the ratio of its longest to shortest side is greater than `threshold`."
@kwdef struct MaxMinRatio <: SkinnyMode
    threshold::Float64 = 3
end

"A triangle is skinny if the ratio of its longest side (its \"base\") to its height is greater then `threshold`."
@kwdef struct BaseHeightRatio <: SkinnyMode
    threshold::Float64 = 10
end

include("ComplexMesh.jl")
include("utils.jl")
include("coordinate_domains.jl")

@enumx SpecialEdge::Int8 begin
    Candidate = 1
    Extreme = 2
    Skinny = 3
    Gradient = 4
    Normal = 0
end

struct MeshIterations{M<:ComplexMesh}
    mesh::Vector{M}
    splitedges::Vector{Dict{EDGETYPE,SpecialEdge.T}}  # reason for splitting
    refinement_mode::Vector{Symbol}
    insertstats::Vector{InsertStats}
end
MeshIterations(m::M) where {M} =
    MeshIterations{M}(Vector{M}(), Vector{Dict{EDGETYPE,SpecialEdge.T}}(),
                      Vector{Symbol}(), InsertStats[])
MeshIterations{M}(mesh, edges, modes) where {M} =
    MeshIterations{M}(mesh, edges, modes, InsertStats[])
push_stats!(mi::MeshIterations, s) = push!(mi.insertstats, s)
push_mesh!(mi::MeshIterations, m) = push!(mi.mesh, m)
push_edges!(mi::MeshIterations, e) = push!(mi.splitedges, e)
push_mode!(mi::MeshIterations, m) = push!(mi.refinement_mode, m)

function Base.show(io::IO, ::MIME"text/plain", m::MeshIterations)
    println(io, "$(length(m.mesh))-element - MeshIterations")
    print(io, "refinement_mode: ", m.refinement_mode)
end

struct PreviousIteration
    gradients::Dict{TRIANGLETYPE,SVector{2,Float64}}
    splitedges::Set{TRIANGLETYPE}  # includes added midpoints
end

export FinderParams, MaxMinRatio, BaseHeightRatio
export ComplexMesh, MeshIterations, ReturnMultiplicity, SpecialEdge, AggressivenessParams
export rootsandpoles


"""
    quadrant(z)

Return quadrant on the complex plane of complex number `z`.

| Quadrant |       Phase       |
|:--------:|:-----------------:|
|    1     | 0 ≤ arg f < π/2   |
|    2     | π/2 ≤ arg f < π   |
|    3     | π ≤ arg f < 3π/2  |
|    4     | 3π/2 ≤ arg f < 2π |

Return quadrant 2 if `isnan(z)`.
"""
function quadrant(z::Number)
    r, i = reim(z)
    if r > 0 && i >= 0
        return 1
    elseif r <= 0 && i >= 0
        return 2
    elseif r < 0 && i < 0
        return 3
    elseif r >= 0 && i < 0
        return 4
    else# if isnan(z)
        return 2  # z is possibly a pole
    end
end

"""
    evalfcn!(f, mesh, startindex; numtasks=Threads.nthreads())

Evaluate function `f` from `startindex` to the last node of `mesh`, updating `mesh.fvals` in place.

Function evaluation is multithreaded into `numtasks` number of tasks.
"""
function evalfcn!(f, mesh, startindex; numtasks=Threads.nthreads())
    indices = startindex:lastindex(mesh)
    if numtasks == 1
        for i in indices
            z = complex(coord(mesh, i)...)
            mesh.fvals[i] = f(z)
        end
    else
        @sync for inds in chunks(indices; n=numtasks, split=RoundRobin())
            @spawn for i in inds
                z = complex(coord(mesh, i)...)
                mesh.fvals[i] = f(z)
            end
        end
    end
    return nothing
end

"""
    iscandidateedge(edge, mesh)

Return `true` if the given edge in `mesh` is a candidate edge, i.e., the change in
[`quadrant`](@ref) between its nodes is 2.

Roots or poles are located where the regions described by four different quadrants meet.
Since any triangulation of the four nodes located in the four different quadrants requires
at least one edge of ``|ΔQ| = 2``, then all such edges are candidates for locating a
root or pole.
"""
function iscandidateedge(edge, mesh)
    A, B = edge_vertices(edge)
    qA, qB = quadrant(mesh, A, B)
    ΔQ = abs(qA - qB)
    return ΔQ == 2
end

# Convenience function for tests
findcandidateedges(mesh) = Set(minmax(e...) for e in each_solid_edge(mesh) if iscandidateedge(e, mesh))

"""
    updatecandidateedges!(candidateedges, mesh, startind)

Bring the persistent candidate-edge set `candidateedges` up to date with `mesh`, assuming
`startind` is the first vertex index inserted since `candidateedges` was last updated.
"""
function updatecandidateedges!(candidateedges, mesh, startind)
    # drop edges destroyed since last update (split or flipped)
    filter!(e -> DT.edge_exists(mesh.tri, e), candidateedges)

    # Add edges created since last update (incident to a vertex with index >= startind)
    for v in startind:num_solid_vertices(mesh)
        for W in get_neighbours(mesh, v)
            DT.is_ghost_vertex(W) && continue
            e = minmax(v, W)
            (e in candidateedges || !iscandidateedge(e, mesh)) && continue
            push!(candidateedges, e)
        end
    end
    return candidateedges
end

"""
    findextremeedges!(edgestosplit, splitedges, mesh)

Return edges for further refinement if the phase of nodes added in the last
iteration is outside the range of the phases of the original edge nodes
(condition (5) of SA-GRPF).

# References

See Figure 5 of Dziedziewicz, et al., "Self-Adaptive Mesh Generator for Global Complex
Roots and Poles Finding Algorithm," doi: 10.1109/TMTT.2023.3238014.
"""
function findextremeedges!(edgestosplit, splitedges, mesh)
    for e in splitedges
        A, B, M = e
        @assert M > A && M > B LazyString("node index M is not greater than A and B")
        unorderedphase(mesh, A, B, M) || continue

        for V in get_neighbours(mesh, M)
            DT.is_ghost_vertex(V) || get!(edgestosplit, minmax(M, V), SpecialEdge.Extreme)
        end
    end
    return nothing
end

function unorderedphase(mesh, A, B, M)
    fA, fB, fM = fval(mesh, A, B, M)
    qA, qB, qM = quadrant(fA), quadrant(fB), quadrant(fM)
    pA, pB, pM = angle(fA), angle(fB), angle(fM)

    # `angle` returns a number -π ≤ angle(z) ≤ π, therefore Q3 and Q4 have ϕ < 0
    # to check pA ≤ pM ≤ pB, we add 2π to phases in Q3 if the other node is in Q2.
    # No need to check Q4 because that would be ΔQ = 2, which makes it a candidate edge.
    #==
              0
        Q4    |    Q1
              |
    -π/2--------------π/2 
              |
        Q3    |    Q2
            -π,π
    ==#

    abs(qA - qB) == 2 && return false

    if qA == 2 && qB == 3
        pB += 2π
        qM == 3 && (pM += 2π)
    elseif qA == 3 && qB == 2
        pA += 2π
        qM == 3 && (pM += 2π)
    end
    
    if (pA <= pM <= pB) || (pA >= pM >= pB)
        Δp = abs(pA - pB)
        return Δp >= π  # should be false, not sure if it's possible to be true
    else
        return true  # is extreme node, must split
    end
end

"""
    findskinnyedges!(edgestosplit::Dict, triangles, mesh, skinny_mode::SkinnyMode)

Return the longest edge of "skinny" triangles as defined by `refinement_mode`. Returns `nothing` if
there are no skinny triangles in `triangles`.

# Modes

- `:baseheightratio`: triangle is skinny if the ratio of the longest edge to the triangle's
height is greater than `skinnyratio`, typically 10
- `:maxminratio`: triangle is skinny if the ratio of the longest edge to the shortest edge
is greater than `skinnyratio`, typically 3
"""
function findskinnyedges!(edgestosplit::Dict, triangles, mesh, skinny_mode::SkinnyMode)
    for T in triangles
        any(DT.is_ghost_vertex, T) && continue
        e = _skinnyedge(T, mesh, skinny_mode)
        isnothing(e) || get!(edgestosplit, minmax(e...), SpecialEdge.Skinny)
    end
end

function _skinnyedge(T, mesh, skinny_mode::SkinnyMode)
    i, j, k = DT.triangle_vertices(T)
    A, B, C = DT.triangle_edges(T)
    @assert (A, B, C) == ((i, j), (j, k), (k, i)) LazyString("triangle edges do not match triangle vertices")

    lA = edge_length(mesh, A)
    lB = edge_length(mesh, B)
    lC = edge_length(mesh, C)

    maxlength, imax = findmax((lA, lB, lC))

    # Area via cross product of edge vectors at vertex i
    ci, cj, ck = coord(mesh, i, j, k)
    area = abs((cj[1]-ci[1])*(ck[2]-ci[2]) - (cj[2]-ci[2])*(ck[1]-ci[1])) / 2

    if isskinny(lA, lB, lC, maxlength, area, skinny_mode)
        # return the longest edge
        imax == 1 && return A
        imax == 2 && return B
        return C  # imax == 3
    else
        return nothing
    end
end

function isskinny(lA, lB, lC, maxlength, area, m::MaxMinRatio)
    minlength = minimum((lA, lB, lC))
    return maxlength/minlength > m.threshold
end

function isskinny(lA, lB, lC, maxlength, area, m::BaseHeightRatio)
    # h = 2*area/maxlength ⇒ maxlength/h = maxlength² / (2*area)
    return maxlength^2/(2*area) > m.threshold
end

"""
    remainingedges!(edgestocheck, edgelengths, mesh, edgestosplit, tol)

Select edges of `mesh` not in `edgestosplit` with length greater than
`max(minlength, tol)`, where `minlength` is the minimum length over all solid
edges, and return `minlength`.
`edgelengths` is a scratch vector that parallels `edgestocheck` on return.
"""
function remainingedges!(edgestocheck, edgelengths, mesh, edgestosplit, tol)
    @assert all(issorted, keys(edgestosplit)) LazyString("each edge of `edgestosplit` must be sorted with `minmax`")
    empty!(edgestocheck)
    empty!(edgelengths)
    minlength = Inf
    for e in each_solid_edge(mesh)
        len = edge_length(mesh, e)
        minlength = min(minlength, len)
        se = minmax(e...)
        if !haskey(edgestosplit, se) && (len > tol)
            push!(edgestocheck, se)
            push!(edgelengths, len)
        end
    end

    # Entries with len <= atol must be excluded: on lattice meshes many edges tie exactly
    # at minlength, and admitting them changes gradient-split selection.
    atol = max(minlength, tol)
    if atol > tol
        n = 0
        for i in eachindex(edgestocheck)
            if edgelengths[i] > atol
                n += 1
                edgestocheck[n] = edgestocheck[i]
                edgelengths[n] = edgelengths[i]
            end
        end
        resize!(edgestocheck, n)
        resize!(edgelengths, n)
    end
    return minlength
end

"""
    analyzegradients!(edgestosplit::Dict, ga::GradientAnalysis, mesh, edges::Vector,
        prev_gradients, scale, numtosplit; collect::Bool=false)

Return up to number `numtosplit` of `edges` for mesh refinement based on indicator value
``I = α log₁₀(𝓁/scale)`` where ``α`` is the angle between phase gradient vectors for
triangles on each side of an edge and ``𝓁`` is the edge length. `scale` is the reference
length of the logarithm: the global minimum solid edge length (SA-GRPF) or the
median of the selection pool (aggressiveness gated mode).
Keyword `collect` (default `false`) records gradient-selected edges into
`ga.selectedgrad` in descending indicator rank for the insertion cap's drop order.

See also: [`trianglegradient`](@ref)
"""
function analyzegradients!(edgestosplit::Dict, ga::GradientAnalysis, mesh,
        edges::Vector, prev_gradients, scale, numtosplit; collect::Bool=false)
    @assert all(issorted, edges) LazyString("each edge of `edges` must be sorted by `minmax`")

    collect && empty!(ga.selectedgrad)

    numedges = length(edges)
    if numedges <= numtosplit
        collect && foreach(e -> push!(ga.selectedgrad, e), edges)
        foreach(e -> get!(edgestosplit, e, SpecialEdge.Gradient), edges)
        return nothing
    end

    append!(ga.indicators,
        edgeindicator!(ga.gradients, e, mesh, prev_gradients, scale) for e in edges)
    p = partialsortperm(ga.indicators, 1:numtosplit, rev=true)
    numposindicators = count(>(eps(eltype(ga.indicators))), ga.indicators)

    if numposindicators < numtosplit
        if numposindicators > 0
            ve = view(edges, view(p, 1:numposindicators))
            collect && foreach(e -> push!(ga.selectedgrad, e), ve)
            foreach(e -> get!(edgestosplit, e, SpecialEdge.Gradient), ve)
            numtosplit -= numposindicators
        end
        zerop = view(p, numposindicators+1:lastindex(p))
        append!(ga.remainingedgelengths, edge_length(mesh, e) for e in view(edges, zerop))
        l = partialsortperm(ga.remainingedgelengths, 1:numtosplit, rev=true)
        ve = view(edges, l)
        collect && foreach(e -> push!(ga.selectedgrad, e), ve)
        foreach(e -> get!(edgestosplit, e, SpecialEdge.Gradient), ve)
    else
        ve = view(edges, p)
        collect && foreach(e -> push!(ga.selectedgrad, e), ve)
        foreach(e -> get!(edgestosplit, e, SpecialEdge.Gradient), ve)
    end
    return nothing
end

"Median of the selection-pool lengths."
function _medianlength(lens::Vector{Float64})
    isempty(lens) && return zero(Float64)
    s = sort(lens)
    n = length(s)
    return iseven(n) ? (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2 : s[(n + 1) ÷ 2]
end

"Edge \"indicator\" where larger values signify better candidates for splitting.
`scale` is the reference length of the indicator's logarithm: the global minimum
solid edge length (reference mode) or the median of the selection pool (gated mode)."
function edgeindicator!(gradients, e, mesh, prev_gradients, scale)
    u = get_adjacent(mesh, e)
    v = get_adjacent(mesh, e[2], e[1])

    if DT.is_ghost_vertex(u) || DT.is_ghost_vertex(v)
        return zero(Float64)
    end

    Tu = (e[1], e[2], u)
    Tv = (e[2], e[1], v)

    gu = gradients[Tu] = get(prev_gradients, Tu, trianglegradient(Tu, mesh))
    gv = gradients[Tv] = get(prev_gradients, Tv, trianglegradient(Tv, mesh))

    α = atan(norm(cross(gu, gv)), dot(gu, gv))
    isnan(α) && (α = π)

    d = edge_length(mesh, e)
    return α * log10(d / scale)
end

"""
    apply_insertion_cap!(edgestosplit, ga, cap)

Trim `edgestosplit` to at most `cap` entries for this iteration's insertion
pass. Drop order — extremes, then lowest-rank gradient slots
(via `ga.selectedgrad`, descending rank), then skinny, then candidates.
Edges that fell to `tol` are filtered before this is called;
dropped extremes simply leave their condition to be re-detected next iteration.
"""
function apply_insertion_cap!(edgestosplit, ga, cap)
    ndrop_ext = ndrop_grad = ndrop_skinny = ndrop_cand = 0
    over(n) = n > cap

    # 1. extremes (arbitrary order; Dict has none)
    while length(edgestosplit) > cap && ndrop_ext < typemax(Int)
        k = nothing
        for (kk, v) in edgestosplit
            v == SpecialEdge.Extreme && (k = kk; break)
        end
        k === nothing && break
        delete!(edgestosplit, k)
        ndrop_ext += 1
    end
    # 2. lowest-rank gradient slots (walk selectedgrad from the tail)
    if length(edgestosplit) > cap && !isempty(ga.selectedgrad)
        for e in reverse(ga.selectedgrad)
            length(edgestosplit) <= cap && break
            if get(edgestosplit, e, SpecialEdge.Normal) == SpecialEdge.Gradient
                delete!(edgestosplit, e)
                ndrop_grad += 1
            end
        end
    end
    # 3. skinny
    while length(edgestosplit) > cap
        k = nothing
        for (kk, v) in edgestosplit
            v == SpecialEdge.Skinny && (k = kk; break)
        end
        k === nothing && break
        delete!(edgestosplit, k)
        ndrop_skinny += 1
    end
    # 4. candidates (last resort; can only bind at the hard cap)
    while length(edgestosplit) > cap
        k = first(keys(edgestosplit))
        delete!(edgestosplit, k)
        ndrop_cand += 1
    end
    return ndrop_ext, ndrop_grad, ndrop_skinny, ndrop_cand
end

"""
    trianglegradient(T, mesh)

Return phase gradient vector for triangle `T`.

# References

See Appendix A of Dziedziewicz, et al., “Self-Adaptive Mesh Generator for Global Complex Roots
and Poles Finding Algorithm,” doi: 10.1109/TMTT.2023.3238014.
"""
function trianglegradient(T, mesh)
    A, B, C = triangle_vertices(T)
    
    pA, pB, pC = angle.(fval(mesh, A, B, C))

    # Phase differences
    ΔpAB = phasediff(pA, pB)
    ΔpBC = phasediff(pB, pC)
    ΔpCA = phasediff(pC, pA)

    circulation = ΔpAB + ΔpBC + ΔpCA

    # Gradient can only be unambiguously determined if the phases sum to zero
    # this is not the case if the triangle has a candidate edge, for example
    if abs(circulation) > 1e-12
        g = SVector(0.0, 0.0)
    else
        cA, cB, cC = coord(mesh, A, B, C)

        W = @SMatrix [cB[1]-cA[1] cB[2]-cA[2]
                      cC[1]-cA[1] cC[2]-cA[2]]
        Wd = SVector(ΔpAB, -ΔpCA)

        g = W\Wd
    end

    return g
end

"Maintain -π ≤ Δp ≤ π"
function phasediff(pA, pB)
    Δp =  pB - pA
    if Δp > π
        Δp -= 2π
    elseif Δp < -π
        Δp += 2π
    end
    return Δp
end

"""
    midpointcoords!(splitedges, mesh, edgestosplit, coordset)

Update `mesh` in place with coordinates at the midpoint of each edge in `edgestosplit`.
Also updates `splitedges` in place with tuples of `(u, v, i)` for vertices `u, v` of each
edge and what will be the index of the new vertex in the mesh, `i`.
`coordset` is a `Set` of coordinates already in the mesh, used to avoid adding duplicate
coordinates.
"""
function midpointcoords!(splitedges, mesh, edgestosplit, coordset)
    empty!(splitedges)
    offset = num_solid_vertices(mesh)
    nnew = 0
    for e in keys(edgestosplit)
        u, v = edge_vertices(e)
        mpt = midpoint(mesh, u, v)

        # Must check if mpt is already in mesh.coords, otherwise a degenerate
        # triangle may cause DelaunayTriangulation to hang
        mpt in coordset && continue

        push!(coordset, mpt)
        push!(mesh.coords, mpt)
        nnew += 1
        push!(splitedges, (u, v, offset + nnew))
    end
    return splitedges
end

"""
    fantriangles!(triangles, mesh, u, v0)

Push every solid triangle incident to vertex `u` into `triangles`, walking the fan
around `u` in both rotational directions from neighbor `v0`.

Each walk terminates when the adjacency crosses the hull (ghost/default vertex)
or when it returns to the seed (interior vertex). The CCW step is
`get_adjacent(mesh, u, v)`; the CW step is `get_adjacent(mesh, v, u)`.
"""
function fantriangles!(triangles, mesh, u, v0)
    for rotate in (false, true)
        v = v0
        while true
            w = rotate ? get_adjacent(mesh, v, u) : get_adjacent(mesh, u, v)
            w <= 0 && break
            # Adjacent guarantees (u,v,w) resp. (v,u,w) is positively oriented;
            # sort_triangle preserves orientation, so both walks push the SAME
            # canonical tuple for a shared triangle into the Set.
            push!(triangles, rotate ? DT.sort_triangle(v, u, w) : DT.sort_triangle(u, v, w))
            w == v0 && break
            v = w
        end
    end
    return nothing
end

function zonetriangles!(triangles, verts, mesh, candidateedges)
    empty!(triangles)
    empty!(verts)

    # Unique candidate endpoints; rings of candidate edges around a root share
    # many vertices, so walk each endpoint once, not once per edge.
    foreach(e -> push!(verts, e...), candidateedges)

    for u in verts
        v0 = first(V for V in get_neighbours(mesh, u) if V > 0)
        fantriangles!(triangles, mesh, u, v0)
    end
    return nothing
end

"""
    adaptive!(edgestosplit::Dict, ga::GradientAnalysis, mesh, previter, edgestocheck,
        edgelengths, tol, nold, skinny_mode::SkinnyMode=BaseHeightRatio();
        agg=nothing)

`nold` is the highest index vertex of the previous iteration. It is `startind - 1`.

Keyword `agg` selects the refinement mode: `nothing` (default) is reference SA-GRPF — the
gradient quota `numtosplit` is the full size of `edgestosplit` and the indicator
scale is the global minimum solid edge length. Passing an `AggressivenessParams` switches
to gated mode: the quota is coupled to the candidate-edge count and the scale is the
median of the selection pool.
"""
function adaptive!(edgestosplit::Dict, ga::GradientAnalysis, mesh, previter,
        edgestocheck, edgelengths, tol, nold, skinny_mode::SkinnyMode=BaseHeightRatio();
        agg=nothing)

    findextremeedges!(edgestosplit, previter.splitedges, mesh)

    numtosplit = agg === nothing ? max(1, length(edgestosplit)) :
                 max(1, count(==(SpecialEdge.Candidate), values(edgestosplit)))

    triangles = (T for T in each_solid_triangle(mesh) if maximum(T) > nold)
    findskinnyedges!(edgestosplit, triangles, mesh, skinny_mode)

    minlength = remainingedges!(edgestocheck, edgelengths, mesh, edgestosplit, tol)
    filter!(e -> edge_length(mesh, e.first) > tol, edgestosplit)

    # Indicator scale: global minimum solid edge length (reference mode;
    # or the median of the selection pool (gated mode; drift removed).
    scale = agg === nothing ? minlength : _medianlength(edgelengths)

    analyzegradients!(edgestosplit, ga, mesh, edgestocheck, previter.gradients,
                      scale, numtosplit; collect = agg !== nothing)

    copy!(previter.gradients, ga.gradients)
    return nothing
end

function increment_solid!(d, e)
    DT.is_ghost_edge(e) && return nothing

    re = DT.reverse_edge(e)
    haskey(d, e) ? (d[e] += 1) : haskey(d, re) ? (d[re] += 1) : (d[e] = 1)

    return nothing
end

findcandidatetriangles(mesh, candidateedges) =
    Set(Iterators.flatten(candidatetriangle(mesh, e) for e in candidateedges))

function candidatetriangle(mesh, e)
    # Need to gather candidate triangles first, rather than edges
    # Otherwise, two candidate edges part of the same triangle will cause an external
    # edge to be counted twice and deleted when it shouldn't be
    u = get_adjacent(mesh, e)
    v = get_adjacent(mesh, e[2], e[1])  # reverse edge for triangle on other side

    return DT.sort_triangle(e[1], e[2], u), DT.sort_triangle(e[2], e[1], v)
end

function contouredges(triangles)
    edgecount = Dict{EDGETYPE,Int8}()
    for T in triangles
        A, B, C = DT.triangle_edges(T)
        foreach(ee -> increment_solid!(edgecount, ee), (A, B, C))
    end
    return edgecount
end

function refinemesh!(f, mesh; params::FinderParams, refinement_mode=:adaptive,
    skinny_mode::SkinnyMode=BaseHeightRatio(),
    iterations::Union{Nothing,MeshIterations}=nothing)

    (; maxiters, maxnodes, maxadaptivenodes, tol, numtasks, aggressiveness) = params
    agg = aggressiveness

    previter = PreviousIteration(
        Dict{TRIANGLETYPE,SVector{2,Float64}}(),
        Set{TRIANGLETYPE}()
    )

    ga = GradientAnalysis(
        Dict{TRIANGLETYPE,SVector{2,Float64}}(),
        Vector{Float64}(),
        Vector{Float64}(),
        Vector{EDGETYPE}()
    )

    edgestosplit = Dict{EDGETYPE, SpecialEdge.T}()
    edgestocheck = Vector{EDGETYPE}()
    edgelengths = Vector{Float64}()
    candidatetriangles = Set{TRIANGLETYPE}()
    candidateedges = Set{EDGETYPE}()
    candidateverts = Set{VERTEXTYPE}()
    coordset = Set(mesh.coords)

    iter = 0
    startind = 1
    while iter < maxiters && num_solid_vertices(mesh) < maxnodes && refinement_mode in (:adaptive, :regular)
        iter += 1

        if iter > 1
            startind = num_solid_vertices(mesh) + 1
            addpoints!(mesh)
        end

        evalfcn!(f, mesh, startind; numtasks)

        updatecandidateedges!(candidateedges, mesh, startind)
        empty!(edgestosplit)
        foreach(e -> edgestosplit[e] = SpecialEdge.Candidate, candidateedges)

        ncandidates = length(candidateedges)
        maxcandidatelen =
            ncandidates == 0 ? 0.0 : maximum(e -> edge_length(mesh, e), keys(edgestosplit))

        if refinement_mode == :adaptive
            empty!(ga)
            adaptive!(edgestosplit, ga, mesh, previter, edgestocheck,
                      edgelengths, tol, startind-1, skinny_mode; agg)
            if num_solid_vertices(mesh) >= maxadaptivenodes
                refinement_mode = :regular
            end
        end

        if refinement_mode == :regular
            zonetriangles!(candidatetriangles, candidateverts, mesh, candidateedges)
            findskinnyedges!(edgestosplit, candidatetriangles, mesh, skinny_mode)
            filter!(e -> edge_length(mesh, e.first) > tol, edgestosplit)
        end

        cap = 0
        dext = dgrad = dskn = dcnd = 0
        if agg !== nothing
            N = num_solid_vertices(mesh)
            hard = max(0, maxnodes - N)
            soft = isfinite(agg.growth_cap_factor) ?
                   min(floor(Int, agg.growth_cap_factor * N), hard) : hard
            cap = soft
            if length(edgestosplit) > soft
                dext, dgrad, dskn, dcnd = apply_insertion_cap!(edgestosplit, ga, soft)
            end
        end

        if refinement_mode == :regular && ncandidates > 0 && maxcandidatelen <= tol
            refinement_mode = :accuracy_achieved
        elseif isempty(edgestosplit)
            refinement_mode = :aborted_empty_edgestosplit
        else
            midpointcoords!(previter.splitedges, mesh, edgestosplit, coordset)
        end

        if !isnothing(iterations)
            stats = InsertStats(
                count(==(SpecialEdge.Candidate), values(edgestosplit)),
                count(==(SpecialEdge.Extreme),   values(edgestosplit)),
                count(==(SpecialEdge.Skinny),    values(edgestosplit)),
                count(==(SpecialEdge.Gradient), values(edgestosplit)),
                dext, dgrad, dskn, dcnd, cap)
            push_mesh!(iterations, copy(mesh))
            push_edges!(iterations, copy(edgestosplit))
            push_mode!(iterations, refinement_mode)
            push_stats!(iterations, stats)
        end
    end

    if iter >= maxiters
        @info "Refinement aborted. `maxiters` reached."
    elseif num_solid_vertices(mesh) >= maxnodes
        @info "Refinement aborted. `maxnodes` reached."
    end

    iter == 0 && updatecandidateedges!(candidateedges, mesh, 1)

    return candidateedges
end

function buildregions(mesh, candidateedges)
    triangles = findcandidatetriangles(mesh, candidateedges)
    edgecount = contouredges(triangles)
    filter!(p -> p.second == 1, edgecount)  # select edges that were part of a single triangle

    contours = Vector{Set{EDGETYPE}}()
    contourcount = 1

    isempty(edgecount) && return contours

    # Pick an edge from edgecount and then look for a connecting edge among the remaining edges
    k, _ = pop!(edgecount)
    push!(contours, Set((k,)))  # must be done for every new contour
    a, b = k  # vertex `b` is starting point

    while !isempty(edgecount)
        closedcontour = false
        matchfound = false
        for k in keys(edgecount)  # edges
            u, v = k

            if u == b
                delete!(edgecount, k)
                push!(contours[contourcount], k)
                v == a && (closedcontour = true)
                b = v
                matchfound = true
            elseif v == b
                delete!(edgecount, k)
                push!(contours[contourcount], k)
                u == a && (closedcontour = true)
                b = u
                matchfound = true
            end

            if closedcontour && !isempty(edgecount)
                #==
                Edge case: Two contours share a node. `closedcontour` is satisifed when one
                of them closes. This is not desired - they are likely a single root/pole.
                  ________
                 /        \  _____
                /          \/     |
                \          .      |
                 \________/\_____/

                ==#
                k = tangentcontour(edgecount, contours[contourcount])
                if isnothing(k)
                    contourcount += 1
                    k, _ = pop!(edgecount)
                    push!(contours, Set((k,)))
                    a, b = k
                    break
                else
                    delete!(edgecount, k)
                    push!(contours[contourcount], k)
                    a, b = k
                    break
                end
            elseif matchfound
                # keys(edgecount) has changed, so break out of the for loop (and reenter)
                break
            end
        end
        if !matchfound
            contourcount += 1
            k, _ = pop!(edgecount)
            push!(contours, Set((k,)))  # must be done for every new contour
            a, b = k  # vertex `b` is starting point
        end
    end
    return contours
end

"If a vertex of `contour` is still in `edgecount`, return `(a, b)` where `a` is the tangent."
function tangentcontour(edgecount, contour)
    for k in keys(edgecount)
        a, b = k
        for c in contour
            u, v = c
            if a == u || a == v
                return (a, b)
            elseif b == u || b == v
                return (b, a)
            end
        end
    end
    return nothing
end

"Average location of contour nodes."
function centerofmass(mesh, contour)
    p = Set(coord(mesh, c) for c in Iterators.flatten(contour))  # Set removes redundant nodes
    z = sum(x->complex(x...), p)/length(p)  # average of contour nodes
    return z
end

function evaluateregion(mesh, contour)
    q = zero(Float64)  # gets divided by 4
    for e in contour
        A, B = edge_vertices(e)
        
        # Shortcut in case one of the vertices is exactly a root or a pole
        zA, zB = fval(mesh, A, B)
        if iszero(zA)
            return (complex(coord(mesh, A)...), 1)
        elseif iszero(zB)
            return (complex(coord(mesh, B)...), 1)
        elseif isinf(zA) || isnan(zA)
            return (complex(coord(mesh, A)...), -1)
        elseif isinf(zB) || isnan(zB)
            return (complex(coord(mesh, B)...), -1)
        end

        qA, qB = quadrant(mesh, A, B)
        ΔQ = qB - qA
        ΔQ == 3 && (ΔQ = -1)
        ΔQ == -3 && (ΔQ = 1)
        @assert abs(ΔQ) != 2 LazyString("|ΔQ| == 2 should not be along candidate boundary")
        q += ΔQ
    end
    q /= 4
    z = centerofmass(mesh, contour)

    return z, q
end

function evaluateregions(mesh, contours)
    roots = Vector{ComplexF64}()
    poles = similar(roots)
    for c in contours
        z, q = evaluateregion(mesh, c)
        if isroot(q)
            push!(roots, z)
        elseif ispole(q)
            push!(poles, z)
        end
    end
    return roots, poles
end

function evaluateregions(mesh, contours, ::ReturnMultiplicity)
    roots = Vector{ComplexF64}()
    poles = similar(roots)
    rootmultiplicity = Vector{Float64}()
    polemultiplicity = similar(rootmultiplicity)
    for c in contours
        z, q = evaluateregion(mesh, c)
        if isroot(q)
            push!(roots, z)
            push!(rootmultiplicity, q)
        elseif ispole(q)
            push!(poles, z)
            push!(polemultiplicity, q)
        end
    end
    return roots, poles, rootmultiplicity, polemultiplicity
end

isroot(q) = q > 0
ispole(q) = q < 0

"""
    rootsandpoles(f, mesh::ComplexMesh, params=FinderParams();
        refinement_mode=:adaptive,
        dedupe::Bool=true,
        skinny_mode::SkinnyMode=BaseHeightRatio(),
        iterations::Union{Nothing,MeshIterations}=nothing)

Return `roots` and `poles` of the function `f` given the initial complex plane `mesh` over
which to search.

- `dedupe` removes duplicate roots and poles within `params.tol`.
- `iterations` saves results at each iteration of the mesh refinement.
- Set `params.aggressiveness = AggressivenessParams(...)` (default `nothing`) to opt
    into the gated refinement mode; see [`AggressivenessParams`](@ref).

!!! warning

    `mesh` is modified in place.
"""
function rootsandpoles(f, mesh::ComplexMesh, params=FinderParams();
    refinement_mode=:adaptive,
    dedupe::Bool=true,
    skinny_mode::SkinnyMode=BaseHeightRatio(),
    iterations::Union{Nothing,MeshIterations}=nothing)

    candidateedges = refinemesh!(f, mesh; params, refinement_mode, skinny_mode, iterations)

    contours = buildregions(mesh, candidateedges)
    roots, poles = evaluateregions(mesh, contours)

    dedupe && dedupe!(roots, poles; tol=params.tol)

    return roots, poles
end

"""
    rootsandpoles(f, mesh::ComplexMesh, ::ReturnMultiplicity, params=FinderParams();
        refinement_mode=:adaptive,
        dedupe::Bool=true,
        skinny_mode::SkinnyMode=BaseHeightRatio(),
        iterations::Union{Nothing,MeshIterations}=nothing)

Return `roots`, `poles`, `rootmult`, and `polemult` multiplicities if `ReturnMultiplicity()`
is also provided to the `rootsandpoles` function.

See [`rootsandpoles(f, mesh::ComplexMesh, params=FinderParams())`](@ref) for the keyword
arguments and the `params.aggressiveness` gated-mode option.
"""
function rootsandpoles(f, mesh::ComplexMesh, ::ReturnMultiplicity, params=FinderParams();
    refinement_mode=:adaptive,
    dedupe::Bool=true,
    skinny_mode::SkinnyMode=BaseHeightRatio(),
    iterations::Union{Nothing,MeshIterations}=nothing)

    candidateedges = refinemesh!(f, mesh; params, refinement_mode, skinny_mode, iterations)

    contours = buildregions(mesh, candidateedges)
    roots, poles, rootmult, polemult = evaluateregions(mesh, contours, ReturnMultiplicity())
    
    if dedupe
        oroots = copy(roots)
        opoles = copy(poles)
        dedupe!(roots, poles; tol=params.tol)

        # Remove multiplicities that had their roots/poles deduped
        Ir = findall(in(roots), oroots)
        Ip = findall(in(poles), opoles)

        keepat!(rootmult, Ir)
        keepat!(polemult, Ip)
    end

    return roots, poles, rootmult, polemult
end

end  # module
