module Contour

include("interpolate.jl")

export
    ContourLevel,
    Curve2,
    contour,
    contours,
    level,
    levels,
    lines,
    coordinates,
    vertices

import Base: push!, length, eltype, show

"""
    Curve2{T}

Containing an extracted chain of points, where `T` is a vector-like element.
"""
struct Curve2{T}
    vertices::Vector{T}
end
Curve2(::Type{T}) where {T} = Curve2(T[])
show(io::IO, ::MIME"text/plain", c2::Curve2) = write(io, "$(typeof(c2))\n  with $(length(c2.vertices)-1) vertices")
show(io::IO, ::MIME"text/plain", c2s::Vector{Curve2{T}}) where {T} = write(io, "$(typeof(c2s))\n  $(length(c2s)) contour line(s)")

struct ContourLevel{T, L}
    level::L
    lines::Vector{Curve2{T}}
end
ContourLevel(h::T) where {T <: AbstractFloat} = ContourLevel(h, Curve2{NTuple{2,T}}[])
ContourLevel(h::T) where {T} = ContourLevel(Float64(h))
show(io::IO, ::MIME"text/plain", cl::ContourLevel) = write(io, "$(typeof(cl))\n  at $(level(cl)) with $(length(lines(cl))) line(s)")
show(io::IO, ::MIME"text/plain", cls::Vector{ContourLevel{T}}) where {T} = write(io, "$(typeof(cls))\n  $(length(cls)) contour level(s)")
"""
`lines(c)` Extracts an iterable collection of isolines from a contour level.
Use [`coordinates`](@ref) or [`vertices`](@ref) to get the coordinates of a line.
"""
lines(cl::ContourLevel) = cl.lines
"""
`level(c)` Indicates the `z`-value at which the contour level `c` was traced.
"""
level(cl::ContourLevel) = cl.level

struct ContourCollection{Tlevel<:ContourLevel}
    contours::Vector{Tlevel}
end
ContourCollection() = ContourCollection(Float64)
ContourCollection(::Type{Tlevel}) where {Tlevel} = ContourCollection(ContourLevel{Tlevel}[])
show(io::IO, ::MIME"text/plain", cc::ContourCollection) = write(io, "$(typeof(cc))\n with $(length(levels(cc))) level(s).")

"""
Turns the output of [`contours`](@ref) into an iterable with each of the traced
contour levels. Each of the objects support [`level`](@ref),
[`coordinates`](@ref), and [`vertices`](@ref).
"""
levels(cc::ContourCollection) = cc.contours

"""
    contour(x, y, z, level::Number)
    contour(x, y, z, level::Number, VT::Type)

Trace a single contour level, indicated by the argument `level`. The extracted vertex type
maybe be specified by `VT`.

You'll usually call [`lines`](@ref) on the output of `contour`, and then iterate
over the result.
"""
contour(x, y, z, level::Number; VT=nothing) = levels(contours(x, y, z, [level]; VT=VT))[1]

"""
`contours` returns a set of isolines.

You'll usually call [`levels`](@ref) on the output of `contours`.
"""
function contours end

"""
    contours(x,y,z,levels;[VT])
Trace the contour levels indicated by the `levels` argument.
The extracted vertex type maybe be specified by the `VT` keyword.
"""
function contours(x, y, z, levels; VT=nothing)
    if !(axes(x) == (axes(z,1),) && axes(y) == (axes(z,2),) || axes(x) == axes(y) == axes(z))
        throw(ArgumentError("Incompatible input axes in `Contour.contour`."))
    end
    ET = promote_type(map(eltype, (x, y, z))...)
    ET = ET <: Integer ? Float64 : ET
    trace_levels(x, y, z, collect(levels), VT === nothing ? NTuple{2,ET} : VT)  # levels: any iterable
end

# VT as a static parameter: a closure capturing a type value does not infer on Julia 1.10
function trace_levels(x, y, z, levels, ::Type{VT}) where {VT}
    # mutable also for static z; shared by all levels: tracing leaves it zeroed
    codes = fill!(similar(Array{UInt8}, axes(z)), 0x0)
    ContourCollection(map((h, cells) -> trace_contour(x, y, z, h, cells, codes, VT), levels, level_cells(z, levels)))
end

"""
    contours(x,y,z,Nlevels::Integer;[VT])

Trace `Nlevels` contour levels at heights
chosen by the library (using the  [`contourlevels`](@ref) function).
The extracted vertex type maybe be specified by the `VT` keyword.
"""
function contours(x, y, z, Nlevels::Integer;VT=nothing)
    contours(x, y, z, contourlevels(z, Nlevels); VT=VT)
end

"""
`contours(x,y,z;[VT])` Trace 10 automatically chosen contour levels.
"""
contours(x, y, z; VT=nothing) = contours(x, y, z, 10; VT=VT)

"""
`contourlevels(z,n)` Examines the values of `z` and chooses `n` evenly spaced
levels to trace.
"""
function contourlevels(z, n)
    zmin, zmax = extrema(z)
    dz = (zmax - zmin) / (n + 1)
    range(zmin + dz; step = dz, length = n)
end

"""
`coordinates(c)` Returns the coordinates of the vertices of the contour line as
a tuple of lists.
"""
function coordinates(c::Curve2{T}) where {T}
    N = length(c.vertices)
    E = eltype(T)
    xlist = Vector{E}(undef, N)
    ylist = Vector{E}(undef, N)

    for (i, v) in enumerate(c.vertices)
        xlist[i] = v[1]
        ylist[i] = v[2]
    end
    xlist, ylist
end

"""
`vertices(c)`

Returns the vertices of a contour line as a vector of 2-element tuples.
"""
vertices(c::Curve2) = c.vertices

# The marching squares algorithm defines 16 cell types
# based on the edges that a contour line enters and exits
# through. The edges of the cells are identified using
# compass directions, while the vertices are ordered as
# follows:
#
#      N
#  4 +---+ 3
# W  |   |  E
#  1 +---+ 2
#      S
#
# Each cell type is identified with 4 bits, with each
# bit corresponding to a vertex (MSB -> 4, LSB -> 1).
# A bit is set for vertex v_i is set if z(v_i) > h. So a cell
# where a contour line only enters from the W edge and exits
# through the N edge will have the cell type: 0b0111
# Note that there are two cases where there are two
# lines crossing through the same cell: 0b0101, 0b1010.
const N, S, E, W = (UInt8(1)), (UInt8(2)), (UInt8(4)), (UInt8(8))
const NS, NE, NW = N|S, N|E, N|W
const SN, SE, SW = S|N, S|E, S|W
const EN, ES, EW = E|N, E|S, E|W
const WN, WS, WE = W|N, W|S, W|E
const NWSE = NW | 0x10 # special (ambiguous case)
const NESW = NE | 0x10 # special (ambiguous case)

# Maps cell type to crossing types for non-ambiguous cells
const edge_LUT = (SW, SE, EW, NE, 0x0, NS, NW, NW, NS, 0x0, NE, EW, SE, SW)

# The way a contour crossing goes through a cell is labeled
# by combining compass directions (e.g. a NW crossing connects
# the N edge and W edges of the cell).  The Cell type records
# the type of crossing that a cell contains.  While most
# cells will have only one crossing, cell type 5 and 10 will
# have two crossings.
function get_next_edge!(codes::AbstractMatrix{UInt8}, key, entry_edge::UInt8)
    cell = codes[key...]
    codes[key...] = 0x0
    if cell == NWSE
        if entry_edge == N || entry_edge == W
            codes[key...] = SE
            cell = NW
        else #SE
            codes[key...] = NW
            cell = SE
        end
    elseif cell == NESW
        if entry_edge == N || entry_edge == E
            codes[key...] = SW
            cell = NE
        else #SW
            codes[key...] = NE
            cell = SW
        end
    end
    return cell ⊻ entry_edge
end

# N, S, E, W
const next_map = ((0,1), (0,-1), (1,0), (-1,0))
const next_edge = (S,N,W,E)

@inline function advance_edge(ind, edge)
    n = trailing_zeros(edge) + 1
    nt = ind .+ next_map[n]
    return nt, next_edge[n]
end

@inline function get_first_crossing(cell)
    if cell == NWSE
        return NW
    elseif cell == NESW
        return NE
    else
        return cell
    end
end

@inline function _get_case(z, h)
    case = z[1] > h ? 0x01 : 0x00
    z[2] > h && (case |= 0x02)
    z[3] > h && (case |= 0x04)
    z[4] > h && (case |= 0x08)
    case
end

# For each level, the cells it crosses, in column-major order. With levels sorted, a point's
# bin is the number of levels l with z > l; the k-th sorted level crosses a cell iff its
# corner bins include both < k and >= k. One pass over z serves all levels.
function level_cells(z, levels)
    perm = sortperm(levels)
    sorted = levels[perm]
    cells = [Tuple{Int,Int}[] for _ in levels]
    x_ax, y_ax = axes(z)
    prev, cur = similar(Array{Int}, x_ax), similar(Array{Int}, x_ax)  # bins of the previous and current column
    b = 0
    @inbounds for yi in y_ax
        for xi in x_ax
            zi = z[xi, yi]
            # walk from the previous point's bin; NaN levels sort last and are never passed
            while b < length(sorted) && zi > sorted[b + 1]
                b += 1
            end
            while b > 0 && !(zi > sorted[b])
                b -= 1
            end
            cur[xi] = b
            if xi > first(x_ax) && yi > first(y_ax)
                lo = min(prev[xi - 1], prev[xi], cur[xi - 1], cur[xi])
                hi = max(prev[xi - 1], prev[xi], cur[xi - 1], cur[xi])
                for k in lo+1:hi
                    push!(cells[perm[k]], (xi - 1, yi - 1))
                end
            end
        end
        prev, cur = cur, prev
    end
    return cells
end


# Given a cell and a starting edge, we follow the contour line until we either
# hit the boundary of the input data, or we form a closed contour.
function chase!(codes, curve, x, y, z, h, start, entry_edge, xi_range, yi_range, ::Type{VT}) where VT

    ind = start

    # When the contour loops back to the starting cell, it is possible
    # for it to not intersect with itself.  This happens if the starting
    # cell contains a saddle-point. So a loop is only closed if the
    # contour returns to the starting edge of the starting cell
    loopback_edge = entry_edge

    @inbounds while true
        exit_edge = get_next_edge!(codes, ind, entry_edge)

        push!(curve, interpolate(x, y, z, h, ind, exit_edge, VT))

        ind, entry_edge = advance_edge(ind, exit_edge)

        !((ind[1], ind[2], entry_edge) != (start[1], start[2], loopback_edge) &&
           ind[2] ∈ yi_range && ind[1] ∈ xi_range) && break
    end

    return ind
end


# `cells` are the cells crossed at level h; `codes` must be all zero and is left so.
function trace_contour(x, y, z, h::Number, cells, codes, ::Type{VT}) where {VT}

    lines = Curve2{VT}[]

    x_ax, y_ax = axes(z)
    xi_range = first(x_ax):last(x_ax)-1
    yi_range = first(y_ax):last(y_ax)-1

    @inbounds for (xi, yi) in cells
        elts = (z[xi, yi], z[xi + 1, yi], z[xi + 1, yi + 1], z[xi, yi + 1])
        case = _get_case(elts, h)

        # Process ambiguous cells (case 5 and 10) using
        # a bilinear interpolation of the cell-center value.
        if case == 0x05
            codes[xi, yi] = 0.25*sum(elts) >= h ? NWSE : NESW
        elseif case == 0x0a
            codes[xi, yi] = 0.25*sum(elts) >= h ? NESW : NWSE
        else
            codes[xi, yi] = edge_LUT[case]
        end
    end

    # Each line starts at the first listed cell with a crossing left, is followed in one
    # direction until it closes or hits the boundary, then from the start in the other
    # direction. Tracing clears the crossings it passes, so every listed cell ends at zero.
    @inbounds for start in cells
        while !iszero(codes[start...])
            contour_arr = VT[]

            # Pick a starting edge
            crossing = get_first_crossing(codes[start...])
            starting_edge = 0x01 << trailing_zeros(crossing)

            # Add the contour entry location for the start cell
            push!(contour_arr, interpolate(x, y, z, h, start, starting_edge, VT))

            # Start trace in forward direction
            ind_end = chase!(codes, contour_arr, x, y, z, h, start, starting_edge, xi_range, yi_range, VT)

            if ind_end != start
                ind, entry_edge = advance_edge(start, starting_edge)

                if ind[2] ∈ yi_range && ind[1] ∈ xi_range
                    # Start trace in reverse direction
                    chase!(codes, reverse!(contour_arr), x, y, z, h, ind, entry_edge, xi_range, yi_range, VT)
                end
            end

            push!(lines, Curve2(contour_arr))
        end
    end

    return ContourLevel(h, lines)

end

end
