module Contour

export
    ContourLevel,
    Curve2,
    contour,
    contourband,
    contourbands,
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
function contour(x, y, z, level::Number; VT=nothing)
    grid = Grid(x, y, z)
    return trace_level!(Workspace(grid, AboveLevel), grid, level, vertex_type(VT, x, y, z))
end

vertex_type(::Type{VT}, x, y, z) where {VT} = VT
function vertex_type(::Nothing, x, y, z)
    ET = promote_type(eltype(x), eltype(y), eltype(z))
    return NTuple{2, ET <: Integer ? Float64 : ET}
end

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
    grid = Grid(x, y, z)
    return trace_levels(grid, levels, vertex_type(VT, x, y, z))
end

function trace_levels(grid, levels, ::Type{VT}) where {VT}
    workspace = Workspace(grid, AboveLevel)
    return ContourCollection([trace_level!(workspace, grid, l, VT) for l in levels])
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

include("cells.jl")
include("outline.jl")
include("lines.jl")
include("bands.jl")

for T in (Float32, Float64)
    precompile(contours, (Vector{T}, Vector{T}, Matrix{T}, Vector{T}))
    precompile(contourbands, (Vector{T}, Vector{T}, Matrix{T}, Vector{T}))
end

end
