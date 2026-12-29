"""
    BandPolygon{T}

A connected part of a contour band. `outer` is its boundary and `holes` are the rings cut out of it.
Rings are closed, so their first and last points are equal. Holes run in the opposite direction
of `outer`.
"""
struct BandPolygon{T}
    outer::Vector{T}
    holes::Vector{Vector{T}}
end

"""
    ContourBand{T}

The region where `low <= z < high`, as a vector of [`BandPolygon`](@ref)s in the field `polygons`.
"""
struct ContourBand{T, L, H}
    low::L
    high::H
    polygons::Vector{BandPolygon{T}}
end
show(io::IO, ::MIME"text/plain", band::ContourBand) = print(io, typeof(band), "\n  from ", band.low, " to ", band.high, " with ", length(band.polygons), " polygon(s)")

"""
    contourband(x, y, z, low::Number, high::Number; [VT])

Compute the region where `low <= z < high`, as a [`ContourBand`](@ref). The limits can be infinite.
The type of the points may be specified by `VT`.
"""
function contourband(x, y, z, low::Number, high::Number; VT=nothing)
    return only_element(contourbands(x, y, z, (low,), (high,); VT=VT))
end

only_element(v) = v[1]

"""
    contourbands(x, y, z, levels; [VT])
    contourbands(x, y, z, lows, highs; [VT])

Compute the bands between neighboring `levels`, or between each pair of `lows` and `highs`, as a vector
of [`ContourBand`](@ref)s. The first and last level can be infinite. The type of the points may be
specified by `VT`.
"""
function contourbands(x, y, z, levels; VT=nothing)
    edges = collect(levels)
    return contourbands(x, y, z, edges[1:end-1], edges[2:end]; VT=VT)
end

function contourbands(x, y, z, lows, highs; VT=nothing)
    length(lows) == length(highs) || throw(DimensionMismatch("lows and highs must have the same length, got $(length(lows)) and $(length(highs))"))
    all(limits -> limits[1] <= limits[2], zip(lows, highs)) || throw(ArgumentError("levels must be sorted"))
    grid = Grid(x, y, z)
    return trace_bands(grid, lows, highs, vertex_type(VT, x, y, z))
end

function trace_bands(grid, lows, highs, ::Type{VT}) where {VT}
    workspace = Workspace(grid, Between)
    return [trace_band!(workspace, grid, low, high, VT) for (low, high) in zip(lows, highs)]
end

"""
The rings of one piece of the band form a polygon. Its outer boundary is the ring with the largest
area in the direction in which cells are outlined, measured in index space where this is always the same.
"""
function trace_band!(workspace::Workspace, grid::Grid, low, high, ::Type{VT}) where {VT}
    region = Between(low, high)
    collect_outline!(workspace, grid, region)
    segments, pieces = workspace.segments, workspace.pieces
    visited = fill(false, length(segments))
    points = VT[]
    polygons = BandPolygon{VT}[]
    outer_areas = Float64[]
    polygon_of_piece = zeros(Int, length(pieces))

    for start in eachindex(segments)
        visited[start] && continue
        area = trace_ring!(points, visited, start, workspace, grid, region)
        ring = copy(points)
        piece = find_piece(pieces, segments[start].piece)
        k = polygon_of_piece[piece]
        if k == 0
            push!(polygons, BandPolygon{VT}(ring, Vector{VT}[]))
            push!(outer_areas, area)
            polygon_of_piece[piece] = length(polygons)
        elseif area > outer_areas[k]
            polygons[k] = BandPolygon{VT}(ring, push!(polygons[k].holes, polygons[k].outer))
            outer_areas[k] = area
        else
            push!(polygons[k].holes, ring)
        end
    end

    forget_segments!(workspace)
    return ContourBand(low, high, polygons)
end

"Collect the closed ring that contains the segment `start`. Returns twice its area in index space."
function trace_ring!(points::Vector{VT}, visited, start, workspace, grid, region) where {VT}
    empty!(points)
    area = 0.0
    origin = previous = (0.0, 0.0)
    current = start
    while true
        visited[current] = true
        point = locate_point(grid, region, workspace.segments[current].from)
        push!(points, make_point(VT, point_coordinates(grid, point)))
        position = index_position(point)
        if current == start
            origin = position
        else
            area += doubled_triangle_area(origin, previous, position)
        end
        previous = position
        current = following_segment(workspace, current)
        current == start && break
    end
    push!(points, first(points))
    return area
end

index_position(point::EdgePoint) = point.from .+ Float64(point.fraction) .* (point.to .- point.from)

doubled_triangle_area(a, b, c) = (b[1] - a[1]) * (c[2] - a[2]) - (c[1] - a[1]) * (b[2] - a[2])
