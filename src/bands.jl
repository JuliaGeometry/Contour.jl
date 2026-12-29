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
    return first(contourbands(x, y, z, (low,), (high,); VT=VT))
end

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
    regions = [Between(low, high) for (low, high) in zip(lows, highs)]
    return trace_regions(Grid(x, y, z), regions, vertex_type(VT, x, y, z))
end

"""
The rings of one connected piece of the band form a polygon, and the one with the largest area is its
outer boundary. Areas are measured in index space, where outer boundaries always run counterclockwise.
"""
function trace_region!(workspace::Workspace, grid::Grid, region::Between, cells, ::Type{VT}) where {VT}
    paths = outline_paths!(workspace, grid, region, cells)
    polygons = BandPolygon{VT}[]
    outer_areas = Float64[]
    polygon_of_piece = zeros(Int, length(workspace.pieces))

    for path in paths
        ring = path_points(VT, path, grid, region)
        area = doubled_index_area(path, grid, region)
        piece = find_piece(workspace.pieces, path.piece)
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
    return ContourBand(region.low, region.high, polygons)
end

function doubled_index_area(ring, grid, region)
    position(id) = index_position(locate_point(grid, region, id))
    origin = previous = position(ring.point_ids[1])
    area = 0.0
    for id in ring.point_ids
        current = position(id)
        area += doubled_triangle_area(origin, previous, current)
        previous = current
    end
    return area
end

index_position(point::EdgePoint) = point.from .+ Float64(point.fraction) .* (point.to .- point.from)

doubled_triangle_area(a, b, c) = (b[1] - a[1]) * (c[2] - a[2]) - (c[1] - a[1]) * (b[2] - a[2])
