# Both isolines and bands are found as outlines of a region of the grid. A corner of a cell is
# `INSIDE` the region, or `BELOW` or `ABOVE` it. An isoline is the outline of the region above its
# level, without the parts of the outline where the data ends.
const BELOW = 0x00
const INSIDE = 0x01
const ABOVE = 0x02

struct AboveLevel{L}
    level::L
end

struct Between{L, H}
    low::L
    high::H
end

classify(region::AboveLevel, z) = z > region.level ? INSIDE : BELOW
classify(region::Between, z) = UInt8(z >= region.low) + UInt8(z >= region.high)

# ties differ from `classify` to keep the results of earlier versions
classify_middle(region::AboveLevel, z) = z >= region.level ? INSIDE : BELOW
classify_middle(region::Between, z) = classify(region, z)

limits(region::AboveLevel) = (region.level,)
limits(region::Between) = promote(region.low, region.high)

includes_data_boundary(::AboveLevel) = false
includes_data_boundary(::Between) = true

# Points are numbered so that neighboring cells agree on them: every grid point owns the level
# crossings on the edges that start there in x and y direction, and itself.
const LOW_ON_X_EDGE = 1
const LOW_ON_Y_EDGE = 2
const HIGH_ON_X_EDGE = 3
const HIGH_ON_Y_EDGE = 4
const GRID_POINT = 5
const POINTS_PER_GRID_POINT = 5

point_id(grid_index, kind) = POINTS_PER_GRID_POINT * (grid_index - 1) + kind

function grid_index_and_kind(id)
    index, kind = divrem(id - 1, POINTS_PER_GRID_POINT)
    return index + 1, kind + 1
end

crossed_level(region::AboveLevel, kind) = region.level
crossed_level(region::Between, kind) = kind <= LOW_ON_Y_EDGE ? region.low : region.high

struct Grid{X, Y, Z}
    x::X
    y::Y
    z::Z

    function Grid(x, y, z::AbstractMatrix)
        rectilinear = axes(x) == (axes(z, 1),) && axes(y) == (axes(z, 2),)
        curvilinear = axes(x) == axes(y) == axes(z)
        rectilinear || curvilinear || throw(ArgumentError("Incompatible input axes in `Contour.contour`."))
        x1, y1, z1 = one_based(x), one_based(y), one_based(z)
        return new{typeof(x1), typeof(y1), typeof(z1)}(x1, y1, z1)
    end
end

one_based(a::Array) = a
one_based(a::AbstractArray) = view(a, map(axis -> first(axis):last(axis), axes(a))...)

Base.@propagate_inbounds x_value(grid::Grid{<:AbstractVector}, i, j) = grid.x[i]
Base.@propagate_inbounds x_value(grid::Grid{<:AbstractMatrix}, i, j) = grid.x[i, j]
Base.@propagate_inbounds y_value(grid::Grid{<:Any, <:AbstractVector}, i, j) = grid.y[j]
Base.@propagate_inbounds y_value(grid::Grid{<:Any, <:AbstractMatrix}, i, j) = grid.y[i, j]

function row_and_column(grid, index)
    column, row = divrem(index - 1, size(grid.z, 1))
    return row + 1, column + 1
end

"A point on the edge between the grid points `from` and `to`, with the given fraction of the edge before it."
struct EdgePoint{F}
    from::Tuple{Int, Int}
    to::Tuple{Int, Int}
    fraction::F
end

function locate_point(grid::Grid, region, id)
    index, kind = grid_index_and_kind(id)
    from = row_and_column(grid, index)
    to = edge_end(kind, from...)
    level = crossed_level(region, kind)
    @inbounds z0, z1 = grid.z[from...], grid.z[to...]
    fraction = fraction_before(z0, z1, level)
    return EdgePoint(from, to, fraction)
end

function edge_end(kind, i, j)
    kind == GRID_POINT && return (i, j)
    along_x = kind == LOW_ON_X_EDGE || kind == HIGH_ON_X_EDGE
    return along_x ? (i + 1, j) : (i, j + 1)
end

function fraction_before(z0, z1, level)
    a, b, l = promote(float(z0), float(z1), float(level)) # `float` as unsigned differences would wrap around
    return a == b ? zero(a / oneunit(a)) : (l - a) / (b - a)
end

function point_coordinates(grid::Grid, point::EdgePoint)
    from, to, fraction = point.from, point.to, point.fraction
    @inbounds begin
        x0, y0 = x_value(grid, from...), y_value(grid, from...)
        from == to && return (x0, y0)
        x1, y1 = x_value(grid, to...), y_value(grid, to...)
    end
    x = x0 + fraction * (x1 - x0)
    y = y0 + fraction * (y1 - y0)
    return (x, y)
end

make_point(::Type{VT}, coordinates) where {VT <: Tuple} = convert(VT, coordinates)
make_point(::Type{VT}, coordinates) where {VT} = VT(coordinates...)

function path_points(::Type{VT}, path, grid, region) where {VT}
    return VT[make_point(VT, point_coordinates(grid, locate_point(grid, region, id))) for id in path.point_ids]
end

# A cell's corners run around it: (i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1).
# Side `s` goes from corner `s` to the next one.
next_side(s) = s == 4 ? 1 : s + 1
previous_side(s) = s == 1 ? 4 : s - 1

@inline function corners(a, i, j)
    @inbounds begin
        c1 = a[i, j]
        c2 = a[i + 1, j]
        c3 = a[i + 1, j + 1]
        c4 = a[i, j + 1]
    end
    return (c1, c2, c3, c4)
end

"""
The class of the two opposite corners that are connected through the middle of a saddle and thereby
split the region into two pieces, or `INSIDE` if the region is in one piece.
"""
function separating_class(region, classes, z_corners)
    middle = classify_middle(region, sum(float, z_corners) / 4)
    like_middle = map(class -> class == middle, classes)
    is_saddle = like_middle == (true, false, true, false) || like_middle == (false, true, false, true)
    return is_saddle ? middle : INSIDE
end

"The part of a cell side that is in the region, between two point ids."
struct Stretch
    from::Int
    to::Int
end

const NO_STRETCH = Stretch(0, 0)

"The stretch of each side that is in the region."
function stretches_on_sides(classes, index, nx)
    corner_indices = (index, index + 1, index + 1 + nx, index + nx)
    edge_indices = (index, index + 1, index + nx, index)
    return ntuple(Val(4)) do s
        from_class, to_class = classes[s], classes[next_side(s)]
        from_class == to_class != INSIDE && return NO_STRETCH
        from = limit_on_side(from_class, corner_indices[s], edge_indices[s], isodd(s))
        to = limit_on_side(to_class, corner_indices[next_side(s)], edge_indices[s], isodd(s))
        return Stretch(from, to)
    end
end

"The point where the region begins or ends on a cell side, at the end that has the given corner."
function limit_on_side(class, corner_index, edge_index, along_x)
    class == INSIDE && return point_id(corner_index, GRID_POINT)
    return point_id(edge_index, crossing_kind(class, along_x))
end

function crossing_kind(class_outside, along_x)
    class_outside == BELOW && return along_x ? LOW_ON_X_EDGE : LOW_ON_Y_EDGE
    return along_x ? HIGH_ON_X_EDGE : HIGH_ON_Y_EDGE
end

"The side on which the outline of the region continues after side `s`."
function following_side(s, stretches, classes, separator)
    separator != INSIDE && classes[next_side(s)] == separator && return previous_side(s)
    s = next_side(s)
    while stretches[s] == NO_STRETCH
        s = next_side(s)
    end
    return s
end
