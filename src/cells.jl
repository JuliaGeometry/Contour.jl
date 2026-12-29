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

classify_middle(region::AboveLevel, z) = z >= region.level ? INSIDE : BELOW
classify_middle(region::Between, z) = classify(region, z)

has_area(::AboveLevel) = false
has_area(::Between) = true

# Points are numbered so that neighboring cells agree on them: every grid point owns the level
# crossings on the edges that start there in x and y direction, and itself.
const X_EDGE_LOW = 1
const Y_EDGE_LOW = 2
const X_EDGE_HIGH = 3
const Y_EDGE_HIGH = 4
const GRID_POINT = 5

points_per_grid_point(::AboveLevel) = 2
points_per_grid_point(::Between) = 5

point_id(region, grid_index, kind) = points_per_grid_point(region) * (grid_index - 1) + kind

function grid_index_and_kind(region, id)
    index, kind = divrem(id - 1, points_per_grid_point(region))
    return index + 1, kind + 1
end

crossed_level(region::AboveLevel, kind) = region.level
crossed_level(region::Between, kind) = kind <= Y_EDGE_LOW ? region.low : region.high

struct Grid{X, Y, Z}
    x::X
    y::Y
    z::Z
    offsets::Tuple{Int, Int}

    function Grid(x::X, y::Y, z::Z) where {X, Y, Z <: AbstractMatrix}
        rectilinear = axes(x) == (axes(z, 1),) && axes(y) == (axes(z, 2),)
        curvilinear = axes(x) == axes(y) == axes(z)
        rectilinear || curvilinear || throw(ArgumentError("Incompatible input axes in `Contour.contour`."))
        x_offset = first(axes(z, 1)) - 1
        y_offset = first(axes(z, 2)) - 1
        return new{X, Y, Z}(x, y, z, (x_offset, y_offset))
    end
end

Base.@propagate_inbounds z_value(grid::Grid, i, j) = grid.z[i + grid.offsets[1], j + grid.offsets[2]]
Base.@propagate_inbounds x_value(grid::Grid{<:AbstractVector}, i, j) = grid.x[i + grid.offsets[1]]
Base.@propagate_inbounds x_value(grid::Grid{<:AbstractMatrix}, i, j) = grid.x[i + grid.offsets[1], j + grid.offsets[2]]
Base.@propagate_inbounds y_value(grid::Grid{<:Any, <:AbstractVector}, i, j) = grid.y[j + grid.offsets[2]]
Base.@propagate_inbounds y_value(grid::Grid{<:Any, <:AbstractMatrix}, i, j) = grid.y[i + grid.offsets[1], j + grid.offsets[2]]

"A point on the edge between the grid points `from` and `to`, with the given fraction of the edge before it."
struct EdgePoint{F}
    from::Tuple{Int, Int}
    to::Tuple{Int, Int}
    fraction::F
end

function locate_point(grid::Grid, region, id)
    index, kind = grid_index_and_kind(region, id)
    column, row = divrem(index - 1, size(grid.z, 1))
    i, j = row + 1, column + 1
    along_x = kind == X_EDGE_LOW || kind == X_EDGE_HIGH
    from = (i, j)
    to = kind == GRID_POINT ? from : along_x ? (i + 1, j) : (i, j + 1)
    level = crossed_level(region, kind)
    @inbounds z0, z1 = z_value(grid, from...), z_value(grid, to...)
    fraction = fraction_before(z0, z1, level)
    return EdgePoint(from, to, fraction)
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

function classify_middle(region, grid::Grid, i, j)
    precise(z) = first(promote(float(z), float(crossed_level(region, X_EDGE_LOW))))
    @inbounds total = precise(z_value(grid, i, j)) + precise(z_value(grid, i + 1, j)) +
        precise(z_value(grid, i, j + 1)) + precise(z_value(grid, i + 1, j + 1))
    return classify_middle(region, total / 4)
end

"""
The class of the two opposite corners that are connected through the middle of a saddle and thereby
split the region into two pieces, or `INSIDE` if the region is in one piece.
"""
function splitting_class(region, grid, classes, i, j)
    c1, c2, c3, c4 = classes
    first_pair_alike = c1 == c3 != INSIDE && c2 != c1 && c4 != c1
    second_pair_alike = c2 == c4 != INSIDE && c1 != c2 && c3 != c2
    first_pair_alike || second_pair_alike || return INSIDE

    middle = classify_middle(region, grid, i, j)
    splits = (first_pair_alike && middle == c1) || (second_pair_alike && middle == c2)
    return splits ? middle : INSIDE
end

"The part of a cell side that is in the region, between two point ids."
struct Stretch
    from::Int
    to::Int
end

const NO_STRETCH = Stretch(0, 0)

"The stretch of each side that is in the region."
function stretches_on_sides(region, classes, index, nx)
    corner_indices = (index, index + 1, index + 1 + nx, index + nx)
    edge_indices = (index, index + 1, index + nx, index)
    return ntuple(Val(4)) do s
        from_class, to_class = classes[s], classes[next_side(s)]
        from_class == to_class != INSIDE && return NO_STRETCH
        from = limit_on_side(region, from_class, corner_indices[s], edge_indices[s], isodd(s))
        to = limit_on_side(region, to_class, corner_indices[next_side(s)], edge_indices[s], isodd(s))
        return Stretch(from, to)
    end
end

"The point where the region begins or ends on a cell side, at the end that has the given corner."
function limit_on_side(region, class, corner_index, edge_index, along_x)
    class == INSIDE && return corner_id(region, corner_index)
    kind = class == BELOW ? (along_x ? X_EDGE_LOW : Y_EDGE_LOW) : (along_x ? X_EDGE_HIGH : Y_EDGE_HIGH)
    return point_id(region, edge_index, kind)
end

# Corners are never part of an isoline, their ids only need to be different from those of crossings.
corner_id(::AboveLevel, corner_index) = -corner_index
corner_id(region::Between, corner_index) = point_id(region, corner_index, GRID_POINT)

"The side on which the outline of the region continues after side `s`."
function following_side(s, stretches, classes, split)
    split != INSIDE && classes[next_side(s)] == split && return previous_side(s)
    s = next_side(s)
    while stretches[s] == NO_STRETCH
        s = next_side(s)
    end
    return s
end
