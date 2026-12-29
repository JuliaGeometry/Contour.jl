struct Segment
    from::Int
    to::Int
    cell::Int
    piece::Int
    earlier_from_same_point::Int # index of a segment, 0 if there is none
end

struct Workspace
    usable_cells::Matrix{Bool} # with a border of unusable cells
    segments::Vector{Segment}
    segment_from_point::Vector{Int32}
    pieces::Vector{Int} # union-find parents
end

function Workspace(grid::Grid, usable_cells)
    segment_from_point = zeros(Int32, POINTS_PER_GRID_POINT * length(grid.z))
    return Workspace(usable_cells, Segment[], segment_from_point, Int[])
end

"A chain of outline segments. The first and last point are the same if it is closed."
struct OutlinePath
    point_ids::Vector{Int}
    piece::Int
end

function trace_regions(grid, regions, ::Type{VT}) where {VT}
    usable_cells = find_usable_cells(grid)
    cells = find_outline_cells(grid, regions, usable_cells)
    workspace = Workspace(grid, usable_cells)
    return [trace_region!(workspace, grid, regions[k], cells[k], VT) for k in eachindex(regions)]
end

function find_usable_cells(grid)
    nx, ny = size(grid.z)
    usable = zeros(Bool, nx + 1, ny + 1)
    @inbounds for j in 1:(ny - 1), i in 1:(nx - 1)
        usable[i + 1, j + 1] = reduce(&, map(isfinite, corners(grid.z, i, j)))
    end
    return usable
end

function neighbors_usable(usable, i, j)
    @inbounds begin
        s1 = usable[i + 1, j]
        s2 = usable[i + 2, j + 1]
        s3 = usable[i + 1, j + 2]
        s4 = usable[i, j + 1]
    end
    return (s1, s2, s3, s4)
end

struct Limit{T}
    value::T
    region_index::Int
end

"The limits of all regions in ascending order, in one type to keep comparisons fast."
function sorted_limits(regions, ::Type{Z}) where {Z}
    T = mapreduce(region -> eltype(limits(region)), promote_type, regions; init = Z)
    all_limits = [Limit{T}(value, k) for (k, region) in enumerate(regions) for value in limits(region)]
    return sort!(all_limits; by = limit -> limit.value)
end

"""
For each region the indices of the cells at its outline, and possibly some others. All of them are
found in one pass, in which the first limit that is not below a cell is usually close to that of the
previous cell.
"""
function find_outline_cells(grid, regions, usable_cells)
    return find_outline_cells(grid, regions, usable_cells, sorted_limits(regions, eltype(grid.z)))
end

function find_outline_cells(grid, regions, usable_cells, limits::Vector{Limit{T}}) where {T}
    cells = [Int[] for _ in regions]
    nx, ny = size(grid.z)
    first_limit = 1
    @inbounds for j in 1:(ny - 1), i in 1:(nx - 1)
        usable_cells[i + 1, j + 1] || continue
        index = i + (j - 1) * nx
        z_corners = corners(grid.z, i, j)
        # rounding both the limits and these keeps their order, so no cell can be missed
        lowest, highest = T(min(z_corners...)), T(max(z_corners...))

        while first_limit > 1 && limits[first_limit - 1].value >= lowest
            first_limit -= 1
        end
        while first_limit <= length(limits) && limits[first_limit].value < lowest
            first_limit += 1
        end
        n = first_limit
        while n <= length(limits) && limits[n].value <= highest
            add_cell_once!(cells[limits[n].region_index], index)
            n += 1
        end

        all(neighbors_usable(usable_cells, i, j)) && continue
        for k in eachindex(regions)
            classify(regions[k], z_corners[1]) == INSIDE && add_cell_once!(cells[k], index)
        end
    end
    return cells
end

function add_cell_once!(cells, index)
    already_added = !isempty(cells) && last(cells) == index
    already_added || push!(cells, index)
    return
end

function find_piece(pieces, piece)
    @inbounds while pieces[piece] != piece
        piece = pieces[piece] = pieces[pieces[piece]]
    end
    return piece
end

function new_piece!(pieces)
    push!(pieces, length(pieces) + 1)
    return length(pieces)
end

function join_pieces!(pieces, a, b)
    a == b && return
    joined, absorbed = minmax(find_piece(pieces, a), find_piece(pieces, b))
    @inbounds pieces[absorbed] = joined
    return
end

"The outline of the region as paths: first the open ones, then the closed ones."
function outline_paths!(workspace::Workspace, grid::Grid, region, cells)
    collect_outline!(workspace, grid, region, cells)
    visited = fill(false, length(workspace.segments))
    point_ids = Int[]
    paths = OutlinePath[]
    for start in [starts_of_open_paths(workspace); eachindex(workspace.segments)]
        visited[start] || push!(paths, trace_path!(point_ids, visited, workspace, start))
    end
    forget_segments!(workspace)
    return paths
end

"""
Collect the directed segments that outline the region, which is to the left of them in index space.
If the region includes the data boundary, so do the segments.

Segments get the same piece number if the region connects them within a column of cells. Together
with the paths they form, this is enough to know what is connected: going down in a column from the
lowest point of a hole always leads to another path of the same piece.
"""
function collect_outline!(workspace, grid, region, cells)
    empty!(workspace.segments)
    empty!(workspace.pieces)
    piece_before = 0
    for index in cells
        piece_before = add_cell!(workspace, grid, region, index, piece_before)
    end
    return
end

"Add the segments of a cell at the outline. Returns the piece at the side of the next cell."
function add_cell!(workspace, grid, region, index, piece_before)
    i, j = row_and_column(grid, index)
    z_corners = corners(grid.z, i, j)
    classes = map(z -> classify(region, z), z_corners)
    separator = separating_class(region, classes, z_corners)
    stretches = stretches_on_sides(classes, index, size(grid.z, 1))
    has_neighbor = neighbors_usable(workspace.usable_cells, i, j)
    connected_before = has_neighbor[4] && stretches[4] != NO_STRETCH
    first_piece = connected_before ? piece_before : new_piece!(workspace.pieces)
    side_pieces = pieces_on_sides!(workspace.pieces, classes, separator, first_piece)

    for s in 1:4
        stretch = stretches[s]
        stretch == NO_STRETCH && continue
        if includes_data_boundary(region) && !has_neighbor[s]
            add_segment!(workspace, stretch.from, stretch.to, index, side_pieces[s])
        end
        next_point = stretches[following_side(s, stretches, classes, separator)].from
        stretch.to == next_point || add_segment!(workspace, stretch.to, next_point, index, side_pieces[s])
    end
    return side_pieces[2]
end

"The piece each side belongs to, given that of the side shared with the previous cell of the column."
function pieces_on_sides!(pieces, classes, separator, p)
    separator == INSIDE && return (p, p, p, p)
    q = new_piece!(pieces)
    return classes[1] == separator ? (q, q, p, p) : (p, q, q, p)
end

function add_segment!(workspace, from, to, cell, piece)
    segments, segment_from_point = workspace.segments, workspace.segment_from_point
    push!(segments, Segment(from, to, cell, piece, segment_from_point[from]))
    segment_from_point[from] = length(segments)
    return
end

function starts_of_open_paths(workspace)
    has_previous = fill(false, length(workspace.segments))
    for current in eachindex(workspace.segments)
        next = following_segment(workspace, current)
        next == 0 || (has_previous[next] = true)
    end
    return findall(!, has_previous)
end

"Follow the segments from `start` on and join their pieces."
function trace_path!(point_ids, visited, workspace, start)
    segments = workspace.segments
    piece = segments[start].piece
    push!(empty!(point_ids), segments[start].from)
    current = start
    while current != 0 && !visited[current]
        visited[current] = true
        segment = segments[current]
        push!(point_ids, segment.to)
        join_pieces!(workspace.pieces, piece, segment.piece)
        current = following_segment(workspace, current)
    end
    return OutlinePath(copy(point_ids), piece)
end

"""
The segment after `current`, 0 if there is none. Two segments only start at the same point if this
is a grid point where two cells touch diagonally and the other two are unusable. The outline then
stays in its cell.
"""
function following_segment(workspace, current)
    segments = workspace.segments
    segment = segments[current]
    next = Int(workspace.segment_from_point[segment.to])
    next == 0 && return 0
    earlier = segments[next].earlier_from_same_point
    return earlier != 0 && segments[next].cell != segment.cell ? earlier : next
end

function forget_segments!(workspace)
    for segment in workspace.segments
        workspace.segment_from_point[segment.from] = 0
    end
    return
end
