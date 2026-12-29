struct Segment
    from::Int
    to::Int
    cell::Int
    piece::Int
    alternative::Int # an earlier segment with the same `from`, 0 if there is none
end

struct Workspace
    classes::Matrix{UInt8}
    usable_cells::Matrix{Bool} # with a border of unusable cells
    segments::Vector{Segment}
    segment_from_point::Vector{Int32}
    pieces::Vector{Int} # union-find parents
    piece_on_side::Vector{Int} # pieces of the previous column of cells, at the sides shared with the current one
end

function Workspace(grid::Grid, ::Type{Region}) where {Region}
    nx, ny = size(grid.z)
    number_of_points = (Region <: Between ? 5 : 2) * nx * ny
    return Workspace(
        Matrix{UInt8}(undef, nx, ny), find_usable_cells(grid), Segment[],
        zeros(Int32, number_of_points), Int[], zeros(Int, nx)
    )
end

function find_usable_cells(grid)
    nx, ny = size(grid.z)
    usable = zeros(Bool, nx + 1, ny + 1)
    @inbounds for j in 1:(ny - 1), i in 1:(nx - 1)
        usable[i + 1, j + 1] = isfinite(z_value(grid, i, j)) & isfinite(z_value(grid, i + 1, j)) &
            isfinite(z_value(grid, i, j + 1)) & isfinite(z_value(grid, i + 1, j + 1))
    end
    return usable
end

function classify_all!(classes, region, grid)
    @inbounds for j in axes(classes, 2)
        @simd for i in axes(classes, 1)
            classes[i, j] = classify(region, z_value(grid, i, j))
        end
    end
    return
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

function find_piece(pieces, piece)
    @inbounds while pieces[piece] != piece
        piece = pieces[piece] = pieces[pieces[piece]]
    end
    return piece
end

function existing_or_new_piece!(pieces, piece)
    piece == 0 || return piece
    push!(pieces, length(pieces) + 1)
    return length(pieces)
end

"Merge two pieces, where 0 stands for no piece."
function join_pieces!(pieces, a, b)
    (a == 0 || a == b) && return b
    b == 0 && return a
    root_a, root_b = find_piece(pieces, a), find_piece(pieces, b)
    joined, absorbed = minmax(root_a, root_b)
    @inbounds pieces[absorbed] = joined
    return joined
end

"""
Collect the directed segments that outline the region, which is to the left of them in index space.
For regions with an area, this includes the sides of cells that have no usable cell behind them, and
the pieces of the region that are connected across cell sides are numbered.
"""
function collect_outline!(workspace::Workspace, grid::Grid, region)
    classes, usable_cells = workspace.classes, workspace.usable_cells
    pieces, piece_on_side = workspace.pieces, workspace.piece_on_side
    nx, ny = size(classes)
    empty!(workspace.segments)
    empty!(pieces)
    fill!(piece_on_side, 0)
    classify_all!(classes, region, grid)

    for j in 1:(ny - 1)
        piece_before = 0
        for i in 1:(nx - 1)
            cell_classes = corners(classes, i, j)
            c1, c2, c3, c4 = cell_classes
            uniform = (c1 == c2) & (c2 == c3) & (c3 == c4)
            if (uniform && (c1 != INSIDE || !has_area(region))) || !(@inbounds usable_cells[i + 1, j + 1])
                piece_before = 0
                @inbounds piece_on_side[i] = 0
            elseif uniform && all(neighbors_usable(usable_cells, i, j))
                piece = join_pieces!(pieces, piece_before, @inbounds piece_on_side[i])
                piece_before = @inbounds piece_on_side[i] = existing_or_new_piece!(pieces, piece)
            else
                piece_before = add_cell!(workspace, grid, region, cell_classes, i, j, piece_before)
            end
        end
    end
    return
end

"Add the segments of a cell at the outline. Returns the piece at the side of the next cell."
function add_cell!(workspace, grid, region, classes, i, j, piece_before)
    piece_on_side = workspace.piece_on_side
    nx = size(workspace.classes, 1)
    index = i + (j - 1) * nx
    split = splitting_class(region, grid, classes, i, j)
    stretches = stretches_on_sides(region, classes, index, nx)
    side_pieces = has_area(region) ?
        pieces_on_sides!(workspace.pieces, classes, stretches, split, (piece_on_side[i], 0, 0, piece_before)) :
        (0, 0, 0, 0)
    has_neighbor = neighbors_usable(workspace.usable_cells, i, j)

    for s in 1:4
        stretch = stretches[s]
        stretch == NO_STRETCH && continue
        has_area(region) && !has_neighbor[s] && add_segment!(workspace, stretch.from, stretch.to, index, side_pieces[s])
        following = stretches[following_side(s, stretches, classes, split)]
        stretch.to == following.from || add_segment!(workspace, stretch.to, following.from, index, side_pieces[s])
    end

    piece_on_side[i] = side_pieces[3]
    return side_pieces[2]
end

"The piece each side belongs to, given those that the neighbors have on the shared sides."
function pieces_on_sides!(pieces, classes, stretches, split, neighbor_pieces)
    n1, n2, n3, n4 = neighbor_pieces
    if split == INSIDE
        joined = join_pieces!(pieces, join_pieces!(pieces, n1, n2), join_pieces!(pieces, n3, n4))
        piece = existing_or_new_piece!(pieces, joined)
        return map(stretch -> stretch == NO_STRETCH ? 0 : piece, stretches)
    elseif classes[1] == split
        p = existing_or_new_piece!(pieces, join_pieces!(pieces, n1, n2))
        q = existing_or_new_piece!(pieces, join_pieces!(pieces, n3, n4))
        return (p, p, q, q)
    else
        p = existing_or_new_piece!(pieces, join_pieces!(pieces, n4, n1))
        q = existing_or_new_piece!(pieces, join_pieces!(pieces, n2, n3))
        return (p, q, q, p)
    end
end

function add_segment!(workspace, from, to, cell, piece)
    segments, segment_from_point = workspace.segments, workspace.segment_from_point
    push!(segments, Segment(from, to, cell, piece, segment_from_point[from]))
    segment_from_point[from] = length(segments)
    return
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
    alternative = segments[next].alternative
    return alternative != 0 && segments[next].cell != segment.cell ? alternative : next
end

function forget_segments!(workspace)
    for segment in workspace.segments
        workspace.segment_from_point[segment.from] = 0
    end
    return
end
