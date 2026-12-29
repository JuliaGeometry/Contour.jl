function trace_level!(workspace::Workspace, grid::Grid, level, ::Type{VT}) where {VT}
    region = AboveLevel(level)
    collect_outline!(workspace, grid, region)
    segments = workspace.segments
    visited = fill(false, length(segments))
    points = VT[]
    lines = Curve2{VT}[]

    starts_open_line = trues(length(segments))
    for current in eachindex(segments)
        next = following_segment(workspace, current)
        next == 0 || (starts_open_line[next] = false)
    end

    for only_open in (true, false), start in eachindex(segments)
        (visited[start] || (only_open && !starts_open_line[start])) && continue
        trace_line!(points, visited, start, workspace, grid, region)
        push!(lines, Curve2(copy(points)))
    end

    forget_segments!(workspace)
    return ContourLevel(level, lines)
end

function trace_line!(points::Vector{VT}, visited, start, workspace, grid, region) where {VT}
    empty!(points)
    add_point!(id) = push!(points, make_point(VT, point_coordinates(grid, locate_point(grid, region, id))))
    add_point!(workspace.segments[start].from)
    current = start
    while current != 0 && !visited[current]
        visited[current] = true
        add_point!(workspace.segments[current].to)
        current = following_segment(workspace, current)
    end
    return
end
