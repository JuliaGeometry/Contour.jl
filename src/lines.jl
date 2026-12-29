function trace_region!(workspace::Workspace, grid::Grid, region::AboveLevel, cells, ::Type{VT}) where {VT}
    paths = outline_paths!(workspace, grid, region, cells)
    lines = Curve2{VT}[Curve2(path_points(VT, path, grid, region)) for path in paths]
    return ContourLevel(region.level, lines)
end
