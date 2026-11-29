# tuple types have no (x, y) constructor
vertex(::Type{VT}, x, y) where {VT} = VT <: Tuple ? convert(VT, (x, y)) : VT(x, y)

# Given the row and column indices of the lower left
# vertex, add the location where the contour level
# crosses the specified edge.
function interpolate(x, y, z::AbstractMatrix, h::Number, ind, edge::UInt8, ::Type{VT}) where {VT}
    xi, yi = ind
    @inbounds if edge == W
        vertex(VT, x[xi], y[yi] + (y[yi + 1] - y[yi]) * (h - z[xi, yi]) / (z[xi, yi + 1] - z[xi, yi]))
    elseif edge == E
        vertex(VT, x[xi + 1], y[yi] + (y[yi + 1] - y[yi]) * (h - z[xi + 1, yi]) / (z[xi + 1, yi + 1] - z[xi + 1, yi]))
    elseif edge == N
        vertex(VT, x[xi] + (x[xi + 1] - x[xi]) * (h - z[xi, yi + 1]) / (z[xi + 1, yi + 1] - z[xi, yi + 1]), y[yi + 1])
    else # S
        vertex(VT, x[xi] + (x[xi + 1] - x[xi]) * (h - z[xi, yi]) / (z[xi + 1, yi] - z[xi, yi]), y[yi])
    end
end

function interpolate(x::AbstractRange, y::AbstractRange, z::AbstractMatrix, h::Number, ind, edge::UInt8, ::Type{VT}) where {VT}
    xi, yi = ind
    @inbounds if edge == W
        vertex(VT, x[xi], y[yi] + step(y) * (h - z[xi, yi]) / (z[xi, yi + 1] - z[xi, yi]))
    elseif edge == E
        vertex(VT, x[xi + 1], y[yi] + step(y) * (h - z[xi + 1, yi]) / (z[xi + 1, yi + 1] - z[xi + 1, yi]))
    elseif edge == N
        vertex(VT, x[xi] + step(x) * (h - z[xi, yi + 1]) / (z[xi + 1, yi + 1] - z[xi, yi + 1]), y[yi + 1])
    else # S
        vertex(VT, x[xi] + step(x) * (h - z[xi, yi]) / (z[xi + 1, yi] - z[xi, yi]), y[yi])
    end
end

function interpolate(x::AbstractMatrix, y::AbstractMatrix, z::AbstractMatrix, h::Number, ind, edge::UInt8, ::Type{VT}) where {VT}
    xi, yi = ind
    @inbounds if edge == W
        dh = h - z[xi, yi]
        dz = z[xi, yi + 1] - z[xi, yi]
        vertex(VT, x[xi, yi] + (x[xi, yi + 1] - x[xi, yi]) * dh / dz, y[xi, yi] + (y[xi, yi + 1] - y[xi, yi]) * dh / dz)
    elseif edge == E
        dh = h - z[xi + 1, yi]
        dz = z[xi + 1, yi + 1] - z[xi + 1, yi]
        vertex(VT, x[xi + 1, yi] + (x[xi + 1, yi + 1] - x[xi + 1, yi]) * dh / dz, y[xi + 1, yi] + (y[xi + 1, yi + 1] - y[xi + 1, yi]) * dh / dz)
    elseif edge == N
        dh = h - z[xi, yi + 1]
        dz = z[xi + 1, yi + 1] - z[xi, yi + 1]
        vertex(VT, x[xi, yi + 1] + (x[xi + 1, yi + 1] - x[xi, yi + 1]) * dh / dz, y[xi, yi + 1] + (y[xi + 1, yi + 1] - y[xi, yi + 1]) * dh / dz)
    else # S
        dh = h - z[xi, yi]
        dz = z[xi + 1, yi] - z[xi, yi]
        vertex(VT, x[xi, yi] + (x[xi + 1, yi] - x[xi, yi]) * dh / dz, y[xi, yi] + (y[xi + 1, yi] - y[xi, yi]) * dh / dz)
    end
end
