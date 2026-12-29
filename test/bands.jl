module BandTests

using Contour, Test
using OffsetArrays
using StaticArrays

function single(collection)
    @test length(collection) == 1
    return first(collection)
end

ring_points(ring) = Set(ring[1:end-1])
holes_per_polygon(band) = sort!([length(p.holes) for p in band.polygons])
doubled_area(ring) = sum(ring[k][1] * ring[k + 1][2] - ring[k + 1][1] * ring[k][2] for k in 1:length(ring)-1)
area(band) = sum(p -> abs(doubled_area(p.outer)) - sum(abs.(doubled_area.(p.holes))), band.polygons) / 2

peak = [1 1 1; 1 2 1; 1 1 1]

@testset "polygon with hole" begin
    band = contourband(1:3, 1:3, peak, 0.5, 1.5)
    polygon = single(band.polygons)
    @test ring_points(polygon.outer) == Set((float(i), float(j)) for i in 1:3, j in 1:3 if (i, j) != (2, 2))
    @test ring_points(single(polygon.holes)) == Set([(1.5, 2.0), (2.0, 2.5), (2.5, 2.0), (2.0, 1.5)])
    @test polygon.outer[1] == polygon.outer[end]
    @test (doubled_area(polygon.outer), doubled_area(single(polygon.holes))) == (8.0, -1.0)
end

@testset "island in a hole" begin
    z = [isodd(max(abs(i - 5), abs(j - 5))) for i in 1:9, j in 1:9]
    @test holes_per_polygon(contourband(1:9, 1:9, z, -0.5, 0.5)) == [0, 1, 1]
end

@testset "descending coordinates" for x in (1:3, 3:-1:1), y in (1:3, 3:-1:1)
    polygon = single(contourband(x, y, peak, 0.5, 1.5).polygons)
    @test (length(polygon.outer), length.(polygon.holes)) == (9, [5])
end

@testset "saddles" begin
    z = [0 2; 2 0]
    @test length(contourband(1:2, 1:2, z, 0.5, 1.5).polygons) == 1 # middle in the band
    @test length(contourband(1:2, 1:2, z, 0.5, 0.8).polygons) == 2 # middle above
    @test length(contourband(1:2, 1:2, z, 1.2, 1.5).polygons) == 2 # middle below
end

@testset "neighboring bands fill the grid" begin
    z = [mod(3i + 5j + i * j, 7) for i in 1:12, j in 1:9]
    bands = contourbands(1:12, 1:9, z, [-Inf, 1, 2.5, 4, Inf])
    @test [(b.low, b.high) for b in bands] == [(-Inf, 1), (1, 2.5), (2.5, 4), (4, Inf)]
    @test sum(area, bands) ≈ 11 * 8
end

@testset "cells with corners that are not finite are left out" begin
    z = ones(5, 5)
    z[3, 3] = NaN
    @test area(contourband(1:5, 1:5, z, 0, 2)) == 16 - 4
end

@testset "cells touching at a point stay separate polygons" begin
    z = [1 1 NaN; 1 1 1; NaN 1 1]
    @test holes_per_polygon(contourband(1:3, 1:3, z, 0, 2)) == [0, 0]
end

@testset "curvilinear grid" begin
    x = [r * cospi(t) for r in 1.0:3, t in 0:0.25:1]
    y = [r * sinpi(t) for r in 1.0:3, t in 0:0.25:1]
    z = [r for r in 1.0:3, t in 0:0.25:1]
    polygon = single(contourband(x, y, z, 1.5, 2.5).polygons)
    @test isempty(polygon.holes)
    @test all(p -> any(r -> hypot(p...) ≈ r, (1.5, 2, 2.5)), polygon.outer)
end

@testset "input and point types" begin
    z = [mod(3i + 5j, 7) for i in 1:6, j in 1:5]
    expected = area(contourband(1:6, 1:5, z, 2, 4))
    @test area(contourband(1:6, 1:5, UInt8.(z), 2, 4)) ≈ expected
    offset = OffsetArray(z, -3, 2)
    @test area(contourband(axes(offset)..., offset, 2, 4)) ≈ expected
    band = @inferred contourband(1f0:6, 1f0:5, Float32.(z), 2f0, 4f0)
    @test eltype(band.polygons[1].outer) == Tuple{Float32, Float32}
    @test eltype(contourband(1:6, 1:5, z, 2, 4; VT=SVector{2, Float64}).polygons[1].outer) == SVector{2, Float64}
end

@testset "invalid input" begin
    @test_throws ArgumentError contourband(1:3, 1:3, peak, 2, 1)
    @test_throws DimensionMismatch contourbands(1:3, 1:3, peak, [0, 1], [1])
    @test_throws ArgumentError contourband(1:2, 1:3, peak, 0, 1)
end

end
