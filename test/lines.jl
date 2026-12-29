module LineTests

using Contour, Test

canonical(line) = min(line, reverse(line))
line_vertices(args...) = sort!([canonical(vertices(l)) for l in lines(contour(args...))])

@testset "lines end at cells with corners that are not finite" for missing_value in (NaN, Inf, -Inf)
    z = [0.0 0 0; 0 2 2; 0 2 missing_value]
    @test line_vertices(1:3, 1:3, z, 1.0) == [[(1.5, 3.0), (1.5, 2.0), (2.0, 1.5), (3.0, 1.5)]]
end

@testset "unsigned integers" begin
    @test line_vertices(1:2, 1:2, UInt8[200 0; 200 0], 100) == [[(1.0, 1.5), (2.0, 1.5)]]
end

@testset "higher values are to the left of a line" begin
    line = vertices(lines(contour(1:3, 1:3, [0 0 0; 0 2 0; 0 0 0], 1))[1])
    signed_area = sum(line[k][1] * line[k + 1][2] - line[k + 1][1] * line[k][2] for k in 1:length(line)-1) / 2
    @test signed_area == 0.5
end

@testset "open lines come before closed ones" begin
    z = [0 0 0 0 0; 0 2 0 0 2; 0 0 0 0 0]
    @test [vertices(l) for l in lines(contour(1:3, 1:5, z, 1))] == [
        [(1.5, 5.0), (2.0, 4.5), (2.5, 5.0)],
        [(1.5, 2.0), (2.0, 1.5), (2.5, 2.0), (2.0, 2.5), (1.5, 2.0)],
    ]
end

@testset "values equal to the level" begin
    @test line_vertices(1:2, 1:2, [1 1; 2 2], 1) == [[(1.0, 1.0), (1.0, 2.0)]]
    @test line_vertices(1:2, 1:2, [1 1; 2 2], 2) == []
    @test line_vertices(1:2, 1:2, [0 2; 2 0], 1) == [[(1.0, 1.5), (1.5, 1.0)], [(1.5, 2.0), (2.0, 1.5)]]
end

@testset "limits of different types around large integers" begin
    n = 2^53
    z = [n n; n + 1 n + 1]
    bands = contourbands(1:2, 1:2, z, Any[-Inf, n + 1, Inf])
    @test [length(b.polygons) for b in bands] == [1, 1]
end

end
