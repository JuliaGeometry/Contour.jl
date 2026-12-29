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
    line = vertices(only(lines(contour(1:3, 1:3, [0 0 0; 0 2 0; 0 0 0], 1))))
    signed_area = sum(line[k][1] * line[k + 1][2] - line[k + 1][1] * line[k][2] for k in 1:length(line)-1) / 2
    @test signed_area == 0.5
end

@testset "lines have a reproducible order" begin
    z = [sin(i) * cos(j) for i in 1:30, j in 1:30]
    @test [vertices(l) for l in lines(contour(1:30, 1:30, z, 0.1))] == [vertices(l) for l in lines(contour(1:30, 1:30, z, 0.1))]
end

end
