module LevelsTests

using Contour, Test
using OffsetArrays
using StaticArrays

isclosed(v) = first(v) == last(v)

# a line's vertices up to start (closed loops) and direction
function canonical(v)
    isclosed(v) || return (false, min(v, reverse(v)))
    r = v[1:end-1]
    (true, minimum(circshift(c, k) for c in (r, reverse(r)) for k in eachindex(c)))
end
samelines(cl, expected) = sort(map(canonical ∘ vertices, lines(cl))) == sort(map(canonical, expected))

@testset "hand-traced field" begin
    # a peak at (2, 2) and a raised corner at (3, 4)
    z = [0.0 0 0 0
         0   2 0 0
         0   0 0 1]
    lines_05 = [[(1.25, 2.0), (2.0, 1.25), (2.75, 2.0), (2.0, 2.75), (1.25, 2.0)],
                [(2.5, 4.0), (3.0, 3.5)]]
    lines_15 = [[(1.75, 2.0), (2.0, 1.75), (2.25, 2.0), (2.0, 2.25), (1.75, 2.0)]]

    ls = [1.5, NaN, 0.5, 1.5, 3.0, -1.0]
    cc = contours(1:3, 1:4, z, ls)
    @test isequal(level.(levels(cc)), ls)
    @test samelines.(levels(cc), [lines_15, [], lines_05, lines_15, [], []]) == fill(true, 6)

    @test samelines(contour(1:3, 1:4, z, 0.5), lines_05)
    @test level(contour(1:3, 1:4, z, 1)) === 1
    @test samelines(contour(1:3, 1:4, SMatrix{3,4}(z), 0.5), lines_05)

    shift(lns) = [[(px - 5, py + 10) for (px, py) in l] for l in lns]
    zo = OffsetArray(z, -5, 10)
    @test samelines(contour(axes(zo)..., zo, 0.5), shift(lines_05))
    cco = contours(OffsetVector([-4.0, -3, -2], -5), OffsetVector(11.0:14, 10), zo, [0.5, 1.5])
    @test samelines.(levels(cco), [shift(lines_05), shift(lines_15)]) == [true, true]
end

@testset "many levels on noise vs brute force" begin
    nx, ny = 23, 17
    z = [mod(43758.5453 * sin(12.9898i + 78.233j), 1) for i in 1:nx, j in 1:ny]
    ls = [reverse(range(0.02; stop=0.98, length=25)); 0.5; 0.5; NaN; -1.0; 2.0]
    cc = contours(1:nx, 1:ny, z, ls)
    @test isequal(level.(levels(cc)), ls)
    for (h, cl) in zip(ls, levels(cc))
        # grid edges crossed at h: (i, j, :x) joins (i, j)-(i+1, j), (i, j, :y) joins (i, j)-(i, j+1)
        expected = [[(i, j, :x) for i in 1:nx-1, j in 1:ny if (z[i, j] > h) != (z[i+1, j] > h)];
                    [(i, j, :y) for i in 1:nx, j in 1:ny-1 if (z[i, j] > h) != (z[i, j+1] > h)]]
        # each crossed edge is a vertex of exactly one line, once
        got = [isinteger(py) ? (floor(Int, px), Int(py), :x) : (Int(px), floor(Int, py), :y)
               for l in lines(cl) for (px, py) in (isclosed(vertices(l)) ? vertices(l)[1:end-1] : vertices(l))]
        @test sort(got) == sort(expected)
        @test samelines(contour(1:nx, 1:ny, z, h), map(vertices, lines(cl)))
    end
end

end
