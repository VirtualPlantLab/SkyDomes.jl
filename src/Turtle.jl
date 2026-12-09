### This file contains public API ###
# turtle

#=
    Turtle discretisation of the sky hemisphere.

The construction of the turtle directions is ported from ArchimedLight.jl (src/turtle.jl,
v0.3.0), so that a SkyDomes sky can reproduce ArchimedLight's sky exactly. Original code:

    MIT License
    Copyright (c) 2025 Rémi Vezy <VEZY@users.noreply.github.com> and contributors

The directions are the upper vertices of an icosahedron refined by splitting every face at
its normalised barycentre (orders 1 to 5 give 6, 16, 46, 136 and 406 directions; order 0
is the zenith alone). The 6- and 16-direction turtles use the directions logged from the
Java ARCHIMED, as ArchimedLight does. All directions are normalised in Float32 arithmetic
(as in Java) and the first one is replaced by the exact zenith.
=#

const TURTLE_SIZES = (1, 6, 16, 46, 136, 406)

function _turtle_order(n::Integer)
    i = findfirst(==(n), TURTLE_SIZES)
    return i === nothing ? -1 : i - 1
end

function _normalize3(v)
    n = norm(v)
    return n == 0.0 ? v : v / n
end

# Normalisation in Float32 arithmetic, as in the Java ARCHIMED
function _normalize3_java(v)
    x = Float32(v[1])
    y = Float32(v[2])
    z = Float32(v[3])
    n2 = (x * x) + (y * y) + (z * z)
    n2 <= 0.0f0 && return SVector{3, Float64}(Float64(x), Float64(y), Float64(z))
    n = sqrt(n2)
    return SVector{3, Float64}(Float64(x / n), Float64(y / n), Float64(z / n))
end

# The 12 vertices of the seed icosahedron (6 upper points and their opposites)
function _turtle_seed_points()
    elevation6 = Float32[90.0f0, 26.57f0, 26.57f0, 26.57f0, 26.57f0, 26.57f0]
    azimuth6 = Float32[0.0f0, 180.0f0, 252.0f0, 324.0f0, 36.0f0, 108.0f0]
    pts = SVector{3, Float64}[]
    for i in eachindex(elevation6)
        elevation = deg2rad(elevation6[i])
        azimuth = deg2rad(azimuth6[i] + 180.0f0)
        c = cos(elevation)
        p = SVector{3, Float64}(c * sin(azimuth), c * cos(azimuth), sin(elevation))
        push!(pts, p)
        push!(pts, -p)
    end
    return pts
end

# Faces of the convex hull of 12 points, oriented outwards
function _hull_faces_12(points)
    n = length(points)
    faces = NTuple{3, Int}[]
    tol = 1e-9
    for i in 1:(n - 2), j in (i + 1):(n - 1), k in (j + 1):n
        nrm = cross(points[j] - points[i], points[k] - points[i])
        norm(nrm) <= 1e-12 && continue
        pos = false
        neg = false
        for l in 1:n
            (l == i || l == j || l == k) && continue
            d = dot(nrm, points[l] - points[i])
            d > tol && (pos = true)
            d < -tol && (neg = true)
            pos && neg && break
        end
        (pos && neg) && continue
        c = (points[i] + points[j] + points[k]) / 3.0
        if dot(nrm, c) < 0.0
            push!(faces, (i, k, j))
        else
            push!(faces, (i, j, k))
        end
    end
    return faces
end

function _orient_face_outward(a::Int, b::Int, c::Int, points)
    pa = points[a]
    pb = points[b]
    pc = points[c]
    nrm = cross(pb - pa, pc - pa)
    cen = (pa + pb + pc) / 3.0
    return dot(nrm, cen) >= 0.0 ? (a, b, c) : (a, c, b)
end

function _refine_turtle_mesh(points, faces)
    new_points = copy(points)
    new_faces = NTuple{3, Int}[]
    for (a, b, c) in faces
        d = length(new_points) + 1
        push!(new_points, _normalize3((points[a] + points[b] + points[c]) / 3.0))
        push!(new_faces, _orient_face_outward(a, b, d, new_points))
        push!(new_faces, _orient_face_outward(b, c, d, new_points))
        push!(new_faces, _orient_face_outward(c, a, d, new_points))
    end
    return new_points, new_faces
end

function _turtle_upward_points(order::Int)
    order == 0 && return [SVector{3, Float64}(0.0, 0.0, 1.0)]
    points = _turtle_seed_points()
    faces = _hull_faces_12(points)
    for _ in 2:order
        points, faces = _refine_turtle_mesh(points, faces)
    end
    return [p for p in points if p[3] >= 0.0]
end

# Java ARCHIMED directions for n = 6 (logged from `log-directions.csv`)
const TURTLE_6_LOGGED = (
    (3.821371e-15, 4.371139e-8, 1.0),
    (1.5637987e-7, 0.89438856, 0.44729084),
    (0.85061413, 0.27638108, 0.44729084),
    (0.5257086, -0.7235755, 0.4472909),
    (-0.5257085, -0.7235755, 0.44729084),
    (-0.85061413, 0.2763814, 0.4472909))

# Java ARCHIMED directions for n = 16 (logged from `log-directions.csv`)
const TURTLE_16_LOGGED = (
    (3.821371e-15, 4.371139e-8, 1.0),
    (1.5637987e-7, 0.89438856, 0.44729084),
    (0.85061413, 0.27638108, 0.44729084),
    (0.5257086, -0.7235755, 0.4472909),
    (-0.5257085, -0.7235755, 0.44729084),
    (-0.85061413, 0.2763814, 0.4472909),
    (-4.0595705e-8, -0.9822395, 0.18763158),
    (2.5001444e-8, -0.6070141, 0.7946911),
    (0.35679406, 0.4910847, 0.794691),
    (0.57730484, -0.18757768, 0.7946909),
    (0.577346, 0.79464835, 0.18763156),
    (-0.5773048, -0.18757758, 0.79469097),
    (-0.35679388, 0.49108484, 0.794691),
    (-0.57734585, 0.7946484, 0.18763156),
    (-0.9341653, -0.30352855, 0.18763156),
    (0.93416524, -0.30352876, 0.18763155))

function _turtle_directions(n::Integer)
    dirs = if n == 6
        [_normalize3_java(SVector{3, Float64}(p)) for p in TURTLE_6_LOGGED]
    elseif n == 16
        [_normalize3_java(SVector{3, Float64}(p)) for p in TURTLE_16_LOGGED]
    else
        [_normalize3_java(u) for u in _turtle_upward_points(_turtle_order(n))]
    end
    # The first direction is the exact zenith
    dirs[1] = SVector{3, Float64}(0.0, 0.0, 1.0)
    return dirs
end

"""
    TurtleDome

Discretisation of the sky hemisphere into directions of equal weight, as created by
[`turtle`](@ref). Use it as `dome_method` in [`discrete_sky`](@ref) or [`sky`](@ref).
"""
struct TurtleDome
    directions::Vector{SVector{3, Float64}}
end

length(t::TurtleDome) = length(t.directions)

"""
    turtle(n)

Discretise the sky hemisphere into `n` directions of equal weight (`1/n` of the
hemisphere each), following the turtle of ArchimedLight and ARCHIMED. `n` must be 1, 6,
16, 46, 136 or 406. The directions are the upper vertices of a refined icosahedron; none
lies on the horizon (the lowest is 26.6° above it for `n = 6`, 10.8° for 16, 4.0° for 46,
1.5° for 136 and 0.6° for 406).

The directions are fixed in scene coordinates (X, Y, Z with Z up) and point towards the
sky; they do not depend on `alpha` (the azimuth of the X axis). Use the result as
`dome_method` in [`discrete_sky`](@ref) or [`sky`](@ref). Turtle domes require a
horizontal soil (`alpha_soil = 0`).

## Examples
```jldoctest
julia> dome = turtle(46);

julia> length(dome)
46
```
"""
function turtle(n::Integer)
    _turtle_order(n) < 0 &&
        throw(ArgumentError("turtle(n) supports n = 1, 6, 16, 46, 136 or 406, got $n."))
    return TurtleDome(_turtle_directions(n))
end
