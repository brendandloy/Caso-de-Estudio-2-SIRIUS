# =============================================================================
# Meshes.jl
#
# Mallas triangulares de las formas de SIRIUS y cálculo de normales y áreas.
# Se incluye desde Geometry.jl, por lo que comparte su espacio de nombres.
#
# Unidades: las de las dimensiones de entrada (en SIRIUS, km; las áreas salen en km²).
# Ejes cuerpo: los de cada función (ver la tabla de ejes en Geometry.jl).
#
# Funciones:
#   cube_vertices_faces       : prisma rectangular (prisma y placa)
#   sphere_mesh               : esfera UV con un vértice en cada polo
#   cylinder_mesh             : cilindro cerrado (lateral + dos tapas)
#   hollow_cone               : superficie lateral de un cono o de un tronco de cono
#   facet_normals             : normales unitarias hacia fuera y áreas de los triángulos
#   generate_points_in_sphere : puntos uniformes dentro de la esfera unidad
#   convex_hull               : envolvente convexa de una nube de puntos pequeña
#   principal_axes            : rota una nube de puntos a sus ejes principales
#   random_fragment           : fragmento irregular con longitud característica dada
# =============================================================================

"""
    cube_vertices_faces(xd, yd, zd) -> (V, F)

Malla de un prisma rectangular centrado en el origen, con aristas `xd`, `yd`, `zd` según x, y,
z: 8 vértices y 12 triángulos (dos por cara).
"""
function cube_vertices_faces(xd, yd, zd)
    x = xd / 2
    y = yd / 2
    z = zd / 2

    # Vértices: cara inferior (z = -z) y superior (z = +z)
    V = [
        -x -y -z;
         x -y -z;
         x  y -z;
        -x  y -z;
        -x -y  z;
         x -y  z;
         x  y  z;
        -x  y  z
    ]

    # Dos triángulos por cara: -z, +z, -y, +x, +y, -x
    F = [
        1 2 3; 1 3 4;
        5 6 7; 5 7 8;
        1 2 6; 1 6 5;
        2 3 7; 2 7 6;
        3 4 8; 3 8 7;
        4 1 5; 4 5 8
    ]

    return Matrix{Float64}(V), Matrix{Int}(F)
end

"""
    sphere_mesh(radius, nθ, nφ) -> (V, F)

Malla triangular de una esfera centrada en el origen (esfera UV): `nφ - 2` anillos de latitud
con `nθ` vértices cada uno, más un vértice en cada polo unido a su anillo más cercano con un
abanico de triángulos. `nθ` y `nφ` tienen que ser ≥ 3.

Los polos no son anillos porque sus `nθ` puntos coincidirían y los triángulos que los tocan
tendrían área nula y normal NaN.

# Ejemplo
```julia
V, F = sphere_mesh(1.0, 20, 20)      # 18 anillos + 2 polos: 362 vértices, 720 triángulos
```
"""
function sphere_mesh(radius::Real, nθ::Int, nφ::Int)
    (nθ >= 3 && nφ >= 3) || error("sphere_mesh: nθ and nφ must be >= 3.")

    θs = range(0, 2π, length = nθ + 1)[1:end-1]            # longitudes (sin repetir 2π)
    φs = range(-π / 2, π / 2, length = nφ)[2:end-1]        # latitudes de los anillos (sin los polos)
    points_per_ring = length(θs)
    n_rings = length(φs)

    # Vértices de los anillos y, al final, polo sur y polo norte
    V = zeros(Float64, n_rings * points_per_ring + 2, 3)
    idx = (i, j) -> (i - 1) * points_per_ring + j          # vértice j del anillo i
    for (i, φ) in enumerate(φs), (j, θ) in enumerate(θs)
        V[idx(i, j), :] .= (radius * cos(φ) * cos(θ), radius * cos(φ) * sin(θ), radius * sin(φ))
    end
    south = n_rings * points_per_ring + 1
    north = south + 1
    V[south, :] .= (0.0, 0.0, -radius)
    V[north, :] .= (0.0, 0.0,  radius)

    F = Int[]

    # Bandas entre anillos consecutivos: dos triángulos por cuadrilátero
    for i in 1:(n_rings - 1), j in 1:points_per_ring
        j2 = (j % points_per_ring) + 1
        append!(F, (idx(i, j), idx(i, j2), idx(i + 1, j), idx(i, j2), idx(i + 1, j2), idx(i + 1, j)))
    end

    # Casquetes: abanicos de triángulos desde cada polo a su anillo más cercano
    for j in 1:points_per_ring
        j2 = (j % points_per_ring) + 1
        append!(F, (south, idx(1, j2), idx(1, j)))
        append!(F, (north, idx(n_rings, j), idx(n_rings, j2)))
    end

    return V, Matrix{Int}(reshape(F, 3, :)')
end

"""
    cylinder_mesh(R, H; Nt=20, Nz=1) -> (V, F)

Malla de un cilindro cerrado de radio `R` y altura `H`, centrado en el origen y con eje según z:
superficie lateral en `Nz + 1` bandas de `Nt` divisiones y dos tapas en abanico.

# Ejemplo
```julia
V, F = cylinder_mesh(1.0, 3.0)        # 62 vértices, 120 triángulos
```
"""
function cylinder_mesh(R::Real, H::Real; Nt::Int = 20, Nz::Int = 1)
    θs = range(0, 2π, length = Nt + 1)[1:end-1]            # ángulos del contorno
    zs = range(-H / 2, H / 2, length = Nz + 2)             # alturas de los anillos

    # Anillos del contorno, de abajo arriba
    verts = Vector{Tuple{Float64,Float64,Float64}}()
    for z in zs
        for θ in θs
            push!(verts, (R * cos(θ), R * sin(θ), z))
        end
    end

    # Centros de las tapas inferior y superior
    push!(verts, (0.0, 0.0, -H / 2))
    push!(verts, (0.0, 0.0,  H / 2))

    V = reduce(vcat, (collect(p)' for p in verts))

    points_per_ring = length(θs)
    n_rings = length(zs)
    idx = (ring, j) -> (ring - 1) * points_per_ring + j     # vértice j del anillo ring
    bottom_center = size(V, 1) - 1
    top_center = size(V, 1)

    F = Int[]

    # Superficie lateral: dos triángulos por cuadrilátero
    for r in 1:(n_rings - 1)
        for j in 1:points_per_ring
            j2 = (j % points_per_ring) + 1
            v1 = idx(r, j)
            v2 = idx(r, j2)
            v3 = idx(r + 1, j)
            v4 = idx(r + 1, j2)
            append!(F, (v1, v2, v3, v2, v4, v3))
        end
    end

    # Tapa inferior
    for j in 1:points_per_ring
        j2 = (j % points_per_ring) + 1
        append!(F, (bottom_center, idx(1, j2), idx(1, j)))
    end

    # Tapa superior
    for j in 1:points_per_ring
        j2 = (j % points_per_ring) + 1
        append!(F, (top_center, idx(n_rings, j), idx(n_rings, j2)))
    end

    F = reshape(F, 3, :)'
    return V, F
end

"""
    hollow_cone(base_radius, height; top_radius=0.0) -> (V, F)

Malla de la superficie lateral de un cono (`top_radius = 0`) o de un tronco de cono
(`0 < top_radius < base_radius`), con `CONE_MESH_DIVISIONS` divisiones en el contorno. La base
mayor está en `z = 0` y la menor (o el vértice) en `z = height`.

No incluye bases: son superficies abiertas (decisión confirmada con el tutor). Solo se mallan
las caras exteriores: unas "interiores" con los mismos vértices duplicarían la superficie,
porque `facet_normals` las orienta hacia fuera y el modelo de Phong no calcula ocultaciones
entre caras.

# Ejemplo
```julia
V, F = hollow_cone(1.0, 2.0)                      # cono: 51 vértices, 50 triángulos
V, F = hollow_cone(1.0, 2.0; top_radius = 0.5)    # tronco: 100 vértices, 100 triángulos
```
"""
function hollow_cone(base_radius::Real, height::Real; top_radius::Real = 0.0)
    (0 <= top_radius < base_radius) ||
        error("hollow_cone: top_radius must be in [0, base_radius) (got $top_radius).")

    n = CONE_MESH_DIVISIONS                                 # divisiones del contorno (parámetro maestro)
    θ = range(0, 2π, length = n + 1)[1:end-1]

    if top_radius > 0
        # Contorno inferior (1..n) y superior (n+1..2n)
        X = vcat(base_radius .* cos.(θ), top_radius .* cos.(θ))
        Y = vcat(base_radius .* sin.(θ), top_radius .* sin.(θ))
        Z = vcat(zeros(n), fill(height, n))

        # Superficie lateral: dos triángulos por segmento del contorno
        F = Int[]
        for i in 1:n
            i2 = (i % n) + 1
            append!(F, (i, i2, n + i2, i, n + i2, n + i))
        end
    else
        # Contorno de la base (1..n) y vértice del cono (n+1)
        X = vcat(base_radius .* cos.(θ), 0.0)
        Y = vcat(base_radius .* sin.(θ), 0.0)
        Z = vcat(zeros(n), height)

        # Superficie lateral: un triángulo por segmento del contorno
        apex = n + 1
        F = Int[]
        for i in 1:n
            i2 = (i % n) + 1
            append!(F, (i, i2, apex))
        end
    end

    return hcat(X, Y, Z), Matrix{Int}(reshape(F, 3, :)')
end

"""
    facet_normals(V, F) -> (normals, areas, tot_area)

Normales unitarias (3 × N), áreas (N) y área total de los triángulos de una malla con vértices
`V` (Nv × 3) y triángulos `F` (Nf × 3, índices desde 1).

Cada normal se orienta hacia fuera respecto al centroide de los vértices, lo que vale para
cuerpos convexos o con forma de estrella respecto a ese punto. Los triángulos degenerados (área
nula, normal indefinida) se descartan con un aviso; si lo son todos, da error.

# Ejemplo
```julia
V, F = cube_vertices_faces(1.0, 1.0, 1.0)
normals, areas, A = facet_normals(V, F)         # 12 triángulos, A = 6.0
```
"""
function facet_normals(V::AbstractMatrix{<:Real}, F::AbstractMatrix{<:Integer})
    M = size(F, 1)
    normals = zeros(Float64, 3, M)
    areas = zeros(Float64, M)
    is_valid = trues(M)                                       # false para triángulos degenerados
    center = vec(mean(V, dims = 1))

    for i in 1:M
        v1, v2, v3 = F[i, 1], F[i, 2], F[i, 3]
        p1 = @view V[v1, :]
        p2 = @view V[v2, :]
        p3 = @view V[v3, :]

        e1 = p2 .- p1
        e2 = p3 .- p1

        # Producto vectorial e1 × e2: normal sin normalizar, de módulo 2·área
        n = [
            e1[2] * e2[3] - e1[3] * e2[2],
            e1[3] * e2[1] - e1[1] * e2[3],
            e1[1] * e2[2] - e1[2] * e2[1]
        ]

        # |e1 × e2| despreciable frente a |e1|·|e2|: vértices alineados o repetidos
        if norm(n) <= eps(Float64) * norm(e1) * norm(e2) || iszero(norm(n))
            is_valid[i] = false
            continue
        end

        facet_area = 0.5 * norm(n)
        facet_center = (p1 .+ p2 .+ p3) ./ 3

        # La normal se gira si apunta hacia el centroide
        if dot(n, facet_center .- center) < 0
            n .= -n
        end

        normals[:, i] .= n ./ norm(n)
        areas[i] = facet_area
    end

    n_degenerate = count(!, is_valid)
    n_degenerate == M && error("facet_normals: all $M triangles are degenerate.")
    n_degenerate > 0 && @warn "facet_normals: $n_degenerate degenerate triangle(s) (zero area) discarded."

    return normals[:, is_valid], areas[is_valid], sum(areas[is_valid])
end

"""
    generate_points_in_sphere(rng, num_points) -> Matrix{Float64}

Sortea con `rng` puntos uniformes dentro de la esfera unidad (`num_points` × 3), por rechazo
dentro del cubo [-1, 1]³.
"""
function generate_points_in_sphere(rng::AbstractRNG, num_points::Int)
    P = zeros(Float64, num_points, 3)
    count = 0

    while count < num_points
        candidate = 2.0 .* rand(rng, 3) .- 1.0             # punto uniforme en el cubo
        if sum(candidate .^ 2) <= 1.0                      # se acepta si cae dentro de la esfera
            count += 1
            P[count, :] .= candidate
        end
    end

    return P
end

"""
    convex_hull(P) -> Matrix{Int}

Triángulos (Nf × 3) de la envolvente convexa de una nube pequeña de puntos `P` (N × 3), por
fuerza bruta: un triángulo (i, j, k) es cara si todos los demás puntos quedan a un mismo lado de
su plano. Con N ≤ 30 puntos son unas 4000 ternas. La orientación la fija `facet_normals`.

Los puntos deben estar en posición general: con puntos aleatorios no hay cuatro coplanares
(probabilidad nula), así que cada cara es un triángulo y no se duplica. Da error con menos de 4
puntos o si todos son coplanares.

# Ejemplo
```julia
P = [0.0 0 0; 1 0 0; 0 1 0; 0 0 1; 0.1 0.1 0.1]
convex_hull(P)          # 4 caras: el punto interior no aparece
```
"""
function convex_hull(P::AbstractMatrix{<:Real})
    N = size(P, 1)
    N >= 4 || error("convex_hull: at least 4 points are needed (got $N).")
    scale = maximum(abs, P)                                # tamaño de la nube, para la tolerancia

    F = Int[]
    for i in 1:N-2, j in i+1:N-1, k in j+1:N
        normal = cross(P[j, :] .- P[i, :], P[k, :] .- P[i, :])  # normal del plano (i, j, k)
        norm(normal) > 0 || continue
        d = (P .- P[i:i, :]) * normal                      # distancia (con signo) × |normal| al plano
        tol = 1e-10 * norm(normal) * scale                 # tolerancia relativa al tamaño
        d[[i, j, k]] .= 0.0
        # Cara de la envolvente: ningún punto a los dos lados del plano
        (all(<=(tol), d) || all(>=(-tol), d)) && append!(F, (i, j, k))
    end

    isempty(F) && error("convex_hull: no faces found (coplanar points?).")
    return Matrix{Int}(reshape(F, 3, :)')
end

"""
    principal_axes(P) -> (rotated_points, extents)

Expresa una nube de puntos `P` (N × 3, centrada en su centroide) en sus ejes principales, los
autovectores de la matriz de covarianza, y da su extensión (máx - mín) en cada uno.

Los ejes van de mayor a menor extensión: x es la dimensión mayor y z la menor. La rotación es
propia (det = +1).
"""
function principal_axes(P::AbstractMatrix{<:Real})
    vecs = eigen(Symmetric(P' * P)).vectors                # columnas: ejes principales
    proj = P * vecs
    extents = vec(maximum(proj, dims = 1) .- minimum(proj, dims = 1))

    # Columnas ordenadas de mayor a menor extensión; se corrige el signo si sale una reflexión
    perm = sortperm(extents; rev = true)
    R = vecs[:, perm]
    det(R) < 0 && (R[:, 3] .*= -1)

    rotated_points = P * R
    return rotated_points, extents[perm]
end

"""
    random_fragment(char_length; rng=Random.default_rng()) -> (V, F)

Fragmento irregular: envolvente convexa de 10 a 30 puntos aleatorios dentro de una esfera,
centrada en el origen, en sus ejes principales y escalada para que su longitud característica
sea `char_length` (en las unidades de la malla; en SIRIUS, km).

La longitud característica es la del NASA Standard Breakup Model, `L_c = (X + Y + Z) / 3`, con X
la dimensión máxima, Y la máxima perpendicular a X y Z la perpendicular a ambas. Aquí son las
extensiones en los ejes principales, que son los ejes cuerpo (x = X, y = Y, z = Z). Los puntos
interiores siguen en `V`, pero no se usan en `F`.

# Ejemplo
```julia
V, F = random_fragment(1e-4; rng = MersenneTwister(1))     # fragmento de L_c = 0.1 m (1e-4 km)
```
"""
function random_fragment(char_length::Real; rng::AbstractRNG = Random.default_rng())
    char_length > 0 || error("random_fragment: char_length must be > 0.")

    num_points = rand(rng, FRAGMENT_NUM_POINTS_RANGE[1]:FRAGMENT_NUM_POINTS_RANGE[2])
    pts = generate_points_in_sphere(rng, num_points)       # en la esfera unidad
    pts .-= mean(pts, dims = 1)                            # centrado en su centroide

    # Ejes cuerpo = ejes principales (x mayor, z menor)
    pts, extents = principal_axes(pts)

    # Escala para que (X + Y + Z)/3 = char_length
    pts .*= char_length / mean(extents)

    return pts, convex_hull(pts)
end
