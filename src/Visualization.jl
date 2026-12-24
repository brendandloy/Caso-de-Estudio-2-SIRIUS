module Visualization

# =============================================================================
# Módulo Visualization
#
# Figura 3D de las órbitas (GLMakie; necesita pantalla). La usa Simulation.show_orbits.
#
# Funciones:
#   setup_scene : figura con la Tierra y el plano ecuatorial
#   add_orbit!  : añade una órbita a la figura
#
# Dependencias: Constants (R_EARTH) y GLMakie.
# =============================================================================

export setup_scene, add_orbit!

using ..Constants

using GLMakie
using StaticArrays
using GeometryBasics: Point3

"""
    setup_scene() -> (fig, ax)

Crea la figura 3D con la Tierra y el plano del ecuador, en ejes ECI y en miles de km.
"""
function setup_scene()
    set_theme!(theme_dark())
    fig = Figure(size=(800, 800))
    ax = Axis3(fig[1, 1], 
        xlabel="x [10³ km]", 
        ylabel="y [10³ km]", 
        zlabel="z [10³ km]")
    ax.aspect = :data

    # Tierra (esfera)
    R_scaled = R_EARTH / 1000
    θ = range(0, 2π, length=50)
    φ = range(0, π, length=50)
    x = [R_scaled * sin(ϕ) * cos(θi) for ϕ in φ, θi in θ]
    y = [R_scaled * sin(ϕ) * sin(θi) for ϕ in φ, θi in θ]
    z = [R_scaled * cos(ϕ) for ϕ in φ, θi in θ]
    surface!(ax, x, y, z, colormap=:blues, transparency=true, alpha=0.7)

    # Ecuador (sin transparencia)
    l = R_scaled * 1.5
    ecuador = [
        Point3f(-l, -l, 0),
        Point3f(l, -l, 0),
        Point3f(l, l, 0),
        Point3f(-l, l, 0)
    ]
    poly!(ax, ecuador, color=:red, transparency=true, alpha=0.4)

    return fig, ax
end

"""
    add_orbit!(ax, traj, label)

Dibuja en `ax` una órbita dada por sus posiciones en ECI (km).
"""
function add_orbit!(ax, traj::Vector{SVector{3, Float64}}, label::String)
    pts = [Point3f(s./ 1000) for s in traj]  # km -> miles de km
    lines!(ax, pts, label=label, linewidth=2)
end

end # module Visualization
