using Pkg
Pkg.activate("/Users/aidanjanney/VS Code/Chaotic_Dynamics")

# using WGLMakie
# using CairoMakie
# using Makie
using GLMakie
# using DynamicalSystems
# CairoMakie.activate!()

abstract type ODESolverAlgorithm end

struct RK4    <: ODESolverAlgorithm end
struct Euler  <: ODESolverAlgorithm end

function ode_solver(f, x0, t0, dt, n, params; alg::ODESolverAlgorithm=RK4())
    # f_wrapper = if hasmethod(f, Tuple{Any, Any, Any})
    #     f 
    # else
    #     (x, p, t) -> f(x, p)
    # end

    return _solver_kernel(alg, f, x0, t0, dt, n, params)
end

function _solver_kernel(alg, f, x0, t0, dt, n::Number, params)
    n_int = round(Int, n)
    return _solver_kernel(alg, f, x0, t0, dt, n_int, params)
end

function _solver_kernel(::RK4, f, x0, t0, dt, n::Integer, params)

    dims = length(x0)
    # Pre-allocate a Matrix: rows = variables (θ, ω), cols = time steps
    trajectory = Matrix{Float64}(undef, dims, n+1)

    x = copy(x0)
    trajectory[:,1] = copy(x0)

    for i in 1:n

        t = t0 + dt*(i-1)

        k1 = dt*f(x, params, t)
        k2 = dt*f(x+0.5*k1, params, t+dt/2)
        k3 = dt*f(x+0.5*k2, params, t+dt/2)
        k4 = dt*f(x+k3, params, t+dt)

        x = x + (1/6)*(k1+2*k2+2*k3+k4)
        trajectory[:,i+1] = copy(x)

    end

    return trajectory

end

function simple_f(x, p, t)
    return -x
end

function damped_pendulum(x,p,t)
    # State vector of form x[1] = θ, x[2] = ω
    dθdt = x[2]
    dωdt = p.A * cos(p.α * t) - (p.g/p.l)*sin(x[1]) - (p.β/p.m)*x[2]
    return Float64[dθdt, dωdt]
end

function plot_traj(traj, params; ax = nothing, title = nothing, display_fig = true)

    if isnothing(title)
        title = "Damped Pendulum Phase Space\nA = $(params.A), α = $(params.α), g = $(params.g), l = $(params.l), m = $(params.m), β = $(params.β)"
    end

    if isnothing(ax)
        fig = Figure()
        ax = Axis(fig[1,1], title = title, xlabel = "θ (rad)", ylabel = "ω (rad/s)")
    end

    buffer_x = 0.05 * (maximum(traj[1, :]) - minimum(traj[1, :]))
    buffer_y = 0.05 * (maximum(traj[2, :]) - minimum(traj[2, :]))
    xlims!(ax, minimum(traj[1, :]) - buffer_x, maximum(traj[1, :]) + buffer_x)
    ylims!(ax, minimum(traj[2, :]) - buffer_y, maximum(traj[2, :]) + buffer_y)

    lines!(ax, traj[1, :], traj[2, :], linewidth = 2)

    if display_fig
        display(ax.parent)
    end

    return fig
end

params = (A = 0, α = 0, g = 9.8, l = 0.1, m = 0.1, β = 0)
x0 = Float64[3,0.1]
t0 = 0
dt = 1e-3
n = 3e4

traj = ode_solver(damped_pendulum, x0, t0, dt, n, params)

plot_traj(traj, params)

# println("Creating video")

# points = Observable(Point2f[(traj[1, 1], traj[2, 1])])

# fig, ax, lnp = lines(points, linewidth = 2)

# buffer_x = 0.05 * (maximum(traj[1, :]) - minimum(traj[1, :]))
# buffer_y = 0.05 * (maximum(traj[2, :]) - minimum(traj[2, :]))
# xlims!(ax, minimum(traj[1, :]) - buffer_x, maximum(traj[1, :]) + buffer_x)
# ylims!(ax, minimum(traj[2, :]) - buffer_y, maximum(traj[2, :]) + buffer_y)
# ax.xlabel = "θ"; ax.ylabel = "ω"

# record(fig, "pendulum_phase_space.mp4", 1:100:size(traj, 2); framerate = 30) do i
#     new_points = [Point2f(traj[1, j], traj[2, j]) for j in 1:i]
#     points[] = new_points
#     scatter!(ax, traj[1, 1:i], traj[2, 1:i], color = :blue, markersize = 2)
# end