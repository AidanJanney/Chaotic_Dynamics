using Pkg
Pkg.activate("/Users/aidanjanney/VS Code/Chaotic_Dynamics")

# using WGLMakie
# using CairoMakie
# using Makie
using GLMakie
using ProgressMeter
using Base.Threads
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

    return fig, ax
end

function plot_trajectories(trajectories, params; ax = nothing, title = nothing, display_fig = true)

    if isnothing(title)
        title = "Damped Pendulum Phase Space\nA = $(params.A), α = $(round(params.α, digits=5)), g = $(params.g), l = $(params.l), m = $(params.m), β = $(params.β)"
    end

    test = false
    if isnothing(ax)
        test = true
        fig = Figure(size = (1200, 600))
        ax = Axis(fig[1,1], title = title, xlabel = "θ (rad)", ylabel = "ω (rad/s)")
    end


    xlims = Float64[0,2π]
    ylims = Float64[-25,25]

    for traj in trajectories
        # if maximum(traj[1, :]) > xlims[2] 
        #     xlims[2] = maximum(traj[1,:])
        # end
        # if minimum(traj[1, :]) < xlims[1]
        #     xlims[1] = minimum(traj[1,:])
        # end
        # if maximum(traj[2, :]) > ylims[2]
        #     ylims[2] = maximum(traj[2,:])
        # end
        # if minimum(traj[2, :]) < ylims[1]
        #     ylims[1] = minimum(traj[2,:])
        # end

        theta = mod.(traj[1, :], 2π)

        dtheta = diff(theta)
        jump_mask = abs.(dtheta) .> 1.5π
        
        theta[vcat(jump_mask, false)] .= NaN 

        lines!(ax, theta, traj[2, :],linewidth = 1.0, color = RGBf(4/255, 112/255, 219/255), alpha = 0.8)

    end

    # buffer_x = 0.05 * (xlims[2] - xlims[1])
    # buffer_y = 0.05 * (ylims[2] - ylims[1])
    # xlims!(ax, xlims[1] - buffer_x, xlims[2] + buffer_x)
    # ylims!(ax, ylims[1] - buffer_y, ylims[2] + buffer_y)
    xlims!(ax, xlims[1], xlims[2])
    ylims!(ax, ylims[1], ylims[2])

    if display_fig
        display(ax.parent)
    end

    if test
        return fig, ax
    else
        return ax
    end
end

function find_basins_attraction(params, θ_range, ω_range, grid_size, t0, dt, n)
    θ_values = range(θ_range[1], θ_range[2], length = grid_size)
    ω_values = range(ω_range[1], ω_range[2], length = grid_size)

    basin_matrix = zeros(Int, grid_size, grid_size)

    @showprogress Threads.@threads for j in eachindex(ω_values) # column indexed julia
        ω = ω_values[j]
        for (i, θ) in enumerate(θ_values)
            traj = ode_solver(damped_pendulum, Float64[θ, ω], t0, dt, n, params)
            final_state = traj[:, end]
            basin_matrix[i,j] = round(Int, final_state[1] / π)
        end
    end

    return basin_matrix, θ_values, ω_values
end

function traj_end(θ, ω)
    params = (A = 0, α = 0, g = 9.8, l = 0.1, m = 0.1, β = 0.25)
    t0 = 0
    dt = 0.005
    n = 5e3
    traj = ode_solver(damped_pendulum, Float64[θ, ω], t0, dt, n, params)
    return traj[1, end]
end

params = (A = 80, α = 1.5*sqrt(98)/(2π), g = 9.8, l = 0.1, m = 0.1, β = 0.25)
x0 = Float64[3, 0.1]

t0 = 0
dt = 0.0001
n = 3e5

stable_fixed = [[0, ω] for ω in -30:1:30] #[-40:1:-20; -20:3:20; 20:1:40]]
#  stable_fixed2 = [[2π, ω] for ω in [-40:1:-20; -20:3:20; 20:1:40]]
#  unstable_fixed = [[π, ω] for ω in [-40:1:-10; -10:2:10; 10:1:40]] 

stable_fixed = [[0, 30]]

init_conds = vcat(stable_fixed)# , stable_fixed2,)#  unstable_fixed,)

trajectories = [ode_solver(damped_pendulum, Float64[θ, ω], t0, dt, n, params) for (θ, ω) in init_conds]

println("Plotting trajectories")

fig, ax = plot_trajectories(trajectories, params)

xlims!(ax, 0, 2π)
ylims!(ax, minimum(trajectories[1][2, :]), maximum(trajectories[1][2, :]))



# ax_new = Axis(fig[1,2], title = "Δt = 0.02", xlabel = "θ (rad)", ylabel = "ω (rad/s)")
# dt = 0.02
# trajectories = [ode_solver(damped_pendulum, Float64[θ, ω], t0, dt, n, params) for (θ, ω) in init_conds]
# ax = plot_trajectories(trajectories, params, title = "Δt = 0.02", ax=ax_new)

# ax_new = Axis(fig[2,1], title = "Δt = 0.03", xlabel = "θ (rad)", ylabel = "ω (rad/s)")
# dt = 0.03
# trajectories = [ode_solver(damped_pendulum, Float64[θ, ω], t0, dt, n, params) for (θ, ω) in init_conds]
# ax = plot_trajectories(trajectories, params, title = "Δt = 0.03", ax=ax_new)

# ax_new = Axis(fig[2,2], title = "Δt = 0.04", xlabel = "θ (rad)", ylabel = "ω (rad/s)")
# dt = 0.04
# trajectories = [ode_solver(damped_pendulum, Float64[θ, ω], t0, dt, n, params) for (θ, ω) in init_conds]
# ax = plot_trajectories(trajectories, params, title = "Δt = 0.04", ax=ax_new)

# basins, x, y = find_basins_attraction(params, [-3π, 3π], [-100, 100], 400, 0, 0.005, 1e4)
# fig, ax, hm = heatmap(x, y, basins, colormap = :lightrainbow, title = "Basins of Attraction\nA = $(params.A), α = $(params.α), g = $(params.g), l = $(params.l), m = $(params.m), β = $(params.β)", xlabel = "θ (rad)", ylabel = "ω (rad/s)")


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