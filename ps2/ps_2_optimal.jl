using Pkg
Pkg.activate("/Users/aidanjanney/VS Code/Dynamic_Chaotics")
using GLMakie
using ProgressMeter
using Base.Threads


# macro logistic_map(x, r)
#     return :($r * $x * (1.0 - $x))
# end

Base.@inline function logistic_map(x, r)
    return r * x * (1 - x)
end

"""
Simulates the logistic map and reduces data to unique stable points on the fly.
This reduces memory usage by ~99%, allowing for massive r-resolution.
"""
function analyze_bifurcation(; 
    x_0 = 0.2, 
    r_min = 2.8, 
    r_max = 4.0, 
    r_step = 0.00001, 
    n_transient = 2000, 
    n_steady = 200, 
    tolerance = 1e-10
)

    r_vals = r_min:r_step:r_max
    n_r = length(r_vals)
    
    println("Simulating $(n_r) values of r with $(Threads.nthreads()) threads...")

    attractors = Vector{Vector{Float64}}(undef, n_r)

    @showprogress Threads.@threads for i in 1:n_r
        @inbounds begin
            r = r_vals[i]
            x = x_0

            for _ in 1:n_transient
                @fastmath x = logistic_map(x, r)
            end

            buffer = Vector{Float64}(undef, n_steady)
            for k in 1:n_steady
                @fastmath x = logistic_map(x, r)
                buffer[k] = x
            end

            sort!(buffer)
            
            unique_pts = Float64[]
            sizehint!(unique_pts, 32)
            
            if !isempty(buffer)
                current_val = buffer[1]
                push!(unique_pts, current_val)
                
                for k in 2:n_steady
                    val = buffer[k]
                    if abs(val - current_val) > tolerance
                        push!(unique_pts, val)
                        current_val = val
                    end
                end
            end
            
            attractors[i] = unique_pts
        end
    end

    return r_vals, attractors
end

function extract_bifurcations(r_vals, attractors; period_limit=64, stability_check = 10)
    bifurcation_points = Float64[]
    periods = Int[]
    
    current_period = 1


    for (i, pts) in enumerate(attractors)
        p = length(pts)

        if p == current_period * 2 && p <= period_limit
            stable = true
            for j in i:i+stability_check
                if length(attractors[j]) != p
                    stable = false
                    break
                end
            end
            if stable
                push!(bifurcation_points, r_vals[i])
                push!(periods, p)
                current_period = p
            end
        elseif p < current_period
            if p == 1; current_period = 1; 
        end
        end 
    end
    
    return bifurcation_points, periods
end

function flatten_for_plot(r_vals, attractors, max_resolution = 8000)
    step = max(1, length(r_vals)÷max_resolution)
    r_vals = r_vals[1:step:end]
    attractors = attractors[1:step:end]

    total_points = sum(length.(attractors))
    plot_rs = Vector{Float64}(undef, total_points)
    plot_xs = Vector{Float64}(undef, total_points)
    
    idx = 1
    for (i, r) in enumerate(r_vals)
        for x in attractors[i]
            plot_rs[idx] = r
            plot_xs[idx] = x
            idx += 1
        end
    end
    return plot_rs, plot_xs
end


r_step_fine = 0.000001 
x_0 = 0.2
R_vals, Attractors = analyze_bifurcation(
    x_0 = x_0,
    r_step = r_step_fine, 
    n_transient = 100000, # Higher transient for better precision near bifurcations
    n_steady = 500
)

r_step = step(R_vals)
stability_check = Int(ceil((1 / r_step) / 1e4))
stability_check = 10

# 2. Extract Constants
bifurcations, periods = extract_bifurcations(R_vals, Attractors, stability_check = stability_check)
println("\n--- Results ---")
println("Found Bifurcation Points (R): $bifurcations")
println("associated periods: $periods")

if length(bifurcations) > 2
    # Calculate delta (difference between R values)
    deltas = diff(bifurcations)
    # Calculate ratio of deltas (approaching delta = 4.669...)
    feigenbaums = deltas[1:end-1] ./ deltas[2:end]
    println("Estimated Feigenbaum Constants: $feigenbaums")
end

# 3. Plotting
println("Preparing plot data...")
plot_rs, plot_xs = flatten_for_plot(R_vals, Attractors)

fig = Figure(size = (1200, 800), backgroundcolor = :white)
ax = Axis(fig[1,1], 
    title = "Logistic Map Bifurcation (r_step = $r_step_fine, x_0 = $x_0)", 
    xlabel = "Growth Rate (r)", 
    ylabel = "Population (x)",
    limits = (2.8, 4.0, -0.05, 1.05)
)

scatter!(ax, plot_rs, plot_xs, markersize = 0.5, color = :black)

vlines!(ax, bifurcations, color = :red, linestyle = :dash, linewidth = 0.5)

save("logistic_test.png", fig)