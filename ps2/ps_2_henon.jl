using Pkg
Pkg.activate("/Users/aidanjanney/VS Code/Dynamic_Chaotics")
# Pkg.add("ProgressMeter")
# using WGLMakie
# using CairoMakie
# using Makie
using GLMakie
using DynamicalSystems
using ProgressMeter
# CairoMakie.activate!()
function logistic_map(x_n, r)
    return r * x_n * (1 - x_n)
end

function henon_map(x_n, y_n, a, b)
    x_n1 = y_n + 1 - a*(x_n^2)
    y_n1 = b*x_n
    return x_n1,y_n1
end

function bifurcation_diagram(; x_0 = 0.2, y_0 = 0.2, a_min = 0, a_max = 1.4, b = 0.3, a_step = 0.0001, n_steps = 2000, n_skip = 1500)
    a_vals = range(a_min, a_max, step = a_step)

    num_a = length(a_vals)
    points_per_a = n_steps - n_skip
    total_points = num_a * points_per_a

    big_total = num_a*n_steps

    println("Calculating $(total_points) points with $(Threads.nthreads()) threads. Total of $(big_total) iterations.")

    all_as = Vector{Float64}(undef, total_points)
    all_xs = Vector{Float64}(undef, total_points)
    all_ys = Vector{Float64}(undef, total_points)

    @showprogress Threads.@threads for i in 1:num_a
        a = a_vals[i]
        x = x_0
        y = y_0

        for _ in 1:n_skip
            x,y = henon_map(x,y,a,b)
        end

        start_idx = (i - 1) * points_per_a + 1
        
        for k in 0:(points_per_a - 1)
            x,y = henon_map(x,y,a,b)
            
            @inbounds all_as[start_idx + k] = a
            @inbounds all_xs[start_idx + k] = x
            @inbounds all_ys[start_idx + k] = y
        end
    end

    return all_as, all_xs, all_ys
end

function identify_bifurcation(R::Vector{Float64}, X::Vector{Float64}; tolerance = 1e-5, n_steps = 2000, n_skip = 1500, num_doubles = 5, stability_check = 10, period_init = 2)
    bifurcation_points = Float64[]
    
    temp_map = Dict{Float64, Set{Float64}}()

    sizehint!(temp_map, length(R) ÷ (n_steps-n_skip))

    for (r, x) in zip(R, X)
        if !haskey(temp_map, r)
            temp_map[r] = Set{Float64}()
        end
        clean_x = round(x / tolerance) * tolerance        
        push!(temp_map[r], clean_x)
    end

    final_map = Dict{Float64, Vector{Float64}}()
    for (r, x_set) in temp_map
        final_map[r] = sort!(collect(x_set))
    end

    Rs = keys(final_map)
    Rs_sorted = sort(collect(Rs))
    Xs_sorted = [length(final_map[r]) for r in Rs_sorted]

    points = Point2{Float64}.(Rs_sorted, Xs_sorted)

    check_doubles = 0
    i = 1
    stable = true
    while i <= length(points)-stability_check && check_doubles < num_doubles
        if points[i][2] == (period_init * 2^check_doubles)
            stable = true
            for j in i:i+stability_check
                if points[j][2] != (period_init * 2^check_doubles)
                    stable = false
                    break
                end
            end
            if stable
                push!(bifurcation_points, points[i][1])
                check_doubles += 1
            end
        end
        if check_doubles > num_doubles
            break
        end
        i += 1
    end

    return final_map, points, bifurcation_points
end

function plot_bifurcation_diagram(all_rs::Vector{Float64}, all_xs::Vector{Float64}, all_ys:: Vector{Float64}; plot_x = true, plot_y = false, r_min = 2.8, r_max = 4.0, title = "Bifurcation Plot")

    println("Plotting...")
    fig = Figure(size = (1200, 800))

    if plot_x
        ax = Axis(fig[1,1], 
            title = title, 
            xlabel = "a", ylabel = L"x_n"
        )
        limits!(ax, r_min, r_max, -1.3,1.5)
        
        scatter!(ax, all_rs, all_xs, markersize = 0.8, color = (:black, 0.1))
    end

    if plot_y
        ax1 = Axis(fig[1,2], 
            title = title, 
            xlabel = "a", ylabel = L"y_n"
        )
        limits!(ax1, r_min, r_max, -2,2)
        
        scatter!(ax1, all_rs, all_ys, markersize = 0.8, color = (:black, 0.1))
    end
    return fig
end

x_0 = 0.2
y_0 = 0.2
a_min = 0
a_max = 1.4
b = 0.3

a_step = 0.0001

n_steps = 10000
n_skip = n_steps - 500

all_as, all_xs, all_ys = bifurcation_diagram(x_0 = x_0, y_0 = y_0, a_min = a_min, a_max = a_max, b = b, a_step = a_step, n_steps = n_steps, n_skip = n_skip)

tol = 1e-8
a_map, points, bifurcation_points = identify_bifurcation(all_as, all_xs; tolerance = tol, num_doubles = 7)

# plot = plot_bifurcation_diagram(all_as, all_xs, all_ys; r_min = a_min, r_max = a_max, title = "Bifurcation Plot", plot_y=false)

# save("test_henon.png", plot)

# save_r_snapshot(0.5, "r_0.5.png")
# save_r_snapshot(1.5, "r_1.5.png")
# save_r_snapshot(3.0, "r_3.0.png")
# save_r_snapshot(3.51, "r_3.51.png")
# save_r_snapshot(4.0, "r_4.0.png")
# save_r_snapshot(4.1, "r_4.1.png")

# launch_interactive()
# x_0 = 0.5
# r_min, r_max = 2.8, 4.0
# n_steps = 100000
# n_skip = n_steps-500

# all_rs, all_xs = bifurcation_diagram(x_0 = x_0, r_min = r_min, r_max = r_max, n_steps = n_steps, n_skip = n_skip)

# x_0 = 0.2

# all_rs_02, all_xs_02 = bifurcation_diagram(x_0 = x_0, r_min = r_min, r_max = r_max, n_steps = n_steps, n_skip = n_skip)

# title = "Initial Conditions of x_0=0.5 and x_0=0.2 overlayed."

# println("Plotting...")
# fig = Figure(size = (1200, 800))
# ax = Axis(fig[1,1], 
#     title = title, 
#     xlabel = "R", ylabel = L"x_n"
# )

# ax1 = Axis(fig[1,2], 
#     title = "Same initial Condition x_0=0.2 overlayed on itself.", 
#     xlabel = "R", ylabel = L"x_n"
# )
# limits!(ax, 3.6, 3.75, 0.25, 0.75)
# limits!(ax1, 3.6, 3.75, 0.25, 0.75)

# scatter!(ax, all_rs_02, all_xs_02, markersize = 1.5, color = (:red, 0.4))
# scatter!(ax, all_rs, all_xs, markersize = 1.5, color = (:blue, 0.4))

# scatter!(ax1, all_rs_02, all_xs_02, markersize = 1.5, color = (:red, 0.4))
# scatter!(ax1, all_rs_02, all_xs_02, markersize = 1.5, color = (:blue, 0.4))

# # plot = plot_bifurcation_diagram(all_rs, all_xs; r_min = r_min, r_max = r_max, title = "Bifurcation Diagram (Total Iterations: $n_steps, Iterations Shown: $(n_steps - n_skip), x_0 = $x_0)")
# save("bifurcation_diagram_logistic_plot_transient_no_overlay_2.png", fig)

# tol = 1e-10
# n_steps = 100000
# n_skip = n_steps - 500

# R,X = bifurcation_diagram(n_steps = n_steps, n_skip = n_skip, r_step = 0.00000001)
# r_map, points, bifurcation_points = identify_bifurcation(R, X; tolerance = tol, num_doubles = 7)

# fig = Figure(size = (1200, 800))
# ax = Axis(fig[1,1], 
#     title = "Period Doubling Bifurcations. R vs Period. $n_steps steps, showing last $(n_steps - n_skip) points, tol=$tol", 
#     xlabel = "R", ylabel = "Period")
# limits!(ax, 2.8, 4.0, 0, 40)
# scatter!(ax, points, markersize = 3, color = :red, alpha = 0.7)
# vlines!(ax, bifurcation_points, linestyle = :dash, color = :blue, linewidth = 1, alpha = 0.5, label = "Bifurcation Points")
# Legend(fig[1,2], ax; title = "Bifurcation Points", fontsize = 14)
# save("bifurcation_diagram_identified_points_$(tol)_zoomed_test.png", fig)
# display(fig)


# println("Bifurcation points identified at R values: $(bifurcation_points)")
# bp_diff = abs.(map(-, bifurcation_points[begin:end-1],bifurcation_points[begin+1:end]))
# feignaum_constants = bp_diff[begin:end-1] ./ bp_diff[begin+1:end]
# println("Estimated Feigenbaum constants at each bifurcation: $(feignaum_constants)")
