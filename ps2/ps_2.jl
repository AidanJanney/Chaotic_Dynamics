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

function bifurcation_diagram(; x_0 = 0.2, r_min = 2.8, r_max = 4.0, r_step = 0.0001,n_steps = 2000, n_skip = 1500)
    r_vals = range(r_min, r_max, step = r_step)

    r_vals = range(r_min, r_max, step = r_step)
    num_r = length(r_vals)
    points_per_r = n_steps - n_skip
    total_points = num_r * points_per_r

    big_total = num_r*n_steps

    println("Calculating $(total_points) points with $(Threads.nthreads()) threads. Total of $(big_total) iterations.")

    all_rs = Vector{Float64}(undef, total_points)
    all_xs = Vector{Float64}(undef, total_points)

    @showprogress Threads.@threads for i in 1:num_r
        r = r_vals[i]
        x = x_0

        for _ in 1:n_skip
            x = logistic_map(x, r)
        end

        start_idx = (i - 1) * points_per_r + 1
        
        for k in 0:(points_per_r - 1)
            x = logistic_map(x, r)
            
            @inbounds all_rs[start_idx + k] = r
            @inbounds all_xs[start_idx + k] = x
        end
    end

    return all_rs, all_xs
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
    Xs = [length(x) for x in values(final_map)]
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

function plot_bifurcation_diagram(all_rs::Vector{Float64}, all_xs::Vector{Float64}; r_min = 2.8, r_max = 4.0, title = "Bifurcation Plot")

    println("Plotting...")
    fig = Figure(size = (1200, 800))
    ax = Axis(fig[1,1], 
        title = title, 
        xlabel = "R", ylabel = L"x_n"
    )
    limits!(ax, r_min, r_max, -0.05, 1.05)
    
    scatter!(ax, all_rs, all_xs, markersize = 0.8, color = (:black, 0.1))

    return fig
end


function interactive_bifurcation_diagram(; x_0 = 0.2, r_min = 2.8, r_max = 4.0, r_step = 0.0001,n_steps = 100, n_skip = 50)
    fig = Figure(size = (800,600))
    ax = Axis(fig[1,1], title = "Bifurcation Diagram of the Logistic Map", xlabel = "R", ylabel = L"x_n")
    limits!(ax, r_min, r_max, -0.1, 1.1)

    lsld = Slider(fig[2, 1], range = 10:10:200, startvalue = 100)
    n_steps_ranqage = lsld.value

    r_vals = range(r_min, r_max, step = r_step)

    x_final = lift(n_steps_range) do n_steps
        x_final_local = [Float64[] for _ in r_vals]
        for (i, r) in enumerate(r_vals)
            x_n = Float64[]
            x = x_0
            for n in 1:n_steps  
                x = logistic_map(x, r)
                if n > n_skip
                    push!(x_n, x)
                end
            end
            x_final_local[i] = x_n
        end
        return x_final_local
    end

    scatterplot = lift(x_final) do x_final_local
        scatterplots = []
        for (i, r) in enumerate(r_vals)
            sp = scatter!(ax, [r], x_final_local[i], markersize = 0.5, color = :black, alpha = 0.3)
            push!(scatterplots, sp)
        end
        return scatterplots
    end

    Label(fig[3, 1], lift(val -> "n_steps = $val", n_steps_range), fontsize = 20)

    return fig, lsld
end


function logistic_map_panel(;x_0=0.2, m=200, r_min = 0.0, r_max = 4.0)
    fig = Figure(size = (1200,600))
    ax = Axis(fig[1,1], title = L"Logistic Map $x_n$ vs $n$", xlabel = L"n", ylabel = L"x_n")
    ax1 = Axis(fig[1,2], title = L"$x_n$ vs $x_{n+1}$", xlabel = L"x_n", ylabel = L"x_{n+1}")
    ax2 = Axis(fig[1,3], title = L"$x_n$ vs $x_{n+2}$", xlabel = L"x_n", ylabel = L"x_{n+2}")

    limits!(ax, 0, m, -0.1, 1.1)
    limits!(ax1, -0.1, 1.1, -0.1, 1.1)
    limits!(ax2, -0.1, 1.1, -0.1, 1.1)

    lsld = Slider(fig[2, 1], range = r_min:0.01:r_max, startvalue = (r_max+r_min)/2)
    r_range = lsld.value

    xn_n = lift(r_range) do r
        x_n = Point2f[]
        push!(x_n, Point2f(0, x_0))
        for n in 1:m
            x_n1 = logistic_map(x_n[end][2], r)
            push!(x_n, Point2f(n, x_n1))
        end
        return x_n
    end

    return_map_1 = lift(r_range) do r
        x_n = Float64[]
        push!(x_n, x_0)
        for n in 1:m
            x_n1 = logistic_map(x_n[end], r)
            push!(x_n, x_n1)
        end
        return Point2f.(x_n[1:end-1], x_n[2:end])
    end

    return_map_2 = lift(r_range) do r
        x_n = Float64[]
        push!(x_n, x_0)
        for n in 1:m
            x_n1 = logistic_map(x_n[end], r)
            push!(x_n, x_n1)
        end
        return Point2f.(x_n[1:end-2], x_n[3:end])
    end

    xn_xn1 = lift(r_range) do r
        x_range = range(0, 1.0, length = 800)
        x_n1 = logistic_map.(x_range, r)
        return Point2f.(x_range, x_n1)
    end

    xn_xn2 = lift(r_range) do r
        x_range = range(0, 1.0, length = 800)
        x_n2 = logistic_map.(logistic_map.(x_range, r), r)
        return Point2f.(x_range, x_n2)
    end

    ## Plotting
    scatter!(ax, xn_n, markersize = 3, color = :blue)

    scatter!(ax1, return_map_1, markersize = 4, color = :blue, alpha = 0.5)
    lines!(ax1, xn_xn1, linewidth=2, alpha=0.35)
    lines!(ax1, [0, 1], [0, 1], color = :gray, linewidth=1)

    scatter!(ax2, return_map_2, markersize = 4, color = :blue, alpha = 0.5)
    lines!(ax2, xn_xn2, linewidth=2, alpha=0.35)
    lines!(ax2, [0, 1], [0, 1], color = :gray, linewidth=1)

    Label(fig[3, 1:3], lift(val -> "r = $(round(val, digits=3))", r_range), fontsize = 20)

    return fig, lsld

end

function launch_interactive(;kwargs...)
    fig, lsld = logistic_map_panel(;kwargs...)
    display(fig)
    return fig
end

function save_r_snapshot(r_val, filename; kwargs...)
    fig, lsld = logistic_map_panel(; kwargs...)
    set_close_to!(lsld, r_val)

    save(filename, fig)
    println("Saved snapshot at r = $r_val to $filename")
end

function save_video(filename="logistic_map.mp4"; r_min = 0.0, r_max = 4.0, kwargs...)
    println("Generating video: $filename...")
    
    fig, lsld = logistic_map_panel(;kwargs...)

    r_values = r_min:0.02:r_max 

    record(fig, filename, r_values; framerate = 30) do r_val
        set_close_to!(lsld, r_val)
    end
    println("Done!")
end

function test_initial_conditions(r=2.5, savename = "")
    fig = Figure(size = (800,600))
    ax = Axis(fig[1,1], title = L"Logistic Map $x_n$ vs $n$ for R = %$r", xlabel = L"n", ylabel = L"x_n")

    m = 25

    limits!(ax, 0, m, -0.1, 1.1)

    for (x_0, x_1) in [(0.2, 0.2001), (0.5, 0.3)]
        x_n_0 = Point2f[]
        push!(x_n_0, Point2f(0, x_0))
        x_n_1 = Point2f[]
        push!(x_n_1, Point2f(0, x_1))
        for n in 1:m
            x_n1_0 = logistic_map(x_n_0[end][2], r)
            push!(x_n_0, Point2f(n, x_n1_0))
            x_n1_1 = logistic_map(x_n_1[end][2], r)
            push!(x_n_1, Point2f(n, x_n1_1))
        end

        scatter!(ax, x_n_0, markersize = 5, label = "x_i = $x_0", alpha = 0.5)
        scatter!(ax, x_n_1, markersize = 5, label = "x_i = $x_1", alpha = 0.5)
        lines!(ax, x_n_0, linewidth = 1, alpha = 0.5)
        lines!(ax, x_n_1, linewidth = 1, alpha = 0.5)
    end

    Legend(fig[1,2], ax; title = "Initial Conditions", fontsize = 14)

    if savename != ""
        save(savename, fig)
    end

    display(fig)
end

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
