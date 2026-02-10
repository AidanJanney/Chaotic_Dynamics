using Pkg
Pkg.activate("/Users/aidanjanney/VS Code/Dynamic_Chaotics")

# using WGLMakie
# using CairoMakie
# using Makie
using GLMakie
using DynamicalSystems
# CairoMakie.activate!()
function logistic_map(x_n, r)
    return r * x_n * (1 - x_n)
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