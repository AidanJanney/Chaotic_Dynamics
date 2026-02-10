using Pkg
Pkg.activate("/Users/aidanjanney/VS Code/Dynamic_Chaotics")

using GLMakie
using LinearAlgebra

function plot_tree_interactive()
    
    function rotate_vec(vec, angle)
        c, s = cosd(angle), sind(angle)
        return Point2f(c * vec[1] - s * vec[2], s * vec[1] + c * vec[2])
    end 

    function generate_tree_data(iterations, l_ratio, r_ratio, l_angle, r_angle)
        branches = Vector{Tuple{Point2f, Point2f}}()
        sizehint!(branches, 2^(iterations+1))
        push!(branches, (Point2f(0, 0), Point2f(0, 1)))

        start_idx = 1
        for i in 1:iterations
            end_idx = length(branches)
            for j in start_idx:end_idx
                b_start, b_end = branches[j]
                direction = b_end - b_start
                
                # Left branch
                push!(branches, (b_end, b_end + l_ratio * rotate_vec(direction, l_angle)))
                # Right branch
                push!(branches, (b_end, b_end + r_ratio * rotate_vec(direction, -r_angle)))
            end
            start_idx = end_idx + 1
        end

        flat_points = Vector{Point2f}(undef, length(branches) * 3)
        for (i, (p_start, p_end)) in enumerate(branches)
            idx = (i - 1) * 3
            flat_points[idx + 1], flat_points[idx + 2], flat_points[idx + 3] = p_start, p_end, Point2f(NaN, NaN)
        end
        return flat_points
    end

    fig = Figure(size = (1200, 800), backgroundcolor = :white)

    ax = Axis(fig[1, 1], 
        title = "Fractal Tree",
        titlesize = 24,
        aspect = DataAspect(),
        alignmode = Outside())
    limits!(ax, -2.5, 2.5, -1, 4.5)
    
    # hidedecorations!(ax, grid = false)

    sidebar = fig[1, 2] = GridLayout(tellheight = false, tellwidth = true)

    sg = SliderGrid(sidebar[1, 1],
        (label = "Angles", range = 0:1:180, format = "{:.1f}°", startvalue = 45),
        (label = "Left Angle", range = 0:1:180, format = "{:.1f}°", startvalue = 45),
        (label = "Right Angle", range = 0:1:180, format = "{:.1f}°", startvalue = 45),
        (label = "Length Ratio", range = 0.1:0.01:0.8, format = "{:.2f}", startvalue = 0.65),
        (label = "Left Length Ratio", range = 0.1:0.01:0.8, format = "{:.2f}", startvalue = 0.65),
        (label = "Right Length Ratio", range = 0.1:0.01:0.8, format = "{:.2f}", startvalue = 0.65),
        (label = "Iterations", range = 1:1:20, startvalue = 10),
        width = 250
    )

    btn_grid = sidebar[2, 1] = GridLayout(tellheight = true)
    save_btn = Button(btn_grid[1, 1], label = "Save Image", width = 120)
    reset_btn = Button(btn_grid[1, 2], label = "Center View", width = 120)

    colsize!(fig.layout, 1, Auto())
    colsize!(fig.layout, 2, Fixed(320))

    angle = sg.sliders[1]
    angle_obs = sg.sliders[1].value
    left_angle = sg.sliders[2]
    right_angle = sg.sliders[3]
    left_angle_obs = sg.sliders[2].value
    right_angle_obs = sg.sliders[3].value

    ratio = sg.sliders[4]
    ratio_obs = sg.sliders[4].value
    left_ratio = sg.sliders[5]
    right_ratio = sg.sliders[6]
    left_ratio_obs = sg.sliders[5].value
    right_ratio_obs = sg.sliders[6].value
    iter_obs = sg.sliders[7].value

    on(angle_obs) do val
        set_close_to!(left_angle, val)
        set_close_to!(right_angle, val)
    end

    on(ratio_obs) do val
        set_close_to!(left_ratio, val)
        set_close_to!(right_ratio, val)
    end

    tree_points = lift(left_angle_obs, right_angle_obs, left_ratio_obs, right_ratio_obs, iter_obs) do l_angle, r_angle, l_ratio, r_ratio, i
        pts = generate_tree_data(i, l_ratio, r_ratio, l_angle, r_angle)
        return pts
    end

    lines!(ax, tree_points, color = :black, linewidth = 0.8)
    
    on(save_btn.clicks) do _
        save("fractal_tree_test.png", fig)
        println("Saved to fractal_tree_test.png")
    end

    on(reset_btn.clicks) do _
        autolimits!(ax)
    end

    screen = display(fig)
    wait(screen)
end

plot_tree_interactive()