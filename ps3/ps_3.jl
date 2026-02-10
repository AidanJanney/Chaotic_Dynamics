using Pkg
Pkg.activate("/Users/aidanjanney/VS Code/Dynamic_Chaotics")

# using WGLMakie
# using CairoMakie
# using Makie
using GLMakie
using DynamicalSystems
using ProgressMeter
using LinearAlgebra
# CairoMakie.activate!()

function fractal_tree(iterations, ratio = 0.6, angle = 90)

    println("Starting Fractal Tree")
    total_branches = 2^(iterations + 1) -1
    tree = Vector{Vector{Point2f}}()
    sizehint!(tree, total_branches)
    print("Expected number of branches: $total_branches\n")

    trunk = Vector([Point2f(0, 0), Point2f(0, 1)])
    push!(tree, trunk)

    @showprogress dt=0.01 "Computing tree..." for item in 1:iterations
        # print("Iteration $item\n")
        for i in range(2^(item-1), length = 2^(item-1))
            branch = tree[i]
            l_branch = rotate_branch(branch, angle, ratio)
            r_branch = rotate_branch(branch, -angle, ratio)
            push!(tree, l_branch)
            push!(tree, r_branch)
        end
    end

    print("Total number of branches: $(length(tree))\n")

    return tree
end

function rotate_branch(branch, angle, ratio)
    new_branch = Vector{Point2f}(undef, length(branch))

    vec = branch[2] - branch[1]
    rotated_vec = rotate(vec, angle)

    new_branch[1] = branch[2]
    new_branch[2] = branch[2] + ratio*rotated_vec
    return new_branch
end

function rotate(vector, angle)
    ## Multiply a 2D vector by a rotation matrix
    ## [ cos(theta) -sin(theta) ]
    ## [ sin(theta)  cos(theta) ]

    c = cosd(angle)
    s = sind(angle)
    new_x = c*vector[1] - s*vector[2]
    new_y = s*vector[1] + c*vector[2]

    return Point2f(new_x, new_y)
end 

function plot_tree(tree)
    flat_points = Vector{Point2f}(undef, length(tree) * 3)

    for i in eachindex(tree)
        idx = (i - 1) * 3
        flat_points[idx + 1] = tree[i][1]
        flat_points[idx + 2] = tree[i][2]
        flat_points[idx + 3] = Point2f(NaN, NaN)
    end

    fig = Figure(size = (1200, 1200))
    ax = Axis(fig[1,1], title = L"Fractal Tree", xlabel = L"x", ylabel = L"y")

    lines!(ax, flat_points, color = :black)

    display(fig)

    controls_layout = GridLayout(fig[1, 2], tellheight = false, alignment = :top)

    save_btn = Button(fig[1, 2][1, 1], label = "Save Image", width = 150)
    close_btn = Button(fig[1, 2][2, 1], label = "Close Window", width = 150, buttoncolor = :tomato)

    colsize!(fig.layout, 2, Fixed(200))

    screen = display(fig)

    on(save_btn.clicks) do _
        save("fractal_tree_output.png", fig)
        println("✓ Saved to fractal_tree_output.png")
    end

    on(close_btn.clicks) do _
        GLMakie.destroy!(screen)
        println("Window closed safely.")
        exit()
    end

    wait(screen)

end

tree = fractal_tree(12, 0.6, 90)
plot_tree(tree)
