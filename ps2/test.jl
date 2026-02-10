using Pkg
Pkg.activate("/Users/aidanjanney/VS Code/Dynamic_Chaotics")

# using WGLMakie
using CairoMakie
# using Makie
# using GLMakie
using DynamicalSystems
# CairoMakie.activate!()
function logistic_map(x_n, r)
    return r * x_n * (1 - x_n)
end

function bifurcation_heatmap(; 
    r_min = 2.9, r_max = 4.0, 
    x_min = 0.0, x_max = 1.0,
    width = 3000, height = 2400, # Resolution of the image
    n_steps = 1000, n_skip = 1000 # Drop transients!
)
    # 1. Create a grid to store counts (the "image")
    # Z will be our density matrix
    Z = zeros(Int, width, height)
    
    # 2. Pre-calculate R values corresponding to pixel columns
    r_vals = range(r_min, r_max, length=width)
    
    # 3. Iterate and fill the bins
    # We iterate over every vertical column of pixels (every r value)
    for (i, r) in enumerate(r_vals)
        x = 0.5 # Start somewhere in the middle
        
        # Burn-in phase: iterate without recording to lose transient behavior
        for _ in 1:n_skip
            x = logistic_map(x, r)
        end
        
        # Recording phase
        for _ in 1:n_steps
            x = logistic_map(x, r)
            
            # Map the x value to a vertical pixel index (row)
            # x goes from 0 to 1, we map it to 1 to height
            if x_min <= x <= x_max
                row_idx = floor(Int, (x - x_min) / (x_max - x_min) * (height - 1)) + 1
                Z[i, row_idx] += 1
            end
        end
    end

    # 4. Plotting
    # We use a log scale for the color to make faint lines visible alongside bright ones
    # We add 1 to Z before log to avoid log(0)
    img_data = log10.(Z .+ 1)

    fig = Figure(size = (width, height), backgroundcolor = :black)
    
    ax = Axis(fig[1,1], 
        title = "Logistic Map Density", 
        titlecolor = :white,
        xlabel = "Growth Rate (r)", ylabel = "Population (x)",
        backgroundcolor = :black,
        xlabelcolor = :white, ylabelcolor = :white,
        xtickcolor = :white, ytickcolor = :white,
        xticklabelcolor = :white, yticklabelcolor = :white
    )

    # Use a heatmap. 'inferno' or 'magma' look great on black backgrounds.
    heatmap!(ax, r_vals, range(x_min, x_max, length=height), img_data, colormap = :magma)

    return fig
end

# Run it
plot = bifurcation_heatmap()
save("bifurcation_heatmap_logistic_map.png", plot)