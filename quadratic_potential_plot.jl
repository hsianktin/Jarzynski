using CSV, DataFrames
using LaTeXStrings
using PGFPlotsX

# Load the data from your CSV file
df = CSV.read("data/quad_potential_D_varying.csv", DataFrame)

PGFPlotsX.CUSTOM_PREAMBLE = ["\\usepackage{amsmath,amssymb}"]

# Suppose each row in df is an average over N independent samples (if needed)
# N = 100000

# Build a PGFPlotsX axis plotting <exp(βΔF)> and <exp(θ)> vs. D
plt = @pgf Axis(
    {
        xlabel = L"D",
        ylabel = "exponentiated observables",
        # ymode = "log",              # log-scale on y-axis
        width = "4in",
        ytick = "{1,2,3,4,5,6,7}",
        height = "2.5in",
        legend_pos = "north west",
        legend_cell_align = "left",
        grid = "both",
    },

    # 1) Plot mean_expβΔF
    Plot(
        {
            color = "blue",
            mark = "o",
            mark_options = "{scale=1.2}"
        },
        Table([
            :x => df.D,
            :y => df.mean_expβΔF,
        ])
    ),
    LegendEntry(L"\mathbb{E}[ e^{\beta (W_t - \Delta F_t)} ]"),

    # 2) Plot mean_expθ
    Plot(
        {
            color = "red",
            mark = "square",
            mark_options = "{scale=1.2}"
        },
        Table([
            :x => df.D,
            :y => df.mean_expθ,
        ])
    ),
    LegendEntry(L"\mathbb{E}[ e^{-\theta_t} ]"),
)

# Save the figure in multiple formats
pgfsave("quadratic_potential_exps_vs_D.pdf", plt)
pgfsave("quadratic_potential_exps_vs_D.tex", plt)
pgfsave("quadratic_potential_exps_vs_D.svg", plt)
plt


using CSV, DataFrames
using LaTeXStrings
using PGFPlotsX

# Load the data from your CSV file
df = CSV.read("data/quad_potential_D_varying.csv", DataFrame)

# Suppose each row in df is an average over N independent samples (if needed)
# N = 100000

# Build a PGFPlotsX axis plotting <exp(βΔF)> and <exp(θ)> vs. D
plt = @pgf Axis(
    {
        xlabel = L"D",
        # ylabel = "exponentiated observables",
        # ymode = "log",              # log-scale on y-axis
        width = "3in",
        ytick = "{1,2,3,4,5,6,7}",
        height = "2in",
        legend_pos = "north west",
        legend_cell_align = "left",
        legend_style = "{fill=none,draw=none}",
        # grid = "both",
    },

    # 1) Plot mean_expβΔF
    Plot(
        {
            color = "blue",
            mark = "o",
            mark_options = "{scale=1.2}"
        },
        Table([
            :x => df.D,
            :y => df.mean_expβΔF,
        ])
    ),
    LegendEntry(L"\mathbb{E}[ e^{\beta (W_t - \Delta F_t)} ]"),

    # 2) Plot mean_expθ
    Plot(
        {
            color = "red",
            mark = "square",
            mark_options = "{scale=1.2}"
        },
        Table([
            :x => df.D,
            :y => df.mean_expθ,
        ])
    ),
    LegendEntry(L"\mathbb{E}[ e^{-\theta_t} ]"),
    Plot(
        {
            color="black",
            mark="none",
            dashed,
        },
        Coordinates([(1,1), (2,1)]),
    ),
    LegendEntry(L"y=1"),
)

# Save the figure in multiple formats
pgfsave("quadratic_potential_exps_vs_D.pdf", plt)
pgfsave("quadratic_potential_exps_vs_D.tex", plt)
pgfsave("quadratic_potential_exps_vs_D.svg", plt)
plt


