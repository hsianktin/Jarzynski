using PGFPlotsX
using CSV, DataFrames
using LaTeXStrings
# Load data
df = CSV.read("data/drifted_brownian_sde.csv", DataFrame)


PGFPlotsX.CUSTOM_PREAMBLE=["\\usepackage{amsmath,amssymb}"]
# Plotting
N = 10000 # number of samples, useful for getting standard error
# from the standard deviation
plt = @pgf Axis(
    {
        xlabel = L"t_2",
        # ylabel = L"\mathbb{E}[ \Delta G ]",
        width = "2.5in",
        height = "2.5in",
        legend_pos = "south east",
        legend_cell_align = "left",
        legend_style = "{draw=none, fill=none}",
        xmin = 1.0,
        xmax = 2.6,
        # xtick = "{1, 1.5, 2, 2.5}",
        # ytick = "{-0.5, 0, 0.5, 1, 1.5}",
        # yticklabel = "\\pgfmathprintnumber{\\tick}",
        # xticklabel = "\\pgfmathprintnumber{\\tick}",
    },
    Plot(
        {
            color = "blue",
            mark = "o",
            mark_options = "{scale=1.2}",
            "error bars/y dir=both, error bars/y explicit",
        },
        Table({"y error"="error"},
        [
            :x => df.t₂,
            :y => df.mean_ΔG,
            :error => 1.96 * df.std_ΔG / sqrt(N),
        ])
    ),
    LegendEntry(L"\mathbb{E}[ -\theta_{\tau} ]"),
    Plot(
        {
            color="green!50!black",
            mark="triangle",
            mark_options="{scale=1.2}",
            "error bars/y dir=both, error bars/y explicit",
        },
        Table({"y error"="error"},
        [
            :x => df.t₂,
            :y => df.mean_ΔΞ,
            :error => 1.96 * df.std_ΔΞ / sqrt(N),
        ])
    ),
    LegendEntry(L"\mathbb{E}[ \Delta \Sigma_{\tau} ]"),
    # lastly, add the entry for exp(ΔG)
    Plot(
        {
            color="red",
            mark="square",
            mark_options="{scale=0.8}",
            "error bars/y dir=both, error bars/y explicit",
        },
        Table({"y error"="error"},
        [
            :x => df.t₂,
            :y => df.mean_expΔG,
            :error => 1.96 * df.std_expΔG / sqrt(N),
        ])
    ),
    LegendEntry(L"\mathbb{E}[ e^{- \theta_{\tau}} ]"),
    # draw a horizontal line at y=1
    Plot(
        {
            color="black",
            mark="none",
            dashed,
        },
        Coordinates([(1,1), (2.6,1)]),
    ),
    LegendEntry(L"y=1"),
)

# Save to file
pgfsave("drifted_brownian_sde.pdf", plt)
pgfsave("drifted_brownian_sde.tex", plt)
pgfsave("drifted_brownian_sde.svg", plt)


plt = @pgf Axis(
    {
        xlabel = L"t_2",
        # ylabel = L"\mathbb{E}[ \Delta G ]",
        width = "2.5in",
        height = "2.5in",
        legend_pos = "south east",
        legend_cell_align = "left",
        # two columns for the legend
        legend_style="{draw=none,fill=none,
        legend columns=2
        }",
        xmin = 1.0,
        xmax = 2.6,
        # xtick = "{1, 1.5, 2, 2.5}",
        # ytick = "{-0.5, 0, 0.5, 1, 1.5}",
        # yticklabel = "\\pgfmathprintnumber{\\tick}",
        # xticklabel = "\\pgfmathprintnumber{\\tick}",
    },
    Plot(
        {
            color = "blue",
            mark = "o",
            mark_options = "{scale=1.2}",
            "error bars/y dir=both, error bars/y explicit",
        },
        Table({"y error"="error"},
        [
            :x => df.t₂,
            :y => df.mean_ΔG,
            :error => 1.96 * df.std_ΔG / sqrt(N),
        ])
    ),
    LegendEntry(L"\mathbb{E}[ \theta_{\tau} ]"),
    Plot(
        {
            color="green!50!black",
            mark="triangle",
            mark_options="{scale=1.2}",
            "error bars/y dir=both, error bars/y explicit",
        },
        Table({"y error"="error"},
        [
            :x => df.t₂,
            :y => df.mean_ΔΞ,
            :error => 1.96 * df.std_ΔΞ / sqrt(N),
        ])
    ),
    LegendEntry(L"\mathbb{E}[ \Delta \Sigma_{\tau} ]"),
    # lastly, add the entry for exp(ΔG)
    Plot(
        {
            color="red",
            mark="square",
            mark_options="{scale=0.8}",
            "error bars/y dir=both, error bars/y explicit",
        },
        Table({"y error"="error"},
        [
            :x => df.t₂,
            :y => df.mean_expΔG,
            :error => 1.96 * df.std_expΔG / sqrt(N),
        ])
    ),
    LegendEntry(L"\mathbb{E}[ e^{- \theta_{\tau}} ]"),
    # draw a horizontal line at y=1
    Plot(
        {
            color="black",
            mark="none",
            dashed,
        },
        Coordinates([(1,1), (2.6,1)]),
    ),
    LegendEntry(L"y=1"),
)

pgfsave("drifted_brownian_sde.pdf", plt)
pgfsave("drifted_brownian_sde.tex", plt)
pgfsave("drifted_brownian_sde.svg", plt)
