# figstyle.jl: style of the manuscript figures (PyPlot, that is matplotlib through PyCall).
#
# Times New Roman with STIX mathematics, as in the analysis reports. Sizes are those of the printed page: one column
# 3.3 in (8.4 cm; the journal allows up to 8.47 cm) or two columns 7.0 in (17.8 cm), with 7-8 pt lettering (the
# journals ask for at least 4.5 pt) and lines of at least 0.6 pt. Each figure is written twice: TIFF at 300 dpi (RGB,
# lossless LZW compression; 300 dpi is the usual minimum for colour art) and PDF (vector, TrueType fonts embedded).
#
# Colour follows the parameter set in every figure: the first slots of the validated categorical palette of the
# reports, in the fixed order of the table (SETS of common.jl), with the sets of the second density tolerance (names
# ending in 2) dashed. Literature sources take slots 6-8.
# Mixtures are told apart by the marker: circle 1:1, triangle 1:2.
# Every text of a figure (axis labels, tick labels, panel titles, legends, colour-bar labels and direct labels) is
# black, TEXT (the authors, 24 November 2026: "use the color black for the texts within the figure"). The axis lines,
# the ticks and the grid keep their grey tones.

using PyPlot, PyCall

const SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
const COLOR = Dict(zip(SETS, SLOTS[1:length(SETS)]))        # SETS of common.jl, included first
const DASH = Dict(n => (endswith(n, "2") ? (0, (5, 2)) : "-") for n in SETS)
const LITCOLOR = Dict("Bergua 2022" => SLOTS[7], "Deepika 2022" => SLOTS[6], "Verma 2021" => SLOTS[8])
const INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
const TEXT = "#000000"                                      # every text of the figures (the authors, 24 November 2026)
const MARK = Dict("1:1" => "o", "1:2" => "^")
const ONE_COLUMN, TWO_COLUMNS = 3.3, 7.0                    # inches
const DPI = 300

const mlines = pyimport("matplotlib.lines")
const mticker = pyimport("matplotlib.ticker")
const mcolors = pyimport("matplotlib.colors")
const PILImage = pyimport("PIL.Image")
const PyIO = pyimport("io")

function setup_style()
    rc = PyPlot.matplotlib."rcParams"            # the Python object itself (the dot syntax would return a copy)
    rc.update(Dict{String,Any}(
        "font.family" => ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
        "mathtext.fontset" => "custom",                     # mathematics in Times New Roman (it has the Greek letters)
        "mathtext.rm" => "Times New Roman",
        "mathtext.it" => "Times New Roman:italic",
        "mathtext.bf" => "Times New Roman:bold",
        "mathtext.fallback" => "stix",
        "font.size" => 8,
        "axes.labelsize" => 8,
        "axes.titlesize" => 8,
        "text.color" => TEXT,
        "axes.edgecolor" => AXIS,
        "axes.linewidth" => 0.7,
        "axes.labelcolor" => TEXT,
        "axes.titlecolor" => TEXT,
        "axes.grid" => true,
        "axes.axisbelow" => true,
        "axes.facecolor" => "white",
        "grid.color" => GRID,
        "grid.linewidth" => 0.6,
        "xtick.color" => MUTED,
        "ytick.color" => MUTED,
        "xtick.labelcolor" => TEXT,
        "ytick.labelcolor" => TEXT,
        "xtick.labelsize" => 7.5,
        "ytick.labelsize" => 7.5,
        "legend.frameon" => false,
        "legend.fontsize" => 7,
        "legend.labelcolor" => TEXT,
        "lines.linewidth" => 1.1,
        "lines.markersize" => 4,
        "figure.dpi" => 100,
        "savefig.facecolor" => "white",
        "pdf.fonttype" => 42,
    ))
end

"Open axes of the reports: no top or right spine, short ticks."
function clean!(ax)
    ax.spines["top"].set_visible(false)
    ax.spines["right"].set_visible(false)
    ax.tick_params(length = 2.5, width = 0.6)
end

panel_title!(ax, text) = ax.set_title(text, loc = "left", pad = 3)

"Legend handle: a line, or a marker without line."
handle_line(; kw...) = mlines.Line2D(Float64[], Float64[]; kw...)
handle_marker(marker; kw...) = mlines.Line2D(Float64[], Float64[]; ls = "none", marker = marker, kw...)

"""Write figures/<name>.tif (300 dpi, RGB, LZW) and figures/<name>.pdf, and close the figure. The TIFF is rendered by
matplotlib at 300 dpi (as PNG in memory, lossless) and written by Pillow without the alpha channel."""
function save_figure(fig, name)
    tif = joinpath(FIGDIR, name * ".tif")
    pdf = joinpath(FIGDIR, name * ".pdf")
    buf = PyIO.BytesIO()
    fig.savefig(buf; format = "png", dpi = DPI)
    buf.seek(0)
    img = PILImage.open(buf).convert("RGB")
    img.save(tif; format = "TIFF", compression = "tiff_lzw", dpi = (DPI, DPI))
    fig.savefig(pdf; metadata = Dict("CreationDate" => nothing))   # no date: a rerun gives the same file
    w, h = fig.get_size_inches()
    plt.close(fig)
    k = write_figdata(name)                                 # the series that the figure recorded (common.jl)
    say(@sprintf("written: %s.tif and .pdf (%.2f x %.2f in, %d x %d px)%s", name, w, h, img.size[1], img.size[2],
                 k > 0 ? "; figure_data/$name.csv ($k series)" : ""))
end
