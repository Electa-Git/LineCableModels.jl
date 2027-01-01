using Documenter, DocumenterCitations, Literate, LineCableModels, Measurements, ForwardDiff,
      Gmsh, GetDP_jll, IntervalArithmetic, Arblib, CairoMakie
using TOML, Markdown

const GmshExt = Base.get_extension(LineCableModels, :LineCableModelsGmshExt)
const MeasurementsExt = Base.get_extension(LineCableModels, :LineCableModelsMeasurementsExt)
const ForwardDiffExt = Base.get_extension(LineCableModels, :LineCableModelsForwardDiffExt)
const IntervalArithmeticExt = Base.get_extension(LineCableModels,
    :LineCableModelsIntervalArithmeticExt)
const ArblibExt = Base.get_extension(LineCableModels, :LineCableModelsArblibExt)
const MakieExt = Base.get_extension(LineCableModels, :LineCableModelsMakieExt)
const REPOSITORY_URL = "https://github.com/Electa-Git/LineCableModels.jl"
const SITE_URL = "https://electa-git.github.io/LineCableModels.jl"

project = TOML.parsefile(joinpath(@__DIR__, "..", "Project.toml"))

# The examples, in the order of the contents, rendered from their scripts at every build.
example_files = ["solid_1000mm2_single.jl", "cable_380kv_no_armour_ac_flat.jl",
    "cable_320kv_armoured_dc_bipole.jl", "cable_525kv_subsea_armoured_ac_flat.jl",
    "cable_30kv_630mm2_trefoil.jl", "study_30kv_630mm2_trefoil.jl"]
rm(joinpath(@__DIR__, "src", "examples"); recursive = true, force = true)
for file in example_files
    Literate.markdown(joinpath(@__DIR__, "..", "examples", file),
        joinpath(@__DIR__, "src", "examples"); documenter = true, credit = false)
end
examples = [String(chopprefix(readline(joinpath(@__DIR__, "..", "examples", file)),
                "# # ")) => joinpath("examples", replace(file, ".jl" => ".md"))
            for file in example_files]
example_pages = last.(examples)

# The index of a formula family: each formula of its `FORMULAS`, with a link to its docstring
# and the first paragraph of that docstring.
function formulas(family::Module)
    docs = Docs.meta(family)[Docs.Binding(family, :Formula)].docs
    rows = map(family.FORMULAS) do id
        md = Documenter.DocSystem.parsedoc(docs[Tuple{Val{id}}])
        summary = first(block for block in md.content if block isa Markdown.Paragraph)
        # The source is cited in the docstring and named by the identifier.
        text = replace(Markdown.plain(summary), r"\s*\[[^\]]*\]\(@cite\)" => "", "\n" => " ")
        "| [`:$(id)`](@ref $(family).Formula(::Val{:$(id)})) | $(strip(text)) |"
    end
    return Markdown.parse(join(["| Formula | Description |", "| :-- | :-- |", rows...], "\n"))
end

DocMeta.setdocmeta!(LineCableModels, :DocTestSetup, :(using LineCableModels);
    recursive = true)

bibliography = CitationBibliography(joinpath(@__DIR__, "src", "bibliography.bib");
    style = :numeric)

makedocs(;
    modules = [
        LineCableModels, GmshExt, MeasurementsExt, ForwardDiffExt, IntervalArithmeticExt,
        ArblibExt, MakieExt],
    authors = join(project["authors"], ", "),
    sitename = "LineCableModels.jl",
    format = Documenter.HTML(;
        canonical = SITE_URL,
        edit_link = "main",
        assets = [
            "assets/citations.css",
            "assets/favicon.ico",
            "assets/custom.css",
            "assets/custom.js"
        ],
        mathengine = MathJax3(
            Dict(
            :loader => Dict("load" => ["[tex]/physics"]),
            :tex => Dict(
                "inlineMath" => [["\$", "\$"], ["\\(", "\\)"]],
                "tags" => "ams",
                "packages" => ["base", "ams", "autoload", "physics"]
            ),
            :chtml => Dict(:scale => 1.1)
        ),
        ),
        prettyurls = get(ENV, "CI", "false") == "true",
        footer = "[LineCableModels.jl]($(REPOSITORY_URL)) v$(project["version"]) supported by the Etch Competence Hub of EnergyVille, financed by the Flemish Government.",
        size_threshold_warn = 700 * 1024,
        size_threshold = 1024 * 1024
    ),
    pages = [
        "Home" => "index.md",
        "Examples" => Any["Contents" => "examples.md", examples...],
        "User guide" => Any[
            "Cable data model" => "data-model.md",
            "Cable gallery" => "gallery.md",
            "Line parameters" => "computing.md",
            "Parametric studies" => "parametric.md",
            "Finite element solver" => "fem.md",
            "Uncertainty quantification" => "uncertainty.md",
            "Harmonic studies" => "harmonics.md",
            "Power-system dynamics" => "dynamics.md",
            "Impedance-based stability" => "stability.md",
            "Electromagnetic transients" => "transients.md"
        ],
        "Theoretical foundations" => Any[
            "Contents" => "theory/contents.md",
            "Matrix formulation" => "theory/matrix.md",
            "Conductors" => "theory/conductors.md",
            "Dielectrics" => "theory/dielectrics.md",
            "Earth-return impedance" => "theory/earth.md",
            "Earth properties" => "theory/earth-properties.md",
            "Modal analysis" => "theory/modes.md",
            "Line models" => "theory/line-models.md"
        ],
        "API reference" => "reference.md",
        "Developers" => Any[
            "Package design" => "developers/design.md",
            "Conventions" => "developers/conventions.md"
        ],
        "Bibliography" => "bibliography.md"
    ],
    plugins = [bibliography],
    checkdocs = :public,
    doctest = true,
    pagesonly = true,
    clean = true
)
