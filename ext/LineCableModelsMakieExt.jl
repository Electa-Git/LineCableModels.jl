"""
    LineCableModelsMakieExt

Draw the cross-section of a cable with Makie. `plot` draws a contour, an `AbstractShape`, a
placed region, a cable design, the data of a cable or a cable system as filled polygons. Each
region has the color of its material, and both axes have equal scale. The methods of `draw`
take Makie's plot type `Poly` as the canvas. The other methods are methods of Makie's
`plottype`, `convert_arguments`, `preferred_axis_attributes` and `to_color`. Coordinates are
in \\[m\\].

The vertex of a segment is its end. The vertices of an arc or an elliptic arc are the ends
of its chords, their number per turn rounded up. The vertices of a path are those of its
curves, and a contour is drawn as a polygon whose interiors are its holes.

`plot` draws a contour, an `AbstractShape` or a placed region alone with 256 chords per
turn. The area of a circle is then 1.0e-4 below its exact value. It draws a cable design,
the data of a cable or a cable system with ``\\max(32, 128\\sqrt{r/R})`` chords per turn for an
arc of radius ``r``. The extent ``R`` is the far distance of the cable, the largest over
the cables of a system. Every chord then lies at most ``3.0 \\times 10^{-4} R`` from its
arc, and the area of the outermost circle is 4.0e-4 below its exact value.

In a design, the data of a cable or a system, a region occupies a hole of a perforated region when
its cross-section equals that hole. A wire occupies its hole in the fill around it. Each
hole that a region occupies is omitted from the polygon of the perforated region. `plot`
draws the perforated regions first and the other regions over them. With a translucent
color, the fill is visible through the region that occupies its hole.

The color of a material is that of its class, graded inside the class. The grade of a
conductor is the logarithm of its resistivity, from 1.72e-8 Ω·m (copper) to 2.5e-7 Ω·m
(steel). The grade of an insulator is its relative permittivity, from 1 to 10. The grade of
a semicon is the logarithm of its resistivity, from 1e-2 Ω·m to 1e4 Ω·m. Outside its range,
a value has the color of the nearer end. An attribute is replaced by a keyword of `plot`, as
in `plot(design; color = :orange)`.
"""
module LineCableModelsMakieExt

using DocStringExtensions: TYPEDSIGNATURES
using Makie: Makie, Poly, Axis, PlotSpec
using GeometryBasics: Point2d, Polygon
using AbstractTrees: PostOrderDFS
using LineCableModels.Commons: nominal
using LineCableModels.Materials: Material
import LineCableModels.BaseGeometry: draw
using LineCableModels.BaseGeometry: Segment, Arc, EllipticArc, Curve, Contour, turn, far
using LineCableModels.DataModel: AbstractShape, PerforatedShape, CablePart, CableDesign,
                                 CableSystem, CableData

"""
$(TYPEDSIGNATURES)

Return the vertex of `segment` after its start, for a Makie polygon. It is the end of the
segment, a `Point2d` of nominal coordinates \\[m\\].
"""
draw(::Type{<:Poly}, segment::Segment) = [Point2d(reim(nominal(segment.q)))]

"""
$(TYPEDSIGNATURES)

Return the vertices of `arc` after its start, for a Makie polygon. They are the ends of its
``n = \\lceil 256 f \\rceil`` chords, at least one. The fraction of a revolution ``f`` of the
arc is returned by `turn`. Each vertex is a `Point2d` of nominal coordinates \\[m\\].
"""
function draw(::Type{<:Poly}, arc::Union{Arc, EllipticArc})
    n = max(1, ceil(Int, 256 * nominal(turn(arc))))
    return [Point2d(reim(nominal(arc(k / n)))) for k in 1:n]
end

"""
$(TYPEDSIGNATURES)

Return the vertex of `segment` after its start, for a Makie polygon of a subject of extent
`R` \\[m\\]. It is the end of the segment, whatever the extent.
"""
draw(P::Type{<:Poly}, segment::Segment, ::Real) = draw(P, segment)

"""
$(TYPEDSIGNATURES)

Return the vertices of `arc` after its start, for a Makie polygon of a subject of extent `R`
\\[m\\]. They are the ends of its ``n = \\lceil \\max(32, 128\\sqrt{r/R})\\, f \\rceil`` chords,
at least one, for its radius ``r`` \\[m\\] and its fraction of a revolution ``f`` from `turn`.
Each vertex is a `Point2d` of nominal coordinates \\[m\\].
"""
function draw(::Type{<:Poly}, arc::Arc, R::Real)
    n = max(1, ceil(Int, max(32, 128 * sqrt(nominal(arc.r) / R)) *
                         nominal(turn(arc))))
    return [Point2d(reim(nominal(arc(k / n)))) for k in 1:n]
end

"""
$(TYPEDSIGNATURES)

Return the vertices of `arc` after its start, for a Makie polygon of a subject of extent `R`
\\[m\\]. They are the ends of its ``n = \\lceil \\max(32, 128\\sqrt{r/R})\\, f \\rceil``
chords, at least one. The radius ``r`` \\[m\\] is the larger semi-axis plus the normal
offset of the arc, and its fraction of a revolution ``f`` is returned by `turn`. Each vertex
is a `Point2d` of nominal coordinates \\[m\\].
"""
function draw(::Type{<:Poly}, arc::EllipticArc, R::Real)
    r = nominal(max(arc.a, arc.b) + arc.offset)
    n = max(1, ceil(Int, max(32, 128 * sqrt(r / R)) * nominal(turn(arc))))
    return [Point2d(reim(nominal(arc(k / n)))) for k in 1:n]
end

"""
$(TYPEDSIGNATURES)

Return the vertices of the closed `path`, for a Makie polygon. The vertices of each curve
after its start are taken in path order. The last vertex is the start of the first curve,
and no vertex repeats. Coordinates are in \\[m\\].
"""
function draw(P::Type{<:Poly}, path::AbstractVector{<:Curve})
    return reduce(vcat, [draw(P, curve) for curve in path])
end

"""
$(TYPEDSIGNATURES)

Return the vertices of the closed `path`, for a Makie polygon of a subject of extent `R`
\\[m\\]. The vertices of each curve after its start are taken in path order, and no vertex
repeats.
Coordinates are in \\[m\\].
"""
function draw(P::Type{<:Poly}, path::AbstractVector{<:Curve}, R::Real)
    return reduce(vcat, [draw(P, curve, R) for curve in path])
end

"""
$(TYPEDSIGNATURES)

Return the `GeometryBasics.Polygon` of `contour`. Its exterior is the vertices of the outer
path, and its interiors are the vertices of the holes. Coordinates are in \\[m\\].
"""
function draw(P::Type{<:Poly}, contour::Contour)
    outer, holes... = contour.paths
    return Polygon(draw(P, outer), Vector{Point2d}[draw(P, hole) for hole in holes])
end

"""
$(TYPEDSIGNATURES)

Return the `GeometryBasics.Polygon` of `contour` in a subject of extent `R` \\[m\\]. Its
exterior is the vertices of the outer path, and its interiors are the vertices of the holes.
Coordinates are in \\[m\\].
"""
function draw(P::Type{<:Poly}, contour::Contour, R::Real)
    outer, holes... = contour.paths
    return Polygon(draw(P, outer, R), Vector{Point2d}[draw(P, hole, R) for hole in holes])
end

"""
$(TYPEDSIGNATURES)

Return the `GeometryBasics.Polygon` of `shape`, a region's cross-section in a subject of
extent `R` \\[m\\]. It is the polygon of the contour of `shape`, whatever the cross-sections
of the other regions. Coordinates are in \\[m\\].
"""
function draw(P::Type{<:Poly}, shape::AbstractShape, R::Real, ::AbstractVector)
    return draw(P, Contour(shape), R)
end

"""
$(TYPEDSIGNATURES)

Return the `GeometryBasics.Polygon` of the perforated `shape`, a region's cross-section in a
subject of extent `R` \\[m\\] whose regions have the cross-sections `shapes`. Each hole
equal to one of `shapes` is omitted from the polygon, since the region of that cross-section
covers it. The other holes, and the holes of `shape.outer`, are interiors of the polygon.
Coordinates are in \\[m\\].
"""
function draw(P::Type{<:Poly}, shape::PerforatedShape, R::Real, shapes::AbstractVector)
    return draw(P, Contour(PerforatedShape(shape.outer, filter(!in(shapes), shape.holes))), R)
end

"""
$(TYPEDSIGNATURES)

Return `Poly`, the plot type of a contour, an `AbstractShape`, a placed region, a cable
design, the data of a cable and a cable system. `plot(subject)` draws filled polygons.
"""
function Makie.plottype(::Union{
        Contour, AbstractShape, CablePart, CableDesign, CableSystem, CableData})
    return Poly
end

"""
$(TYPEDSIGNATURES)

Return the arguments of the `Poly` plot of a contour or an `AbstractShape`: its one polygon,
from `draw`. Coordinates are in \\[m\\].
"""
function Makie.convert_arguments(P::Type{<:Poly}, subject::Union{Contour, AbstractShape})
    return (draw(P, subject),)
end

"""
$(TYPEDSIGNATURES)

Return the `PlotSpec` of the placed region `placed`. Its polygon is computed by `draw` and
has the color of the region's material. The stroke is black, of width 0.5. Coordinates are
in \\[m\\].
"""
function Makie.convert_arguments(P::Type{<:Poly}, placed::CablePart)
    return PlotSpec(:Poly, draw(P, placed); color = placed.source.material,
        strokecolor = :black, strokewidth = 0.5)
end

"""
$(TYPEDSIGNATURES)

Return the `PlotSpec` of the placed `regions` of a subject of extent `R` \\[m\\]. It contains one
polygon per region, from `draw`. The regions with a `PerforatedShape` come first, then the
others, each in the order of `regions`. Each polygon has the color of its region's
material. The strokes are black, of width 0.5. Coordinates are in \\[m\\].
"""
function Makie.convert_arguments(
        P::Type{<:Poly}, regions::AbstractVector{<:CablePart}, R::Real)
    shapes = [placed.shape for placed in regions]
    perforated = findall(placed -> placed.shape isa PerforatedShape, regions)
    order = [perforated; setdiff(eachindex(regions), perforated)]
    return PlotSpec(:Poly, [draw(P, shapes[k], R, shapes) for k in order];
        color = [regions[k].source.material for k in order],
        strokecolor = :black, strokewidth = 0.5)
end

"""
$(TYPEDSIGNATURES)

Return the `PlotSpec` of the regions of `design`, from `convert_arguments` of its placed
regions. The extent is the far distance of `design.outer` \\[m\\].
"""
function Makie.convert_arguments(P::Type{<:Poly}, design::CableDesign)
    return Makie.convert_arguments(P, design.regions, nominal(far(design.outer)))
end

"""
$(TYPEDSIGNATURES)

Return the `PlotSpec` of the regions of `data`, from `convert_arguments` of its placed
regions. The extent is the largest far distance of their cross-sections \\[m\\].
"""
function Makie.convert_arguments(P::Type{<:Poly}, data::CableData)
    regions = [node for node in PostOrderDFS(data) if node isa CablePart]
    return Makie.convert_arguments(P, regions,
        maximum(placed -> nominal(far(placed.shape)), regions))
end

"""
$(TYPEDSIGNATURES)

Return the `PlotSpec` of the regions of `system`, from `convert_arguments` of its placed
regions. The extent is the largest far distance of the outlines of its designs \\[m\\].
Each cable then has the chords of its design.
"""
function Makie.convert_arguments(P::Type{<:Poly}, system::CableSystem)
    return Makie.convert_arguments(P, system.regions,
        maximum(design -> nominal(far(design.outer)), system.designs))
end

"""
$(TYPEDSIGNATURES)

Return the attributes of the axis of a contour, an `AbstractShape` or a placed region. The
axes have equal scale, and the limits are widened until the axis fills its place in the
figure.
"""
function Makie.preferred_axis_attributes(
        ::Type{Axis}, ::Union{Contour, AbstractShape, CablePart})
    return (autolimitaspect = 1,)
end

"""
$(TYPEDSIGNATURES)

Return the attributes of the axis of a cable design, the data of a cable or a cable system,
with the identifier `subject.id` as the title. The axes have equal scale, and the limits
are widened until the axis fills its place in the figure.
"""
function Makie.preferred_axis_attributes(
        ::Type{Axis}, subject::Union{CableDesign, CableSystem, CableData})
    return (autolimitaspect = 1, title = subject.id)
end

"""
$(TYPEDSIGNATURES)

Return the color of a conductor: the colormap of `#C88743`, `#CCBAA1` and `#8C99A8` at the
logarithm of its resistivity `rho` \\[Ω·m\\], from 1.72e-8 Ω·m to 2.5e-7 Ω·m.
"""
function Makie.to_color(material::Material{<:Real, :conductor})
    return Makie.interpolated_getindex(
        Makie.to_colormap(["#C88743", "#CCBAA1", "#8C99A8"]),
        log10(nominal(material.rho)), (log10(1.72e-8), log10(2.5e-7)))
end

"""
$(TYPEDSIGNATURES)

Return the color of an insulator: the colormap of `#FFFFFF`, `#F8F5E8` and `#EBCF99` at its
relative permittivity `eps_r` \\[dimensionless\\], from 1 to 10.
"""
function Makie.to_color(material::Material{<:Real, :insulator})
    return Makie.interpolated_getindex(
        Makie.to_colormap(["#FFFFFF", "#F8F5E8", "#EBCF99"]),
        nominal(material.eps_r), (1.0, 10.0))
end

"""
$(TYPEDSIGNATURES)

Return the color of a semicon: the colormap of `#596466` and `#997859` at the logarithm
of its resistivity `rho` \\[Ω·m\\], from 1e-2 Ω·m to 1e4 Ω·m.
"""
function Makie.to_color(material::Material{<:Real, :semicon})
    return Makie.interpolated_getindex(
        Makie.to_colormap(["#596466", "#997859"]),
        log10(nominal(material.rho)), (-2.0, 4.0))
end

end
