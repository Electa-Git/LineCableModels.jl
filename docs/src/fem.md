# Finite element solver

```@meta
CurrentModule = LineCableModels
```

The Gmsh extension computes the series impedances and shunt admittances of a problem by means
of the finite-element method. The cross-section of the system is built and meshed by Gmsh,
and each frequency is solved by GetDP. The matrices of the terminals are then reduced in the
same way as in the coaxial computation.

## Loading the extension

The extension is loaded by `using LineCableModels, Gmsh, GetDP_jll`.
Its triggers are Gmsh, `GetDP_jll`, `OpenBLAS32_jll` and `OpenBLAS_jll`.
Both OpenBLAS packages load automatically.
Gmsh.jl provides the Gmsh library. The field equations are solved by GetDP in
complex arithmetic, provided by `GetDP_jll` as described below. The
finite-element computation is tested on Linux, macOS and Windows.

## GetDP executable

`GetDP_jll` 3.5.1 provides GetDP's release candidate `getdp_4_0_0_rc2` (`c6c73876`) for the
platforms of its Yggdrasil recipe. That GetDP links Yggdrasil's `gmsh_jll` and `PETSc_jll`, with PETSc
in complex arithmetic and MUMPS. On a platform without a `GetDP_jll` build, the finite-element backend
is unavailable.

The backend runs `GetDP_jll`'s GetDP through `GetDP_jll.getdp()`. A build of your own is
selected through `GetDP_jll`'s `getdp_path` preference. Set it in the project:

```julia
using Preferences, GetDP_jll
set_preferences!(GetDP_jll, "getdp_path" => "/opt/getdp/bin/getdp")
```

Restart Julia after setting the preference: JLLWrappers reads it when `GetDP_jll` loads.

The extension sets `LBT_DEFAULT_LIBS` to the ILP64 and LP64 OpenBLAS libraries for PETSc and
MUMPS in each GetDP process. This includes a build selected through `GetDP_jll`'s `getdp_path` preference.

The executable path must be shorter than 256 bytes, a limit of the native path arguments.

## Finite-element formulation

The [`FEM`](@ref) formulation selects the material laws of a finite-element computation. Its
keywords are:

| Keyword | Default | Meaning |
| --- | --- | --- |
| `insulation_admittance` | `:lossless` | admittivity law for insulator layers |
| `semicon_admittance` | `:lossless` | admittivity law for semicon layers |
| `resistivity` | `:linear` | conductor resistivity law |
| `earth_properties` | `:constant` | frequency law of each earth layer |
| `equivalent_earth` | `:bottommost` | model of the equivalent earth of the layers below the air |
| `modes` | `()` | formula that continues the modes from one frequency to the next |
| `Γ` | `()` | longitudinal wavenumber in 1/m: one value, or the propagation constant of a medium |
| `bundle` | `true` | merge the conductors that share a positive connection index |
| `kron` | `true` | remove the conductors of connection index zero |
| `transposition` | `false` | apply the ideal cyclic transposition |

Since the trait [`backend`](@ref) of [`FEM`](@ref) is [`GmshBackend`](@ref), the call
`compute(problem, FEM())` runs the extension.

## Field equations

The finite element model solves the fields of the cross-section with the dependence
``e^{\mathrm{j}\omega t - \Gamma z}``, where ``z`` is the axial coordinate, ``x`` and ``y``
are the horizontal and vertical coordinates of the cross-section, and the interface between
air and earth lies at ``y = 0``. Each region has the admittivity
``\hat{y} = \sigma + \mathrm{j}\omega\varepsilon`` and the reluctivity
``\nu = 1/\mu``. A conductor takes the admittivity
``\hat{y} = 1/\rho(\theta) + \mathrm{j}\omega\varepsilon_0\varepsilon_r``, with ``\rho(\theta)``
from the resistivity law at the operating temperature, and a dielectric the admittivity of its
law. The air and the earth take the admittivity
``\hat{y} = 1/\rho + \mathrm{j}\omega\varepsilon_0\varepsilon_r`` from the law of the earth
properties. Each region has the permeability ``\mu = \mu_0\mu_r`` and the impedivity
``\hat{z} = \mathrm{j}\omega\mu``.

The native files have one file for each constitutive law
of a material, named as its formula. They evaluate the law from the properties of the
material, the temperature and the frequency. They compute ``\hat{y}`` and ``\mu`` of the
air and of the equivalent earth from the conductivity, the relative permittivity and the
relative permeability of each.

The fields are expressed by the normalized potentials ``a``, ``\mathbf b`` and ``v``, with
``A_z = a``, ``\mathbf A_t = \Gamma\mathbf b`` and ``\phi = \Gamma v``, in the framework of
the potential formulation of [Ciuprina2024](@cite). The normalization retains every
``\Gamma^2`` term and has a regular limit for ``\Gamma = 0``:

```math
\mathbf E_t = -\Gamma\left(\nabla_t v + \mathrm{j}\omega\mathbf b\right), \qquad
E_z = \Gamma^2 v - \mathrm{j}\omega a, \qquad
\mathbf B_t = \nabla_t \times (a\hat{\mathbf z}) - \Gamma^2\hat{\mathbf z} \times \mathbf b.
```

Outside the metal, the axial component of Ampère's law, its transverse component divided by
``\Gamma``, and the continuity of the current divided by ``\Gamma`` give

```math
\begin{aligned}
\hat{\mathbf z} \cdot \nabla_t \times (\nu\mathbf B_t) &= \hat{y} E_z, \\
\nabla_t \times (\nu\nabla_t \times \mathbf b)
    + (\mathrm{j}\omega\hat{y} - \Gamma^2\nu)\mathbf b
    + \hat{y}\nabla_t v - \nu\nabla_t a &= 0, \\
\nabla_t \cdot \left[\hat{y}\left(\nabla_t v + \mathrm{j}\omega\mathbf b\right)\right]
    + \hat{y}\left(\Gamma^2 v - \mathrm{j}\omega a\right) &= 0.
\end{aligned}
```

In the metal of terminal ``k``, the axial field is ``E_z = -\mathrm{j}\omega a - w_k``, with
one unknown ``w_k`` per terminal, and the axial equation holds with the total current

```math
\int_{\Omega_k} \hat{y} E_z \, \mathrm{d}\Omega = I_k.
```

The transverse fields are solved outside the metal only. The contour of each terminal is an
equipotential electrode at the floating potential ``V_k``, with ``\mathbf b \times \mathbf n
= 0``, and its outward leakage current per unit length is ``\Gamma I_k``, which follows from
the continuity of the axial current. The physical axial drive of the terminal is
``w_k + \Gamma^2 V_k``. The outer boundary of the perfectly matched layer has ``a = 0``,
``\mathbf b \times \mathbf n = 0`` and ``v = 0``, and a tree gauge, started on the conductor
contours and on the outer boundary, removes the gradient part of ``\mathbf b``.

GetDP solves
the Galerkin form of these equations with nodal functions for ``a`` and ``v`` and edge
functions for ``\mathbf b``, by the direct solver MUMPS. The functions are of the second order
in the air, the earth and their layers, and of the first order in the cables. Each column ``j`` of the
solution imposes ``I_j = 1`` A on terminal ``j`` and zero on the other terminals, in both
the axial current and the leakage.

## Line parameters from the fields

The voltage of terminal ``i`` divided by ``\Gamma`` is the integral of the normalized
transverse field along a vertical line ``\ell_i``, from the outer boundary of the bottom layer
to the metal of terminal ``i``. The line of a terminal in the air has a segment in each medium,
split at the interface. With the excitation of column ``j``,

```math
P_{ij} = \frac{1}{I_j} \int_{\ell_i} \left(\nabla_t v + \mathrm{j}\omega\mathbf b\right)
    \cdot \mathrm{d}\boldsymbol\ell, \qquad
K_{ij} = -\frac{w_i + \Gamma^2 V_i}{I_j}, \qquad
Z_{ij} = K_{ij} + \Gamma^2 P_{ij}, \qquad
\mathbf Y = \mathbf P^{-1},
```

where ``w_i`` and ``V_i`` are the axial drive and the floating potential of terminal ``i`` in
column ``j``, ``P`` is in Ω·m, ``K`` and ``Z`` in Ω/m, and ``Y`` in S/m. The potential
coefficients of the coaxial computation correspond to ``\mathrm{j}\omega P``. The
starting points of the lines reproduce the voltage reference of `:martins2026`, infinite depth
for every conductor. Each line is shifted horizontally by ``\min(10^{-5}, 0.01 d_i)`` m from the anchor of
the terminal, where ``d_i`` is the least distance across the metal of the regions of the
terminal, and the metal interiors add nothing to the integral. The matrices are then reduced by bundling, Kron
elimination and ideal transposition, as in the coaxial computation.

A sample can give the transverse wavenumbers of the two media, as the next section describes. The
layers and the mesh of its run follow from these wavenumbers and do not depend on ``\Gamma``. The
Galerkin system of the field equations is then ``\mathbf A = \mathbf A_0 + \Gamma^2\mathbf A_1``,
and the excitation of a column does not depend on ``\Gamma``. Such a run also solves the
derivative ``\mathbf x_j' = \partial\mathbf x_j/\partial\Gamma^2`` of the solution
``\mathbf x_j`` of each column, with the factorization of that column:

```math
\left(\mathbf A_0 + \Gamma^2\mathbf A_1\right)\mathbf x_j' = -\mathbf A_1\mathbf x_j.
```

A prime denotes a quantity evaluated with ``\mathbf x_j'`` in place of ``\mathbf x_j``. The
derivatives of the matrices of the terminals at fixed transverse wavenumbers are

```math
\frac{\partial K_{ij}}{\partial\Gamma^2} = -\frac{w_i' + V_i + \Gamma^2 V_i'}{I_j}, \qquad
\frac{\partial P_{ij}}{\partial\Gamma^2} = P_{ij}', \qquad
\frac{\partial Z_{ij}}{\partial\Gamma^2} =
    \frac{\partial K_{ij}}{\partial\Gamma^2} + P_{ij} + \Gamma^2 P_{ij}',
```

where ``\partial Z/\partial\Gamma^2`` is in Ω·m and ``\partial P/\partial\Gamma^2`` in Ω·m³.

## Domain and perfectly matched layers

For each medium ``m``, the propagation constant ``\gamma_m = \sqrt{\hat{z}_m\hat{y}_m}
= a_{0,m} + \mathrm{j} b_{0,m}`` has a nonnegative real part, and the transverse wavenumber
``\kappa_m = a_m + \mathrm{j} b_m``, the root of
``\kappa_m^2 = \hat{z}_m\hat{y}_m - \Gamma^2``, has ``b_m \geq 0`` when
``\operatorname{Im}\Gamma < b_{0,m}`` and ``a_m \geq 0`` otherwise. The layout radius
``R_l`` equals the largest of twice each cable's distance from ``(x_c, 0)`` plus its radius
and twice each pair's separation.
The coordinate ``x_c`` is the mean horizontal position of the cables. The sizing length of the earth ``L`` and the half-width
``D`` of the physical domain ``|x - x_c| \leq D``, ``|y| \leq D`` are

```math
L_0 = \min\left(\frac{1}{a_{0,e}}, \frac{2\pi}{|\gamma_e|}\right), \qquad
L = \min\left(L_0, \sqrt{\frac{2\rho_\mathrm{cap}}{\omega\mu_e}}\right), \qquad
D = \max\left(R_l, m_D L \frac{|\gamma_e|}{\max(|\gamma_e|, |\kappa_e|)}\right),
```

where the index ``e`` denotes the earth, ``1/a_{0,e}`` is omitted for ``a_{0,e} = 0``,
``\rho_\mathrm{cap} = 10^5`` Ω·m, and ``m_D`` is `domain_size_factor`. The side, top and
bottom layers have the thicknesses ``L_d = f_d D``, with ``f_d`` the overrides
`PmlSideThicknessFactor`, `PmlTopThicknessFactor` and `PmlBottomThicknessFactor`.

Each layer stretches its normal coordinate by the staged profile

```math
s_d(u) = 1 + A_d\left(u^3 - \mathrm{j}\frac{9}{4}\eta_d u^8\right),
```

where ``u`` is the normalized depth in the layer, ``(|x - x_c| - D)/L_d`` on the sides and
``(|y| - D)/L_d`` at the top and bottom. The real part starts cubically, and the absorption
of propagating waves is delayed to the eighth degree. The stretches enter the materials as
``\nu\mathbf T^{-1}`` and ``\hat{y}\mathbf T`` in the transverse terms and as
``\hat{y} s_x s_y`` in the axial terms, with
``\mathbf T = \operatorname{diag}(s_y/s_x, s_x/s_y, s_x s_y)``, and the side stretch is the
same in both media, which keeps the interface matched. The layers of the sides use both
media, the top layer the air and the bottom layer the earth, denoted by the sets ``M_d``.
The imaginary stretch and the strength of each layer are

```math
\begin{aligned}
\eta_d &= \min\left(\max_{m \in M_d} \nu_m, \min_{m \in M_d} \beta_m\right), \qquad
\nu_m = \operatorname{clamp}\left(\frac{b_m - a_m}{b_m}, 0, 1\right), \qquad
\beta_m = \min\left(1, \frac{2 a_m}{9 |b_m|}\right), \\
A_d &= \frac{4 T}{L_d \min_{m \in M_d} \widehat d_{m,d}}, \qquad
\widehat d_{m,d} = \max\left(\frac{a_m + \eta_d b_m}{C_m}, 0.1 b_{0,m}\right), \qquad
C_m = \frac{a_{0,m} + b_{0,m}}{b_{0,m}}, \qquad
T = -\frac{\ln R}{2},
\end{aligned}
```

where ``\nu_m = 0`` for ``b_m \leq 0``, ``\beta_m = 1`` for ``b_m \geq 0``, and ``R`` is
`pml_reflection`.

A limit applies when every conductor lies below the interface. If the air
field is quasi-static over 100 half-widths, ``100 |\gamma_a| D \leq 0.1``, and the rate of a
layer is below ``T / (100 D)``, the layer takes ``\eta_d = 0`` and the rate
``\max(T / (100 D), a_m / C_m, 0.1 b_{0,m})``, which limits the added real stretch to 100
half-widths. A conductor that extends above the interface disables this limit. Its voltage
integrates the air field, and the field that a buried source transmits into air extends to
distances of order ``1/|\gamma_a|``. With ``X_d = L_d(1 + A_d/4 -
\mathrm{j}\eta_d A_d/4)``, the net exponent
``\operatorname{Re}[\kappa_m(D + X_d)]`` must be positive in every medium of each layer, except
at the exact cutoff ``\kappa_m = 0``. Otherwise, Gmsh stops with an error when it reads the
native parameters, before any mesh.

A sample can give the transverse wavenumber ``\kappa_m`` of each medium. Its run then
takes these wavenumbers in place of the rule above, with either sign of the square root. In
such a run, a layer whose net exponent is below the target ``T`` in some medium turns its
stretch to one complex direction:

```math
s_d(u) = 1 + A_d u^3 e^{-\mathrm{j}\varphi_d}, \qquad
A_d = \max_{m \in M_d}
    \frac{4\left[T + (D + L_d)\max(0, -a_m)\right]}{L_d \operatorname{Re}(\kappa_m e^{-\mathrm{j}\varphi_d})}.
```

The maximum runs over the media of the layer with a positive rate
``\operatorname{Re}(\kappa_m e^{-\mathrm{j}\varphi_d})``. The angle ``\varphi_d`` is the argument of
the transverse wavenumber of the air at the top and of the earth at the bottom. On the sides, it is the argument of
``\kappa_a/|\kappa_a| + \kappa_e/|\kappa_e|``, which bisects the two wavenumbers. With
``X_d = L_d(1 + A_d e^{-\mathrm{j}\varphi_d}/4)``, the net exponent then reaches the target in
each such medium, even for a wavenumber whose field grows outward.

One stretch cannot absorb two wavenumbers more than about 168.5° apart, where
``|\kappa_a/|\kappa_a| + \kappa_e/|\kappa_e|| < 0.2``. Each half of a side layer, above and below the interface,
then turns along the wavenumber of its own medium. It takes ``\varphi_d = \arg \kappa_m`` and the strength
``4[T + (D + L_d)\max(0, -a_m)]/(L_d |\kappa_m|)``.

## Mesh

The nodes of layer ``d`` lie at equal steps of the integral

```math
\Phi_d(u) = \frac{1}{2\pi} \int_0^u \max_{m \in M_d} w_m(t)
    \max\left(L_d |s_d(t)| \left(\mathrm{PPW}_m |\kappa_m| + \frac{\mathrm{PPW}}{|\tilde x_d(t)|}\right),
    \mathrm{PPW} \left|\frac{s_d'(t)}{s_d(t)}\right|\right) \mathrm{d}t,
\qquad
w_m = \left|e^{-\kappa_m (\tilde x_d - D)}\right|^{1/3},
```

along the stretched path ``\tilde x_d(u) = D + L_d \int_0^u s_d(t)\,\mathrm{d}t``. The first rate is
the change of the logarithm of the field along that path: the decay and the phase of the wave of
medium ``m``, and the spreading of the field from the conductors. The second rate is the change of
the logarithm of the stretch, the coefficient of the operator in ``u``. The weight ``w_m`` is the
cube root of the amplitude of the field, because the error of a second-order element is the
amplitude times the cube of the change across it. Near the entry of a strong stretch, the second rate
places the nodes. Where a field decays slowly, the first rate places them toward the wall. The
layer takes

```math
N_d = \max\left(N_{\min,d}, \left\lceil \Phi_d(1) \right\rceil\right)
```

intervals, where ``\mathrm{PPW} = 10/m_h``,
``\mathrm{PPW}_m = 10 \operatorname{clamp}\left(\sqrt{0.1|\kappa_m|/a_m}, 1, 3\right)/m_h`` for
``a_m > 0`` and ``30/m_h`` otherwise, ``m_h`` is `mesh_size_factor`, and ``N_{\min,d}`` are the
overrides `PmlSideLayers`, `PmlTopLayers` and `PmlBottomLayers`. The air takes part only when its
field is excited, which happens when a cable lies in the air or when the exterior of a buried
cable lies within ``6/a_e`` of the interface, and always for ``a_e = 0``. A medium that does not
take part counts its spreading alone, with ``|\kappa_m| = 0`` and ``w_m = 1``. In a run whose sample
gives the transverse wavenumbers, the air is also excited for ``a_e < 0``, where the field does not decay in the earth.
Such a run meshes a layer with at most 300 intervals. When the count ``N_d`` is larger, the
computation warns with the count asked. In a split side layer, each half of the side takes its own
stretch in the integral.

The physical regions are meshed with triangles and the layers with quadrangles. With the
resolution radius ``R_r = \max(R_l, L)``, the bulk target ``h_b``, the remote target
``h_r``, the wave target ``h_{w,m}`` and the decay radius ``r_{d,m}`` of each medium are

```math
h_b = \frac{m_h R_r}{20}, \qquad
h_r = \min\left(f_\mathrm{ext} h_b, h_b + 0.2 m_h \max(0, D - 2 R_r)\right), \qquad
h_{w,m} = \min\left(h_b, \frac{m_h}{2 |\kappa_m|}\right), \qquad
r_{d,m} = \min\left(2 R_r, \frac{6}{a_m}\right),
```

where ``f_\mathrm{ext}`` is `ExteriorMeshSizeFactor` and ``6/a_m`` is omitted for
``a_m \leq 0``. In a lossy earth, the exterior size grows with the distance ``d`` from the
cables as ``h(d) = \min(h_{r,e}, h_{w,e} e^{a_e d / 2})``. A mesh boundary layer on the earth side
of the interface has the first size ``h_{w,e}``, the growth ratio 1.4 and the thickness
``\min(r_{d,e}, \frac{1}{2}\min_p(|y_p| - r_p - h_p))`` over the buried cables ``p``, with
``h_p`` the target of the neighbourhood of the cable. The layer is used when
``h_{w,e} < h_{r,e}`` and its thickness is at least ``2 h_{w,e}``.

Before meshing, the native files estimate the triangles of each medium meshed at its remote
size over the domain, ``N = \frac{16}{\sqrt 3} 2 D^2 (h_{r,a}^{-2} + h_{r,e}^{-2})``. Where
``N`` exceeds `max_elements`, Gmsh does not write the mesh. The search of a mode then has no
evaluation at that point, and a computation without modes throws. Where ``a_m \leq 0``, the
field does not decay in the medium and its decay radius stays ``2 R_r``. A domain within that
radius takes the wave target ``h_{w,m}`` as the remote size of the medium, and ``N`` grows as
``|\kappa_m|^2``.

A circular arc of radius ``R`` takes at least ``\max(n_c, 2\pi R/h)`` segments per turn,
with ``h`` the target of its region and
``n_c = 12 \cdot 2^{\max(0, \lceil \log_2(\sqrt{2\pi^2/(3\tau)}/12) \rceil)}``, which bounds
the relative error of the area of a circle by ``\tau``, the override
`ConductorGeometryTolerance`. A straight side of length ``L`` of a conductor takes
at least ``\lceil L/h \rceil`` intervals. When the skin depth is below the conductor's width, Gmsh grades
toward the corners as described below. Each region has the target ``h`` equal to ``m_h`` times
``r/5`` for a solid circle of radius ``r``, ``r`` for a round strand, ``(r_o - r_i)/2`` for an
annulus, ``\min(w, h_\square)/5`` for a rectangle of width ``w`` and height ``h_\square``,
and ``\min(w, h_\square)/2`` for a rectangular strand. A sector of radii ``r_i`` and ``r_o``
and angle ``\varphi`` takes the target of the rectangle of width ``r_o - r_i`` and height
``\varphi (r_o + r_i)/2``.

An ellipse takes ``m_h r/5`` laid alone and ``m_h r`` as a strand.
Here, ``r`` is half its distance across. A polygon or arc polygon takes ``m_h d/5`` laid alone and ``m_h d/2`` as a strand.
Here, ``d`` is its distance across. A layer around another outline takes ``m_h`` times half its thickness.

A thin passive annulus is meshed as a
strip of ``\max(2, \lceil 2/m_h \rceil)`` radial intervals, with the target of the region at
least ``2\pi r_o/n_c``. Where a circle touches the inside of a larger one and either
bounds a passive annulus, the larger circle's arc takes the smaller interval angle.

The parallel of an ellipse enters the geometry as a spline through points at equal steps
of the angle of its normal. The spline takes ``n_c`` intervals per turn and at least two in
each quarter of the ellipse.

In a conductor, a circle uses its radius as the width ``w``. An ellipse uses half its distance across the metal.
An annulus or a layer around another outline uses its thickness. Sectors, rectangles, polygons and arc polygons use the distance across the metal, except a pressed wire, described below. The skin depth ``\delta`` and the phase rate ``\beta`` follow from
``\sqrt{\hat{z}\hat{y}} = 1/\delta + \mathrm{j}\beta``. A graded layer of
elements along the contour of the conductor, of depth ``e`` and ``N`` intervals growing by
the ratio ``g``, starts at the first size ``h_1``:

```math
e = \min(n_s\delta, f w), \qquad
N = \left\lceil \frac{\ln\left(1 + (g - 1) e / h_1^\ast\right)}{\ln g} \right\rceil, \qquad
h_1 = \frac{e (g - 1)}{g^N - 1}, \qquad
h_1^\ast = \min\left(\frac{m_h\delta}{n_\delta}, \frac{m_h w}{n_t}\right),
```

where ``n_s``, ``n_\delta``, ``g`` and, for an annulus, ``n_t`` are the overrides
`ConductorSkinDepths`, `ConductorSkinDepthElements`, `ConductorMeshGrowth` and
`ConductorThicknessElements`. For every other outline, ``n_t = 5``. A circle, an ellipse, an annulus or a layer takes the graded layer when its width ``w`` exceeds ``\delta``.
Gmsh extrudes it inward from the contour. Circles and ellipses use ``f = 0.5``. Annuli and layers use ``f = 0.45``.

Ellipses have no strips.

A round wire that its group pressed into a sector or another outline keeps the width and
the targets of its round wire. Its outline has corners and shares faces with the wires
beside it. Gmsh cannot extrude the graded layer from such an outline, and strips do not
fit its short faces. When its width ``w`` exceeds ``\delta``, the target inside it grows
with the distance ``d`` to the skin of its terminal as ``\min(h, h_1^\ast + (g - 1) d)``.

The skin is the curves between the metal of the terminal and the materials around it. It
excludes the faces between two wires of the terminal and the outlines of the voids that
its metal encloses, which enclose no current. The target starts from ``h_1^\ast`` on the
skin and ends at the target ``h`` of the interior. Each curve of the skin takes intervals
of at most ``h_1^\ast``, and the target alone spaces the other curves of the wire.

Sectors, rectangles, polygons and arc polygons other than pressed wires use four-sided strips of depth ``e = 0.45 w`` at every frequency. Each curve of each path of the contour
bounds one strip with the piece of its parallel inside the metal. A straight line joins each
junction of the contour to the junction of the parallels. These lines take the ``N``
intervals of the layer, which grow by the ratio ``g`` from the contour.

The extension cuts each arc parallel at its outline's junction angles.
Where the outline and parallel have as many pieces, each parallel piece takes its outline
piece's interval count and grading. Otherwise the parallel takes as many intervals as its
outline. Its pieces share those intervals in proportion to their lengths. An outline with a
corner whose interior angle exceeds ``\pi`` has no strips, and the computation stops with an
error.

When a conductor region has strips and ``\delta < w``, a straight line between junctions
that exceeds the strip depth
identifies a vertex. When the first layer size ``h_1`` is below a side's uniform spacing,
Gmsh grades the side from ``h_1``. It uses a Bump for two vertices and a Progression for one
vertex. A side whose ends are corners of two different regions takes the same Bump.
Outside the region, the target
grows from each vertex with distance ``d`` as
``\min(\mathtt{MeshRemoteMax}, h_1 + \mathtt{MeshGrowthSlope}\,d)``.

A conductor curve left ungraded that touches a vertex starts from the smallest first layer
there, and adjacent intervals grow by at most `ConductorMeshGrowth`. An arc of a thin
layer's structured patch keeps the patch's uniform count, shared by its paired arcs.

The interior of a conductor, inside the parallels where it has strips, has the target
``\min(h, m_h w / n_t)``. That target is at most ``2\pi m_h / (12\beta)`` when
``w / \delta \leq n_s``.

## Modes

With a formula in the slot `modes`, `compute(problem, FEM(; modes = :fan2009))` returns a
[`PropagationParameters`](@ref) record, the line in its modes. The loop that follows the modes
along the frequencies is the one of the coaxial formulation. The option `Γ` of the formulation
sets the modal condition. Under a value or a medium, the line parameters are those of the
regular computation at that wavenumber, and the modes are the eigenpairs of
``\mathbf Y \mathbf Z``. Where `Γ` is none, each mode solves the modal equation with its own
``\Gamma``.

Each evaluation of the modal matrix ``\mathbf M = \mathbf Z - \Gamma^2 \mathbf P`` of the
reduced matrices is one sample on the run directory of the computation. The sample gives the
native files its longitudinal wavenumber and the
transverse wavenumber of the mode in each medium. The
layers of the run follow these transverse wavenumbers. The run also returns the derivatives of the matrices in
``\Gamma^2``.

The search of a mode steps by Newton's method on that derivative. Its step then comes from
one run on one mesh, where a secant step is a difference between two meshes. The residue of a
mode takes the derivative at its root. The computation keeps what each run returned, and a
point that the loop evaluates again does not run a second time. The residue then costs no
run.

With the control `tm_pole`, the loop also seeks the root that issues from the TM pole of the
interface. Each evaluation of that search is one more run. On a thin buried pair at 251 kHz,
the coaxial formulation finds that root and the finite-element search finds none. The modal
matrix of the runs is nearly constant towards the pole there.

A finite-element matrix repeats from one mesh to the next to fewer digits than a formula
gives. A search cannot converge below that, and `rtol` defaults to ``10^{-5}`` here.

## Computation options

The keywords of `compute(problem, FEM(); kw...)` are the computation options of
[`GmshBackend`](@ref):

| Option | Default | Meaning |
| --- | --- | --- |
| `mesh_size_factor` | `1.0` | factor ``m_h`` of every native resolution target (larger values coarsen the mesh) |
| `domain_size_factor` | `2.0` | multiplier ``m_D`` of the earth sizing length for the half-width of the domain |
| `pml_reflection` | `1e-3` | nominal attenuation target ``R`` of the perfectly matched layer, in the open interval (0, 1) |
| `max_elements` | `10^7` | largest number of elements that the native files estimate for the mesh of a sample |
| `workers` | `clamp(Sys.CPU_THREADS ÷ 4, 1, 8)` | number of Gmsh and GetDP processes at once |
| `solver_threads` | `1` | number of BLAS and OpenMP threads of each GetDP process |
| `keep_run_directory` | `false` | whether to keep the run directory |
| `trace` | `false` | whether to keep the matrices `Z` in Ω/m and `P` in m/F by terminal, before the reductions, in the result |
| `gmsh_verbosity` | `2` | Gmsh's `-v` level, from 0 to 5 |
| `getdp_verbosity` | `2` | GetDP's `-v` level, from 0 to 5 |
| `overrides` | each at its default | native expert controls by native name |
| `max_evals` | `40` | largest number of evaluations of the modal matrix in one search |
| `rtol` | `1e-5` | largest relative distance of a solved ``\Gamma^2`` from its root, and largest relative residual of the modal equation at an accepted mode |
| `step_rtol` | `0.25` | largest distance of a mode from its predictor in an accepted step |
| `max_halvings` | `4` | largest number of halvings of the step of a mode |
| `tm_pole` | `false` | whether the loop also seeks the root that issues from the TM pole of the interface |

The last five are the controls of the loop of the modes. They are options of a formulation
with a formula in its slot `modes`. A computation without modes refuses them as unknown
options. With modes and `trace = true`, the field `trace` of the record keeps the steps of
the loop by mode and frequency: `relative_step`, `evaluations`, `halvings` and `accepted`.

The factors must be finite and positive, and `workers` and `solver_threads` must be at
least 1. Each native control must lie inside its range, otherwise `validate` throws an
`ArgumentError`. The native controls accepted by `overrides` are:

```@docs
Main.GmshExt.OVERRIDES
```

```@eval
using LineCableModels, Gmsh, Markdown
GmshExt = Base.get_extension(LineCableModels, :LineCableModelsGmshExt)
rows = ["| `$(name)` | `$(repr(entry.default))` | `$(entry.range)` |"
        for (name, entry) in pairs(GmshExt.OVERRIDES)]
Markdown.parse(join(["| Control | Default | Range |", "| :-- | :-- | :-- |", rows...], "\n"))
```

## Run directory

Each computation writes its inputs and outputs under the current directory, in
`.linecablemodels/fem/<system id>/<yyyymmdd-HHMMSS>-<4 random characters>/`. The run
directory contains the native sources and the geometry under `input/`, the meshes under
`mesh/`, the matrices `results/Z.tsv` and `results/P.tsv`, and the logs under `logs/`.

One mesh and one solve at a frequency and a longitudinal wavenumber form a sample. A
computation has one sample for each frequency, and a computation of the modes has one for
each evaluation. The files of a sample have its number, as `mesh/sample-0001.msh`.

With the default `keep_run_directory = false`, the run directory is removed after the result is built. With
`keep_run_directory = true`, the directory is kept and its path is logged. When a native
process fails, the run directory is kept, and the error message gives the sample, its
frequency and the log file with its last twenty lines.

## Example

The reference case `two_bare_wires` consists of two bare copper wires, buried at 1 m depth
with a horizontal spacing of 1 m, in a homogeneous earth of 0.1 Ω·m. The example below
computes this system at three frequencies of its range.

Build the system and compute its line parameters:

```@example fem
using LineCableModels, Gmsh
copper = Material(:conductor, 1.7241e-8, 1, 0.999994, 20, 0.00393) # [Ω·m], [°C], [1/°C]
wire = build(CableDesign, "bare_wire",
    Terminal(:core, Region(:core_metal, Circular(0.0425), copper))) # [m]
system = build(CableSystem, [wire, wire], [Placement(0.0, -1.0), Placement(1.0, -1.0)];
    connections = [(core = 1,), (core = 2,)], id = "two_bare_wires", line_length = 1.0)
frequencies = (10.0 .^ range(-1, 7; length = 101))[[1, 51, 101]] # [Hz]
problem = LineParametersProblem(system, homogeneous(rho = 0.1); frequencies) # [Ω·m]
result = compute(problem, FEM())
result.Z[1, 1, :] # [Ω/m]
```

Self admittance of the first wire at the three frequencies:

```@example fem
result.Y[1, 1, :] # [S/m]
```

## Accuracy

The test suite compares the finite-element results with the analytical ones for the
reference cases, at each frequency, by means of the relative errors

```math
e_Z = \frac{\max_{ij} |\Delta Z_{ij}|}{\max_i |Z_{ii}|}, \qquad
e_Y = \frac{\max_{ij} |\Delta Y_{ij}|}{\max_i |Y_{ii}|}.
```

The accuracy level of the finite-element computation is 1 %. The table gives the maximum errors over the
eleven finite-element frequencies for eleven of the reference cases:

| Case | ``e_Z`` | ``e_Y`` |
| --- | --- | --- |
| `two_bare_wires` | 0.0636 % | 0.0645 % |
| `two_insulated_wires` | 0.0635 % | 0.0446 % |
| `coaxial_circular_strands` | 4.64 % | 10.5 % |
| `coaxial_rectangular_strands` | 4.92 % | 10.6 % |
| `overhead_bare_wires` | 0.0687 % | 0.0601 % |
| `mixed_bare_wires` | 0.0629 % | 0.0327 % |
| `one_bare_wire` | 0.0628 % | 0.0275 % |
| `one_insulated_sector` | 0.812 % | 1.23 % |
| `milliken_solid_segments` | 2.67 % | 40.3 % |
| `three_insulated_sectors` | 5.78 % | 40.6 % |
| `three_cores_steel_pipe` | 0.0536 % | 0.135 % |

The differences in the coaxial cases result from the different representations of the cable
in the two models:

- ``e_Y``: the analytical model represents the armor wires as a tube. In the finite-element
  model, the wires touch the bedding of 3 mm only at their crowns, with a filler of relative
  permittivity 1 in the wedges between them.
- ``e_Z`` below about 25 Hz: the lay correction of the armor is included in the equivalent
  conductor of the analytical model and absent from the two-dimensional model.
- ``e_Z`` above about 40 kHz: the lay correction of the core, for the same reason.
- ``e_Z`` from 25 Hz to 40 kHz: the magnetic armor wires compared with the equivalent tube.

The README of `test/references/` explains the deviations of the four other cases frequency
by frequency.

## Continuous integration

The workflow `.github/workflows/FEM.yml` runs the complete test suite, including the
finite-element tests of the reference cases, on every pull request that is not a draft.

## Uncertain inputs

For any number type of the problem, the backend computes the nominal problem, in which each
number is replaced by the `Float64` value of its nominal value, and returns a
`LineParameters{Float64}` without uncertainty. The propagation of uncertainties is performed
by the coaxial computation, as described in [Uncertainty quantification](uncertainty.md).
