# Finite element solver

```@meta
CurrentModule = LineCableModels
```

With the Gmsh extension, the series impedances and shunt admittances of a problem are computed
by the finite-element method. The cross-section of the system is built and meshed by Gmsh,
and each frequency is solved by GetDP. The matrices of the terminals are then reduced in the
same way as in the coaxial computation.

## Loading the extension

The extension is loaded by `using LineCableModels, Gmsh, GetDP_jll`.
Its triggers are Gmsh, `GetDP_jll`, `OpenBLAS32_jll` and `OpenBLAS_jll`.
Both OpenBLAS packages are loaded automatically.
The Gmsh library is provided by Gmsh.jl. The field equations are solved by GetDP in
complex arithmetic, provided by `GetDP_jll` as described below. The
finite-element computation is tested on Linux, macOS and Windows.

## GetDP executable

GetDP's release candidate `getdp_4_0_0_rc2` (`c6c73876`) is provided by `GetDP_jll` 3.5.2 for
the platforms of its Yggdrasil recipe. The recipe adds GetDP's commit `cba70083`, which finalizes
MPI in a serial run. Without it, each run leaves a file of 1 MB in the shared memory of Linux. That
GetDP is linked against Yggdrasil's `gmsh_jll` and `PETSc_jll`, with PETSc in complex arithmetic
and MUMPS. On a platform without a `GetDP_jll` build, the finite-element backend
is unavailable.

The backend runs `GetDP_jll`'s GetDP through `GetDP_jll.getdp()`. A build of your own is
selected through `GetDP_jll`'s `getdp_path` preference. Set it in the project:

```julia
using Preferences, GetDP_jll
set_preferences!(GetDP_jll, "getdp_path" => "/opt/getdp/bin/getdp")
```

Restart Julia after setting the preference: JLLWrappers reads it when `GetDP_jll` is loaded.

In each GetDP process, `LBT_DEFAULT_LIBS` is set to the ILP64 and LP64 OpenBLAS libraries for
PETSc and MUMPS, also for a build selected through `GetDP_jll`'s `getdp_path` preference.

The executable path must be shorter than 256 bytes, a limit of the native path arguments.

## Finite-element formulation

A [`FEM`](@ref) formulation contains the constitutive relations of a finite-element
computation. Its keywords are:

| Keyword | Default | Meaning |
| --- | --- | --- |
| `insulation_admittance` | `:lossless` | admittivity relation for insulator layers |
| `semicon_admittance` | `:lossless` | admittivity relation for semicon layers |
| `resistivity` | `:linear` | conductor resistivity relation |
| `earth_properties` | `:constant` | relation for the frequency-dependent properties of each earth layer |
| `equivalent_earth` | `:bottommost` | homogeneous equivalent earth model of the layers below the air |
| `modes` | `()` | formula for the tracking of the modes from one frequency to the next |
| `Γ` | `()` | longitudinal wavenumber in 1/m: one value, or the propagation constant of a medium |
| `bundle` | `true` | merge the conductors that share a positive connection index |
| `kron` | `true` | remove the conductors of connection index zero |
| `transposition` | `false` | apply the ideal cyclic transposition |

Since the trait [`backend`](@ref) of [`FEM`](@ref) is [`GmshBackend`](@ref), the call
`compute(problem, FEM())` runs the extension.

## Field equations

In the finite-element model, the fields of the cross-section are solved with the dependence
``e^{\mathrm{j}\omega t - \Gamma z}``, where ``z`` is the axial coordinate, ``x`` and ``y``
are the horizontal and vertical coordinates of the cross-section, and the interface between
air and earth lies at ``y = 0``. Each region has the admittivity
``\hat{y} = \sigma + \mathrm{j}\omega\varepsilon`` and the reluctivity ``\nu = 1/\mu``. A
conductor has the admittivity
``\hat{y} = 1/\rho(\theta) + \mathrm{j}\omega\varepsilon_0\varepsilon_r``, with
``\rho(\theta)`` from the resistivity relation at the operating temperature, and a
dielectric the admittivity of its relation. The air and the earth have the admittivity
``\hat{y} = 1/\rho + \mathrm{j}\omega\varepsilon_0\varepsilon_r`` from the relation of the
slot `earth_properties`. Each region has the permeability ``\mu = \mu_0\mu_r`` and the
impedivity ``\hat{z} = \mathrm{j}\omega\mu``.

The native files include one file for each constitutive relation of a material, named after
its formula. In that file, the relation is evaluated from the properties of the material,
the temperature and the frequency. ``\hat{y}`` and ``\mu`` of the air and of the equivalent
earth are computed in the native files from the conductivity, the relative permittivity and
the relative permeability of each.

The fields are expressed by the axial potential ``a`` and the normalized transverse field
``\mathbf e``. With the potentials ``A_z``,
``\mathbf A_t = \Gamma\mathbf b/(\mathrm{j}\omega)`` and ``\phi = \Gamma v`` of the formulation
of [Ciuprina2024](@cite), they are ``a = A_z - \Gamma^2 v/(\mathrm{j}\omega)`` and
``\mathbf e = \mathbf b + \nabla_t v``, and

```math
\mathbf E_t = -\Gamma\mathbf e, \qquad
E_z = -\mathrm{j}\omega a, \qquad
\mathbf B_t = \nabla_t \times (a\hat{\mathbf z})
    - \frac{\Gamma^2}{\mathrm{j}\omega}\hat{\mathbf z} \times \mathbf e.
```

In this normalization, every ``\Gamma^2`` term is retained, no term is divided by ``\Gamma``,
and the limit ``\Gamma = 0`` is regular.

Outside the metal, the field equations are the axial component of Ampère's law and its
transverse component divided by ``-\Gamma/(\mathrm{j}\omega)``:

```math
\begin{aligned}
-\nabla_t \cdot (\nu\nabla_t a) - \frac{\Gamma^2}{\mathrm{j}\omega}\nabla_t \cdot (\nu\mathbf e)
    + \mathrm{j}\omega\hat{y} a &= 0, \\
\nabla_t \times (\nu\nabla_t \times \mathbf e)
    + (\mathrm{j}\omega\hat{y} - \Gamma^2\nu)\mathbf e
    - \mathrm{j}\omega\nu\nabla_t a &= 0.
\end{aligned}
```

The divergence of the second equation, with the first, gives the continuity of the current
divided by ``\Gamma``,

```math
\nabla_t \cdot (\hat{y}\mathbf e) - \mathrm{j}\omega\hat{y} a = 0,
```

which the formulation does not impose as a separate equation.

In the metal of terminal ``k``, the axial field is ``E_z = -\mathrm{j}\omega a - U_k``, with
one unknown ``U_k`` per terminal, the axial drive of the terminal, and the axial equation holds
with the total current

```math
\int_{\Omega_k} \hat{y} E_z \, \mathrm{d}\Omega = I_k.
```

The transverse field is solved outside the metal only. The contour of each terminal is an
equipotential electrode at the floating potential ``V_k``, with ``\mathbf e \times \mathbf n
= 0``. The transverse equation, tested with the potential of the terminal, and the axial
current of the terminal give its outward leakage current per unit length, ``\Gamma I_k``: the
imposed axial current is the only excitation. The outer boundary of the perfectly matched
layer has ``a = 0``, ``\mathbf e \times \mathbf n = 0`` and ``v = 0``.

GetDP [Dular1998](@cite) solves the Galerkin form of these equations by the direct solver
MUMPS. The elements are of the second order and follow the curved outlines of the geometry.
The potential ``a`` has nodal functions of the second order. Where a cable lies in the earth,
it also has the hierarchical functions of the third order in the earth outside the charge
patches defined below, where the wave of the cable accumulates its phase.

The transverse field has two representations, each in its media. The earth conducts, and there
the edge functions represent the whole field ``\mathbf e``, the gradient ``\nabla_t v``
included. They are the edge functions of the first order, the interior functions of each
element that complete its curl to the first order, and the gradients of the hierarchical nodal
functions of the orders of ``a``. In the air, in the dielectrics of the cables and in a charge
patch of the earth around each buried cable, the field is
``\mathbf e = \mathbf b + \nabla_t v``. The nodal functions of ``v``, of the second order, give
the gradient, with one coefficient ``V_k`` for all the metal of terminal ``k`` and ``v = 0`` on
the boundary curves of these media with the earth. A tree gauge [Albanese1988](@cite) removes
the gradients from the edge functions of ``\mathbf b``. The tree is built first on these
boundary curves and on the contours of the terminals. The hierarchical functions are those of
GetDP [Geuzaine2001](@cite).

The charge patch of a buried cable of radius ``r`` is the part of the earth inside the circle
of radius ``\sqrt{r(r + c)}`` around it, where ``c`` is the smaller of ``1/a_e`` and half the
clear distance ``g`` from the cable to the interface and to the other buried cables, and
``a_e`` is the real part of the transverse wavenumber of the earth, defined under
[Domain and perfectly matched layers](@ref), with ``1/a_e`` omitted for ``a_e \leq 0``. The
outline of a patch has a point of the geometry where a measurement line crosses it, as
described under [Line parameters from the fields](@ref).

Cables can be declared in contact with each other and with the ground surface. Round cables in
contact can enclose a pocket of earth or air, as the three cables of a trefoil formation do.
The pocket joins the rest of the medium only at the points of contact. A current through such a
point has no path of finite width, and its computed value would depend on the size of the
elements there. In the finite-element model a film of the medium lies between the outlines. The
distance ``d_{ij}`` between the centers of two cables of outer radii ``r_i`` and ``r_j`` is at
least ``1.001\,(r_i + r_j)``, and the distance ``|y_i|`` of a center from the ground surface at
least ``1.001\,r_i``. Where the declared centers ``(x_i, y_i)`` are closer, all of them are
scaled by one factor about the point of the ground surface at their mean abscissa ``\bar x``:

```math
(x_i, y_i) \mapsto (\bar x + s\,(x_i - \bar x),\; s\,y_i), \qquad
s = 1.001 \max\left(\max_{i \neq j} \frac{r_i + r_j}{d_{ij}},\;
    \max_i \frac{r_i}{|y_i|}\right).
```

The cables keep their dimensions, and the coaxial computation takes the declared placements. At
low frequency, the current of a pocket passes through the films, and the ``\mathbf Y`` of cables
in contact depends on their thickness.

At a prescribed ``\Gamma = 0``, the axial equation contains no transverse unknown. The axial
system is then solved first, and the transverse system after it with ``a`` as its source. Each
of the two is complex symmetric. At a finite ``\Gamma``, the two equations are one system.

In each column ``j`` of the solution, ``I_j = 1`` A is imposed on terminal ``j`` and zero on
the other terminals.

## Correction of the charge

The functions of ``\mathbf e`` in the earth represent the gradient of the potential to the
first order, and to the second order where ``a`` has the functions of the third order. The
discrete field ``\mathbf e`` leaves a residual in the continuity of the current. After each
solve, the scalar ``p`` is computed from that residual: for every test function ``q``,

```math
\int \hat{y}\,\nabla_t p \cdot \nabla_t q \,\mathrm{d}\Omega
    + \int \hat{y}\kappa_m^2\, p\, q \,\mathrm{d}\Omega
= -\int \hat{y}\,\mathbf e \cdot \nabla_t q \,\mathrm{d}\Omega
    - \mathrm{j}\omega \int \hat{y}\, a\, q \,\mathrm{d}\Omega + \sum_k I_k q_k,
```

where the integrals extend over the media outside the metal,
``\kappa_m^2 = \hat{z}_m\hat{y}_m - \Gamma^2`` is the square of the transverse wavenumber of
the medium, and ``q_k`` is the value of ``q`` on terminal ``k``. The functions of ``p`` are
nodal and of the second order, with one coefficient ``D_k`` for all the metal of terminal ``k``
and ``p = 0`` on the outer boundary. The right-hand side is the weak form of
``\nabla_t \cdot (\hat{y}\mathbf e) - \mathrm{j}\omega\hat{y} a`` with the leakage of each terminal,
and it vanishes for the exact fields at every ``\Gamma``. The voltages of the terminals are
computed from the corrected field ``\mathbf e + \nabla_t p``.

## Line parameters from the fields

The voltage of terminal ``i`` divided by ``\Gamma`` is the integral of the corrected field
along a line ``\ell_i``, from the outer boundary of the bottom layer
to the metal of terminal ``i``. The line of a terminal in the air has a segment in each medium,
split at the interface. With the excitation of column ``j``,

```math
P_{ij} = \frac{1}{I_j} \int_{\ell_i} \left(\mathbf e + \nabla_t p\right)
    \cdot \mathrm{d}\boldsymbol\ell, \qquad
K_{ij} = -\frac{U_i}{I_j}, \qquad
Z_{ij} = K_{ij} + \Gamma^2 P_{ij}, \qquad
\mathbf Y = \mathbf P^{-1},
```

where ``U_i`` is the axial drive of terminal ``i`` in column ``j``, ``P`` is in Ω·m, ``K`` and
``Z`` in Ω/m, and ``Y`` in S/m. The potential
coefficients of the coaxial computation correspond to ``\mathrm{j}\omega P``. With
these starting points, the voltage reference is that of `:martins2026`, infinite depth for every
conductor. The matrices are then
reduced by bundling, Kron elimination and ideal transposition, as in the coaxial computation.

Outside the cables, the line ``\ell_i`` is the vertical through the middle of the outline of the
cable of terminal ``i``, up to the point ``A_i`` where it enters that cable. A conductor that floats in the field
of the earth is polarized by it, and the voltage between the conductor and a point under it
changes in the first order with the abscissa of that point. On the vertical through the center
of a round conductor that term vanishes, and the integral is the voltage that the theory of
thin wires gives the conductor.

The vertical runs from the outer boundary of the bottom layer to
the point where it enters a cable, and from each point where it leaves a cable to the next
point where it enters one. Inside the cables the line is the shortest chain of curves of the
cross-section from each point where it enters a cable to the point where it leaves it, and from
``A_i`` to the metal of the terminal. On the contour of a terminal ``\mathbf b`` vanishes and
``v`` and ``p`` each have one coefficient, so that the field has no component along the contour.
The chain crosses a metal from any point of its contour to any other.

The line is a chain of edges of the mesh. The layers have a column at the abscissa of each line,
and the points where a line enters and leaves a cable, crosses the outline of a charge patch and
crosses the interface are points of the geometry ([Mesh](@ref)).

With ``\mathbf e = \mathbf b + \nabla_t v``, where ``\mathbf b`` stands for the edge functions
of the field in every medium, the integral over a part of the line between the points ``A``
and ``B`` is

```math
\int_A^B \left(\mathbf e + \nabla_t p\right) \cdot \mathrm{d}\boldsymbol\ell
= (v + p)(B) - (v + p)(A) + \int_A^B \mathbf b \cdot \mathrm{d}\boldsymbol\ell.
```

The left side is integrated along the edges of the line. On an edge, the components along it of
``\mathbf b``, of ``\nabla_t v`` and of ``\nabla_t p`` are those of the functions of the edge
and of its nodes, the same in every element that shares the edge. In the coordinate
``u \in [-1, 1]`` of a second-order edge ``\mathbf x(u)``, the product
``\mathbf b \cdot \mathbf x'(u)`` is constant, and the products of the gradients are linear up to
the second order of ``v`` and ``p``. The gradients of the third order have a zero integral along
an edge, and the integrand leaves them out. At ``u = 0`` the tangent ``\mathbf x'`` is half the
vector between the ends of the edge, for any position of its middle node. The rule of one point
at ``u = 0`` is then exact on a curved edge as on a straight one, and the integral is that of the
discrete field. Outside the cables ``\mathbf b`` has the voltage of the earth and, at high
frequency, of the air. Under the tree gauge, ``\mathbf b`` on an edge of the co-tree is the
circulation of the field around the loop that the edge closes in the tree, and that loop can
enclose the field of the earth. Across an insulation, the integral of ``\mathbf b`` is then a
part of the mutual voltages of the terminals. The readout replaces no part of the line, inside
the cables or outside them, by the difference of ``v + p`` between its ends.

The transverse wavenumbers of the two media can be given in a sample, as described under
[Domain and perfectly matched layers](@ref). The layers and the mesh of its run follow from
these wavenumbers and do not depend on ``\Gamma``. The Galerkin system of the field equations
is then ``\mathbf A = \mathbf A_0 + \Gamma^2\mathbf A_1``, and the excitation of a column does
not depend on ``\Gamma``. Such a run also solves for the derivative
``\mathbf x_j' = \partial\mathbf x_j/\partial\Gamma^2`` of the solution ``\mathbf x_j`` of each
column, with the factorization of that column:

```math
\left(\mathbf A_0 + \Gamma^2\mathbf A_1\right)\mathbf x_j' = -\mathbf A_1\mathbf x_j.
```

The derivative ``p'`` of the correction solves the equation of ``p`` with the derivatives of
the fields on its right-hand side and the additional source ``\hat{y} p``, the derivative of
its mass. A prime denotes a quantity evaluated with ``\mathbf x_j'`` and ``p'`` in place of
``\mathbf x_j`` and ``p``. The
derivatives of the matrices of the terminals at fixed transverse wavenumbers are

```math
\frac{\partial K_{ij}}{\partial\Gamma^2} = -\frac{U_i'}{I_j}, \qquad
\frac{\partial P_{ij}}{\partial\Gamma^2} = P_{ij}', \qquad
\frac{\partial Z_{ij}}{\partial\Gamma^2} =
    \frac{\partial K_{ij}}{\partial\Gamma^2} + P_{ij} + \Gamma^2 P_{ij}',
```

where ``\partial Z/\partial\Gamma^2`` is in Ω·m and ``\partial P/\partial\Gamma^2`` in Ω·m³.

## Selections of a solve

One formulation covers the quasi-static and the full-wave regimes, and the native files select
the following from the sample, the materials and the geometry:

| Selection | Criterion | Control |
| :-- | :-- | :-- |
| The axial system, then the transverse system, each complex symmetric | ``\Gamma = 0`` prescribed | `Γ` of the formulation |
| One system of the axial and transverse unknowns | finite ``\Gamma``, or a sample with its transverse wavenumbers | `Γ`, `modes` |
| Third-order functions of ``a`` in the earth | a cable lies in the earth | none |
| Waves of the air resolved in the layers and in the mesh of the air | a cable in the air, a buried cable within ``6/a_e`` of the interface, or ``a_e = 0`` | none |
| One stretch for each half of a side layer | arguments of ``\kappa_a`` and ``\kappa_e`` more than about 168.5° apart | none |
| Boundary layer extruded from the contour of a conductor without patches | skin depth below the width of the conductor | `ConductorSkinDepths`, `ConductorSkinDepthElements` |
| Rows of triangles in the earth under the interface | ``h_{w,e} < h_{r,e}`` and ``b \geq 2 h_{w,e}`` | none |

The sections below define each criterion.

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

In each layer, the normal coordinate is stretched by

```math
s_d(u) = 1 + A_d e^{-\mathrm{j}\varphi_d} \frac{u^3}{1 - u},
```

where ``u`` is the normalized depth in the layer, ``(|x - x_c| - D)/L_d`` on the sides and
``(|y| - D)/L_d`` at the top and bottom. The stretched coordinate

```math
\tilde x_d(u) = D + L_d\left(u + A_d e^{-\mathrm{j}\varphi_d} G(u)\right), \qquad
G(u) = -\ln(1 - u) - u - \frac{u^2}{2} - \frac{u^3}{3},
```

grows without bound toward the outer wall ``u = 1``, so that the whole exterior is mapped into
the layer. The stretch is an unbounded absorbing function [Bermudez2007](@cite).
The stretches are applied to the materials as ``\nu\mathbf T^{-1}`` and ``\hat{y}\mathbf T`` in the
transverse terms and as ``\hat{y} s_x s_y`` in the axial terms, with
``\mathbf T = \operatorname{diag}(s_y/s_x, s_x/s_y, s_x s_y)``. The set ``M_d`` of the media of
layer ``d`` contains both media for a side layer, the air for the top layer and the earth for the
bottom layer.

The field ``e^{-\kappa_m (\tilde x_d - D)}`` of medium ``m`` falls toward the wall as
``(1 - u)^{L_d A_d d_{m,d}}``, with the decay ``d_{m,d} = \operatorname{Re}(\kappa_m e^{-\mathrm{j}\varphi_d})``
of the medium along the layer. It vanishes at the wall for any ``d_{m,d} > 0``, however small
``|\kappa_m|`` is. The direction and the strength of a layer are

```math
\varphi_d = \frac{1}{2}\left(\min_{m \in M_d}\min(0, \arg\kappa_m) + \max_{m \in M_d}\max(0, \arg\kappa_m)\right),
\qquad
A_d = \frac{T}{L_d \min_{m \in M_d} d_{m,d}}, \qquad
T = -\frac{\ln R}{2},
```

where ``R`` is `pml_reflection`. The direction bisects the arguments of the wavenumbers of the
layer's media and the real axis, along which a quasi-static field decays by its spreading. A
medium at the cutoff ``\kappa_m = 0`` has the argument zero and is left out of the minimum. The
strength is chosen so that the medium that decays slowest has the power ``T`` at the wall.

The side stretch is the same in both media, so that the media remain matched at the interface.
Where the two arguments spread over more than about 168.5°, a cosine of 0.1 at half the spread,
both waves cannot be absorbed by one stretch. Each half of a side layer, above and below the interface, then
has ``\varphi = \arg\kappa_m / 2`` and the strength ``T/(L_d d_{m,d})`` of its own medium.
The decay ``d_{m,d}`` must be positive in each medium of each layer, except at the cutoff.
Otherwise, Gmsh stops with an error when it reads the native parameters, before any mesh.

The transverse wavenumber ``\kappa_m`` of each medium can be given in a sample. In its run,
these wavenumbers are used in place of the rule above, with either sign of the square root.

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
determines the spacing of the nodes. Where a field decays slowly, the first rate determines it
toward the wall. The layer has

```math
N_d = \max\left(N_{\min,d}, \left\lceil \Phi_d(1) \right\rceil\right)
```

intervals, where ``\mathrm{PPW} = 10/m_h``,
``\mathrm{PPW}_m = 10 \operatorname{clamp}\left(\sqrt{0.1|\kappa_m|/a_m}, 1, 3\right)/(n_e m_h)`` for
``a_m > 0`` and ``30/(n_e m_h)`` otherwise, ``m_h`` is `mesh_size_factor`, and ``N_{\min,d}`` are the
overrides `PmlSideLayers`, `PmlTopLayers` and `PmlBottomLayers`. A second-order quadrangle
spans two intervals of the interpolation of the wave: ``n_e = 2`` in layers of quadrangles,
the default of the override `PmlQuadrangles`, and ``n_e = 1`` in layers of triangles. The field of the air is excited
where a cable lies in the air, where the exterior of a buried cable lies within ``6/a_e`` of the
interface, and for ``a_e = 0``. Only then does the air contribute to the integral. The first rate
of a medium that does not contribute includes its spreading alone, with
``|\kappa_m| = 0``. Its weight ``w_m`` includes the decay of its wave, so that the integral is
finite at the wall. In a run whose sample
contains the transverse wavenumbers, the air is also excited for ``a_e < 0``, where the field does not decay in the earth.
Such a run meshes a layer with at most 300 intervals, and warns with the requested count when
``N_d`` is larger. In a split side layer, each half of the side has its own stretch in the
integral.

The physical regions are meshed with triangles and the layers with quadrangles
[Geuzaine2009](@cite). The elements are of the second order: their midside nodes lie on the
curves of the geometry, and an edge has two intervals between nodes. With the
resolution radius ``R_r = \max(R_l, L)``, the bulk size ``h_b``, the wave size
``h_{w,m}`` and the decay radius ``r_{d,m}`` of each medium are

```math
h_b = \frac{m_h R_r}{10}, \qquad
h_{w,m} = \min\left(h_b, \frac{m_h}{2 |\kappa_m|}\right), \qquad
r_{d,m} = \min\left(2 R_r, \frac{6}{a_m}\right),
```

where ``6/a_m`` is omitted for ``a_m \leq 0``. The remote size ``h_{r,m}`` of a medium is
``h_b``, or its wave size in a domain within its decay radius. In a lossy earth, the exterior
size grows with the distance ``d`` from the cables as
``h(d) = \min(h_{r,e}, h_{w,e} e^{a_e d / 2})``. In an earth with ``a_e \leq 0``, and in the
air where its field is excited, the size is ``h_{w,m}`` for ``d \leq r_{d,m}`` and grows
linearly to ``h_{r,m}`` at ``d = 2 r_{d,m}``. In the air, and in an earth without the band
defined below, ``d`` is the smaller of the distance from the cables and the distance from the
segments of the interface at ``|x - x_i| \leq m_I (|y_i| + r_i)``, one for each cable ``i`` of
radius ``r_i`` centered at ``(x_i, y_i)``, where ``m_I`` is the override
`InterfaceRefinementFactor`. The field of a buried cable decays as ``e^{-a_e (d_1 + d_2)}``
along its paths to the interface, to the measurement line of each terminal and to each other
buried cable, where ``d_1`` is the distance to the center of the cable and ``d_2`` the distance
to the other object. For each such pair, the size is also at most

```math
h(d_1, d_2) = \min\left(h_{r,e},
    h_{w,e} \exp\frac{a_e \max(0, d_1 + d_2 - \rho)}{2 o}\right),
```

where ``o`` is the order of the functions of ``a`` and ``\rho`` the resolved length of the
pair. It is the separation of the two, and at most the radius of each cable of the pair plus
``\ln(\tau/2^{-52})/a_e``, the distance at which the field has fallen from the tolerance
``\tau`` of `ConductorGeometryTolerance` to the rounding of double precision. For the interface,
that distance is halved when no cable lies in the air.

In the earth of a buried cable outside the charge patches, where ``a`` has the functions of the
third order, the wave size is

```math
h_{3,e} = \min\left(h_{r,e}, \max\left(h_{w,e},
    \frac{\left(140\,(|\kappa_e| h_{w,e})^4\right)^{1/6}}{|\kappa_e|}\right)\right),
```

at which the dispersion error of the third order, ``(|\kappa| h)^6/201600``, equals that of the
second order, ``(|\kappa| h)^4/1440``, at ``h_{w,e}`` [Ainsworth2004](@cite).

Under the interface, a band of the earth of depth ``b`` has rows of triangles whose heights grow
from at most ``h_{w,e}`` by the ratio ``r = e^{B/4}``. Each row has the nodes of the interface
above it, so that the elements are as long along the interface as the edges of the interface.
The ``N = \lceil \ln(1 + b (r - 1)/h_{w,e}) / \ln r \rceil`` rows have the heights ``a r^k``,
``k = 0, \ldots, N - 1``, with ``a = b (r - 1)/(r^N - 1)``, or ``N = \lceil b/h_{w,e} \rceil``
rows of equal height for ``r = 1``. The depth of the band is
``b = \min(t_e, D - h_{r,e}, s/2)``, with ``t_e = \min(r_{d,e}, \frac{1}{2}\min_p(|y_p| - r_p - h_p))``
over the buried cables ``p``, ``h_p`` the size of the neighborhood of the cable, and ``s`` the
depth of the top of the shallowest charge patch. The budget ``B`` is the smaller of
``\max(0, a_e) h_{w,e}`` and, over the buried cables, ``\max(0, 2 a_e (|y_p| - r_p) + \ln 2^{-52})``,
with ``a_e`` in place of ``2 a_e`` when a cable lies in the air: the heights grow by the
attenuation that the path of a cable through the band has beyond the rounding of double
precision. Along the walls of the earth below the band, the size grows from the last row to
``h_{r,e}``. The band is used when ``h_{w,e} < h_{r,e}`` and ``b \geq 2 h_{w,e}``.

Around each cable of radius ``r`` at the distance ``\varrho`` from its center, the size in the
air and in the earth is also at most

```math
h(\varrho) = \theta \min(\max(\varrho, r), \varrho_n) + 0.2 m_h \max(0, \varrho - \varrho_n),
\qquad
\theta = \frac{2\pi}{\max(n_c/2, n_q, N_c)},
```

so that an element near the cable has the same radial and tangential width in the logarithm of
the radius, the coordinate of the potential of an isolated cable. ``N_c`` is the number of
elements of the outline of a cable whose outline is one circle of metal, ``n_c`` and ``n_q``
are the counts per turn defined below, and the near radius ``\varrho_n`` is the smallest of
``|y|``, ``1/|\kappa_m|`` of the medium of the cable and, for each other cable, ``r`` plus half
the clear distance to it. Where ``a`` has the functions of the third order, ``\theta`` and the
slope are raised to the power ``2/3``. The elements that the bound on the sagitta of an arc,
given below, adds to the outline resolve no variation of the field around the cable and are
not counted in ``N_c``. With ``N_o`` the number of all the elements of such an outline, the
size is also at most ``2\pi r/N_o + 0.2 m_h (\varrho - r)``: the medium grows from the
edge of the outline to its own angular width.

Before meshing, the number of triangles of each medium meshed at its remote size over the
domain is estimated in the native files, ``N = \frac{16}{\sqrt 3} 2 D^2 (h_{r,a}^{-2} + h_{r,e}^{-2})``. Where
``N`` exceeds `max_elements`, Gmsh does not write the mesh. The search of a mode then has no
evaluation at that point, and a computation without modes throws an error. Where ``a_m \leq 0``, the
field does not decay in the medium and its decay radius is ``2 R_r``. In a domain within that
radius, the wave size ``h_{w,m}`` is the remote size of the medium, and ``N`` grows as
``|\kappa_m|^2``.

Gmsh meshes the curves before the faces, from the size fields alone, and a curve takes the
smallest size of the fields on it. A curve has the smallest size ``h`` of the regions that it
bounds. A circular arc of radius ``R`` on the outline of a conductor has at least ``n_q`` elements
per turn, with ``n_q = 4\lceil(\pi/2)/\tau^{1/4}\rceil``, where ``\tau`` is the override
`ConductorGeometryTolerance`: the energy error of a second-order element of width ``h`` at the
radius ``r`` of a logarithmic potential is ``(h/r)^4``. On an arc next to the
air or the earth, ``n_q`` is multiplied by ``\sqrt{1 + R|\kappa_m|}`` of that medium. At the
distance ``d`` from the curves of a region of size ``h``, any curve has at most the size
``h + 0.2 m_h d``. The outline of a wire that touches a thin layer has the size of that layer at the
contact, and grows from it.

Each region has a size ``h``, which its cross-section determines. It is ``m_h`` times ``r``
for a circle of radius ``r``, ``(r_o - r_i)/2`` for an annulus and ``\min(w, h_\square)/2``
for a rectangle of width ``w`` and height ``h_\square``. A sector of radii ``r_i`` and ``r_o``
and angle ``\varphi`` has the size of the rectangle of width ``r_o - r_i`` and height
``\varphi (r_o + r_i)/2``. An ellipse has the size ``m_h r``, where ``r`` is half its distance
across. A polygon or arc polygon has the size ``m_h d/2``, where ``d`` is its distance across. A
region between two outlines, such as a layer, has the size ``m_h`` times half its thickness,
which is its area over the mean length of its two outlines. The filler around several parts has
the size of its container.

A passive region has its size ``h`` in its faces. Outside a cable, the size grows from the size
``h`` of its outermost region by ``0.2 m_h`` per unit of distance from its outline.

The parallel of an ellipse is a spline through points at equal steps of the angle of its
normal. The spline has
``n_c = 12 \cdot 2^{\max(0, \lceil \log_2(\sqrt{2\pi^2/(3\tau)}/12) \rceil)}`` intervals per
turn, which bound the relative error of the area of a circle of straight segments by ``\tau``,
and at least two in each quarter of the ellipse.

In a conductor, the width ``w`` of a circle is its radius, that of an ellipse half its distance
across the metal, and that of an annulus or a layer around another outline its thickness. For
sectors, rectangles, polygons and arc polygons, ``w`` is the distance across the metal, except
for a pressed wire, described below. The skin depth ``\delta`` and the phase rate ``\beta`` follow from
``\sqrt{\hat{z}\hat{y}} = 1/\delta + \mathrm{j}\beta``. A boundary layer of
elements along the contour of the conductor, of depth ``e`` and ``N`` intervals growing by
the ratio ``g``, starts at the first size ``h_1``:

```math
e = \min(n_s\delta, f w), \qquad
N = \left\lceil \frac{\ln\left(1 + (g - 1) e / h_1^\ast\right)}{\ln g} \right\rceil, \qquad
h_1 = \frac{e (g - 1)}{g^N - 1}, \qquad
h_1^\ast = \min\left(\frac{2 m_h\delta}{n_\delta}, \frac{2 m_h w}{n_t}\right),
```

where ``n_s``, ``n_\delta``, ``g`` and, for an annulus or a layer around another outline,
``n_t`` are the overrides `ConductorSkinDepths`, `ConductorSkinDepthElements`,
`ConductorMeshGrowth` and `ConductorThicknessElements`. For every other outline, ``n_t = 5``.
The factors 2 are the two intervals between nodes of a second-order element. A conductor with
patches has ``m_h w/n_t`` in place of ``2 m_h w/n_t``, the divisions of its patches. A circle,
an ellipse, an annulus or a layer has the boundary layer when its width ``w`` exceeds
``\delta``. Gmsh extrudes it inward from the contour. For circles and ellipses ``f = 0.5``, and
for annuli and layers ``f = 0.45``.

An element of the first layer on a circular arc of the contour has that arc as an edge, and the
edges of the layers beneath it are chords. Over the height ``h_1`` of that element, the
Jacobian of its second-order map varies by ``1 + 2s/h_1``, where ``s = R(\pi/n)^2/2`` is the
sagitta of the arc of radius ``R`` with ``n`` elements per turn. A circular arc of a conductor
with the boundary layer, extruded or in the patches described below, has at least
``\pi\sqrt{R/(2h_1)}`` elements per turn, for which ``s \leq h_1``.

Two arcs that leave a tangent contact on the same side enclose a cusp, as the outlines of two
round wires that touch. The element at the tip of the cusp has an edge on each arc. A
second-order edge of span ``\theta`` leaves the tangent of the contact by only
``\theta^3/32``. Between two such edges the corner of the element has almost no opening, and
the rounding of the coordinates can invert it. A chord of the span ``\theta`` leaves the
tangent by ``\theta/2``. To keep the corner open, each arc ends at the contact in a chord. The
chords of a contact have one length,

```math
s = \min\left(\frac{2\pi r}{n_c}, h\right),
```

where ``r`` is the radius of the smallest circle that has the contact and ``h`` the smallest
size of the regions with an arc at the cusp. Where a round wire lies on a thin layer, Gmsh can
fail to extrude the boundary layer of the wire from chords longer than ``h``. The part of an arc
between two contacts or corners is divided equally where it is shorter than its chords and one
more.

Beside the tip, an element has an edge on the arc of one circle and a corner on the other. At the
distance ``d`` from the contact of circles of the radii ``r < R``, the gap between them is
``g = \frac{d^2}{2}\left(\frac{1}{r} \pm \frac{1}{R}\right)``, with the minus where one lies
inside the other. The element is valid for an edge of the arc of ``r`` shorter than
``\sqrt{2 r g} = d\sqrt{1 \pm r/R}``. A chord has two edges, and beyond it any curve has at most
the size ``d/2``. That is within the limit for circles that touch from outside and, where one
lies inside the other, for ``r/R \leq 3/4``. For circles closer in radius, the elements beside
the contact rely on the optimization of the high-order nodes by Gmsh.

A point of the geometry divides a circle where an arc of another circle touches or crosses it,
and each such point is a node of the mesh. Where an outline draws only a part of a circle, as
that of a round wire pressed into a sector, the rest of the circle divides no other one.
A point of a circle that lies on a straight side divides the side in the two regions that it
separates.

Ellipses have no patches.

A round wire pressed into a sector or another outline has the width and the sizes of the round
wire before pressing. Its outline has corners and shares faces with the wires beside it. Gmsh
cannot extrude the boundary layer from such an outline, and patches do not fit its short faces.
When its width ``w`` exceeds ``\delta``, the size inside it grows with the distance ``d`` to
the skin of its terminal as ``\min(h_i, h_1^\ast + (g - 1) d)``, where ``h_i`` is the size of
the interior of a conductor, given below.

The skin consists of the curves between the metal of the terminal and the materials around it.
It excludes the faces between two wires of the terminal and the outlines of the voids that its
metal encloses, in which no current flows. The size starts from ``h_1^\ast`` on the skin and
ends at ``h_i``. Each curve of the skin has at most the size ``h_1^\ast``. The other curves of
the wire have the size inside it.

In sectors, rectangles, polygons and arc polygons other than pressed wires, the boundary layer
consists of four-sided patches of depth ``e = 0.45 w``, used at every frequency. Each curve of
each path of the contour bounds one patch with the piece of its parallel inside the metal. A
straight line joins each junction of the contour to the junction of the parallels. These lines have the ``N``
intervals of the layer, which grow by the ratio ``g`` from the contour.
Gmsh meshes a patch from equal counts on its opposite sides, so a curve of such a contour, of
length ``L`` and size ``h_s``, has ``\lceil L/h_s \rceil`` equal intervals.

Each arc parallel is cut at the junction angles of its outline, and where the outline and the
parallel have as many pieces, a piece of the parallel has the interval count and grading of its
outline piece. Otherwise the parallel has as many intervals as its
outline. Its pieces share those intervals in proportion to their lengths. An outline with a
corner whose interior angle exceeds ``\pi`` has no boundary layer, and the computation stops with an
error.

When a conducting region has patches and ``\delta < w``, a vertex is identified by each
straight line between junctions that exceeds the depth of the patches. Let ``h_1`` be the
smallest first layer at the vertices of a curve of the contour. Where ``h_1`` is below the
uniform spacing of the curve, the curve is graded from ``h_1`` to that spacing. The grading is
a Bump for two vertices and a Progression for one. At the distance ``d`` from a vertex the
curve has at most the size ``h_1 + d/2``, so the spacing is at most ``h_1 + L/8`` for a Bump
and ``(2h_1 + L)/3`` for a Progression. The ends of a chord are such vertices, with ``s/2`` in
place of ``h_1``. Outside the region, the size grows from each vertex of the patches with
distance ``d`` as ``\min(h_b, h_1 + 0.2 m_h d)``.

The interior of a conductor, inside the parallels where it has patches, has the size
``h_i = \min(2h, 2 m_h w / n_t)``, with ``m_h w/n_t`` for a conductor with patches. That size is at
most ``4\pi m_h / (12\beta)`` when ``w / \delta \leq n_s``.

The measurement lines are curves of the mesh. The outer layers and the band of the earth have a
column at the abscissa of each line, whose side is the line. Elsewhere a line is a curve
embedded in the earth, in a charge patch or in the air.

Gmsh meshes the curves before the faces, before the sizes that the faces give their curves
are known. A curve of a line has the smallest of the sizes of the faces next to it, declared
from the same relations. In an earth of the third order, it keeps the wave size ``h_{w,e}``
of the second order and its growth. Below the band, the size of a curve at the depth ``d``
is also at most the height of a row continued, ``h_{w,e} + (r - 1) \min(d, b)``, growing by
``0.2 m_h`` per unit of depth below ``b``.

Inside the cables the curves of a line are curves of the cables. A hole of a passive region drawn
as faces floats in the face when no chain of holes in contact joins it to the outer outline of
the region. Such a hole gets a bridge when it encloses metal of a terminal absent from the joined
holes. The bridge is a segment embedded in the face, on the ray from the centroid of the outer
outline through the centroid of the hole, or straight down when the two coincide. It starts where
the ray leaves the hole and ends on the next curve of the region. The curves that a bridge ends
on are cut there.

## Modes

With a formula in the slot `modes`, `compute(problem, FEM(; modes = :fan2009))` returns a
[`PropagationParameters`](@ref) record, the description of the line by its modes. The loop that
follows the modes along the frequencies is the one of the coaxial formulation. The modal
condition is set by the option `Γ` of the formulation. Under a value or a medium, the line parameters are those of the
regular computation at that wavenumber, and the modes are the eigenpairs of
``\mathbf Y \mathbf Z``. Where `Γ` is `()`, the modal equation is solved for the ``\Gamma`` of
each mode. Both solutions are described in [Modal analysis](theory/modes.md).

Each evaluation of the modal matrix ``\mathbf M = \mathbf Z - \Gamma^2 \mathbf P`` of the
reduced matrices is one sample in the run directory of the computation. The longitudinal
wavenumber of the sample and the transverse wavenumber of the mode in each medium are passed to
the native files. The layers of the run follow from these transverse wavenumbers. The run also returns the
derivatives of the matrices with respect to ``\Gamma^2``.

The search of a mode steps by Newton's method on that derivative. Its step is then computed
from one run on one mesh, whereas a secant step is a difference between two meshes. The residue of a
mode is computed with the derivative at its root. The computation stores the output of each
run, and a point that the loop evaluates again is not run a second time. The residue is
then computed without another run.

A finite-element matrix is reproduced from one mesh to the next to fewer digits than the value
of a formula. A search cannot converge below that, and `rtol` defaults to ``10^{-5}`` here. A
solved ``\Gamma`` is accepted when the next step of the search is at most `rtol` times
``|\Gamma|`` and the relative residual of the modal equation is at most `rtol`. The distance of
``\Gamma^2`` from its predictor, which `step_rtol` limits, is relative to the distance of the
predictor from the nearer of the ``\gamma^2`` of the air and of the earth.

## Computation options

The keywords of `compute(problem, FEM(); kw...)` are the computation options of
[`GmshBackend`](@ref):

| Option | Default | Meaning |
| --- | --- | --- |
| `mesh_size_factor` | `1.0` | factor ``m_h`` of every native element size (larger values coarsen the mesh) |
| `domain_size_factor` | `2.0` | multiplier ``m_D`` of the earth sizing length for the half-width of the domain |
| `pml_reflection` | `1e-3` | nominal reflection ``R`` of the perfectly matched layer, in the open interval (0, 1) |
| `max_elements` | `10^7` | largest number of elements estimated in the native files for the mesh of a sample |
| `workers` | `clamp(Sys.CPU_THREADS ÷ 4, 1, 8)` | number of Gmsh and GetDP processes at once |
| `solver_threads` | `1` | number of BLAS and OpenMP threads of each GetDP process |
| `keep_run_directory` | `false` | whether to keep the run directory |
| `trace` | `false` | whether to keep the matrices `Z` in Ω/m and `P` in m/F by terminal, before the reductions, in the result |
| `gmsh_verbosity` | `2` | Gmsh's `-v` level, from 0 to 5 |
| `getdp_verbosity` | `2` | GetDP's `-v` level, from 0 to 5 |
| `overrides` | each at its default | native expert controls by native name |
| `max_evals` | `40` | largest number of evaluations of the modal matrix in one search |
| `rtol` | `1e-5` | largest step of the search at an accepted ``\Gamma``, relative to ``|\Gamma|``, and largest relative residual of the modal equation at an accepted mode |
| `step_rtol` | `0.25` | largest distance of a mode from its predictor in an accepted step |
| `max_halvings` | `4` | largest number of halvings of the step of a mode |

The last four are the controls of the loop of the modes. They are options of a formulation
with a formula in its slot `modes`. A computation without modes refuses them as unknown
options. With modes and `trace = true`, the field `trace` of the record stores the steps of
the loop by mode and frequency: `relative_step`, `evaluations`, `halvings` and `accepted`.

The factors must be finite and positive, and `workers` and `solver_threads` must be at
least 1. Each native control must lie inside its range. A value outside its range throws a
`DomainError`. The native controls accepted by `overrides` are:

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

`PetscPrealloc` is the number of entries that GetDP reserves for each row of the matrix. A
value below the number of entries of a row makes PETSc reallocate the matrix during the
assembly. At `0`, a solve with a finite or continued ``\Gamma`` reserves 150 entries, and a
solve at ``\Gamma = 0`` keeps the reserve of GetDP.

`PhysicalVolumeQuadrature` is the number of integration points of a triangle in the cables,
`VolumeQuadrature` that of a triangle in the air, in the earth and in layers of triangles, and
`PmlQuadrature` that of a quadrangle in the layers.

`MumpsOrdering`, `MumpsErrorAnalysis` and `MumpsRefinementMax` are the parameters ICNTL(7),
ICNTL(11) and ICNTL(10) of MUMPS: the ordering of the factorization, where `-1` keeps the
default of PETSc, the error analysis of each solution, and the largest number of steps of
iterative refinement. `MumpsBackwardErrorTolerance` is its parameter CNTL(2), the backward
error at which the refinement stops. With the error analysis, a warning reports a solution
whose backward error exceeds that tolerance.

## Run directory

Each computation writes its inputs and outputs under the current directory, in
`.linecablemodels/fem/<system id>/<yyyymmdd-HHMMSS>-<4 random characters>/`. The run directory
contains the native sources and the geometry under `input/`, the meshes under `mesh/`, the
matrices `results/Z.tsv` and `results/P.tsv`, the files of each sample under `results/jobs/`,
and the logs under `logs/`. A computation of the modes without a prescribed ``\Gamma`` also
writes the derivatives `results/dZ.tsv` and `results/dP.tsv`.

One mesh and one solve at a frequency and a longitudinal wavenumber form a sample. A
computation has one sample for each frequency. Without a prescribed ``\Gamma``, the modes are
computed from one sample at ``\Gamma = 0`` for each frequency and each halving, and one for
each evaluation of the modal matrix. The files of a sample have its number, as
`mesh/sample-0001.msh`.

With the default `keep_run_directory = false`, the run directory is removed after the result is built. With
`keep_run_directory = true`, the directory is kept and its path is logged. When a native
process fails, the run directory is kept, and the error message contains the sample, its
frequency and the log file with its last twenty lines.

`meshreport(path)` measures a kept mesh, where `path` is a file under `mesh/`. It returns
the number of connected parts and holes of the mesh, and the number of elements, the area
and the quality of each surface. For each physical group, keyed by its dimension and tag,
it returns the name, the entities and the measure.

## Example

The reference case `two_bare_wires` consists of two bare copper wires, buried at 1 m depth
with a horizontal spacing of 1 m, in a homogeneous earth of 0.1 Ω·m. This system is computed
below at three frequencies of its range.

Build the system and compute its line parameters:

```@example fem
using LineCableModels, Gmsh, GetDP_jll
copper = Material(:conductor, 1.7241e-8, 1, 0.999994, 20, 0.00393) # [Ω·m], [°C], [1/°C]
wire = build(CableDesign, "bare_wire",
    Terminal(:core, Solid(:core_metal, Circular(0.0425), copper))) # [m]
system = build(CableSystem, [wire, wire], [Placement(0.0, -1.0), Placement(1.0, -1.0)];
    connections = [[:core => 1], [:core => 2]], id = "two_bare_wires", line_length = 1.0)
frequencies = (10.0 .^ range(-1, 7; length = 101))[[1, 51, 101]] # [Hz]
problem = LineParametersProblem(system, homogeneous(rho = 0.1); frequencies) # [Ω·m]
result = compute(problem, FEM())
result.Z[1, 1, :] # [Ω/m]
```

Self admittance of the first wire at the three frequencies:

```@example fem
result.Y[1, 1, :] # [S/m]
```

## Reference systems

The finite-element results are compared with the analytical ones on the reference systems of
the test suite. The systems, their results and the deviations between the two formulations
are documented with the [reference results](https://github.com/Electa-Git/LineCableModels.jl/tree/main/test/references).

## Continuous integration

The finite-element test files mesh and solve the reference cases. They run when a change touches
the package, the reference cases or these test files. The workflows are in `.github/workflows/`:

- `FEM.yml` runs them on Linux, macOS and Windows, on a pull request that is not a draft, in the
  merge queue and on `main`.
- `FEM-intel.yml` runs them on Intel Mac, in the merge queue and on `main`. A push to a pull
  request does not start it, because the tests take twice the time there.
- `FEM-result.yml` restarts the jobs for which GitHub had no machine, up to three times, and
  reports the result as the commit status `Finite elements`.
- `CI.yml` runs the other test files.

## Uncertain inputs

For any number type of the problem, the backend computes the nominal problem, in which each
number is replaced by the `Float64` value of its nominal value, and returns a
`LineParameters{Float64}` without uncertainty. The propagation of uncertainties is performed
by the coaxial computation, as described in [Uncertainty quantification](uncertainty.md).
