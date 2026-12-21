# Loads {#loads}

Distributed loads are models of their own, added to the `Multi` model
next to the finite element model. `SurfaceLoad` and `BodyLoad` derive
from ElementLoad and share these properties (`LineLoad` is described
at the end):

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `elements` | element group, as for the bulk model | — |
| `shape` | element shape, as for the bulk model (`type`, `intScheme`) | — |
| `axisymmetric` | 2D only: y is the radius, the load is for the full ring | false |

The loads are functions, as in jive's `Load` model: a number or an
expression of the step number `i`, the time `t` and, where stated, the
coordinates `x`, `y` (`z`). The external force is the total load at the
current time, so a growing load is written as for example `"10.0 * t"`.
Loads act on the reference configuration (no follower loads).

## Surface load {#surface_load}

`SurfaceLoad` (SurfaceLoad) applies a traction on the element faces (3D)
or edges (2D) whose nodes all lie in `nodeGroup`; faces shared by two
elements of the group are not loaded.

  t = − p n + τ s + t_g

| Property | Meaning |
|:---------|:--------|
| `nodeGroup` | node group of the loaded surface |
| `pressure` | p, normal to the face; positive pushes into the body. Function of `i`, `t`, `x`, `y` (`z`) |
| `shear` | τ along the tangent s. 2D: s = (−n_y, n_x), counterclockwise around the body |
| `shearDir` | 3D only, needed with `shear`: direction of s, projected on the face |
| `traction` | t_g, global components, one function per direction |

At least one of `pressure`, `shear` and `traction` is needed; they add
up.

```
pressure = "SurfaceLoad"
{
  elements     = "DomainElems";
  nodeGroup    = "InnerNodes";
  shape        = { type = "Quad4"; intScheme = "Gauss2*Gauss2"; };
  pressure     = "100.0 * t";
  axisymmetric = true;
};
```

## Body load {#body_load}

`BodyLoad` (BodyLoad) applies gravity and centrifugal forces,
b = ρ (g + ω² r_⊥), with ρ the density of the material.

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `material` | the material block of the bulk model: gives `rho` (> 0) and `state` | — |
| `gravity` | acceleration vector, one number per direction | none |
| `omega` | angular velocity: function of `i`, `t` | none |
| `center` | point on the rotation axis | origin |
| `axis` | 3D: direction of the rotation axis | [0, 0, 1] |

The rotation axis is the z axis through `center` in 2D, and the symmetry
(x) axis for an axisymmetric material, for which gravity must be along
x. The centrifugal force uses the reference configuration (no spin
softening or Coriolis terms).

```
gravity = "BodyLoad"
{
  elements = "DomainElems";
  shape    = bulk.shape;
  material = bulk.material;     // same material as the bulk model
  gravity  = [ 0.0, -9810.0 ];
};
```

The demo `demo/research/solidmech/smallstrain/elasticity/gravityDam` uses both load models.

## LineLoad {#lineload}

`LineLoad` (LineLoad) is not an ElementLoad: it integrates a constant
load per DOF type over a group of boundary elements (line elements in
2D) with a boundary shape (`BLine2`, `BLine3`, ...). `loads` holds one
value per DOF type of the DOF space, in the order in which the types
were added (for `SaturatedPorousFracture` in 2D: `ux`, `uy`, `p`,
`phi`), so it can load any field, for example a fluid flux on `p`. It
must come after the finite element model. Wrap it in a jive
`LoadScale` model to scale it.

```
force = "LoadScale"
{
  model =
  {
    type     = "LineLoad";
    elements = "InternalElems";
    loads    = [0.0, 0.0, 1.e-2, 0.0];   // ux, uy, p, phi
    shape    = { type = "BLine2"; shapeFuncs = { type = "Linear"; }; intScheme = "Gauss1"; };
  };
};
```

| Property | Meaning | Default |
|:---------|:--------|:--------|
| `loads` | load per DOF type | — |
| `dtimeMult` | multiply the load by the time step `dtime` (changed by XActions::SET_STEP_SIZE) | false |
| `dtime` | initial time step | 1 |

