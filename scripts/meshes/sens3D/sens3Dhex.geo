SetFactory("OpenCASCADE");

// =====================================================
// GEOMETRY PARAMETERS
// =====================================================

a  = 0.5;              // Specimen half-width and half-height
l0 = 0.015;            // Phase-field regularization length
h  = l0/4;             // Notch opening and target fine mesh size
lc = 0.05;             // Target coarse mesh size

t  = 0.1;              // Specimen thickness

// =====================================================
// MESH PARAMETERS
// =====================================================

// The 2D mesh is extruded through the thickness, and all
// elements are split into hexahedra at the end (all-hex
// subdivision), so all sizes are given at twice their
// final value.

nz     = 8;            // Final layers through thickness (even)
nzBase = nz/2;         // Layers before all-hex subdivision

// With nz = 8 the layer thickness t/nz lies between the
// fine and the coarse in-plane sizes, which keeps the
// hexahedra from becoming too flat or too thin.

hs  = 2*h;             // Fine size before subdivision
lcs = 2*lc;            // Coarse size before subdivision

// The coarse regions are unstructured. Their element size
// grows linearly with the distance from the fine region,
// by 'grad' per unit length (0.2: each element about 20%
// larger than its neighbour). Smaller values give smoother
// but larger meshes.

grad = 0.2;

nxFine = Ceil(a/hs);
nyFine = Ceil((a-h/2)/hs);

// =====================================================
// POINTS
// =====================================================
//
//       4--------------------------------3
//       |                                |
//       |         104: Coarse            |
//       |                                |
//       5---------------6---------------11  y = h/2
//             NOTCH     |  103: Fine     |
//       8---------------7---------------10  y = -h/2
//       |               |                |
//       | 101: Coarse   |  102: Fine     |
//       |               |                |
//       1---------------9----------------2
//
//      x=-a            x=0              x=a
//
// =====================================================

Point(1)  = {-a, -a,   0};
Point(2)  = { a, -a,   0};
Point(3)  = { a,  a,   0};
Point(4)  = {-a,  a,   0};

Point(5)  = {-a,  h/2, 0};
Point(6)  = { 0,  h/2, 0};
Point(7)  = { 0, -h/2, 0};
Point(8)  = {-a, -h/2, 0};

Point(9)  = { 0, -a,   0};
Point(10) = { a, -h/2, 0};
Point(11) = { a,  h/2, 0};

// =====================================================
// EXTERNAL BOUNDARY CURVES
// =====================================================

Line(1)  = {1,9};       // Bottom-left boundary
Line(2)  = {9,2};       // Bottom-right boundary
Line(3)  = {2,10};      // Lower-right boundary
Line(4)  = {10,11};     // Right central boundary
Line(5)  = {11,3};      // Upper-right boundary
Line(6)  = {3,4};       // Top boundary
Line(7)  = {4,5};       // Upper-left boundary
Line(8)  = {8,1};       // Lower-left boundary

// =====================================================
// NOTCH BOUNDARY CURVES
// =====================================================

Line(9)  = {5,6};       // Upper notch face
Line(10) = {6,7};       // Notch tip
Line(11) = {7,8};       // Lower notch face

// =====================================================
// INTERNAL PARTITION CURVES
// =====================================================

Line(12) = {9,7};       // Vertical fine-to-coarse interface
Line(13) = {7,10};      // Lower edge of central strip
Line(14) = {6,11};      // Horizontal fine-to-coarse interface

// =====================================================
// PLANE SURFACES
// =====================================================

// Lower-left coarse region

Curve Loop(101) = {1,12,11,8};
Plane Surface(101) = {101};

// Lower-right fine region

Curve Loop(102) = {2,3,-13,-12};
Plane Surface(102) = {102};

// Central fine strip including the notch tip

Curve Loop(103) = {13,4,-14,10};
Plane Surface(103) = {103};

// Upper coarse region

Curve Loop(104) = {14,5,6,7,9};
Plane Surface(104) = {104};

// =====================================================
// STRUCTURED MESH: FINE REGION
// =====================================================

// Uniform square elements of size h (after subdivision)
// where the crack propagates.

Transfinite Curve {2,13,14} = nxFine + 1;
Transfinite Curve {3,12}    = nyFine + 1;
Transfinite Curve {4,10}    = 2;

Transfinite Surface {102,103};
Recombine Surface {102,103};

// =====================================================
// UNSTRUCTURED MESH: COARSE REGIONS
// =====================================================

// Element size grows smoothly with the distance from the
// boundary of the fine region (curves 10, 12 and 14),
// from hs to lcs. A gradual size change keeps the
// recombined quads close to square.

Field[1] = Distance;
Field[1].CurvesList = {10,12,14};
Field[1].Sampling   = 400;

Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = hs;
Field[2].SizeMax = lcs;
Field[2].DistMin = 0;
Field[2].DistMax = (lcs-hs)/grad;

Background Field = 2;

// The field only acts on the 2D mesh at z = 0; the rest
// follows from the extrusion.

// Set all size options explicitly, so that user defaults
// (e.g. in ~/.gmsh-options) cannot change the mesh.

Mesh.MeshSizeMin    = hs;
Mesh.MeshSizeMax    = lcs;
Mesh.MeshSizeFactor = 1;

Mesh.MeshSizeFromPoints         = 0;
Mesh.MeshSizeFromCurvature      = 0;
Mesh.MeshSizeExtendFromBoundary = 0;

// =====================================================
// EXTRUDE INTO 3D
// =====================================================

// Extrude together to retain shared interfaces. The sweep
// gives hexahedra from quads and prisms from any remaining
// triangles; the subdivision below makes all of them hexes.

Extrude {0,0,t}
{
    Surface {101,102,103,104};
    Layers{nzBase};
    Recombine;
}

// =====================================================
// GENERATE ALL-HEXAHEDRAL MESH
// =====================================================

Mesh.Algorithm              = 8;    // Frontal-Delaunay for quads
Mesh.RecombineAll           = 1;    // Recombine triangles into quads
Mesh.RecombinationAlgorithm = 1;    // Blossom recombination
Mesh.RecombineMinimumQuality = 0.01;
Mesh.Smoothing              = 5;
Mesh.SubdivisionAlgorithm   = 2;    // Split all elements into hexes

// =====================================================
// PHYSICAL GROUPS
// =====================================================

// Allow for OpenCASCADE bounding-box tolerances.
eps = 1e-5;

bottom[] = Surface In BoundingBox {
    -a-eps,-a-eps,-eps,
    a+eps,-a+eps,t+eps
};

top[] = Surface In BoundingBox {
    -a-eps,a-eps,-eps,
    a+eps,a+eps,t+eps
};

left[] = Surface In BoundingBox {
    -a-eps,-a-eps,-eps,
    -a+eps,a+eps,t+eps
};

right[] = Surface In BoundingBox {
    a-eps,-a-eps,-eps,
    a+eps,a+eps,t+eps
};

notchUpper[] = Surface In BoundingBox {
    -a-eps,h/2-eps,-eps,
    eps,h/2+eps,t+eps
};

notchLower[] = Surface In BoundingBox {
    -a-eps,-h/2-eps,-eps,
    eps,-h/2+eps,t+eps
};

notchTip[] = Surface In BoundingBox {
    -eps,-h/2-eps,-eps,
    eps,h/2+eps,t+eps
};

front[] = Surface In BoundingBox {
    -a-eps,-a-eps,-eps,
    a+eps,a+eps,eps
};

back[] = Surface In BoundingBox {
    -a-eps,-a-eps,t-eps,
    a+eps,a+eps,t+eps
};

domain[] = Volume In BoundingBox {
    -a-eps,-a-eps,-eps,
    a+eps,a+eps,t+eps
};

Physical Surface("Bottom") = {bottom[]};
Physical Surface("Top") = {top[]};
Physical Surface("Left") = {left[]};
Physical Surface("Right") = {right[]};
Physical Surface("Front") = {front[]};
Physical Surface("Back") = {back[]};
Physical Surface("NotchUpper") = {notchUpper[]};
Physical Surface("NotchLower") = {notchLower[]};
Physical Surface("NotchTip") = {notchTip[]};

Physical Volume("Domain") = {domain[]};

// =====================================================
// MESH SETTINGS
// =====================================================

Mesh.ElementOrder = 1;          // HEX8 elements
Mesh.MshFileVersion = 2.2;
Mesh.Binary = 0;

// =====================================================
// GENERATE AND SAVE MESH
// =====================================================

Mesh 3;

Save "sens3Dhex.msh";
