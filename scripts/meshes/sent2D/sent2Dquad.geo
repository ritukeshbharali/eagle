SetFactory("OpenCASCADE");

// =====================================================
// GEOMETRY PARAMETERS
// =====================================================

a  = 0.5;              // Specimen half-width and half-height
l0 = 0.015;            // Phase-field regularization length
h  = l0/4;             // Notch opening and target fine mesh size
lc = 0.05;             // Target coarse mesh size

b  = 2*l0;             // Half-width of refined crack zone

// =====================================================
// MESH PARAMETERS
// =====================================================

// The mesh is built from triangles and quads that are
// split into four quads at the end (all-quad subdivision),
// so all sizes are given at twice their final value.

hs  = 2*h;             // Fine size before subdivision
lcs = 2*lc;            // Coarse size before subdivision

// The coarse regions are unstructured. Their element size
// grows linearly with the distance from the crack zone,
// by 'grad' per unit length (0.15: each element about 15%
// larger than its neighbour). Smaller values give smoother
// but larger meshes.

grad = 0.15;

nxFine = Ceil(a/hs);           // Along crack propagation direction
nyFine = Ceil((b-h/2)/hs);     // Across crack zone, above/below strip

// =====================================================
// POINTS
// =====================================================
//
//       13--------------------------------14
//       |                                 |
//       |          105: Coarse            |
//       |                                 |
//       |              11----------------10   y = b
//       |              |   104: Fine      |
//       12-------------9-----------------8    y = h/2
//              NOTCH   |   103: Fine      |
//        6-------------5-----------------7    y = -h/2
//       |              |   102: Fine      |
//       |              4-----------------3    y = -b
//       |                                 |
//       |          101: Coarse            |
//       |                                 |
//        1--------------------------------2
//
//       x=-a          x=0                x=a
//
// =====================================================

Point(1)  = {-a, -a,   0};
Point(2)  = { a, -a,   0};
Point(3)  = { a, -b,   0};
Point(4)  = { 0, -b,   0};
Point(5)  = { 0, -h/2, 0};
Point(6)  = {-a, -h/2, 0};

Point(7)  = { a, -h/2, 0};
Point(8)  = { a,  h/2, 0};
Point(9)  = { 0,  h/2, 0};

Point(10) = { a,  b,   0};
Point(11) = { 0,  b,   0};
Point(12) = {-a,  h/2, 0};
Point(13) = {-a,  a,   0};
Point(14) = { a,  a,   0};

// =====================================================
// CURVES
// =====================================================

// Lower coarse region

Line(1)  = {1,2};       // Bottom boundary
Line(2)  = {2,3};       // Lower-right boundary
Line(3)  = {3,4};       // Lower edge of crack zone
Line(4)  = {4,5};       // Lower crack zone interface at x = 0
Line(5)  = {5,6};       // Lower notch face
Line(6)  = {6,1};       // Lower-left boundary

// Crack zone

Line(7)  = {3,7};       // Right boundary, below strip
Line(8)  = {7,5};       // Lower edge of central strip
Line(9)  = {7,8};       // Right boundary, central strip
Line(10) = {8,9};       // Upper edge of central strip
Line(11) = {9,5};       // Notch tip

Line(12) = {8,10};      // Right boundary, above strip
Line(13) = {10,11};     // Upper edge of crack zone
Line(14) = {11,9};      // Upper crack zone interface at x = 0

// Upper coarse region

Line(15) = {12,9};      // Upper notch face
Line(16) = {10,14};     // Upper-right boundary
Line(17) = {14,13};     // Top boundary
Line(18) = {13,12};     // Upper-left boundary

// =====================================================
// PLANE SURFACES
// =====================================================

// Lower coarse region

cl = newcl; Curve Loop(cl) = {1,2,3,4,5,6};
Plane Surface(101) = {cl};

// Crack zone below the strip

cl = newcl; Curve Loop(cl) = {7,8,-4,-3};
Plane Surface(102) = {cl};

// Central strip ahead of the notch tip

cl = newcl; Curve Loop(cl) = {9,10,11,-8};
Plane Surface(103) = {cl};

// Crack zone above the strip

cl = newcl; Curve Loop(cl) = {12,13,14,-10};
Plane Surface(104) = {cl};

// Upper coarse region

cl = newcl; Curve Loop(cl) = {15,-14,-13,16,17,18};
Plane Surface(105) = {cl};

// =====================================================
// STRUCTURED MESH: CRACK ZONE
// =====================================================

// Uniform, nearly square elements of size h (after
// subdivision) along the crack path.

Transfinite Curve {3,8,10,13} = nxFine + 1;
Transfinite Curve {4,7,12,14} = nyFine + 1;
Transfinite Curve {9,11}      = 2;

Transfinite Surface {102,103,104};
Recombine Surface {102,103,104};

// =====================================================
// UNSTRUCTURED MESH: COARSE REGIONS
// =====================================================

// Element size grows smoothly with the distance from the
// crack zone (curves 3, 4, 13 and 14), from hs to lcs.
// A gradual size change keeps the recombined quads close
// to square.

Field[1] = Distance;
Field[1].CurvesList = {3,4,13,14};
Field[1].Sampling   = 400;

Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = hs;
Field[2].SizeMax = lcs;
Field[2].DistMin = 0;
Field[2].DistMax = (lcs-hs)/grad;

Background Field = 2;

// Set all size options explicitly, so that user defaults
// (e.g. in ~/.gmsh-options) cannot change the mesh.

Mesh.MeshSizeMin    = hs;
Mesh.MeshSizeMax    = lcs;
Mesh.MeshSizeFactor = 1;

Mesh.MeshSizeFromPoints         = 0;
Mesh.MeshSizeFromCurvature      = 0;
Mesh.MeshSizeExtendFromBoundary = 0;

// =====================================================
// GENERATE ALL-QUADRILATERAL MESH
// =====================================================

Mesh.Algorithm              = 8;    // Frontal-Delaunay for quads
Mesh.RecombineAll           = 1;    // Recombine triangles into quads
Mesh.RecombinationAlgorithm = 1;    // Blossom recombination
Mesh.RecombineMinimumQuality = 0.01;
Mesh.Smoothing              = 5;
Mesh.SubdivisionAlgorithm   = 1;    // Split all elements into quads

// =====================================================
// PHYSICAL GROUPS
// =====================================================

Physical Curve("Bottom") = {1};
Physical Curve("Top")    = {17};
Physical Curve("Left")   = {6,18};
Physical Curve("Right")  = {2,7,9,12,16};

Physical Curve("NotchUpper") = {15};
Physical Curve("NotchLower") = {5};
Physical Curve("NotchTip")   = {11};

Physical Surface("Domain") = {101:105};

// =====================================================
// MESH SETTINGS
// =====================================================

Mesh.ElementOrder = 1;          // QUAD4 elements
Mesh.MshFileVersion = 2.2;
Mesh.Binary = 0;

// =====================================================
// GENERATE AND SAVE MESH
// =====================================================

Mesh 2;

Save "sent2Dquad.msh";
