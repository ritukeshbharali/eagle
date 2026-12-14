SetFactory("OpenCASCADE");

// =====================================================
// GEOMETRY PARAMETERS
// =====================================================

L  = 450;              // Beam length
H  = 100;              // Beam height
t  = 50;               // Beam thickness

xc = L/2;              // Notch centre (mid-span)
wn = 2.5;              // Notch half-width
d  = 50;               // Notch depth

tp = 0.5;              // Loading plate thickness (plate width = notch width)

l0 = 5;                // Phase-field regularization length
h  = l0/5;             // Target fine mesh size
lc = 25;               // Target coarse mesh size

b  = l0;               // Half-width of refined crack zone

// =====================================================
// MESH PARAMETERS
// =====================================================

// The 2D mesh is extruded through the thickness, and all
// elements are split into hexahedra at the end (all-hex
// subdivision), so all sizes are given at twice their
// final value.

nz     = 18;           // Final layers through thickness (even)
nzBase = nz/2;         // Layers before all-hex subdivision

// With nz = 18 the layer thickness t/nz lies between the
// fine and the coarse in-plane sizes, which keeps the
// hexahedra from becoming too flat or too thin.

hs  = 2*h;             // Fine size before subdivision
lcs = 2*lc;            // Coarse size before subdivision

// The coarse regions are unstructured. Their element size
// grows linearly with the distance from the crack zone,
// by 'grad' per unit length (0.15: each element about 15%
// larger than its neighbour). Smaller values give smoother
// but larger meshes.

grad = 0.15;

nxSide  = Ceil((b-wn)/hs);     // Crack zone beside the notch
nxNotch = Ceil(2*wn/hs);       // Crack zone above the notch tip
nyNotch = Ceil(d/hs);          // Along the notch faces
nyFine  = Ceil((H-d)/hs);      // Between notch tip and load

// =====================================================
// POINTS
// =====================================================
//
//                                 13--12
//                                 |108|
//      16--------------------15---14--11---10-------------------9   y = H
//      |                     |    |   |    |                    |
//      |                     |103 |104|105 |                    |
//      |                     |Fine|   |Fine|                    |
//      |        101:         17---4---5----18       107:        |   y = d
//      |       Coarse        |    |   |    |       Coarse       |
//      |                     |102 |NOTCH106|                    |
//      |                     |Fine|   |Fine|                    |
//      1---------------------2----3   6----7--------------------8   y = 0
//
//     x=0                 x=xc-b xc-wn xc+wn xc+b              x=L
//
// =====================================================

Point(1)  = { 0,     0,    0};
Point(2)  = { xc-b,  0,    0};
Point(3)  = { xc-wn, 0,    0};
Point(4)  = { xc-wn, d,    0};
Point(5)  = { xc+wn, d,    0};
Point(6)  = { xc+wn, 0,    0};
Point(7)  = { xc+b,  0,    0};
Point(8)  = { L,     0,    0};
Point(9)  = { L,     H,    0};
Point(10) = { xc+b,  H,    0};
Point(11) = { xc+wn, H,    0};
Point(12) = { xc+wn, H+tp, 0};
Point(13) = { xc-wn, H+tp, 0};
Point(14) = { xc-wn, H,    0};
Point(15) = { xc-b,  H,    0};
Point(16) = { 0,     H,    0};

Point(17) = { xc-b,  d,    0};
Point(18) = { xc+b,  d,    0};

// =====================================================
// EXTERNAL BOUNDARY CURVES
// =====================================================

Line(1)  = {1,2};       // Bottom, left coarse part
Line(2)  = {2,3};       // Bottom, left of notch
Line(3)  = {6,7};       // Bottom, right of notch
Line(4)  = {7,8};       // Bottom, right coarse part
Line(5)  = {8,9};       // Right boundary
Line(6)  = {16,15};     // Top, left coarse part
Line(7)  = {15,14};     // Top, left of loading plate
Line(8)  = {11,10};     // Top, right of loading plate
Line(9)  = {10,9};      // Top, right coarse part
Line(10) = {1,16};      // Left boundary

// =====================================================
// NOTCH BOUNDARY CURVES
// =====================================================

Line(11) = {3,4};       // Left notch face
Line(12) = {4,5};       // Notch tip
Line(13) = {6,5};       // Right notch face

// =====================================================
// LOADING PLATE CURVES
// =====================================================

Line(14) = {14,13};     // Left side of loading plate
Line(15) = {13,12};     // Top of loading plate (load)
Line(16) = {11,12};     // Right side of loading plate

// =====================================================
// INTERNAL PARTITION CURVES
// =====================================================

Line(17) = {2,17};      // Left fine-to-coarse interface, below y = d
Line(18) = {17,15};     // Left fine-to-coarse interface, above y = d
Line(19) = {7,18};      // Right fine-to-coarse interface, below y = d
Line(20) = {18,10};     // Right fine-to-coarse interface, above y = d
Line(21) = {17,4};      // Crack zone at y = d, left of notch
Line(22) = {5,18};      // Crack zone at y = d, right of notch
Line(23) = {4,14};      // Column interface above left notch face
Line(24) = {5,11};      // Column interface above right notch face
Line(25) = {14,11};     // Beam-to-plate interface

// =====================================================
// PLANE SURFACES
// =====================================================

// Left coarse region

cl = newcl; Curve Loop(cl) = {1,17,18,-6,-10};
Plane Surface(101) = {cl};

// Fine column beside the left notch face

cl = newcl; Curve Loop(cl) = {2,11,-21,-17};
Plane Surface(102) = {cl};

// Crack zone, left column

cl = newcl; Curve Loop(cl) = {21,23,-7,-18};
Plane Surface(103) = {cl};

// Crack zone, centre column above the notch tip

cl = newcl; Curve Loop(cl) = {12,24,-25,-23};
Plane Surface(104) = {cl};

// Crack zone, right column

cl = newcl; Curve Loop(cl) = {22,20,-8,-24};
Plane Surface(105) = {cl};

// Fine column beside the right notch face

cl = newcl; Curve Loop(cl) = {3,19,-22,-13};
Plane Surface(106) = {cl};

// Right coarse region

cl = newcl; Curve Loop(cl) = {4,5,-9,-20,-19};
Plane Surface(107) = {cl};

// Loading plate

cl = newcl; Curve Loop(cl) = {25,16,-15,-14};
Plane Surface(108) = {cl};

// =====================================================
// STRUCTURED MESH: CRACK ZONE AND LOADING PLATE
// =====================================================

// Uniform, nearly square elements of size h (after
// subdivision) between the notch tip and the load, and
// beside the notch faces, so that the coarse regions
// have straight boundaries.

Transfinite Curve {2,3,7,8,21,22} = nxSide + 1;
Transfinite Curve {12,15,25}      = nxNotch + 1;
Transfinite Curve {11,13,17,19}   = nyNotch + 1;
Transfinite Curve {18,20,23,24}   = nyFine + 1;
Transfinite Curve {14,16}         = 2;

Transfinite Surface {102:106,108};
Recombine Surface {102:106,108};

// =====================================================
// UNSTRUCTURED MESH: COARSE REGIONS
// =====================================================

// Element size grows smoothly with the distance from the
// fine region (curves 17 to 20), from hs to lcs. A gradual
// size change keeps the recombined quads close to square.

Field[1] = Distance;
Field[1].CurvesList = {17,18,19,20};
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
    Surface {101:108};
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
eps = 1e-3;

bottom[] = Surface In BoundingBox {
    -eps,-eps,-eps,
    L+eps,eps,t+eps
};

// Beam top, and sides and top of the loading plate

top[] = Surface In BoundingBox {
    -eps,H-eps,-eps,
    L+eps,H+tp+eps,t+eps
};

left[] = Surface In BoundingBox {
    -eps,-eps,-eps,
    eps,H+eps,t+eps
};

right[] = Surface In BoundingBox {
    L-eps,-eps,-eps,
    L+eps,H+eps,t+eps
};

front[] = Surface In BoundingBox {
    -eps,-eps,-eps,
    L+eps,H+tp+eps,eps
};

back[] = Surface In BoundingBox {
    -eps,-eps,t-eps,
    L+eps,H+tp+eps,t+eps
};

// The top box also holds the beam-to-plate interface, which
// lies inside the body, and the front and back faces of the
// loading plate: remove them.

plateBase[] = Surface In BoundingBox {
    xc-wn-eps,H-eps,-eps,
    xc+wn+eps,H+eps,t+eps
};

top[] -= {plateBase[]};
top[] -= {front[]};
top[] -= {back[]};

load[] = Surface In BoundingBox {
    xc-wn-eps,H+tp-eps,-eps,
    xc+wn+eps,H+tp+eps,t+eps
};

notchLeft[] = Surface In BoundingBox {
    xc-wn-eps,-eps,-eps,
    xc-wn+eps,d+eps,t+eps
};

notchRight[] = Surface In BoundingBox {
    xc+wn-eps,-eps,-eps,
    xc+wn+eps,d+eps,t+eps
};

notchTip[] = Surface In BoundingBox {
    xc-wn-eps,d-eps,-eps,
    xc+wn+eps,d+eps,t+eps
};

domain[] = Volume In BoundingBox {
    -eps,-eps,-eps,
    L+eps,H+tp+eps,t+eps
};

Physical Surface("Bottom")     = {bottom[]};
Physical Surface("Top")        = {top[]};
Physical Surface("Left")       = {left[]};
Physical Surface("Right")      = {right[]};
Physical Surface("Front")      = {front[]};
Physical Surface("Back")       = {back[]};
Physical Surface("Load")       = {load[]};

Physical Surface("NotchLeft")  = {notchLeft[]};
Physical Surface("NotchRight") = {notchRight[]};
Physical Surface("NotchTip")   = {notchTip[]};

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

Save "rots3pt3D.msh";
