# Orthographic Reconstructor (Manifold)
Reconstruct a watertight 3D solid from 2 or 3 orthographic view groups inside IngeTrazo.

This plugin implements the classic design workflow used in engineering, architecture, and industrial design: describe an object through aligned orthographic views, then recover its three-dimensional volume from the intersection of those views. Instead of leaving a collection of disconnected faces, it produces a clean, solid, manifold result suitable for modeling, documentation, fabrication, and downstream solid operations.

<img width="596" height="371" alt="reconstructor" src="https://github.com/user-attachments/assets/fe831097-fc8f-4f3b-b277-ccab04f98128" />


## Overview
Orthographic projection is the traditional language of technical design. A part, component, building element, or product is commonly communicated through views such as:

- Top / Bottom view — XY plane
- Front / Back view — XZ plane
- Left / Right view — YZ plane
Each view is a flat silhouette or profile of the object. When those views are correctly aligned to a common world origin, their shared volume can be reconstructed as a solid.

### Orthographic Reconstructor (Manifold) performs that reconstruction automatically:

Reads selected flat view groups.
Projects each view to its 2D plane.
Unions the faces of each view with Shapely.
Extrudes each 2D profile into a watertight prism using manifold3d.
Intersects the prisms with a real CSG boolean operation.
Fuses coplanar triangles back into clean polygons.
Inserts the result as one group in one undo step.
The source views are left untouched.

### Why this matters
In technical drawing and CAD modeling, orthographic views are not just illustrations. They are a precise spatial description. Reconstructing from views allows designers and engineers to move from:

### 2D design intent to 3D solid geometry
Concept sketches to manufacturable or documentable models
Legacy view-based drawings to modern solid models
Cross-sections and silhouettes to volumetric objects
This is especially useful in:

- Mechanical engineering
- Product design
- Architectural detailing
- Industrial design

Reverse engineering from technical views
Educational geometry and descriptive geometry workflows

## Key Features

Reconstructs from 2 or 3 orthographic views
Supports the three principal planes:
- ### XY
- ### XZ
- ### YZ
Uses real CSG intersection, not approximate face filtering
Builds watertight prisms with manifold3d
Handles coincident and coplanar faces robustly
Merges coplanar triangles into cleaner polygons
Produces a watertight solid
Inserts the result as one group in one undo step
Leaves original view groups unchanged
Reports volume and face count after reconstruction

### Requirements

IngeTrazo
Python dependencies:
numpy
manifold3d
shapely
IngeTrazo core modules:
core.group
core.history
core.mesh
core.bim (optional, used for volume reporting)
core.solids (optional, used for solid reporting)
formats.fuse (optional, used for coplanar face fusion)

### Installation
Install the plugin per user:

%APPDATA%\ingetrazo\plugins\orthographic_reconstructor.py
Then:

Restart IngeTrazo.
Open:

Extensions > Orthographic Reconstructor (Manifold)…

## Quick Start

Create or select 2 or 3 flat groups representing orthographic views.
Make sure each view lies on a different principal plane:
- ### one XY
- ### one XZ
- ### one YZ
  
Align all views to the same world origin.
Open the plugin panel.
Select the view groups.
Enable Merge coplanar faces for a cleaner result.
Click Reconstruct 3D solid.
The reconstructed solid is added to the scene as:


## Reconstructed 3D

View Alignment Rules
This is the most important practical requirement.

The views must share the same world origin. A top view placed beside a front view is not aligned and will not reconstruct correctly.

Correct alignment means:

Common axes must coincide in world coordinates.
The XY view must occupy the same X and Y range as the intended solid.
The XZ view must occupy the same X and Z range.
The YZ view must occupy the same Y and Z range.
All views must represent the same object at the same scale and position.
If the views are laid out side by side for drafting convenience, move them into their common spatial positions before running the reconstruction.

## How It Works
1. Plane Detection
Each selected group is analyzed to determine its dominant plane. The plugin examines:

Bounding-box extents
Area-weighted face normals
Flatness
A view is considered flat when its smallest bounding-box extent is at most 10% of its largest extent.

2. 2D Projection
Each view is projected onto its plane:

XY view uses coordinates (X, Y)
XZ view uses coordinates (X, Z)
YZ view uses coordinates (Y, Z)
Faces are converted into Shapely polygons, including holes. The polygons are unioned into a single 2D profile per view.

3. Prism Creation
Each 2D profile is converted into a manifold3d.CrossSection and extruded across the full model bounds along the view’s normal axis. This creates a watertight prism.

4. Boolean Intersection
The prisms are intersected using a real CSG boolean:

2 prisms: direct intersection
3 prisms: batched intersection
This is the core of the reconstruction. The resulting volume is the region common to all selected views.

5. Mesh Cleaning
The boolean result is converted to an IngeTrazo mesh. Coplanar triangles can be fused into cleaner polygons. If fusion produces a non-watertight mesh, the plugin falls back to the raw triangle surface, which remains closed.

6. Solid Validation
The result is checked for watertightness and volume. Only valid solids are inserted into the model.

UI Panel
The plugin panel provides:

Status text showing selected groups and detected planes
A checkbox:

Merge coplanar faces (cleaner result)
A button:

Reconstruct 3D solid
The button is enabled only when 2 or 3 valid groups are selected.

Troubleshooting
“Select 2 or 3 Views”
Make sure you selected groups, not loose geometry. Each selected object must have both mesh and name attributes.

“Duplicate View Planes”
Two selected groups lie on the same plane. Select one view per principal plane.

“Empty View”
The group has no usable geometry or projects to zero area on its detected plane.

“Prism Failed”
The 2D profile could not be converted into a valid extruded prism. Check for degenerate geometry, invalid polygons, or zero thickness.

“Boolean Failed”
manifold3d could not intersect the prisms. This may indicate malformed geometry or an internal kernel error.

“No Overlap”
The prisms do not overlap in 3D. This usually means the views are not aligned to a common origin.

“No Volume”
The views only touch but do not create a volumetric intersection. Check overlap in all three dimensions.

“Result Is Not a Solid”
The boolean result is not watertight. Check the Python console for details. The source views may be misaligned, degenerate, or inconsistent.

## Limitations

Requires flat orthographic views.
Requires views on distinct principal planes.
Requires correct spatial alignment.
Reconstruction quality depends on the accuracy and completeness of the input views.
Hidden or internal features not represented in the views cannot be recovered.
The result is the intersection of the extruded view profiles, not a semantic interpretation of drafting conventions.
Complex curved geometry depends on how accurately the view silhouettes represent the object.
Technical Notes
The plugin uses manifold3d, the same kernel behind IngeTrazo’s Solid Tools. This avoids the problems of older face-filtering approaches:

No whole-face keeping or discarding based only on centroid tests
No uncut faces poking through each other
No reliance on fragile topology healing
Real boolean intersection
Robust handling of coincident and coplanar faces
The reconstruction is intentionally conservative: if the result is not a valid solid, nothing is added to the model.

## Classic Design Principle

This plugin is based on the classical principle of orthographic reconstruction:

A three-dimensional object can be recovered from the intersection of its orthographic projections.

In practice, this means:

The top view constrains the object in X and Y.
The front view constrains it in X and Z.
The side view constrains it in Y and Z.
The intersection of these constraints defines the solid. This is the same foundational idea behind technical drawing, descriptive geometry, and many CAD reconstruction workflows.

## License

GPL-3.0-or-later
