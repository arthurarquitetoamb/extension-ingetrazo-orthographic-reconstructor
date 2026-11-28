#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Orthographic View Reconstructor (Manifold) — IngeTrazo plugin.

Reconstructs a 3D solid from two or three orthographic view groups.

WHY THE OLD VERSION CORRUPTED THE MODEL
---------------------------------------
The previous plugin did not actually perform a boolean intersection:

* it kept or discarded WHOLE faces according to whether a face's centroid
  happened to fall inside the other prism (ray casting);
* it never split a face where another prism crossed it;
* its prisms were built face-by-face and then "healed" with topology passes,
  which can leave T-junctions, doubled caps and non-manifold edges.

The result was therefore a skin with uncut faces poking through each other.
IngeTrazo's Solid Tools / Intersect Faces cannot repair that, and the
coincident/coplanar faces made the failure more visible.

This version does the real thing:

1. each selected view is projected to its 2D plane and unioned with Shapely;
2. each view becomes a watertight prism made by manifold3d
   (the same kernel behind IngeTrazo's Solid Tools);
3. the prisms are intersected with a real CSG boolean;
4. the resulting triangles are fused back into clean polygons
   (formats.fuse) and inserted as ONE group in ONE undo step.

manifold3d handles coincident faces, coplanar walls and shared edges
robustly, so the caps of one prism may lie exactly on the walls of another
without corrupting the result.

Install (per user):
    %APPDATA%\\ingetrazo\\plugins\\orthographic_reconstructor.py
Then restart IngeTrazo and choose
    Extensions > Orthographic Reconstructor (Manifold)…
"""

from __future__ import annotations

import math
import traceback
from dataclasses import dataclass
from typing import Iterable, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Dependencies
# ---------------------------------------------------------------------------
try:
    import numpy as np
    import manifold3d as m3d
    from shapely.geometry import Polygon
    from shapely.geometry.polygon import orient
    from shapely.ops import unary_union

    GEOM_OK = True
    GEOM_ERR = None
except ImportError as exc:  # pragma: no cover - shown in the UI
    GEOM_OK = False
    GEOM_ERR = exc

CORE_OK = False
CORE_ERR = None
try:
    from core.group import Group, iter_placements
    from core.history import SnapshotImport
    from core.mesh import Mesh

    CORE_OK = True
except ImportError as exc:  # pragma: no cover - shown in the UI
    CORE_ERR = exc

from PySide6.QtCore import Qt
from PySide6.QtGui import QVector3D
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QFormLayout,
    QGroupBox,
    QLabel,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

PLUGIN_NAME = "Orthographic Reconstructor (Manifold)"

#: Plane normal axis -> the two axes of the view's 2D coordinates.
PLANE_AXES = {2: (0, 1), 1: (0, 2), 0: (1, 2)}
AXIS_NAMES = {0: "YZ", 1: "XZ", 2: "XY"}

#: A view is considered flat when its smallest bounding-box extent is at
#: most this fraction of the largest one.
FLAT_RATIO = 0.10

#: Geometry below this (metres) is treated as degenerate.
EPS = 1e-9


# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
def dlog(message: str) -> None:
    try:
        print(f"[OrthoRecon] {message}")
        import sys

        sys.stdout.flush()
    except Exception:
        pass


def ulog(viewport, title: str, message: str,
         icon=QMessageBox.Icon.Information) -> None:
    dlog(f"UI [{title}]: {message}")
    try:
        parent = viewport.window() if viewport is not None else None
        if icon == QMessageBox.Icon.Warning:
            QMessageBox.warning(parent, title, message)
        elif icon == QMessageBox.Icon.Critical:
            QMessageBox.critical(parent, title, message)
        else:
            QMessageBox.information(parent, title, message)
    except Exception:
        pass


# ---------------------------------------------------------------------------
# Scene helpers
# ---------------------------------------------------------------------------
def _map_point(point: QVector3D, matrix) -> Optional[Tuple[float, float, float]]:
    try:
        if matrix is not None:
            point = matrix.map(point)
        return (float(point.x()), float(point.y()), float(point.z()))
    except Exception:
        return None


def _iter_selection(scene):
    return list(getattr(scene, "selection", None) or ())


def _group_meshes(group):
    """Yield ``(mesh, world_matrix_or_None)`` for a group, instances included."""
    try:
        for placement, matrix in iter_placements(group):
            mesh = getattr(placement, "mesh", None)
            if mesh is not None:
                yield mesh, matrix
    except Exception:
        mesh = getattr(group, "mesh", None)
        if mesh is not None:
            yield mesh, None


def _world_points_and_normals(group):
    """World points and area-weighted face normals of a group."""
    points = []
    normals = []
    for mesh, matrix in _group_meshes(group):
        for face in list(getattr(mesh, "faces", ()) or ()):
            loop = list(getattr(face, "loop", ()) or ())
            if len(loop) < 3:
                continue
            world = []
            for vertex in loop:
                position = getattr(vertex, "position", None)
                if position is None:
                    continue
                mapped = _map_point(position, matrix)
                if mapped is not None:
                    world.append(mapped)
            if len(world) < 3:
                continue
            points.extend(world)
            # Newell normal of the world polygon: no matrix-inverse needed.
            nx = ny = nz = 0.0
            n = len(world)
            for i in range(n):
                ax, ay, az = world[i]
                bx, by, bz = world[(i + 1) % n]
                nx += (ay - by) * (az + bz)
                ny += (az - bz) * (ax + bx)
                nz += (ax - bx) * (ay + by)
            length = math.sqrt(nx * nx + ny * ny + nz * nz)
            if length > EPS:
                normals.append((nx, ny, nz, length * 0.5))
    return points, normals


def _group_plane(group) -> Optional[Tuple[int, float]]:
    """Return ``(normal_axis, flatness)`` for a view group.

    ``flatness`` is 1 for a perfectly flat view and approaches 0 for a
    volumetric group. The normal axis is 0=X, 1=Y or 2=Z.
    """
    points, normals = _world_points_and_normals(group)
    if not points:
        return None

    mins = [min(p[i] for p in points) for i in range(3)]
    maxs = [max(p[i] for p in points) for i in range(3)]
    extents = [maxs[i] - mins[i] for i in range(3)]
    largest = max(extents)
    if largest <= EPS:
        return None

    smallest_axis = extents.index(min(extents))
    flatness = 1.0 - (min(extents) / largest)

    if min(extents) <= FLAT_RATIO * largest:
        return smallest_axis, flatness

    # Not flat by its bounding box: trust the area-weighted normals.
    if normals:
        total = sum(w for *_n, w in normals)
        if total > EPS:
            avg = [sum(n[i] * w for *n, w in normals) / total for i in range(3)]
            axis = max(range(3), key=lambda i: abs(avg[i]))
            strength = abs(avg[axis]) / max(
                math.sqrt(sum(c * c for c in avg)), EPS)
            return axis, strength

    return smallest_axis, flatness


# ---------------------------------------------------------------------------
# 2D view -> Shapely
# ---------------------------------------------------------------------------
def _clean_ring(coords: Sequence[Tuple[float, float]],
                tolerance: float = EPS) -> List[Tuple[float, float]]:
    """Drop repeated points (and the closing point Shapely repeats)."""
    ring = []
    for x, y in coords:
        point = (float(x), float(y))
        if not ring or (abs(point[0] - ring[-1][0]) > tolerance
                        or abs(point[1] - ring[-1][1]) > tolerance):
            ring.append(point)
    if len(ring) > 1:
        first, last = ring[0], ring[-1]
        if (abs(first[0] - last[0]) <= tolerance
                and abs(first[1] - last[1]) <= tolerance):
            ring.pop()
    return ring


def _make_polygon(outer: Sequence[Tuple[float, float]],
                  holes: Sequence[Sequence[Tuple[float, float]]]):
    outer = _clean_ring(outer)
    if len(outer) < 3:
        return None
    clean_holes = []
    for hole in holes:
        ring = _clean_ring(hole)
        if len(ring) >= 3:
            clean_holes.append(ring)
    try:
        polygon = Polygon(outer, clean_holes)
        if not polygon.is_valid:
            polygon = polygon.buffer(0)
        if polygon.is_empty or polygon.area <= EPS:
            return None
        return polygon
    except Exception:
        return None


def _polygons(geometry) -> List:
    """Flatten a Shapely geometry into its Polygons."""
    if geometry is None or getattr(geometry, "is_empty", True):
        return []
    kind = getattr(geometry, "geom_type", "")
    if kind == "Polygon":
        return [geometry]
    if kind in ("MultiPolygon", "GeometryCollection"):
        out = []
        for part in geometry.geoms:
            out.extend(_polygons(part))
        return out
    return []


def _view_polygon(group, axis: int):
    """The union of the group's faces projected on the view plane."""
    u_axis, v_axis = PLANE_AXES[axis]
    polygons = []
    for mesh, matrix in _group_meshes(group):
        for face in list(getattr(mesh, "faces", ()) or ()):
            outer = []
            for vertex in list(getattr(face, "loop", ()) or ()):
                position = getattr(vertex, "position", None)
                if position is None:
                    continue
                mapped = _map_point(position, matrix)
                if mapped is not None:
                    outer.append((mapped[u_axis], mapped[v_axis]))
            if len(outer) < 3:
                continue
            holes = []
            for hole_loop in list(getattr(face, "hole_loops", ()) or ()):
                ring = []
                for vertex in hole_loop:
                    position = getattr(vertex, "position", None)
                    if position is None:
                        continue
                    mapped = _map_point(position, matrix)
                    if mapped is not None:
                        ring.append((mapped[u_axis], mapped[v_axis]))
                if len(ring) >= 3:
                    holes.append(ring)
            polygon = _make_polygon(outer, holes)
            if polygon is not None:
                polygons.append(polygon)

    if not polygons:
        return None
    try:
        merged = unary_union(polygons)
    except Exception:
        merged = polygons[0]
        for polygon in polygons[1:]:
            try:
                merged = merged.union(polygon)
            except Exception:
                pass
    try:
        if not merged.is_valid:
            merged = merged.buffer(0)
    except Exception:
        pass
    return merged


# ---------------------------------------------------------------------------
# Prisms and boolean
# ---------------------------------------------------------------------------
def _ring_array(ring) -> Optional[np.ndarray]:
    coordinates = _clean_ring(list(ring.coords))
    if len(coordinates) < 3:
        return None
    array = np.asarray(coordinates, dtype=np.float64)
    if array.shape[0] < 3:
        return None
    return array


def _cross_section(geometry):
    """A manifold3d CrossSection from a Shapely (Multi)Polygon."""
    contours = []
    for polygon in _polygons(geometry):
        try:
            polygon = orient(polygon, sign=1.0)
        except Exception:
            pass
        outer = _ring_array(polygon.exterior)
        if outer is not None:
            contours.append(outer)
        for interior in polygon.interiors:
            hole = _ring_array(interior)
            if hole is not None:
                contours.append(hole)
    if not contours:
        return None
    try:
        # EvenOdd is winding-independent: outer rings fill, holes empty,
        # islands inside holes fill again. unary_union removed overlaps.
        return m3d.CrossSection(contours, m3d.FillRule.EvenOdd)
    except Exception as exc:
        dlog(f"CrossSection failed: {exc}")
        return None


def _make_prism(geometry, axis: int,
                bounds_min: Sequence[float],
                bounds_max: Sequence[float]):
    """Extrude a 2D view across the whole model along its normal axis."""
    cross_section = _cross_section(geometry)
    if cross_section is None:
        return None
    try:
        if cross_section.num_contour() == 0:
            return None
    except Exception:
        pass

    low = float(bounds_min[axis])
    high = float(bounds_max[axis])
    height = high - low
    if height <= EPS:
        return None

    try:
        prism = cross_section.extrude(height)
    except Exception as exc:
        dlog(f"extrude failed on {AXIS_NAMES.get(axis)}: {exc}")
        return None

    if axis == 2:
        # CS (x, y), extruded +Z.
        prism = prism.translate((0.0, 0.0, low))
    elif axis == 1:
        # CS (x, z): CS x -> world x, CS y -> world z, extrusion -> -Y.
        matrix = np.array(
            [[1.0, 0.0, 0.0, 0.0],
             [0.0, 0.0, -1.0, high],
             [0.0, 1.0, 0.0, 0.0]],
            dtype=np.float64,
        )
        prism = prism.transform(matrix)
    else:
        # CS (y, z): CS x -> world y, CS y -> world z, extrusion -> +X.
        matrix = np.array(
            [[0.0, 0.0, 1.0, low],
             [1.0, 0.0, 0.0, 0.0],
             [0.0, 1.0, 0.0, 0.0]],
            dtype=np.float64,
        )
        prism = prism.transform(matrix)

    try:
        if prism.status() != m3d.Error.NoError or prism.is_empty():
            dlog(f"prism {AXIS_NAMES.get(axis)} invalid: {prism.status()}")
            return None
    except Exception:
        pass
    return prism


def _intersect(prisms):
    """Real CSG intersection of two or three watertight prisms."""
    if not prisms:
        return None
    try:
        if len(prisms) == 2:
            return prisms[0] ^ prisms[1]
        return m3d.Manifold.batch_boolean(prisms, m3d.OpType.Intersect)
    except Exception as exc:
        dlog(f"boolean failed: {exc}")
        return None


# ---------------------------------------------------------------------------
# Manifold -> IngeTrazo Mesh
# ---------------------------------------------------------------------------
def _watertight(mesh) -> bool:
    if not getattr(mesh, "faces", None):
        return False
    for edge in getattr(mesh, "edges", ()) or ():
        count = sum(1 for face in edge.faces
                    if not getattr(face, "interior", False))
        if count != 2:
            return False
    return True


def _mesh_volume(mesh) -> Optional[float]:
    """Closed-mesh volume in m³, or None when it is not closed."""
    try:
        from core.bim import face_set_volume

        volume = face_set_volume(
            [face for face in mesh.faces
             if not getattr(face, "interior", False)])
        if volume is not None:
            return abs(float(volume))
    except Exception:
        pass
    total = 0.0
    try:
        for face in mesh.faces:
            if getattr(face, "interior", False):
                continue
            for a, b, c in face.triangulate():
                total += QVector3D.dotProduct(
                    a, QVector3D.crossProduct(b, c))
        return abs(total) / 6.0
    except Exception:
        return None


def _solid_report(mesh) -> Tuple[bool, Optional[float]]:
    """Prefer the engine's own solid test; fall back to edge counting."""
    try:
        from core.solids import solid_report

        ok, volume = solid_report(mesh)
        return bool(ok), volume
    except Exception:
        pass
    ok = _watertight(mesh)
    return ok, (_mesh_volume(mesh) if ok else None)


def _loops_from_manifold(manifold):
    mesh64 = manifold.to_mesh64()
    vertices = np.asarray(mesh64.vert_properties, dtype=np.float64)[:, :3]
    triangles = np.asarray(mesh64.tri_verts, dtype=np.int64)
    loops = []
    for triangle in triangles:
        points = []
        for index in triangle:
            x, y, z = vertices[int(index)]
            points.append(QVector3D(float(x), float(y), float(z)))
        if len(points) == 3:
            loops.append((points, None))
    return loops


def _build_mesh(manifold, merge_coplanar: bool = True):
    """Convert the boolean result into a clean, watertight IngeTrazo Mesh."""
    loops = _loops_from_manifold(manifold)
    if not loops:
        return None

    fused = None
    if merge_coplanar:
        try:
            from formats.fuse import fuse_coplanar_loops

            fused = fuse_coplanar_loops(loops)
        except Exception as exc:
            dlog(f"coplanar fuse unavailable/failed: {exc}")
            fused = None

    if fused:
        mesh = Mesh()
        for outer, holes, _attrs, originals in fused:
            try:
                mesh.add_face(outer, holes or None)
            except Exception:
                # Never lose geometry: add the region's source triangles.
                for points in originals or ():
                    try:
                        mesh.add_face(points)
                    except Exception:
                        pass
        try:
            mesh.prune_orphan_vertices()
        except Exception:
            pass
        if _watertight(mesh):
            return mesh
        dlog("fused mesh is not watertight; falling back to raw triangles")

    # Raw triangles: manifold3d already guarantees a closed triangle surface.
    mesh = Mesh()
    for points, _attrs in loops:
        try:
            mesh.add_face(points)
        except Exception:
            pass
    try:
        mesh.prune_orphan_vertices()
    except Exception:
        pass
    return mesh


# ---------------------------------------------------------------------------
# Reconstruction
# ---------------------------------------------------------------------------
@dataclass
class ViewInfo:
    group: object
    axis: int
    flatness: float
    polygon: object
    area: float


def _reconstruct(viewport, settings: dict) -> bool:
    if not GEOM_OK:
        ulog(viewport, "Missing Geometry Libraries",
             f"Could not import Shapely/manifold3d:\n{GEOM_ERR}",
             QMessageBox.Icon.Critical)
        return False
    if not CORE_OK:
        ulog(viewport, "Missing IngeTrazo Core",
             f"Could not import core modules:\n{CORE_ERR}",
             QMessageBox.Icon.Critical)
        return False

    scene = viewport.scene
    selection = _iter_selection(scene)
    groups = [obj for obj in selection
              if hasattr(obj, "mesh") and hasattr(obj, "name")]

    if len(groups) not in (2, 3):
        ulog(viewport, "Select 2 or 3 Views",
             f"Select 2 or 3 flat groups (orthographic views).\n"
             f"Found: {len(groups)} group(s).",
             QMessageBox.Icon.Warning)
        return False

    viewport.flash_status("Reconstructing: reading views…", 0)
    QApplication.processEvents()

    # --- 1. Plane of each view ------------------------------------------------
    views = []
    for group in groups:
        plane = _group_plane(group)
        if plane is None:
            ulog(viewport, "Empty View",
                 f"Group '{getattr(group, 'name', '?')}' has no geometry.",
                 QMessageBox.Icon.Warning)
            return False
        axis, flatness = plane
        if flatness < 0.5:
            dlog(f"view '{group.name}' is not flat (flatness={flatness:.2f}); "
                 f"using {AXIS_NAMES[axis]} silhouette")
        polygon = _view_polygon(group, axis)
        if polygon is None or getattr(polygon, "is_empty", True):
            ulog(viewport, "Empty View",
                 f"Group '{getattr(group, 'name', '?')}' has no usable faces "
                 f"on the {AXIS_NAMES[axis]} plane.",
                 QMessageBox.Icon.Warning)
            return False
        area = float(getattr(polygon, "area", 0.0))
        if area <= EPS:
            ulog(viewport, "Empty View",
                 f"Group '{getattr(group, 'name', '?')}' projects to zero area.",
                 QMessageBox.Icon.Warning)
            return False
        views.append(ViewInfo(group, axis, flatness, polygon, area))
        dlog(f"view '{group.name}': plane={AXIS_NAMES[axis]} "
             f"flatness={flatness:.2f} area={area:.6f} m²")

    axes = [view.axis for view in views]
    if len(set(axes)) != len(axes):
        ulog(viewport, "Duplicate View Planes",
             "Two selected groups lie on the same plane.\n"
             "Select one view on XY, one on XZ and/or one on YZ.",
             QMessageBox.Icon.Warning)
        return False

    # --- 2. Common bounds ----------------------------------------------------
    all_points, _normals = [], []
    for view in views:
        points, _ = _world_points_and_normals(view.group)
        all_points.extend(points)
    if not all_points:
        ulog(viewport, "Empty Selection", "The selected groups have no geometry.",
             QMessageBox.Icon.Warning)
        return False

    bounds_min = [min(p[i] for p in all_points) for i in range(3)]
    bounds_max = [max(p[i] for p in all_points) for i in range(3)]
    dlog(f"bounds: {bounds_min} .. {bounds_max}")

    # --- 3. Watertight prisms ------------------------------------------------
    viewport.flash_status("Reconstructing: building watertight prisms…", 0)
    QApplication.processEvents()

    prisms = []
    for view in views:
        prism = _make_prism(view.polygon, view.axis, bounds_min, bounds_max)
        if prism is None:
            ulog(viewport, "Prism Failed",
                 f"Could not build the {AXIS_NAMES[view.axis]} prism from "
                 f"group '{view.group.name}'.",
                 QMessageBox.Icon.Warning)
            return False
        prisms.append(prism)
        try:
            dlog(f"prism {AXIS_NAMES[view.axis]}: "
                 f"tris={prism.num_tri()} volume={prism.volume():.6f}")
        except Exception:
            pass

    # --- 4. Real boolean intersection ---------------------------------------
    viewport.flash_status("Reconstructing: boolean intersection…", 0)
    QApplication.processEvents()

    result = _intersect(prisms)
    if result is None:
        ulog(viewport, "Boolean Failed",
             "manifold3d could not intersect the prisms.",
             QMessageBox.Icon.Critical)
        return False
    try:
        if result.status() != m3d.Error.NoError:
            ulog(viewport, "Boolean Failed",
                 f"manifold3d returned: {result.status()}",
                 QMessageBox.Icon.Critical)
            return False
    except Exception:
        pass
    if result.is_empty():
        ulog(viewport, "No Overlap",
             "The prisms do not overlap in 3D, so the intersection is empty.\n\n"
             "Make sure the views share the same world origin and are aligned "
             "(the same X, Y and Z coordinates). Views laid out side by side "
             "must be moved so their common axes coincide.",
             QMessageBox.Icon.Warning)
        return False
    try:
        volume = float(result.volume())
    except Exception:
        volume = 0.0
    if volume <= EPS:
        ulog(viewport, "No Volume",
             "The views only touch; the intersection has no volume.\n"
             "Check that the views overlap in all three dimensions.",
             QMessageBox.Icon.Warning)
        return False

    # --- 5. Clean IngeTrazo mesh --------------------------------------------
    viewport.flash_status("Reconstructing: cleaning the result…", 0)
    QApplication.processEvents()

    merge = bool(settings.get("merge_coplanar", True))
    mesh = _build_mesh(result, merge_coplanar=merge)
    if mesh is None or not getattr(mesh, "faces", None):
        ulog(viewport, "Empty Result",
             "The boolean produced no faces.",
             QMessageBox.Icon.Warning)
        return False

    ok, solid_volume = _solid_report(mesh)
    if not ok:
        # Last resort: keep the raw triangle surface (never the fused one).
        dlog("clean mesh rejected; rebuilding from raw triangles")
        mesh = _build_mesh(result, merge_coplanar=False)
        ok, solid_volume = _solid_report(mesh) if mesh is not None else (False, None)
    if not ok:
        ulog(viewport, "Result Is Not a Solid",
             "The boolean result is not watertight. Nothing was added to the "
             "model. See the Python console for details.",
             QMessageBox.Icon.Critical)
        return False

    if solid_volume is None:
        solid_volume = _mesh_volume(mesh)

    face_count = len(mesh.faces)
    dlog(f"result: faces={face_count} watertight={ok} "
         f"volume={solid_volume if solid_volume is not None else '?'}")

    # --- 6. One undoable insertion ------------------------------------------
    result_name = "Reconstructed 3D"

    def mutate(current_scene):
        group = Group(mesh, name=result_name)
        try:
            group.layer = getattr(current_scene, "active_layer", None)
        except Exception:
            pass
        current_scene.groups.append(group)
        try:
            current_scene.selection.clear()
            current_scene.selection.add(group)
        except Exception:
            pass

    viewport.history.execute(SnapshotImport(mutate))
    if getattr(viewport.history, "last_error", None):
        ulog(viewport, "History Error", str(viewport.history.last_error),
             QMessageBox.Icon.Critical)
        return False

    notify = getattr(viewport, "notify_scene_changed", None)
    if callable(notify):
        notify()
    viewport.update()

    volume_text = (f"{solid_volume:.4f} m³"
                   if solid_volume is not None else "unknown volume")
    viewport.flash_status(
        f"Reconstructed: {face_count} faces, {volume_text} "
        f"({len(views)} views, manifold3d).",
        6000,
    )
    dlog("=== RECONSTRUCTION SUCCESS ===")
    return True


# ---------------------------------------------------------------------------
# UI panel
# ---------------------------------------------------------------------------
class OrthoReconstructPanel:
    def __init__(self, app):
        self.widget = QWidget()
        self._app = app
        self._build()

    def _build(self) -> None:
        root = QVBoxLayout(self.widget)
        root.setContentsMargins(8, 8, 8, 8)
        root.setSpacing(8)

        group_box = QGroupBox("Orthographic Reconstruction")
        form = QFormLayout(group_box)

        hint = QLabel(
            "<b>Select 2 or 3 flat groups</b>, one per orthogonal plane:<br>"
            "• <b>XY</b> — top / bottom view<br>"
            "• <b>XZ</b> — front / back view<br>"
            "• <b>YZ</b> — left / right view<br><br>"
            "Each view is projected to its plane and extruded into a "
            "watertight prism. The prisms are intersected with a real CSG "
            "boolean (manifold3d, the same kernel as IngeTrazo's Solid "
            "Tools). Coincident and coplanar faces are handled by the "
            "kernel.<br><br>"
            "The views must share the same world origin: a top view drawn "
            "beside the front view is not aligned. The result is added as "
            "one group in one undo step; the source views are left untouched."
        )
        hint.setWordWrap(True)
        hint.setTextFormat(Qt.RichText)
        form.addRow(hint)

        self.merge = QCheckBox("Merge coplanar faces (cleaner result)")
        self.merge.setChecked(True)
        self.merge.setToolTip(
            "Fuse the boolean's triangles back into quads and n-gons. "
            "Disable only for debugging."
        )
        form.addRow(self.merge)

        self.button = QPushButton("Reconstruct 3D solid")
        self.button.setStyleSheet(
            "font-weight: bold; padding: 10px; background-color: #2a6; "
            "color: white; font-size: 13px;"
        )
        self.button.setEnabled(False)
        self.button.clicked.connect(self._do)
        form.addRow(self.button)
        root.addWidget(group_box)

        self.status = QLabel("Ready. Select 2 or 3 orthographic view groups.")
        self.status.setWordWrap(True)
        root.addWidget(self.status)
        root.addStretch(1)

    def refresh(self) -> None:
        try:
            scene = self._app.scene
            selection = _iter_selection(scene)
            groups = [obj for obj in selection
                      if hasattr(obj, "mesh") and hasattr(obj, "name")]
            self.button.setEnabled(2 <= len(groups) <= 3)
            if not groups:
                self.status.setText(
                    "Select 2 or 3 flat groups (orthographic views).")
                return
            labels = []
            for group in groups[:4]:
                plane = _group_plane(group)
                if plane is None:
                    labels.append(f"{group.name}: empty")
                else:
                    labels.append(
                        f"{group.name}: {AXIS_NAMES[plane[0]]} "
                        f"(flat {plane[1]:.0%})")
            self.status.setText(
                f"{len(groups)} group(s): " + " · ".join(labels))
        except Exception:
            self.button.setEnabled(False)
            self.status.setText("Ready.")

    def _do(self) -> None:
        settings = {"merge_coplanar": self.merge.isChecked()}
        try:
            _reconstruct(self._app.viewport, settings)
        except Exception:
            dlog("CRASH:\n" + traceback.format_exc())
            ulog(self._app.viewport, PLUGIN_NAME,
                 "Unexpected error. See the Python console for the traceback.",
                 QMessageBox.Icon.Critical)
        self.refresh()


# ---------------------------------------------------------------------------
# Plugin entry
# ---------------------------------------------------------------------------
def setup(app) -> None:
    dlog(">>> setup: Orthographic Reconstructor (Manifold)")
    if not GEOM_OK:
        try:
            QMessageBox.critical(None, PLUGIN_NAME,
                                 f"Shapely/manifold3d: {GEOM_ERR}")
        except Exception:
            pass
        return
    if not CORE_OK:
        try:
            QMessageBox.critical(None, PLUGIN_NAME, f"Core: {CORE_ERR}")
        except Exception:
            pass
        return
    try:
        panel = OrthoReconstructPanel(app)
        dock = app.add_panel(
            PLUGIN_NAME,
            panel.widget,
            name="orthographic_reconstructor_manifold",
        )
        app.add_menu_action(
            "Orthographic Reconstructor (Manifold)…",
            lambda: app.show_panel(dock),
            tip="Reconstruct a 3D solid from 2 or 3 orthographic view groups "
                "using a real manifold3d boolean.",
        )
        app.on_document_changed(panel.refresh)
        panel.refresh()
        dlog(">>> setup SUCCESS")
    except Exception:
        dlog("SETUP CRASH:\n" + traceback.format_exc())
        try:
            QMessageBox.critical(None, PLUGIN_NAME,
                                 "Could not load the plugin. See the Python "
                                 "console for the traceback.")
        except Exception:
            pass
