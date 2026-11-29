"""topolab TDA: topological data analysis in Rust.

The Python package of topolab's TDA engine, the same Rust code and the same
API as the npm package ``@topolab/tda``: functions are named for what they
return (``…_complex`` a filtered complex, ``…_persistence`` a persistence
diagram, ``diagram_…`` a distance between two diagrams), options are
keyword-only arguments with the npm package's defaults, and results are
frozen dataclasses of NumPy arrays.

Point clouds are ``(n, d)`` arrays (or ``PointCloud``), images and volumes
arrays in NumPy's order, complexes ``Complex`` (three arrays, CSR) and
diagrams ``Diagram`` (``pairs[k]`` an ``(n, 2)`` array per homology
dimension). A wrong type is a ``TypeError``. A value out of range, NaN
where none is accepted, or an input over a documented size limit (a message
starting ``input too large:``) is a ``ValueError`` whose message names the
parameter. A request too large to allocate that the package detects first
(a capacity overflow, or zigzag operation objects past the 1 GiB conversion
budget; the npm package's ``TOO_LARGE``) is a ``MemoryError``, and a failure
inside an engine a ``RuntimeError``. Only an allocation the operating system
refuses in the middle of a computation ends the process. The engines run
with the GIL released.

Documentation: https://topolab.ai/tda/docs/
"""

from ._complex import (
    alpha_complex,
    alpha_persistence,
    box_filtration,
    box_filtration_persistence,
    cech_complex,
    cech_persistence,
    coupled_alpha_complex,
    cubical_complex,
    delaunay_cech_complex,
    ellipsoid_cech_complex,
    ellipsoid_cech_persistence,
    ellipsoid_rips_complex,
    ellipsoid_rips_persistence,
    ellipsoids,
    k_fold_cover_complex,
    k_fold_cover_persistence,
    rips_complex,
    wing_complex,
    wing_persistence,
    wings,
    witness_complex,
)
from ._diagram import (
    betti_curve,
    betti_numbers,
    diagram_bottleneck,
    diagram_wasserstein,
    persistence_image,
    persistence_landscape,
)
from ._flat import flatten, materialize, point_cloud
from ._native import version as _version
from ._persistence import (
    cubical_persistence,
    insert_op,
    persistence,
    remove_op,
    rips_persistence,
    volume_optimal_cycles,
    zigzag_persistence,
)
from ._types import (
    AlphaPersistence,
    BoxExtent,
    BoxFiltration,
    BoxFiltrationDiagnostics,
    BuilderPersistence,
    Complex,
    CubicalComplex,
    CubicalVineyard,
    Diagram,
    DiagramMatching,
    DistanceMatrix,
    EllipsoidGeometry,
    FlattenableComplex,
    Flattened,
    ImageBounds,
    InsertOp,
    KFoldCoverComplex,
    KFoldCoverDiagnostics,
    PackedZigzag,
    PersistenceImage,
    PointCloud,
    RemoveOp,
    RipsPersistence,
    RipsRepresentative,
    RipsRepresentatives,
    RipsVineyard,
    Scale,
    Simplex,
    Vineyard,
    VineyardRepresentatives,
    VolumeOptimalCycle,
    VolumeOptimalCycles,
    WingGeometry,
    WingNormalSource,
    ZigzagOp,
    ZigzagPersistence,
)
from ._vineyard import cubical_vineyard, rips_vineyard, vineyard

__version__: str = _version()


def version() -> str:
    """The version of the package and of its compiled module."""
    return __version__


__all__ = [
    "AlphaPersistence",
    "BoxExtent",
    "BoxFiltration",
    "BoxFiltrationDiagnostics",
    "BuilderPersistence",
    "Complex",
    "CubicalComplex",
    "CubicalVineyard",
    "Diagram",
    "DiagramMatching",
    "DistanceMatrix",
    "EllipsoidGeometry",
    "FlattenableComplex",
    "Flattened",
    "ImageBounds",
    "InsertOp",
    "KFoldCoverComplex",
    "KFoldCoverDiagnostics",
    "PackedZigzag",
    "PersistenceImage",
    "PointCloud",
    "RemoveOp",
    "RipsPersistence",
    "RipsRepresentative",
    "RipsRepresentatives",
    "RipsVineyard",
    "Scale",
    "Simplex",
    "Vineyard",
    "VineyardRepresentatives",
    "VolumeOptimalCycle",
    "VolumeOptimalCycles",
    "WingGeometry",
    "WingNormalSource",
    "ZigzagOp",
    "ZigzagPersistence",
    "alpha_complex",
    "alpha_persistence",
    "betti_curve",
    "betti_numbers",
    "box_filtration",
    "box_filtration_persistence",
    "cech_complex",
    "cech_persistence",
    "coupled_alpha_complex",
    "cubical_complex",
    "cubical_persistence",
    "cubical_vineyard",
    "delaunay_cech_complex",
    "diagram_bottleneck",
    "diagram_wasserstein",
    "ellipsoid_cech_complex",
    "ellipsoid_cech_persistence",
    "ellipsoid_rips_complex",
    "ellipsoid_rips_persistence",
    "ellipsoids",
    "flatten",
    "insert_op",
    "k_fold_cover_complex",
    "k_fold_cover_persistence",
    "materialize",
    "persistence",
    "persistence_image",
    "persistence_landscape",
    "point_cloud",
    "remove_op",
    "rips_complex",
    "rips_persistence",
    "rips_vineyard",
    "version",
    "vineyard",
    "volume_optimal_cycles",
    "wing_complex",
    "wing_persistence",
    "wings",
    "witness_complex",
    "zigzag_persistence",
]
