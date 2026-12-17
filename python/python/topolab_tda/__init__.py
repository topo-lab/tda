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
    chromatic_alpha_complex,
    chromatic_subcomplex_indices,
    cubical_complex,
    delaunay_cech_complex,
    ellipsoidal_cech_complex,
    ellipsoidal_cech_persistence,
    rips_type_ellipsoid_complex,
    rips_type_ellipsoid_persistence,
    ellipsoids,
    order_k_delaunay_mosaic,
    order_k_delaunay_mosaic_persistence,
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
from ._rivet import parse_rivet_input, rivet_presentation
from ._two_parameter import (
    bifiltration_presentation,
    bigraded_betti,
    coarsen_presentation,
    degree_rips_presentation,
    barcode,
    firep_presentation,
    function_rips_presentation,
)
from ._types import (
    AlphaPersistence,
    Bifiltration,
    BigradedBetti,
    BoxExtent,
    BoxFiltration,
    BoxFiltrationDiagnostics,
    BuilderPersistence,
    Complex,
    CubicalComplex,
    ChromaticAlphaLayers,
    CubicalVineyard,
    Diagram,
    DiagramMatching,
    DistanceMatrix,
    EllipsoidGeometry,
    Barcode,
    Firep,
    FirepMatrix,
    ComplexWithOptionalProjection,
    ProjectionInfo,
    ImageBounds,
    InsertOp,
    OrderKDelaunayMosaic,
    OrderKDelaunayMosaicDiagnostics,
    PackedZigzag,
    PersistenceImage,
    PointCloud,
    Presentation,
    RemoveOp,
    RipsPersistence,
    RipsRepresentative,
    RipsRepresentatives,
    RipsVineyard,
    Scale,
    RivetInput,
    Simplex,
    SliceLine,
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
    "Bifiltration",
    "BigradedBetti",
    "BoxExtent",
    "BoxFiltration",
    "BoxFiltrationDiagnostics",
    "BuilderPersistence",
    "Complex",
    "CubicalComplex",
    "ChromaticAlphaLayers",
    "CubicalVineyard",
    "Diagram",
    "DiagramMatching",
    "DistanceMatrix",
    "EllipsoidGeometry",
    "Barcode",
    "Firep",
    "FirepMatrix",
    "ComplexWithOptionalProjection",
    "ProjectionInfo",
    "ImageBounds",
    "InsertOp",
    "OrderKDelaunayMosaic",
    "OrderKDelaunayMosaicDiagnostics",
    "PackedZigzag",
    "PersistenceImage",
    "PointCloud",
    "Presentation",
    "RemoveOp",
    "RipsPersistence",
    "RipsRepresentative",
    "RipsRepresentatives",
    "RipsVineyard",
    "RivetInput",
    "Scale",
    "Simplex",
    "SliceLine",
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
    "bifiltration_presentation",
    "bigraded_betti",
    "box_filtration",
    "box_filtration_persistence",
    "cech_complex",
    "cech_persistence",
    "coarsen_presentation",
    "coupled_alpha_complex",
    "chromatic_alpha_complex",
    "chromatic_subcomplex_indices",
    "cubical_complex",
    "cubical_persistence",
    "cubical_vineyard",
    "degree_rips_presentation",
    "delaunay_cech_complex",
    "diagram_bottleneck",
    "diagram_wasserstein",
    "ellipsoidal_cech_complex",
    "ellipsoidal_cech_persistence",
    "rips_type_ellipsoid_complex",
    "rips_type_ellipsoid_persistence",
    "ellipsoids",
    "barcode",
    "firep_presentation",
    "flatten",
    "function_rips_presentation",
    "insert_op",
    "order_k_delaunay_mosaic",
    "order_k_delaunay_mosaic_persistence",
    "materialize",
    "parse_rivet_input",
    "persistence",
    "persistence_image",
    "persistence_landscape",
    "point_cloud",
    "remove_op",
    "rips_complex",
    "rips_persistence",
    "rips_vineyard",
    "rivet_presentation",
    "version",
    "vineyard",
    "volume_optimal_cycles",
    "wing_complex",
    "wing_persistence",
    "wings",
    "witness_complex",
    "zigzag_persistence",
]
