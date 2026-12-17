"""Each array passed directly to PyO3 must be contiguous, in every position."""

import numpy as np
import pytest
from topolab_tda import _native as native

# Upper case marks an array. Keep the low-level signatures explicit so
# that a signature change cannot silently reduce the matrix of tests.
DTYPES = dict(D=np.float64, U=np.uint32, I=np.int32, B=np.uint8)
SCALARS = dict(d=1.0, i=1, u=1, b=False)
SIGNATURES = [
    ("filter_pairs", "Dd"),
    ("rips_complex", "Didi"),
    ("rips_complex_from_matrix", "Didi"),
    ("cubical_complex", "UD"),
    ("persistence", "IUDi"),
    ("vineyard", "IUDudiDbUb"),
    ("cubical_vineyard", "UDudiDbUb"),
    ("rips_vineyard", "DuududiDbUb"),
    ("PreparedComplex", "IUD"),
    ("cubical_persistence", "UDi"),
    ("cubical_vertex_persistence", "Duu"),
    ("rips_persistence", "Diidi"),
    ("rips_persistence_from_matrix", "Diidi"),
    ("rips_representatives", "Diidiiid"),
    ("rips_representatives_from_matrix", "Diidiiid"),
    ("zigzag_persistence", "Db"),
    ("volume_optimal_cycles", "IUDibddd"),
    ("diagram_bottleneck", "DD"),
    ("diagram_wasserstein", "DDdd"),
    ("persistence_landscape", "DiiD"),
    ("persistence_image", "Diibdddddd"),
    ("betti_curve", "DD"),
    ("betti_numbers", "Dd"),
    ("weighted_alpha_complex", "Ddd"),
    ("weighted_alpha_pipeline", "Ddibd"),
    ("delaunay_cech_complex", "Didid"),
    ("order_k_delaunay_mosaic", "Didi"),
    ("order_k_delaunay_mosaic_pipeline", "Didiib"),
    ("rips_type_ellipsoid_complex", "Diidid"),
    ("rips_type_ellipsoid_pipeline", "Diididib"),
    ("ellipsoidal_cech_complex", "Diidid"),
    ("ellipsoidal_cech_pipeline", "Diididib"),
    ("ellipsoid_geometry", "Diid"),
    ("wing_complex", "DddDid"),
    ("wing_pipeline", "DddDidib"),
    ("wing_geometry", "DddD"),
    ("box_filtration", "Diddiib"),
    ("box_filtration_pipeline", "Diddiibib"),
    ("cech_complex", "Didi"),
    ("cech_pipeline", "Didiib"),
    ("witness_complex", "Diidi"),
    ("chromatic_alpha_complex", "DuDdib"),
    ("function_rips_presentation", "DiDdi"),
    ("function_rips_presentation_from_matrix", "DiDdi"),
    ("degree_rips_presentation", "Didi"),
    ("degree_rips_presentation_from_matrix", "Didi"),
    ("bifiltration_presentation", "BDUUi"),
    ("multicritical_presentation", "BUDUUi"),
    ("presentation_invariants", "DDUUUU"),
    ("presentation_slices", "DDUUUUDB"),
    ("presentation_coarsen", "DDUUUUiiDD"),
    ("firep_presentation", "DUUDUUi"),
    ("TwoParameterArrangement", "DDUUUU"),
    ("ladder_interval_approximation", "uUUUUuu"),
    ("ladder_decompose_cl4", "uUUUUuu"),
    ("ladder_course_rank", "uUUUUUuu"),
    ("ladder_rips_thinning", "DuBDu"),
    ("barcodes", "DB"),
]


@pytest.mark.parametrize(
    "name,signature,index",
    [(name, sig, j) for name, sig in SIGNATURES for j, c in enumerate(sig) if c in DTYPES],
)
def test_reject_a_strided_view_before_reading_the_complex(name, signature, index):
    args = [np.zeros(4, DTYPES[c]) if c in DTYPES else SCALARS[c] for c in signature]
    args[index] = np.arange(8, dtype=DTYPES[signature[index]])[::2]
    assert not args[index].flags.c_contiguous
    if name == "barcodes":
        p = native.function_rips_presentation(np.array([0., 2.]), 1, np.array([0., 1.]), 2., 0)
        handle = native.TwoParameterArrangement(*p)
        call = handle.barcodes
    else:
        call = getattr(native, name)
    with pytest.raises(TypeError, match="not contiguous or is misaligned"):
        call(*args)
    np.testing.assert_array_equal(args[index], [0, 2, 4, 6])
    if name == "barcodes":
        assert not handle.disposed
        handle.dispose()
    # An independent control also checks that no pending Python error leaked.
    np.testing.assert_array_equal(native.filter_pairs(np.array([0., 0., 2.]), 0.), [0., 0., 2.])
