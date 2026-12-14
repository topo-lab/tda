//! The explicit representation `H_q(X)` of a ladder filtration, by dense
//! linear algebra. This is the ORACLE: it shares nothing with the zigzag path
//! except the input. It is cubic in the number of simplices and meant for
//! small complexes.
//!
//! At every vertex `v` of CL(n): cycles `Z_q = ker ∂_q`, boundaries
//! `B_q = im ∂_{q+1}`, and a basis of `H_q = Z_q / B_q` given by cycles that
//! complete a basis of `B_q` to one of `Z_q`. An arrow `u → v` maps a cycle of
//! `X_u` into the chains of `X_v` (inclusion) and reads off its coordinates
//! in the basis `[H_v | B_v]`.

use crate::ladder::complex::LadderFiltration;
use crate::ladder::error::LadderError;
use crate::ladder::field::Field;
use crate::ladder::linalg::Mat;
use crate::ladder::quiver::Vertex;
use crate::ladder::repr::Module;

/// `H_q` of one subcomplex, with the data needed to map into it.
pub(crate) struct VertexHomology {
    /// Index (into the filtration) of every q-simplex of the subcomplex, ascending.
    q_simplices: Vec<usize>,
    /// Columns: a basis of H_q as cycles in q-chain coordinates.
    pub(crate) basis: Mat,
    /// `[basis | boundary basis]`, full column rank.
    frame: Mat,
}

fn boundary_matrix(lf: &LadderFiltration, field: Field, rows: &[usize], cols: &[usize]) -> Mat {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(7);
    let mut pos = std::collections::HashMap::with_capacity(rows.len());
    for (k, &s) in rows.iter().enumerate() {
        pos.insert(s as u32, k);
    }
    let mut m = Mat::zeros(rows.len(), cols.len());
    for (j, &s) in cols.iter().enumerate() {
        for (i, &f) in lf.faces(s).iter().enumerate() {
            let k = *pos
                .get(&f)
                .expect("a face of a simplex of X_v is in X_v (closure and monotonicity)");
            m.set(k, j, field.sign(i));
        }
    }
    m
}

fn vertex_homology(lf: &LadderFiltration, field: Field, q: u8, v: Vertex) -> VertexHomology {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(7);
    subcomplex_homology(lf, field, q, &|s| lf.contains(v, s))
}

/// `H_q` of the subcomplex `{s : member(s)}` (which must be closed).
pub(crate) fn subcomplex_homology(
    lf: &LadderFiltration,
    field: Field,
    q: u8,
    member: &dyn Fn(usize) -> bool,
) -> VertexHomology {
    let at = |d: u8| -> Vec<usize> {
        (0..lf.len())
            .filter(|&s| lf.dim(s) == d && member(s))
            .collect()
    };
    let cq = at(q);
    let cycles = if q == 0 {
        Mat::identity(cq.len())
    } else {
        boundary_matrix(lf, field, &at(q - 1), &cq).nullspace(field)
    };
    let bounds = boundary_matrix(lf, field, &cq, &at(q + 1));
    // Pivots of [B | Z]: those in B span B, those in Z complete them to Z.
    let joined = bounds.hcat(&cycles);
    let (_, pivots) = joined.rref(field);
    let b_cols: Vec<usize> = pivots
        .iter()
        .copied()
        .filter(|&c| c < bounds.cols())
        .collect();
    let h_cols: Vec<usize> = pivots
        .iter()
        .copied()
        .filter(|&c| c >= bounds.cols())
        .collect();
    let basis = joined.select_cols(&h_cols);
    let frame = basis.hcat(&joined.select_cols(&b_cols));
    VertexHomology {
        q_simplices: cq,
        basis,
        frame,
    }
}

/// The matrix of `H_q(X_u) → H_q(X_v)` induced by inclusion (`X_u ⊆ X_v`).
pub(crate) fn induced(field: Field, hu: &VertexHomology, hv: &VertexHomology) -> Mat {
    let beta_u = hu.basis.cols();
    let beta_v = hv.basis.cols();
    if beta_u == 0 || beta_v == 0 {
        return Mat::zeros(beta_v, beta_u);
    }
    // Embed X_u's q-chains into X_v's coordinates.
    let mut embed = Mat::zeros(hv.q_simplices.len(), hu.q_simplices.len());
    for (j, s) in hu.q_simplices.iter().enumerate() {
        let i = hv
            .q_simplices
            .binary_search(s)
            .expect("X_u ⊆ X_v for u ≤ v");
        embed.set(i, j, 1);
    }
    let cycles = embed.mul(field, &hu.basis);
    let coords = hv
        .frame
        .solve(field, &cycles)
        .expect("a cycle of X_u is a cycle of X_v");
    let mut m = Mat::zeros(beta_v, beta_u);
    for i in 0..beta_v {
        for j in 0..beta_u {
            m.set(i, j, coords.get(i, j));
        }
    }
    m
}

/// `H_q(X)` as an explicit representation of CL(n) over GF(p).
pub fn homology_module(lf: &LadderFiltration, q: u8, field: Field) -> Result<Module, LadderError> {
    let n = lf.n();
    let lf = lf.truncated(q + 1);
    let hs: Vec<VertexHomology> = (1..=2u8)
        .flat_map(|r| (1..=n).map(move |c| Vertex::new(c, r)))
        .map(|v| vertex_homology(&lf, field, q, v))
        .collect();
    let h = |v: Vertex| &hs[v.index(n)];
    let dims = hs.iter().map(|x| x.basis.cols()).collect();
    let horizontal = [1u8, 2].map(|r| {
        (1..n)
            .map(|c| induced(field, h(Vertex::new(c, r)), h(Vertex::new(c + 1, r))))
            .collect::<Vec<_>>()
    });
    let vertical = (1..=n)
        .map(|c| induced(field, h(Vertex::new(c, 1)), h(Vertex::new(c, 2))))
        .collect();
    checked_module(field, n, dims, horizontal, vertical)
}

fn checked_module(
    field: Field,
    n: u32,
    dims: Vec<usize>,
    horizontal: [Vec<Mat>; 2],
    vertical: Vec<Mat>,
) -> Result<Module, LadderError> {
    let m = Module::new(n, dims, horizontal, vertical).map_err(LadderError::inconsistent)?;
    if !m.is_commutative(field) {
        return Err(LadderError::inconsistent(
            "the induced homology maps do not commute",
        ));
    }
    Ok(m)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A hollow triangle in the upper row that the lower row fills later.
    #[test]
    fn small_ladder() {
        let s = vec![
            vec![0],
            vec![1],
            vec![2],
            vec![0, 1],
            vec![1, 2],
            vec![0, 2],
            vec![0, 1, 2],
        ];
        let lower = vec![1, 1, 1, 1, 1, 2, 3];
        let upper = vec![1, 1, 1, 1, 1, 1, 3];
        let lf = LadderFiltration::from_simplices(3, &s, &lower, &upper).unwrap();
        let f = Field::new(3).unwrap();
        let m = homology_module(&lf, 1, f).unwrap();
        assert_eq!(m.dims(), &[0, 1, 0, 1, 1, 0]);
        let h0 = homology_module(&lf, 0, f).unwrap();
        assert_eq!(h0.dims(), &[1, 1, 1, 1, 1, 1]);
        // The lower cycle at column 2 maps to the upper cycle at column 2.
        assert_eq!(m.vertical(2).rank(f), 1);
        assert_eq!(m.horizontal(2, 1).rank(f), 1);
    }
}

#[test]
fn homology_contracts_require_compatible_maps_and_commuting_squares() {
    for p in [2, 3] {
        let f = Field::new(p).unwrap();
        let square = |right: Mat| {
            checked_module(
                f,
                2,
                vec![1; 4],
                [vec![Mat::identity(1)], vec![Mat::identity(1)]],
                vec![Mat::identity(1), right],
            )
        };
        square(Mat::identity(1)).unwrap();
        assert_eq!(
            square(Mat::identity(2)).unwrap_err(),
            LadderError::inconsistent("arrow (2,1)→(2,2) is 2×2, expected 1×1")
        );
        assert_eq!(
            square(Mat::zeros(1, 1)).unwrap_err(),
            LadderError::inconsistent("the induced homology maps do not commute")
        );
    }
}
