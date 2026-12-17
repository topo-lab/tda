//! The persistence of a [`Complex`] ([`Complex::persistence`]), with the
//! simplices of each pair ([`Complex::persistence_with_simplices`]), and the
//! one-call functions of the npm package's `persistence` and
//! `getPersistentPairs` ([`complex_persistence`], [`persistent_pairs`]).

use super::{persistence_diagram_auto, validate_coefficient_field, Diagram, FlatComplex};
use crate::complex::{check_list_offsets, close_simplices, Complex};
use crate::{Error, Pair};

impl Complex {
    /// The persistence diagram of the complex over Z/`coeff_field` (a prime
    /// up to 2^31 - 1, [`crate::MAX_MODULUS`]): the complex, or its
    /// [`Complex::lowered`] copy when a face is valued above one of its
    /// cofaces (possible only with [`crate::complex::Monotonicity::Keep`]),
    /// read by [`FlatComplex::from_complex`] and reduced by
    /// [`persistence_diagram_auto`]. The order and the facets are computed
    /// here if [`Complex::prepare`] has not computed them. An empty complex
    /// has an empty diagram (the field is still checked).
    ///
    /// The cells of the diagram's pairs are positions in the documented order
    /// of the complex reduced: this complex, or its lowered copy.
    ///
    /// This is what every simplicial builder of the npm package (`…Persistence`)
    /// and `PreparedComplex.persistence` reduce.
    ///
    /// # Errors
    ///
    /// In this order: [`Error::TooLarge`] when the lowering, the order or the
    /// facets run out of memory; then the reducer's ([`persistence_diagram_auto`]),
    /// the field first ("coefficient field must be a prime, got {p}").
    pub fn persistence(&mut self, coeff_field: i32) -> Result<Diagram, Error> {
        match self.lowered()? {
            Some(mut low) => reduce(&mut low, coeff_field),
            None => reduce(self, coeff_field),
        }
    }

    /// [`Complex::persistence`] with the simplices that create and destroy
    /// each pair, as vertex lists (ids increasing). Computes the vertex lists
    /// of the complex reduced if they are not.
    ///
    /// # Errors
    ///
    /// As [`Complex::persistence`].
    pub fn persistence_with_simplices(&mut self, coeff_field: i32) -> Result<SimplexPairs, Error> {
        match self.lowered()? {
            Some(mut low) => with_simplices(&mut low, coeff_field),
            None => with_simplices(self, coeff_field),
        }
    }
}

fn reduce(c: &mut Complex, coeff_field: i32) -> Result<Diagram, Error> {
    let view = FlatComplex::from_complex(c)?;
    persistence_diagram_auto(&view, coeff_field)
}

fn with_simplices(c: &mut Complex, coeff_field: i32) -> Result<SimplexPairs, Error> {
    c.prepare(true, true)?;
    let diagram = reduce(c, coeff_field)?;
    let (ids, starts) = (c.vertices(), c.offsets());
    let mut out = SimplexPairs::empty();
    let mut add = |k: Option<u32>| {
        if let Some(k) = k {
            let at = out.vertices.len();
            let k = k as usize;
            out.vertices
                .extend_from_slice(&ids[starts[k] as usize..starts[k + 1] as usize]);
            out.vertices[at..].sort_unstable();
        }
        out.simplex_offsets.push(out.vertices.len() as u32);
    };
    for p in diagram.pairs() {
        add(Some(p.birth_cell));
        add(p.death_cell);
    }
    out.diagram = diagram;
    Ok(out)
}

/// A diagram with the simplices of its pairs: pair `i` of
/// `diagram.pairs()` is created by the simplex
/// `vertices[simplex_offsets[2 i]..simplex_offsets[2 i + 1]]` and destroyed
/// by `vertices[simplex_offsets[2 i + 1]..simplex_offsets[2 i + 2]]` (empty
/// for an essential class), vertex ids increasing.
#[derive(Clone, Debug, PartialEq)]
pub struct SimplexPairs {
    /// The diagram.
    pub diagram: Diagram,
    /// `2 m + 1` offsets into `vertices` for `m` pairs, starting at 0.
    pub simplex_offsets: Vec<u32>,
    /// The vertex ids of the simplices, pair by pair, birth then death.
    pub vertices: Vec<i32>,
}

impl SimplexPairs {
    fn empty() -> SimplexPairs {
        SimplexPairs {
            diagram: Diagram::default(),
            simplex_offsets: vec![0],
            vertices: Vec::new(),
        }
    }
}

/// The persistence diagram of a filtered simplicial complex given as CSR
/// arrays, over Z/`coeff_field`, as the npm package's
/// `persistence(complex, { coeff })` computes it: simplex `k` has the vertex
/// ids `vertices[offsets[k]..offsets[k + 1]]` and the value
/// `filtrations[k]`.
///
/// In this order: the field ([`validate_coefficient_field`]); the complex
/// validated and ordered by [`Complex::from_flat`] (closed, monotone, no
/// repeated simplex or vertex, no NaN); an empty complex refused; the order
/// and facets ([`Complex::prepare`]); [`Complex::persistence`]. The pairs
/// come in the reducer's order: by dimension, within a dimension the finite
/// pairs in the order of their death simplex, then the essential classes in
/// the order of their birth simplex.
///
/// The npm options: `coeff` is `coeff_field` (default 2); `minPersistence`
/// (default 0) is [`crate::min_persistence::keeps_pair`] applied to the pairs.
/// A [`Complex`] prepared once and reduced per field is npm's
/// `prepareComplex`: [`Complex::from_flat`], [`Complex::prepare`] with
/// facets, then [`Complex::persistence`] per query.
///
/// ```
/// use topolab_tda::persistence::complex_persistence;
///
/// // The boundary of a triangle: three vertices at 0, three edges at 1, 2, 3.
/// let vertices = [0, 1, 2, 0, 1, 1, 2, 0, 2];
/// let offsets = [0, 1, 2, 3, 5, 7, 9];
/// let values = [0.0, 0.0, 0.0, 1.0, 2.0, 3.0];
/// let pairs = complex_persistence(&vertices, &offsets, &values, 2)?;
///
/// // Two components destroyed at 1 and 2, one that persists, and the loop
/// // created at 3 that persists.
/// let dims: Vec<u32> = pairs.iter().map(|p| p.dim).collect();
/// assert_eq!(dims, [0, 0, 0, 1]);
/// assert_eq!((pairs[3].birth, pairs[3].death), (3.0, f64::INFINITY));
/// # Ok::<(), topolab_tda::Error>(())
/// ```
///
/// # Errors
///
/// [`Error::InvalidInput`]: "coefficient field must be a prime, got {p}";
/// the refusals of [`Complex::from_flat`]; "Cannot compute persistence from
/// empty complex". [`Error::TooLarge`] past the complex's limits.
pub fn complex_persistence(
    vertices: &[i32],
    offsets: &[u32],
    filtrations: &[f64],
    coeff_field: i32,
) -> Result<Vec<Pair>, Error> {
    validate_coefficient_field(coeff_field)?;
    let mut c = Complex::from_flat(vertices, offsets, filtrations)?;
    if c.is_empty() {
        return Err(Error::InvalidInput(
            "Cannot compute persistence from empty complex".into(),
        ));
    }
    c.prepare(false, true)?;
    Ok(c.persistence(coeff_field)?.to_pairs())
}

/// The pairs of a list of simplices with the simplices that create and
/// destroy them (the npm package's test hook `getPersistentPairs`): the
/// list closed by [`close_simplices`] (every face of a listed simplex added
/// at the smallest value of the listed simplices containing it), then
/// [`Complex::persistence_with_simplices`] over Z/`coeff_field`.
///
/// In this order: `offsets` checked against `filtrations` and `vertices`;
/// an empty list has no pair (the field is not checked); the list closed;
/// the field; a closed list with no simplex (every listed simplex empty)
/// has no pair; the explicit complex ([`Complex::from_flat`]) and its order,
/// facets and vertex lists ([`Complex::prepare`]); the reduction.
///
/// # Errors
///
/// [`Error::InvalidInput`]: "offsets must have one entry more than
/// filtrations", "offsets must rise from 0 to the number of vertex ids",
/// the refusals of [`close_simplices`] and of [`Complex::from_flat`],
/// "coefficient field must be a prime, got {p}". [`Error::TooLarge`]: "the
/// complex has more than 2^32 - 1 vertex entries", and past the complex's
/// limits.
pub fn persistent_pairs(
    vertices: &[i32],
    offsets: &[u32],
    filtrations: &[f64],
    coeff_field: i32,
) -> Result<SimplexPairs, Error> {
    check_list_offsets(vertices, offsets, filtrations.len())?;
    if filtrations.is_empty() {
        return Ok(SimplexPairs::empty());
    }
    let list = close_simplices(vertices, offsets, filtrations)?;
    validate_coefficient_field(coeff_field)?;
    if list.is_empty() {
        return Ok(SimplexPairs::empty());
    }
    let mut c = Complex::from_flat(&list.vertices, &list.offsets, &list.values)?;
    c.prepare(true, true)?;
    c.persistence_with_simplices(coeff_field)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_listed_triangle_brings_its_faces() {
        let r = persistent_pairs(&[0, 1, 2], &[0, 3], &[1.0], 2).unwrap();
        // One component persists; the loop of the third edge is destroyed by
        // the triangle at length zero (left out).
        assert_eq!(r.diagram.to_pairs().len(), 1);
        assert_eq!(r.simplex_offsets, vec![0, 1, 1]);
        assert_eq!(r.vertices, vec![0]);
        assert_eq!(
            persistent_pairs(&[], &[0], &[], 4).unwrap(),
            SimplexPairs::empty()
        );
        assert_eq!(
            persistent_pairs(&[0, 1, 2], &[0, 3], &[1.0], 4).unwrap_err(),
            Error::InvalidInput("coefficient field must be a prime, got 4".into())
        );
    }

    #[test]
    fn the_one_call_is_the_steps() {
        let vertices = [0, 1, 2, 0, 1, 1, 2, 0, 2, 0, 1, 2];
        let offsets = [0, 1, 2, 3, 5, 7, 9, 12];
        let values = [0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0];
        let pairs = complex_persistence(&vertices, &offsets, &values, 3).unwrap();
        let mut c = Complex::from_flat(&vertices, &offsets, &values).unwrap();
        assert_eq!(c.persistence(3).unwrap().to_pairs(), pairs);
        assert_eq!(
            pairs,
            vec![
                Pair {
                    dim: 0,
                    birth: 0.0,
                    death: 1.0
                },
                Pair {
                    dim: 0,
                    birth: 0.0,
                    death: 2.0
                },
                Pair {
                    dim: 0,
                    birth: 0.0,
                    death: f64::INFINITY
                },
                Pair {
                    dim: 1,
                    birth: 3.0,
                    death: 4.0
                },
            ]
        );
        assert_eq!(
            complex_persistence(&[], &[0], &[], 2).unwrap_err(),
            Error::InvalidInput("Cannot compute persistence from empty complex".into())
        );
        let mut empty = Complex::from_flat(&[], &[0], &[]).unwrap();
        assert!(empty.persistence(2).unwrap().is_empty());
    }
}

#[cfg(test)]
mod one_call_contracts {
    use super::*;
    use crate::complex::Monotonicity;

    #[test]
    fn inverted_edge_lowers_its_late_vertex_on_a_copy() {
        let mut c = Complex::from_flat_with(
            &[0, 1, 0, 1],
            &[0, 1, 2, 4],
            &[0., 3., 1.],
            Monotonicity::Keep,
        )
        .unwrap();
        c.prepare(true, true).unwrap();
        for p in [2, 5] {
            let d = c.persistence(p).unwrap();
            let with = c.persistence_with_simplices(p).unwrap();
            assert_eq!(d.birth_death(0), [0., f64::INFINITY]);
            assert_eq!(d, with.diagram);
            assert_eq!(with.vertices, [0]);
            assert_eq!(with.simplex_offsets, [0, 1, 1]);
            assert_eq!(c.values(), [0., 1., 3.]);
        }
    }
    #[test]
    fn malformed_lists_and_empty_simplex_are_distinct() {
        let invalid = |m: &str| Error::InvalidInput(m.into());
        assert_eq!(
            complex_persistence(&[], &[], &[], 6).unwrap_err(),
            invalid("coefficient field must be a prime, got 6")
        );
        assert_eq!(
            complex_persistence(&[3], &[0, 1], &[f64::NAN], 2).unwrap_err(),
            invalid("the value of simplex 0 is NaN")
        );
        assert_eq!(
            persistent_pairs(&[], &[], &[], 2).unwrap_err(),
            invalid("offsets must have one entry more than filtrations")
        );
        assert_eq!(
            persistent_pairs(&[3], &[0, 1], &[f64::NAN], 2).unwrap_err(),
            invalid("the value of simplex 0 is NaN")
        );
        assert_eq!(
            persistent_pairs(&[], &[0, 0], &[1.], 2).unwrap(),
            SimplexPairs::empty()
        );
    }
}
