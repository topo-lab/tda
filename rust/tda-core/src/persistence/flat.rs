//! A filtered complex held as flat arrays, including prefixes of the Rust
//! core's [`Complex`].

use super::FilteredCells;
use crate::complex::Complex;
use crate::Error;

/// Cells `0..n` in filtration order, cell `k` of dimension `dims[k]` and
/// value `values[k]`, its facets `facets[offsets[k]..offsets[k + 1]]` as
/// cell indices (read only for dimensions `>= 1`), facet `j` carrying the
/// sign `(-1)^j`. Simplicial ([`FlatComplex::simplicial`]: a `d`-simplex
/// lists its `d + 1` facets, facet `j` omitting the `j`-th largest vertex) or
/// a general cell complex ([`FlatComplex::cellular`]: two facets per edge, at
/// least one per cell above).
#[derive(Clone, Copy, Debug)]
pub struct FlatComplex<'a> {
    dims: &'a [u8],
    values: &'a [f64],
    offsets: &'a [u32],
    facets: &'a [u32],
    cell_complex: bool,
    /// Built by the Rust core ([`FlatComplex::from_complex`]): see
    /// [`FilteredCells::is_trusted`].
    trusted: bool,
}

impl<'a> FlatComplex<'a> {
    /// A simplicial complex. The arrays must be consistent (one dimension
    /// per value, `n + 1` non-decreasing offsets within `facets`), which is
    /// checked here; what the cells list is checked by the reducers.
    pub fn simplicial(
        dims: &'a [u8],
        values: &'a [f64],
        offsets: &'a [u32],
        facets: &'a [u32],
    ) -> Result<FlatComplex<'a>, Error> {
        FlatComplex::new(dims, values, offsets, facets, false)
    }

    /// A general cell complex (cubical cells, a cone), arrays as for
    /// [`FlatComplex::simplicial`].
    pub fn cellular(
        dims: &'a [u8],
        values: &'a [f64],
        offsets: &'a [u32],
        facets: &'a [u32],
    ) -> Result<FlatComplex<'a>, Error> {
        FlatComplex::new(dims, values, offsets, facets, true)
    }

    fn new(
        dims: &'a [u8],
        values: &'a [f64],
        offsets: &'a [u32],
        facets: &'a [u32],
        cell_complex: bool,
    ) -> Result<FlatComplex<'a>, Error> {
        let n = values.len();
        check_lengths(n, dims.len(), offsets.len())?;
        if let Some(k) = offsets.windows(2).position(|w| w[1] < w[0]) {
            return Err(Error::InvalidInput(format!(
                "flat complex: offsets must be non-decreasing; offsets[{}] = {} < offsets[{k}] = {}",
                k + 1,
                offsets[k + 1],
                offsets[k]
            )));
        }
        if offsets[n] as usize > facets.len() {
            return Err(Error::InvalidInput(format!(
                "flat complex: offsets[{n}] = {} is past the end of facets ({} entries)",
                offsets[n],
                facets.len()
            )));
        }
        Ok(FlatComplex {
            dims,
            values,
            offsets,
            facets,
            cell_complex,
            trusted: false,
        })
    }

    /// The simplices of a Rust-core complex in its documented order (value,
    /// dimension, then lexicographic on the increasing vertex lists), with
    /// their facets (what `persistence(complex)` reduces). Prepares the
    /// complex's order and facets if it has not been. A trusted view
    /// ([`FilteredCells::is_trusted`]): the core lists the `d + 1` distinct
    /// facets of every `d`-simplex, each a `(d-1)`-simplex.
    pub fn from_complex(complex: &'a mut Complex) -> Result<FlatComplex<'a>, Error> {
        complex.prepare(false, true)?;
        let complex: &'a Complex = complex;
        let mut view = FlatComplex::simplicial(
            complex.dims(),
            complex.values(),
            complex.offsets(),
            complex.facets(),
        )?;
        view.trusted = true;
        Ok(view)
    }

    /// The first `count` cells (all of them if there are fewer). A prefix of
    /// a filtration order is a subcomplex: in the documented order, the
    /// simplices valued at most some value. Trusted if `self` is.
    pub fn prefix(&self, count: u32) -> FlatComplex<'a> {
        let c = (count as usize).min(self.values.len());
        FlatComplex {
            dims: &self.dims[..c],
            values: &self.values[..c],
            offsets: &self.offsets[..c + 1],
            ..*self
        }
    }
}

impl FilteredCells for FlatComplex<'_> {
    #[inline]
    fn num_cells(&self) -> u32 {
        self.values.len() as u32
    }

    #[inline]
    fn dimension(&self, k: u32) -> u32 {
        u32::from(self.dims[k as usize])
    }

    #[inline]
    fn value(&self, k: u32) -> f64 {
        self.values[k as usize]
    }

    #[inline]
    fn facets<'b>(&'b self, k: u32, _buf: &'b mut Vec<u32>) -> &'b [u32] {
        let k = k as usize;
        &self.facets[self.offsets[k] as usize..self.offsets[k + 1] as usize]
    }

    fn is_cell_complex(&self) -> bool {
        self.cell_complex
    }

    fn is_trusted(&self) -> bool {
        self.trusted
    }
}

fn check_lengths(n: usize, dimensions: usize, offset_count: usize) -> Result<(), Error> {
    if dimensions != n {
        return Err(Error::InvalidInput(format!(
            "flat complex: {} dimensions for {n} values",
            dimensions
        )));
    }
    if offset_count != n + 1 {
        return Err(Error::InvalidInput(format!(
            "flat complex: offsets must have length n + 1 = {}, got {}",
            n + 1,
            offset_count
        )));
    }
    if n > u32::MAX as usize {
        return Err(Error::TooLarge(format!(
            "flat complex: {n} cells; at most {} are supported",
            u32::MAX
        )));
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn length_contracts() {
    for n in [u32::MAX as usize, usize::MAX] {
        let Some(count) = n.checked_add(1) else {
            assert_eq!(n, usize::MAX);
            continue;
        };
        assert_eq!(check_lengths(n, n, count), Ok(()));
        assert_eq!(
            check_lengths(count, count, count + 1),
            Err(Error::TooLarge(
                "flat complex: 4294967296 cells; at most 4294967295 are supported".into()
            ))
        );
    }
}
