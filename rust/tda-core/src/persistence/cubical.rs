//! The cells of a cubical complex as a general cell complex, used for grids
//! that are neither 2D nor 3D (`cubical_any_dimension` in
//! `rust/tda-wasm/src/api.rs`).

use super::FilteredCells;
use crate::complex::{alloc, CubicalCells};
use crate::Error;

/// The cells of a T-construction cubical complex
/// ([`crate::complex::cubical_cells`]: bitmap positions in the order value,
/// dimension, position) as a general cell complex. A cell's facets are its
/// two faces across each axis along which it is open (an odd bitmap
/// coordinate). With the cubical boundary
/// `d(Q) = sum over the open axes a_0 < a_1 < ... of (-1)^i (Q_i^+ - Q_i^-)`,
/// `Q_i^+` and `Q_i^-` the faces at the upper and the lower end of axis
/// `a_i` ([28](https://topolab.ai/tda/docs/references/#kaczynski-mischaikow-and-mrozek-2004), section 2.2), listing `Q_i^+, Q_i^-` for even `i` and
/// `Q_i^-, Q_i^+` for odd `i` gives the reducer's alternating signs (facet
/// `j` carries `(-1)^j`).
#[derive(Clone, Debug)]
pub struct CubicalView<'a> {
    cells: &'a CubicalCells,
    /// Bitmap stride of each axis (axis 0 fastest).
    mult: Vec<u32>,
    /// Bitmap position -> position in the order.
    rank: Vec<u32>,
}

/// The axes along which bitmap position `cell` has an odd coordinate, as
/// bits (a grid of at most 2^32 - 1 cells has at most 20 axes). Axis 0 has
/// stride 1, so its coordinate is what the other axes leave: one division
/// per axis but the first.
#[inline]
fn open_axes(mult: &[u32], cell: u32) -> u32 {
    let mut rest = cell;
    let mut odd = 0u32;
    for a in (1..mult.len()).rev() {
        let c = rest / mult[a];
        rest -= c * mult[a];
        if c % 2 == 1 {
            odd |= 1 << a;
        }
    }
    odd | (rest & 1)
}

impl<'a> CubicalView<'a> {
    /// The view of `cells`, the complex of a grid of extents `extents` in
    /// the Rust core's order, the first axis fastest (the 0.3 API's NumPy
    /// `shape` reversed, as `cubicalComplex` hands it to the core). Checks
    /// that the cells are those of that grid: every bitmap position once,
    /// each at the dimension its position gives.
    pub fn new(extents: &[usize], cells: &'a CubicalCells) -> Result<CubicalView<'a>, Error> {
        if extents.is_empty() {
            return Err(Error::InvalidInput(
                "cubical view: the grid needs at least one axis".into(),
            ));
        }
        if let Some(i) = extents.iter().position(|&s| s == 0) {
            return Err(Error::InvalidInput(format!(
                "cubical view: extent {i} is 0"
            )));
        }
        let mut mult = memory_phase::capacity_vec!(extents.len(), (extents.len()) as u64);
        let mut total = 1u64;
        for &s in extents {
            mult.push(total as u32);
            total = (s as u64)
                .checked_mul(2)
                .and_then(|t| t.checked_add(1))
                .and_then(|t| t.checked_mul(total))
                .filter(|&t| t <= u64::from(u32::MAX))
                .ok_or_else(|| {
                    Error::TooLarge(format!(
                        "the cubical complex has more than {} cells, and cell positions are 32-bit; use a smaller image or volume",
                        u32::MAX
                    ))
                })?;
        }
        let total = total as usize;
        let n = cells.cells.len();
        if n != total || cells.dims.len() != total || cells.values.len() != total {
            return Err(Error::InvalidInput(format!(
                "cubical view: {n} cells, {} dimensions and {} values for a grid of {total} cells",
                cells.dims.len(),
                cells.values.len()
            )));
        }
        let mut rank = alloc(total, u32::MAX)?;
        for (k, &pos) in cells.cells.iter().enumerate() {
            if pos as usize >= total {
                return Err(Error::InvalidInput(format!(
                    "cubical view: cell {k} is at position {pos}, past the grid's {total} cells"
                )));
            }
            if rank[pos as usize] != u32::MAX {
                return Err(Error::InvalidInput(format!(
                    "cubical view: cells {} and {k} are both at position {pos}",
                    rank[pos as usize]
                )));
            }
            rank[pos as usize] = k as u32;
            let open = open_axes(&mult, pos).count_ones();
            if u32::from(cells.dims[k]) != open {
                return Err(Error::InvalidInput(format!(
                    "cubical view: cell {k} at position {pos} has dimension {}, but its position \
                     spans {open} axes",
                    cells.dims[k]
                )));
            }
        }
        Ok(CubicalView { cells, mult, rank })
    }
}

impl FilteredCells for CubicalView<'_> {
    #[inline]
    fn num_cells(&self) -> u32 {
        self.cells.cells.len() as u32
    }

    #[inline]
    fn dimension(&self, k: u32) -> u32 {
        u32::from(self.cells.dims[k as usize])
    }

    #[inline]
    fn value(&self, k: u32) -> f64 {
        self.cells.values[k as usize]
    }

    #[inline]
    fn facets<'b>(&'b self, k: u32, buf: &'b mut Vec<u32>) -> &'b [u32] {
        let cell = self.cells.cells[k as usize];
        let odd = open_axes(&self.mult, cell);
        // Two facets per open axis, written through a slice (no push).
        let m = 2 * odd.count_ones() as usize;
        memory_phase::capacity_resize!(buf, m, (m) as u64, 0);
        let out = &mut buf[..m];
        let mut j = 0;
        for (a, &stride) in self.mult.iter().enumerate() {
            if odd & (1 << a) == 0 {
                continue;
            }
            let upper = self.rank[(cell + stride) as usize];
            let lower = self.rank[(cell - stride) as usize];
            // Q_i^+, Q_i^- for even i, Q_i^-, Q_i^+ for odd i.
            let (first, second) = if j % 4 == 0 {
                (upper, lower)
            } else {
                (lower, upper)
            };
            out[j] = first;
            out[j + 1] = second;
            j += 2;
        }
        out
    }

    fn is_cell_complex(&self) -> bool {
        true
    }

    /// The constructor checked that the cells are those of the grid, so
    /// every cell's facets are its distinct faces one dimension down.
    fn is_trusted(&self) -> bool {
        true
    }
}

#[test]
fn bitmap_contracts() {
    let cells = crate::complex::cubical_cells(&[1], &[0.]).unwrap();
    for shape in [&[usize::MAX][..], &[1; 21]] {
        assert!(
            matches!(CubicalView::new(shape,&cells),Err(Error::TooLarge(m)) if m.contains("32-bit"))
        );
    }
}
