//! Packed rows grouped by the high bits of the filtration order. Within a
//! bin, fixed-size pages keep the vertex tuples in place as more rows arrive.
use crate::alpha::FlatSimplices;
use crate::Error;
use std::collections::BTreeMap;

const PAGE_WORDS: usize = 16 * 1024;

#[derive(Default)]
struct Bin {
    pages: Vec<Vec<u32>>,
}

impl Bin {
    fn push(&mut self, header: [u32; 2], simplex: &[u32]) {
        let needed = header.len() + simplex.len();
        if self.pages.is_empty() {
            // Many bins have only a few rows. Grow the first page on demand.
            self.pages.push(Vec::new());
        } else if self.pages.last().unwrap().len() + needed > PAGE_WORDS {
            self.pages.push(Vec::with_capacity(PAGE_WORDS));
        }
        let page = self.pages.last_mut().unwrap();
        page.extend_from_slice(&header);
        page.extend_from_slice(simplex);
    }

    fn vertices(&self, address: usize, arity: usize) -> &[u32] {
        let pos = address % PAGE_WORDS;
        &self.pages[address / PAGE_WORDS][pos..pos + arity]
    }
}

#[derive(Default)]
pub(super) struct Rows {
    bins: BTreeMap<u16, Bin>,
    vertices: u32,
    count: usize,
}

impl Rows {
    pub(super) fn push(&mut self, simplex: &[u32], value: f64) -> Result<(), Error> {
        self.vertices = self
            .vertices
            .checked_add(simplex.len() as u32)
            .ok_or_else(|| Error::TooLarge("simplex offsets exceed u32".into()))?;
        self.count += 1;
        // Squared births are nonnegative, with exact zero written as +0.
        // On this domain unsigned binary64 bits are already ordered.
        debug_assert!(value.is_finite() && value.is_sign_positive());
        let bits = value.to_bits();
        let bin = self.bins.entry((bits >> 48) as u16).or_default();
        // The bin supplies the high 16 bits. Store the arity in their place.
        let header = (bits >> 32) as u16 as u32 | ((simplex.len() as u32) << 16);
        bin.push([header, bits as u32], simplex);
        Ok(())
    }

    pub(super) fn into_flat(self) -> FlatSimplices {
        let mut flat = FlatSimplices {
            vertices: Vec::with_capacity(self.vertices as usize),
            offsets: Vec::with_capacity(self.count + 1),
            values: Vec::with_capacity(self.count),
        };
        flat.offsets.push(0);
        let mut order = Vec::new();
        for (prefix, bin) in self.bins {
            order.clear();
            for (i, page) in bin.pages.iter().enumerate() {
                let mut pos = 0;
                while pos < page.len() {
                    let header = page[pos];
                    let arity = (header >> 16) as usize;
                    let suffix = (u64::from(header as u16) << 32) | u64::from(page[pos + 1]);
                    order.push(((suffix << 3) | arity as u64, i * PAGE_WORDS + pos + 2));
                    pos += 2 + arity;
                }
            }
            order.sort_unstable_by(|&(a, i), &(b, j)| {
                a.cmp(&b).then_with(|| {
                    let n = (a & 7) as usize;
                    bin.vertices(i, n).cmp(bin.vertices(j, n))
                })
            });
            for &(key, address) in &order {
                let n = (key & 7) as usize;
                let ordered = (u64::from(prefix) << 48) | (key >> 3);
                flat.values.push(f64::from_bits(ordered));
                flat.vertices
                    .extend(bin.vertices(address, n).iter().map(|&v| v as i32));
                flat.offsets.push(flat.vertices.len() as u32);
            }
        }
        flat
    }
}

#[test]
fn packed_offsets_refuse_overflow_on_each_kind_of_row() {
    // A unique site and its copy emit a representative, a duplicate
    // vertex and their edge. Simulate an almost full vertex lane.
    for left in 0..=4 {
        let cloud = super::Cloud::new(&[1., 2., 1., 2.], 2, &[0, 0]).unwrap();
        let rows = Rows {
            vertices: u32::MAX - left,
            ..Rows::default()
        };
        if left == 4 {
            let mut rows = rows;
            rows.push(&[0], 0.).unwrap();
            rows.push(&[1], 0.).unwrap();
            rows.push(&[0, 1], 0.).unwrap();
            assert_eq!(rows.vertices, u32::MAX);
        } else {
            assert_eq!(
                super::build(cloud, 1., None, rows).unwrap_err(),
                Error::TooLarge("simplex offsets exceed u32".into())
            );
        }
    }
}
