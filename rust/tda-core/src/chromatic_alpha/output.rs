//! Packed rows grouped by the high bits of the filtration order. Each bin
//! can be sorted, appended to the CSR and released independently.
use crate::alpha::FlatSimplices;
use crate::sort::f64_total_key;
use crate::Error;
use std::collections::BTreeMap;

#[derive(Default)]
pub(super) struct Rows {
    bins: BTreeMap<u16, Vec<u32>>,
    vertices: u32,
    count: usize,
}

impl Rows {
    pub(super) fn push(&mut self, simplex: &[u32], value: f64) -> Result<(), Error> {
        if !value.is_finite() {
            return Err(Error::InvalidInput(
                "squared radius exceeds binary64 range".into(),
            ));
        }
        self.vertices = self
            .vertices
            .checked_add(simplex.len() as u32)
            .ok_or_else(|| Error::TooLarge("simplex offsets exceed u32".into()))?;
        self.count += 1;
        let bits = f64_total_key(value);
        let bin = self.bins.entry((bits >> 48) as u16).or_default();
        // The bin supplies the high 16 bits. Store the arity in their place.
        bin.push(((bits >> 32) as u16 as u32) | ((simplex.len() as u32) << 16));
        bin.push(bits as u32);
        bin.extend_from_slice(simplex);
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
        for (prefix, data) in self.bins {
            order.clear();
            let mut pos = 0;
            while pos < data.len() {
                let header = data[pos];
                let arity = (header >> 16) as usize;
                let suffix = (u64::from(header as u16) << 32) | u64::from(data[pos + 1]);
                order.push(((suffix << 3) | arity as u64, pos + 2));
                pos += 2 + arity;
            }
            order.sort_unstable_by(|&(a, i), &(b, j)| {
                a.cmp(&b).then_with(|| {
                    let n = (a & 7) as usize;
                    data[i..i + n].cmp(&data[j..j + n])
                })
            });
            for &(key, start) in &order {
                let n = (key & 7) as usize;
                let ordered = (u64::from(prefix) << 48) | (key >> 3);
                let sign = 1 << 63;
                let bits = if ordered & sign != 0 {
                    ordered ^ sign
                } else {
                    !ordered
                };
                flat.values.push(f64::from_bits(bits));
                flat.vertices
                    .extend(data[start..start + n].iter().map(|&i| i as i32));
                flat.offsets.push(flat.vertices.len() as u32);
            }
        }
        flat
    }
}
