//! Packed rows grouped by the high bits of the filtration order. Each bin
//! can be sorted, appended to the CSR and released independently.
use crate::alpha::FlatSimplices;
use crate::sort::f64_total_key;
use crate::Error;
use std::collections::BTreeMap;

#[derive(Default)]
struct Bin {
    words: Vec<u32>,
    vertices: usize,
}

#[derive(Default)]
pub(super) struct Rows {
    bins: BTreeMap<u16, Bin>,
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
        bin.vertices += simplex.len();
        let words = &mut bin.words;
        // The bin supplies the high 16 bits. Store the arity in their place.
        words.push(((bits >> 32) as u16 as u32) | ((simplex.len() as u32) << 16));
        words.push(bits as u32);
        words.extend_from_slice(simplex);
        Ok(())
    }

    pub(super) fn into_flat(self) -> FlatSimplices {
        let mut offsets = Vec::with_capacity(self.count + 1);
        let mut values = Vec::with_capacity(self.count);
        offsets.push(0);
        let mut order = Vec::new();
        let mut chunks = Vec::with_capacity(self.bins.len());
        let mut end = 0u32;
        for (prefix, bin) in self.bins {
            let data = bin.words;
            let mut chunk = Vec::with_capacity(bin.vertices);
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
                values.push(f64::from_bits(bits));
                chunk.extend(data[start..start + n].iter().map(|&i| i as i32));
                end += n as u32;
                offsets.push(end);
            }
            chunks.push(chunk);
        }
        // Allocate the contiguous vertex lane after retiring the packed
        // bins and their sort scratch. The offsets and radii are already final.
        drop(order);
        let mut chunks = chunks.into_iter();
        let mut vertices = chunks.next().unwrap_or_default();
        vertices.reserve_exact(self.vertices as usize - vertices.len());
        for chunk in chunks {
            vertices.extend_from_slice(&chunk);
        }
        FlatSimplices {
            vertices,
            offsets,
            values,
        }
    }
}
