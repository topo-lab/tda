//! Native scale driver. Arguments: point count, ambient dimension, colours.
//! The parent process can measure peak RSS, including the returned CSR arrays.
use std::time::Instant;
use topolab_tda::chromatic_alpha::chromatic_alpha_complex;

fn main() {
    let args: Vec<usize> = std::env::args()
        .skip(1)
        .map(|s| s.parse().unwrap())
        .collect();
    let [n, d, colors]: [usize; 3] = args.try_into().expect("point count, dimension, colours");
    let mut seed = 237u64;
    let p: Vec<f64> = (0..n * d)
        .map(|_| {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        })
        .collect();
    let labels: Vec<_> = (0..n).map(|i| (i % colors) as u32).collect();
    let start = Instant::now();
    let k = chromatic_alpha_complex(&p, d, &labels, f64::INFINITY, None).unwrap();
    let elapsed = start.elapsed();
    assert_eq!(k.offsets.len(), k.values.len() + 1);
    assert!(k.values.windows(2).all(|w| w[0] <= w[1]));
    assert_eq!(k.values.iter().take_while(|&&r| r == 0.).count(), n);
    println!(
        "{n},{d},{colors},{},{:.6}",
        k.values.len(),
        elapsed.as_secs_f64()
    );
}
